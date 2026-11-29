#pragma once

#include <exigence/exigence.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace metasurface {

namespace ex = exigence;
namespace dr = drjit;

struct RunConfig {
    size_t nx               = 96;
    size_t ny               = 96;
    size_t epochs           = 60;
    size_t steps            = 360;
    size_t segment_steps    = 12;
    size_t evo_export_every = 15;
    size_t record_stride    = 8;
    double r_min_cells      = 2.5;
    double beta_init        = 1.5;
    double beta_max         = 12.0;
    double delta_eta        = 0.12;
    double robust_alpha     = 6.0;
    double lr_study1        = 0.08;
    double lr_study2        = 0.06;
    double t_limit          = 0.12;
    double vol_max_window   = 0.55;
    std::filesystem::path out_dir = "outputs";
};

struct Study1Summary {
    double init_loss          = 0.0;
    double final_loss         = 0.0;
    double final_transmittance = 0.0;
    double final_reflectance  = 0.0;
    double final_absorption   = 0.0;
    double final_peak_temp    = 0.0;
    double final_hurst        = 0.0;
    double final_fractal_dim  = 0.0;
    size_t design_dofs        = 0;
    size_t open_mesh_edges    = 0;
};

struct Study2Summary {
    double init_loss         = 0.0;
    double final_loss        = 0.0;
    double final_focus_ratio = 0.0;
    double final_peak_temp   = 0.0;
    double final_fractal_dim = 0.0;
    size_t design_dofs       = 0;
    size_t attr_entries      = 0;
};

namespace detail {

template <ex::FieldBackend B>
struct DomainMasks {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;

    Float design_window;   ///< 1 inside metasurface slab [0.36, 0.64] x [0.18, 0.82], 0 outside
    Float src_profile;     ///< Incident plane-wave line source profile at x = 0.20
    Float rx_monitor;      ///< Reflected field monitor band [0.24, 0.29] x [0.20, 0.80]
    Float tx_monitor;      ///< Transmitted field monitor band [0.72, 0.80] x [0.18, 0.82]
    Float target_zone;     ///< Study 2 upper focus zone [0.74, 0.84] x [0.58, 0.78]
    Float shadow_zone;     ///< Study 2 lower protected zone [0.74, 0.84] x [0.22, 0.42]
    UInt32 rx_idx;         ///< Compact index list of rx_monitor cells for background subtraction

    Scalar design_area_frac = Scalar(0);
    Scalar rx_norm          = Scalar(1);
    Scalar tx_norm          = Scalar(1);
    Scalar target_norm      = Scalar(1);
    Scalar shadow_norm      = Scalar(1);
};

template <ex::FieldBackend B>
[[nodiscard]] DomainMasks<B> build_masks(const ex::StaggeredGrid2D<B> &stag) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const Float &cx = stag.cc_x();
    const Float &cy = stag.cc_y();
    const Float &vx = stag.v_x();
    const Float &vy = stag.v_y();
    const Scalar dx = stag.dx();

    auto box_mask = [](const Float &x, const Float &y,
                       Scalar x0, Scalar x1, Scalar y0, Scalar y1) -> Float {
        auto m = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1);
        return dr::select(m, Float(Scalar(1)), Float(Scalar(0)));
    };

    DomainMasks<B> dm;
    dm.design_window = box_mask(cx, cy, Scalar(0.36), Scalar(0.64), Scalar(0.18), Scalar(0.82));
    dm.rx_monitor    = box_mask(vx, vy, Scalar(0.24), Scalar(0.29), Scalar(0.20), Scalar(0.80));
    dm.tx_monitor    = box_mask(vx, vy, Scalar(0.72), Scalar(0.80), Scalar(0.18), Scalar(0.82));
    dm.target_zone   = box_mask(vx, vy, Scalar(0.74), Scalar(0.84), Scalar(0.58), Scalar(0.78));
    dm.shadow_zone   = box_mask(vx, vy, Scalar(0.74), Scalar(0.84), Scalar(0.22), Scalar(0.42));

    // Smooth Gaussian-in-x, super-Gaussian-in-y incident source sheet at x = 0.20
    const Scalar sx = Scalar(1.5) * dx;
    Float dx_src    = (vx - Scalar(0.20)) / sx;
    Float dy_src    = (vy - Scalar(0.50)) / Scalar(0.28);
    Float dy2       = dy_src * dy_src;
    Float dy6       = dy2 * dy2 * dy2;
    dm.src_profile  = dr::exp(Scalar(-0.5) * dx_src * dx_src) * dr::exp(-dy6);

    Float d_mean = dr::mean(dm.design_window);
    Float rx_sum = dr::sum(dm.rx_monitor);
    Float tx_sum = dr::sum(dm.tx_monitor);
    Float tg_sum = dr::sum(dm.target_zone);
    Float sh_sum = dr::sum(dm.shadow_zone);
    dr::eval(dm.design_window, dm.src_profile, dm.rx_monitor, dm.tx_monitor,
             dm.target_zone, dm.shadow_zone, d_mean, rx_sum, tx_sum, tg_sum, sh_sum);

    dm.design_area_frac = d_mean[0];
    dm.rx_norm          = Scalar(1) / std::max(Scalar(1), rx_sum[0]);
    dm.tx_norm          = Scalar(1) / std::max(Scalar(1), tx_sum[0]);
    dm.target_norm      = Scalar(1) / std::max(Scalar(1), tg_sum[0]);
    dm.shadow_norm      = Scalar(1) / std::max(Scalar(1), sh_sum[0]);

    auto rx_host = B::to_host(dm.rx_monitor);
    std::vector<uint32_t> rx_ids;
    rx_ids.reserve(rx_host.size() / 16);
    for (uint32_t i = 0; i < static_cast<uint32_t>(rx_host.size()); ++i) {
        if (rx_host[i] > Scalar(0.5))
            rx_ids.push_back(i);
    }
    dm.rx_idx = dr::load<typename B::UInt32>(rx_ids.data(), rx_ids.size());
    dr::eval(dm.rx_idx);
    return dm;
}

struct CoupledMaterialParams {
    double eps_void    = 1.0;
    double eps_solid   = 3.5;
    double sigma_void  = 0.0;
    double sigma_solid = 14.0;
    double kappa_void  = 4.0e-4;
    double kappa_solid = 2.5e-3;
    double joule_gain  = 0.85;
    double h_cool      = 0.35;
    double ramp_q_eps  = 3.0;
    double ramp_q_sig  = 4.0;
    double ramp_q_kap  = 3.0;
};

struct CoupledFieldIds {
    ex::FieldId ez;
    ex::FieldId hx;
    ex::FieldId hy;
    ex::FieldId temp;
};

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .ez   = sc->add_field("Ez", dof_count, 1),
        .hx   = sc->add_field("Hx", dof_count, 1),
        .hy   = sc->add_field("Hy", dof_count, 1),
        .temp = sc->add_field("T",  dof_count, 1),
    };
    return { std::move(sc), ids };
}

/// Broadband modulated Gaussian incident pulse J(t).
template <ex::FieldBackend B>
[[nodiscard]] typename B::Float incident_pulse_amplitude(const typename B::Float &t_op,
                                                         typename B::Scalar t0,
                                                         typename B::Scalar width,
                                                         typename B::Scalar omega0,
                                                         typename B::Scalar amp) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    Float tau = (t_op - t0) / width;
    return amp * dr::exp(Scalar(-0.5) * tau * tau) * dr::sin(omega0 * (t_op - t0));
}

/// Safe CFL timestep covering both 2D Yee EM propagation (c = 1) and explicit thermal diffusion.
inline double compute_safe_dt(double dx, double dy, const CoupledMaterialParams &mat) {
    const double h      = std::min(dx, dy);
    const double dt_em  = 0.45 * h / std::sqrt(2.0);
    const double dt_th  = 0.18 * (h * h) / std::max(1e-12, mat.kappa_solid);
    return std::min(dt_em, dt_th);
}

/// Single coupled 2D TM-Maxwell (staggered Yee + matched PML) + conservative Joule thermal step.
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_tm_thermal(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    typename B::Scalar t,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &pml_v,
    const typename B::Float &rho_win,
    const typename B::Float &jz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Ez = y.field(ids.ez);
    const Float &Hx = y.field(ids.hx);
    const Float &Hy = y.field(ids.hy);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    // 1. Material properties mapped from projected windowed density (RAMP preserves nucleation grads)
    Float eps_cc   = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.eps_void),
                                             static_cast<Scalar>(mat.eps_solid),
                                             static_cast<Scalar>(mat.ramp_q_eps));
    Float sigma_cc = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.sigma_void),
                                             static_cast<Scalar>(mat.sigma_solid),
                                             static_cast<Scalar>(mat.ramp_q_sig));
    Float kappa_cc = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.kappa_void),
                                             static_cast<Scalar>(mat.kappa_solid),
                                             static_cast<Scalar>(mat.ramp_q_kap));

    Float eps_v    = stag.cell_to_vertex(eps_cc);
    Float sigma_v  = stag.cell_to_vertex(sigma_cc);
    Float kappa_fx = stag.cell_to_fx_harmonic(kappa_cc);
    Float kappa_fy = stag.cell_to_fy_harmonic(kappa_cc);

    // 2. Faraday update on faces (FX, FY): mu = 1, semi-implicit matched PML damping
    Vec2 curl_E = stag.curl_vertex_to_faces(Ez);
    Float hx_next = ((Scalar(1) - hdt * pml_fx) * Hx - dt_op * curl_E.x()) /
                    (Scalar(1) + hdt * pml_fx);
    Float hy_next = ((Scalar(1) - hdt * pml_fy) * Hy - dt_op * curl_E.y()) /
                    (Scalar(1) + hdt * pml_fy);

    // 3. Ampere-Maxwell update on vertices (V): semi-implicit Ohmic + PML damping
    Float curl_H  = stag.curl_faces_to_vertex(hx_next, hy_next);
    Float gamma_e = (sigma_v + pml_v) / eps_v;
    Float ez_next = ((Scalar(1) - hdt * gamma_e) * Ez + (dt_op / eps_v) * (curl_H - jz_total)) /
                    (Scalar(1) + hdt * gamma_e);

    // 4. Conservative thermal diffusion + Ohmic Joule heating + semi-implicit surface cooling
    Float ez_sq   = Scalar(0.5) * (Ez * Ez + ez_next * ez_next);
    Float q_joule = static_cast<Scalar>(mat.joule_gain) * sigma_v * ez_sq;
    Vec2 grad_T   = stag.grad_cell_to_faces(T);
    Float div_q   = stag.div_faces_to_cell(kappa_fx * grad_T.x(), kappa_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_joule)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));

    (void) t;
    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.ez, std::move(ez_next));
    out.set_field(ids.hx, std::move(hx_next));
    out.set_field(ids.hy, std::move(hy_next));
    out.set_field(ids.temp, std::move(t_next));
    return out;
}

/// Write a 2D field table CSV for matplotlib/seaborn plotting scripts.
inline void write_fields_csv(const std::filesystem::path &path,
                             const std::vector<std::string> &cols,
                             const std::vector<std::vector<double>> &data) {
    if (path.has_parent_path() && !path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());
    std::ofstream os(path, std::ios::trunc);
    EXIGENCE_CHECK(os.is_open(), "Failed to open CSV file: " + path.string());
    os << std::setprecision(8);
    for (size_t c = 0; c < cols.size(); ++c)
        os << cols[c] << (c + 1 < cols.size() ? "," : "\n");
    const size_t n = data.empty() ? 0 : data[0].size();
    for (size_t i = 0; i < n; ++i) {
        for (size_t c = 0; c < data.size(); ++c)
            os << data[c][i] << (c + 1 < data.size() ? "," : "\n");
    }
}

template <ex::FieldBackend B>
[[nodiscard]] std::vector<double> to_host_double(const typename B::Float &arr) {
    auto h = B::to_host(dr::detach(arr));
    std::vector<double> out(h.size());
    for (size_t i = 0; i < h.size(); ++i)
        out[i] = static_cast<double>(h[i]);
    return out;
}

} // namespace detail

// ===========================================================================
// Study 1: Multi-Scale Pyramid Broadband Metasurface + Thermal + Robustness
// ===========================================================================
template <ex::FieldBackend B>
[[nodiscard]] Study1Summary run_study1_pyramid_absorber(const RunConfig &cfg) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const std::filesystem::path study_dir = cfg.out_dir / "study1";
    const std::filesystem::path evo_dir   = study_dir / "evolution";
    const std::filesystem::path vtk_dir   = study_dir / "trajectory_vtk";
    std::filesystem::create_directories(evo_dir);

    const size_t nx        = cfg.nx;
    const size_t ny        = cfg.ny;
    const size_t n_cells   = nx * ny;
    const size_t pml_cells = std::max<size_t>(8, nx / 10);

    ex::StaggeredGrid2D<B> stag({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.0,
        .x_max    = 1.0,
        .y_min    = 0.0,
        .y_max    = 1.0,
        .topology = ex::BoundaryTopology::Clamped,
    });

    const double dx = static_cast<double>(stag.dx());
    const double dy = static_cast<double>(stag.dy());
    ex::StructuredGrid2D<B> grid2d({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.5 * dx,
        .x_max    = 1.0 - 0.5 * dx,
        .y_min    = 0.5 * dy,
        .y_max    = 1.0 - 0.5 * dy,
        .topology = ex::BoundaryTopology::Clamped,
    });

    auto pml = stag.build_pml({
        .pml_cells = pml_cells,
        .sigma_max = 28.0,
        .order     = 3.0,
        .x_min     = true,
        .x_max     = true,
        .y_min     = true,
        .y_max     = true,
    });
    Float pml_fx = pml.sigma_x_fx + pml.sigma_y_fx;
    Float pml_fy = pml.sigma_x_fy + pml.sigma_y_fy;
    Float pml_v  = pml.sigma_x_v  + pml.sigma_y_v;
    dr::eval(pml_fx, pml_fy, pml_v);

    const detail::CoupledMaterialParams mat {};
    const auto masks          = detail::build_masks<B>(stag);
    const auto [schema, ids]  = detail::make_schema(n_cells);
    const double dt_d         = detail::compute_safe_dt(dx, dy, mat);
    const Scalar dt_s         = static_cast<Scalar>(dt_d);
    const double t_total      = dt_d * static_cast<double>(cfg.steps);

    // Broadband incident pulse parameters (physical time scales independent of t_total)
    const Scalar pulse_t0    = static_cast<Scalar>(0.14);
    const Scalar pulse_w     = static_cast<Scalar>(0.045);
    const Scalar pulse_omega = static_cast<Scalar>(2.0 * std::numbers::pi * 6.5);
    const Scalar pulse_amp   = static_cast<Scalar>(60.0);

    auto incident_jz = [&](Scalar t_mid) -> Float {
        Float amp = detail::incident_pulse_amplitude<B>(
            B::opaque_scalar(t_mid), pulse_t0, pulse_w, pulse_omega, pulse_amp);
        return amp * masks.src_profile;
    };

    // 1. Reference free-space rollout (rho = 0): record rx_monitor baseline for exact
    //    background-field subtraction (Ez_refl = Ez - Ez_ref) and energy normalization
    ex::SimulationState<B> y0 = ex::SimulationState<B>::zeros(schema);
    y0.eval();

    double ref_tx_energy = 0.0;
    double ref_rx_energy = 0.0;
    std::vector<Float> ref_rx_ez(cfg.steps);
    {
        dr::suspend_grad<Float> no_grad;
        Float zero_rho = B::zeros(n_cells);
        ex::SimulationState<B> y = y0.detach();
        for (size_t s = 0; s < cfg.steps; ++s) {
            Float ez_rx = dr::gather<Float>(y.field(ids.ez), masks.rx_idx);
            Float e_rx  = dr::sum(ez_rx * ez_rx) * masks.rx_norm;
            Float e_tx  = dr::sum(masks.tx_monitor * y.field(ids.ez) * y.field(ids.ez)) * masks.tx_norm;
            dr::eval(ez_rx, e_rx, e_tx);
            ref_rx_ez[s]   = std::move(ez_rx);
            ref_rx_energy += static_cast<double>(e_rx[0]) * dt_d;
            ref_tx_energy += static_cast<double>(e_tx[0]) * dt_d;

            Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
            Float jz     = incident_jz(t_cur + Scalar(0.5) * dt_s);
            y = detail::step_coupled_tm_thermal<B>(
                y, dt_s, t_cur, stag, pml_fx, pml_fy, pml_v, zero_rho, jz, ids, mat);
            y.eval();
        }
    }
    const Scalar inv_e_tx_ref = static_cast<Scalar>(1.0 / std::max(1e-12, ref_tx_energy));
    const Scalar inv_e_rx_ref = static_cast<Scalar>(1.0 / std::max(1e-12, ref_rx_energy));

    // 2. MultiScalePyramid2D + Helmholtz filter + ContinuationSchedule + AdamOptimizer
    const Scalar r_min = static_cast<Scalar>(cfg.r_min_cells * std::min(dx, dy));
    const Scalar r2    = (r_min * r_min) / Scalar(12);
    auto helm_matvec = [&](const Float &v) -> Float {
        return v - r2 * grid2d.laplacian(v);
    };
    const ex::KrylovConfig helm_det_cfg {
        .max_iters         = 48,
        .rtol              = 1e-10,
        .atol              = 1e-14,
        .check_convergence = true,
        .check_every       = 4,
        .mode              = ex::KrylovAdjointMode::Detached,
    };

    ex::MultiScalePyramid2D<B> pyramid({
        .nx              = nx,
        .ny              = ny,
        .num_octaves     = 5,
        .fine_downsample = 1,
        .init_hurst      = 0.75,
        .periodic        = false,
        .seed            = 2026ULL,
        .init_noise_std  = 0.35,
    });

    ex::DesignSpace<B> ds;
    pyramid.register_params(ds, "pyr", /*optimize_hurst=*/true, 1.0);
    ex::AdamOptimizer<B> adam(ds, {
        .lr            = cfg.lr_study1,
        .beta1         = 0.9,
        .beta2         = 0.999,
        .eps           = 1e-8,
        .weight_decay  = 0.0,
        .max_grad_norm = 5.0,
    });
    const size_t beta_ramp_epochs = std::max<size_t>(1, (cfg.epochs * 3) / 4);
    ex::ContinuationSchedule sched {
        .beta_init    = cfg.beta_init,
        .beta_max     = cfg.beta_max,
        .tau_init     = 1.0,
        .tau_min      = 0.1,
        .total_epochs = beta_ramp_epochs,
    };

    const ex::TrajectoryCheckpointConfig traj_cfg {
        .t0                      = 0.0,
        .t_end                   = t_total,
        .max_steps               = cfg.steps,
        .segment_steps           = cfg.segment_steps,
        .adaptive_stop           = false,
        .eval_each_step          = true,
        .tier                    = ex::CheckpointTier::Auto,
        .tape_multiplier         = 14.0,
        .memory                  = nullptr,
        .check_live_each_segment = true,
    };

    // Physics rollout helper differentiating w.r.t. a leaf windowed density field
    const Scalar t_lim     = static_cast<Scalar>(cfg.t_limit);
    const Scalar w_rx      = Scalar(1.0);
    const Scalar w_tx      = Scalar(1.0);
    const Scalar w_thermal = Scalar(12.0);

    struct BranchEval {
        double loss          = 0.0;
        double transmittance = 0.0;
        double reflectance   = 0.0;
        double peak_temp     = 0.0;
        Float grad_rho_win;
        ex::SimulationState<B> y_final;
    };

    auto eval_branch_and_grad = [&](const Float &rho_win_det, bool compute_metrics) -> BranchEval {
        Float rho_leaf = dr::detach(rho_win_det);
        dr::enable_grad(rho_leaf);
        std::array<Float *, 1> leaf_params { &rho_leaf };

        double tx_acc = 0.0;
        double rx_acc = 0.0;

        auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
            Float jz = incident_jz(t_cur + Scalar(0.5) * dt);
            return detail::step_coupled_tm_thermal<B>(
                ys, dt, t_cur, stag, pml_fx, pml_fy, pml_v, rho_leaf, jz, ids, mat);
        };
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        auto running_loss_fn = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t step) -> Float {
            const Float &ez = ys.field(ids.ez);
            Float ez2       = ez * ez;
            Float tx_step   = dr::sum(masks.tx_monitor * ez2) * masks.tx_norm * dt * inv_e_tx_ref;
            Float ez_refl   = dr::gather<Float>(ez, masks.rx_idx) - ref_rx_ez[step];
            Float rx_step   = dr::sum(ez_refl * ez_refl) * masks.rx_norm * dt * inv_e_rx_ref;
            if (compute_metrics && !dr::grad_enabled(ez)) {
                dr::eval(tx_step, rx_step);
                tx_acc += static_cast<double>(tx_step[0]);
                rx_acc += static_cast<double>(rx_step[0]);
            }
            return w_tx * tx_step + w_rx * rx_step;
        };

        auto terminal_loss_fn = [&](const ex::SimulationState<B> &yf, Scalar) -> Float {
            Float exc = dr::maximum(Float(Scalar(0)), yf.field(ids.temp) - t_lim);
            return w_thermal * dr::mean(exc * exc);
        };

        auto res = ex::checkpointed_trajectory_and_backward<B>(
            y0, traj_cfg, step_fn, dt_fn, running_loss_fn, terminal_loss_fn, leaf_params);

        Float g_rho = dr::detach(dr::grad(rho_leaf));
        Float t_pk  = dr::max(res.y_final.field(ids.temp));
        dr::eval(g_rho, t_pk);

        BranchEval out;
        out.loss          = static_cast<double>(res.loss);
        out.transmittance = tx_acc;
        out.reflectance   = rx_acc;
        out.peak_temp     = static_cast<double>(t_pk[0]);
        out.grad_rho_win  = std::move(g_rho);
        out.y_final       = std::move(res.y_final);
        return out;
    };

    std::ofstream conv_csv(study_dir / "study1_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study1_convergence.csv");
    conv_csv << "epoch,beta,total_loss,robust_phys_loss,L_eroded,L_nominal,L_dilated,"
             << "transmittance,reflectance,absorption,peak_temp,vol_frac,grayness,hurst,fractal_dim\n"
             << std::setprecision(8);

    const Scalar vol_max_global = static_cast<Scalar>(cfg.vol_max_window) * masks.design_area_frac;
    const Scalar w_bin          = Scalar(0.06);
    const Scalar w_vol          = Scalar(4.0);
    const Scalar w_tv           = Scalar(0.015);
    const size_t max_box        = std::max<size_t>(4, std::min(nx, ny) / 8);

    Study1Summary summary;
    summary.design_dofs = ds.total_dofs();
    size_t evo_frames   = 0;

    for (size_t ep = 0; ep < cfg.epochs; ++ep) {
        const Scalar beta_s = static_cast<Scalar>(sched.beta_at(ep));
        const Scalar eta_s  = Scalar(0.5);
        const Scalar deta_s = static_cast<Scalar>(cfg.delta_eta);

        // 1. Detached primal geometry pipeline -> filtered density & robust triplet
        Float rho_tilde_det;
        ex::RobustTriplet<B> tri_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float rho_raw_det = ex::sigmoid_unit<B>(pyramid.synthesize());
            rho_tilde_det     = ex::helmholtz_filter_2d(grid2d, rho_raw_det, r_min, helm_det_cfg);
            tri_det           = ex::robust_project_triplet<B>(rho_tilde_det, beta_s, eta_s, deta_s);
            tri_det.eroded    = tri_det.eroded  * masks.design_window;
            tri_det.nominal   = tri_det.nominal * masks.design_window;
            tri_det.dilated   = tri_det.dilated * masks.design_window;
            dr::eval(rho_tilde_det, tri_det.eroded, tri_det.nominal, tri_det.dilated);
        }

        // 2. Checkpointed physics adjoints on eroded / nominal / dilated branches
        auto ev_e = eval_branch_and_grad(tri_det.eroded,  false);
        auto ev_n = eval_branch_and_grad(tri_det.nominal, true);
        auto ev_d = eval_branch_and_grad(tri_det.dilated, false);

        // Exact smooth_max_triplet value & softmax weights d(smooth_max)/dL_k
        const double alpha = cfg.robust_alpha;
        const double m_l   = std::max(ev_e.loss, std::max(ev_n.loss, ev_d.loss));
        const double ee    = std::exp(alpha * (ev_e.loss - m_l));
        const double en    = std::exp(alpha * (ev_n.loss - m_l));
        const double ed    = std::exp(alpha * (ev_d.loss - m_l));
        const double esum  = ee + en + ed;
        const double L_rob = m_l + std::log(esum / 3.0) / alpha;

        Float g_e = static_cast<Scalar>(ee / esum) * ev_e.grad_rho_win;
        Float g_n = static_cast<Scalar>(en / esum) * ev_n.grad_rho_win;
        Float g_d = static_cast<Scalar>(ed / esum) * ev_d.grad_rho_win;
        dr::eval(g_e, g_n, g_d);

        // 3. Exact single-pass projection + regularizer backward -> dL / d(rho_tilde)
        Float rt_leaf = dr::detach(rho_tilde_det);
        dr::enable_grad(rt_leaf);
        auto tri_att = ex::robust_project_triplet<B>(rt_leaf, beta_s, eta_s, deta_s);
        Float re_w   = tri_att.eroded  * masks.design_window;
        Float rn_w   = tri_att.nominal * masks.design_window;
        Float rd_w   = tri_att.dilated * masks.design_window;

        Float bin_val = ex::binarization_penalty<B>(rn_w);
        Float vol_pen = ex::volume_budget_penalty<B>(rn_w, vol_max_global);
        Float tv_pen  = ex::total_variation_2d(grid2d, rn_w);
        Float reg_l   = w_bin * bin_val + w_vol * vol_pen + w_tv * tv_pen;

        Float surr_rt = reg_l + dr::sum(re_w * g_e) + dr::sum(rn_w * g_n) + dr::sum(rd_w * g_d);
        dr::eval(reg_l, bin_val);
        const double reg_val   = static_cast<double>(reg_l[0]);
        const double total_l   = L_rob + reg_val;
        const double gray_val  = static_cast<double>(bin_val[0]) /
                                 std::max(1e-8, static_cast<double>(masks.design_area_frac));

        dr::backward(surr_rt);
        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        dr::eval(dL_drt);

        // 4. O(1)-tape exact Helmholtz IFT backward into MultiScalePyramid2D octaves + Hurst H
        Float lambda = ex::solve_linear_adjoint<B>(helm_matvec, dL_drt, true, helm_det_cfg).solution;
        dr::eval(lambda);

        ds.enable_grad();
        Float rho_raw_att = ex::sigmoid_unit<B>(pyramid.synthesize());
        Float surr_geom   = dr::sum(rho_raw_att * lambda);
        dr::backward(surr_geom);

        // Diagnostic metrics (emergent fractal dimension D_B, volume fraction, Hurst H)
        Float b_ind    = ex::soft_boundary_indicator_2d(grid2d, tri_det.nominal);
        Float d_box    = ex::soft_box_dimension_2d<B>(b_ind, nx, ny, 1, max_box);
        Float vol_mean = dr::mean(tri_det.nominal);
        dr::eval(d_box, vol_mean);

        const double vol_win = static_cast<double>(vol_mean[0]) /
                               std::max(1e-8, static_cast<double>(masks.design_area_frac));
        const double hurst_v = static_cast<double>(pyramid.hurst()[0]);
        const double dbox_v  = static_cast<double>(d_box[0]);
        const double absorp  = std::clamp(1.0 - ev_n.transmittance - ev_n.reflectance, -1.0, 1.0);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << total_l << "," << L_rob
                 << "," << ev_e.loss << "," << ev_n.loss << "," << ev_d.loss
                 << "," << ev_n.transmittance << "," << ev_n.reflectance << "," << absorp
                 << "," << ev_n.peak_temp << "," << vol_win << "," << gray_val
                 << "," << hurst_v << "," << dbox_v << "\n";

        if (ep == 0)
            summary.init_loss = total_l;
        if (ep + 1 == cfg.epochs) {
            summary.final_loss          = total_l;
            summary.final_transmittance = ev_n.transmittance;
            summary.final_reflectance   = ev_n.reflectance;
            summary.final_absorption    = absorp;
            summary.final_peak_temp     = ev_n.peak_temp;
            summary.final_hurst         = hurst_v;
            summary.final_fractal_dim   = dbox_v;
        }

        // Export periodic geometry evolution meshes for Blender animation loader
        if (cfg.evo_export_every > 0 && (ep % cfg.evo_export_every == 0 || ep + 1 == cfg.epochs)) {
            std::vector<ex::NamedFieldRef<B>> ef {
                { "temperature", &ev_n.y_final.field(ids.temp) },
                { "density",     &tri_det.nominal },
            };
            auto m = ex::extract_extruded_plate_2d<B>(
                grid2d, tri_det.nominal, 0.5, 0.0, 0.06, ef, "metasurface");
            if (!m.empty()) {
                m.colorize_from_attribute("temperature");
                std::ostringstream fn;
                fn << "geom_" << std::setw(6) << std::setfill('0') << evo_frames << ".ply";
                (void) ex::write_ply_binary(m, evo_dir / fn.str());
                ++evo_frames;
            }
        }

        if (ep % 10 == 0 || ep + 1 == cfg.epochs) {
            std::cout << "[study1] ep=" << std::setw(3) << ep
                      << " loss=" << std::fixed << std::setprecision(4) << total_l
                      << " A=" << absorp << " T=" << ev_n.transmittance << " R=" << ev_n.reflectance
                      << " Tpk=" << ev_n.peak_temp << " H=" << hurst_v << " D_B=" << dbox_v << "\n";
        }

        if (ep + 1 < cfg.epochs) {
            const double prog = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, cfg.epochs));
            const double lr_ep = cfg.lr_study1 * (0.2 + 0.8 * 0.5 * (1.0 + std::cos(std::numbers::pi * prog)));
            adam.set_lr(lr_ep);
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();

    // 5. Final evaluation rollout with Slice 11 async VTK recording + Slice 12 full geometry exports
    Float rho_tilde_f;
    ex::RobustTriplet<B> tri_f;
    {
        dr::suspend_grad<Float> no_grad;
        Float rho_raw_f = ex::sigmoid_unit<B>(pyramid.synthesize());
        rho_tilde_f     = ex::helmholtz_filter_2d(grid2d, rho_raw_f, r_min, helm_det_cfg);
        tri_f           = ex::robust_project_triplet<B>(
            rho_tilde_f, static_cast<Scalar>(cfg.beta_max), Scalar(0.5), static_cast<Scalar>(cfg.delta_eta));
        tri_f.eroded  = tri_f.eroded  * masks.design_window;
        tri_f.nominal = tri_f.nominal * masks.design_window;
        tri_f.dilated = tri_f.dilated * masks.design_window;
        dr::eval(rho_tilde_f, tri_f.eroded, tri_f.nominal, tri_f.dilated);
    }

    const size_t expected_frames = (cfg.steps / std::max<size_t>(1, cfg.record_stride)) + 2;
    std::ostringstream setup_js;
    setup_js << "{\"study\":\"study1_pyramid_absorber\",\"nx\":" << nx << ",\"ny\":" << ny
             << ",\"steps\":" << cfg.steps << ",\"dt\":" << std::setprecision(12) << dt_d << "}";

    ex::TrajectoryRecorder<B> recorder(
        schema,
        ex::GridExportSpec::from_grid(stag),
        {
            .output_dir                 = vtk_dir,
            .prefix                     = "study1",
            .format                     = ex::RecordFormat::VtkXml,
            .vtk_precision              = ex::VtkPrecision::Float32,
            .stride                     = std::max<size_t>(1, cfg.record_stride),
            .snapshot_every             = 1,
            .expected_frames            = expected_frames,
            .max_in_flight              = 4,
            .async_io                   = true,
            .check_live_disk_each_frame = true,
            .field_filter               = {},
            .setup_json                 = setup_js.str(),
            .memory                     = nullptr,
        });

    ex::SimulationState<B> y_final = y0.detach();
    Float ez_sq_acc                = B::zeros(n_cells);
    {
        dr::suspend_grad<Float> no_grad;
        recorder.record_step(0, 0.0, y_final);
        for (size_t s = 0; s < cfg.steps; ++s) {
            Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
            Float jz     = incident_jz(t_cur + Scalar(0.5) * dt_s);
            y_final      = detail::step_coupled_tm_thermal<B>(
                y_final, dt_s, t_cur, stag, pml_fx, pml_fy, pml_v, tri_f.nominal, jz, ids, mat);
            y_final.eval();
            ez_sq_acc = ez_sq_acc + y_final.field(ids.ez) * y_final.field(ids.ez);
            dr::eval(ez_sq_acc);
            recorder.record_step(s + 1, static_cast<double>(s + 1) * dt_d, y_final);
        }
    }
    (void) recorder.finish();

    Float ez_rms = dr::sqrt(ez_sq_acc * (Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, cfg.steps))));
    dr::eval(ez_rms);

    (void) ex::write_snapshot<B>(
        study_dir / "final_state.exg",
        y_final,
        ex::SnapshotMeta { .time = t_total, .step = cfg.steps, .setup_json = setup_js.str() },
        &ds);

    // Final fields CSV for Python plots (contours of eroded/nominal/dilated + E_rms + T)
    detail::write_fields_csv(
        study_dir / "study1_fields.csv",
        { "x", "y", "rho_eroded", "rho_nominal", "rho_dilated", "ez_final", "ez_rms", "temperature" },
        {
            detail::to_host_double<B>(grid2d.coords_x()),
            detail::to_host_double<B>(grid2d.coords_y()),
            detail::to_host_double<B>(tri_f.eroded),
            detail::to_host_double<B>(tri_f.nominal),
            detail::to_host_double<B>(tri_f.dilated),
            detail::to_host_double<B>(y_final.field(ids.ez)),
            detail::to_host_double<B>(ez_rms),
            detail::to_host_double<B>(y_final.field(ids.temp)),
        });

    // Slice 12 watertight 3D plate & 2D CAD contour exports
    std::vector<ex::NamedFieldRef<B>> plate_fields {
        { "temperature", &y_final.field(ids.temp) },
        { "ez_rms",      &ez_rms },
        { "density",     &tri_f.nominal },
    };
    auto plate = ex::extract_extruded_plate_2d<B>(
        grid2d, tri_f.nominal, 0.5, 0.0, 0.06, plate_fields, "metasurface_plate");
    if (!plate.empty()) {
        summary.open_mesh_edges = plate.count_open_edges();
        plate.colorize_from_attribute("temperature");
        (void) ex::write_ply_binary(plate, study_dir / "metasurface_final.ply");
        (void) ex::write_obj(plate,        study_dir / "metasurface_final.obj");
        (void) ex::write_stl_binary(plate, study_dir / "metasurface_final.stl");
        (void) ex::write_glb(plate,        study_dir / "metasurface_final.glb");
    }

    auto c_nom = ex::extract_contours_2d<B>(grid2d, tri_f.nominal, 0.5, true);
    auto c_ero = ex::extract_contours_2d<B>(grid2d, tri_f.eroded,  0.5, true);
    auto c_dil = ex::extract_contours_2d<B>(grid2d, tri_f.dilated, 0.5, true);
    (void) ex::write_svg(c_nom, study_dir / "contour_nominal.svg");
    (void) ex::write_svg(c_ero, study_dir / "contour_eroded.svg");
    (void) ex::write_svg(c_dil, study_dir / "contour_dilated.svg");
    (void) ex::write_dxf(c_nom, study_dir / "contour_nominal.dxf", "METASURFACE_NOMINAL");

    if (evo_frames > 0) {
        (void) ex::write_blender_sequence_loader(
            evo_dir / "load_in_blender.py", "geom", evo_frames, "temperature");
    }

    return summary;
}

// ===========================================================================
// Study 2: Self-Similar IFS Metasurface + Active Source & Waveform Co-Design
// ===========================================================================
template <ex::FieldBackend B>
[[nodiscard]] Study2Summary run_study2_ifs_active_codesign(const RunConfig &cfg) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const std::filesystem::path study_dir = cfg.out_dir / "study2";
    const std::filesystem::path vtk_dir   = study_dir / "trajectory_vtk";
    std::filesystem::create_directories(study_dir);

    const size_t nx        = cfg.nx;
    const size_t ny        = cfg.ny;
    const size_t n_cells   = nx * ny;
    const size_t pml_cells = std::max<size_t>(8, nx / 10);

    ex::StaggeredGrid2D<B> stag({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.0,
        .x_max    = 1.0,
        .y_min    = 0.0,
        .y_max    = 1.0,
        .topology = ex::BoundaryTopology::Clamped,
    });

    const double dx = static_cast<double>(stag.dx());
    const double dy = static_cast<double>(stag.dy());
    ex::StructuredGrid2D<B> grid2d({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.5 * dx,
        .x_max    = 1.0 - 0.5 * dx,
        .y_min    = 0.5 * dy,
        .y_max    = 1.0 - 0.5 * dy,
        .topology = ex::BoundaryTopology::Clamped,
    });

    auto pml = stag.build_pml({
        .pml_cells = pml_cells,
        .sigma_max = 28.0,
        .order     = 3.0,
        .x_min     = true,
        .x_max     = true,
        .y_min     = true,
        .y_max     = true,
    });
    Float pml_fx = pml.sigma_x_fx + pml.sigma_y_fx;
    Float pml_fy = pml.sigma_x_fy + pml.sigma_y_fy;
    Float pml_v  = pml.sigma_x_v  + pml.sigma_y_v;
    dr::eval(pml_fx, pml_fy, pml_v);

    const detail::CoupledMaterialParams mat {};
    const auto masks         = detail::build_masks<B>(stag);
    const auto [schema, ids] = detail::make_schema(n_cells);
    const double dt_d        = detail::compute_safe_dt(dx, dy, mat);
    const Scalar dt_s        = static_cast<Scalar>(dt_d);
    const double t_total     = dt_d * static_cast<double>(cfg.steps);

    // 1. Differentiable Self-Similar IFS Geometry + 4-Emitter Active Array + Multi-Channel Waveform
    const size_t n_emitters = 4;
    const size_t ifs_depth  = 3;

    ex::SelfSimilarIFS2D<B> ifs({
        .nx         = nx,
        .ny         = ny,
        .transforms = 4,
        .scale_min  = 0.28,
        .scale_max  = 0.65,
        .max_trans  = 0.60,
    });

    ex::SourceArray2D<B> sources({
        .count     = n_emitters,
        .x_min     = 0.16,
        .x_max     = 0.30,
        .y_min     = 0.22,
        .y_max     = 0.78,
        .z_min     = 0.0,
        .z_max     = 1.0,
        .sigma_min = 0.025,
        .sigma_max = 0.085,
        .amp_min   = -45.0,
        .amp_max   = 45.0,
    });
    sources.set_initial_physical(
        { Scalar(0.22), Scalar(0.22), Scalar(0.22), Scalar(0.22) },
        { Scalar(0.30), Scalar(0.43), Scalar(0.57), Scalar(0.70) },
        { Scalar(0.04), Scalar(0.04), Scalar(0.04), Scalar(0.04) },
        { Scalar(24.0), Scalar(24.0), Scalar(24.0), Scalar(24.0) });

    ex::TemporalWaveform<B> waveform({
        .channels       = n_emitters,
        .knots          = 16,
        .t0             = 0.0,
        .t_end          = t_total,
        .u_min          = -1.0,
        .u_max          = 1.0,
        .bounded        = true,
        .zero_endpoints = true,
    });
    // Initialize waveform knots with small staggered sinusoidal seed for rich phase gradients
    {
        std::vector<Scalar> kw(n_emitters * 16);
        for (size_t ch = 0; ch < n_emitters; ++ch) {
            for (size_t k = 0; k < 16; ++k) {
                double s = static_cast<double>(k) / 15.0;
                double ph = 2.0 * std::numbers::pi * (3.0 * s + 0.15 * static_cast<double>(ch));
                kw[ch * 16 + k] = static_cast<Scalar>(0.8 * std::sin(ph));
            }
        }
        waveform.knots_raw() = B::from_host(kw);
        dr::eval(waveform.knots_raw());
    }

    ex::DesignSpace<B> ds;
    ifs.register_params(ds, "ifs", /*optimize_motif=*/true, 1.0);
    sources.register_params(ds, "emit", true, true, true, 1.2);
    waveform.register_params(ds, "wf", 1.5);

    ex::AdamOptimizer<B> adam(ds, {
        .lr            = cfg.lr_study2,
        .beta1         = 0.9,
        .beta2         = 0.999,
        .eps           = 1e-8,
        .weight_decay  = 0.0,
        .max_grad_norm = 5.0,
    });
    const size_t beta_ramp_epochs = std::max<size_t>(1, (cfg.epochs * 3) / 4);
    ex::ContinuationSchedule sched {
        .beta_init    = cfg.beta_init,
        .beta_max     = cfg.beta_max,
        .tau_init     = 1.0,
        .tau_min      = 0.1,
        .total_epochs = beta_ramp_epochs,
    };

    const Scalar r_min = static_cast<Scalar>(cfg.r_min_cells * std::min(dx, dy));
    const Scalar r2    = (r_min * r_min) / Scalar(12);
    auto helm_matvec = [&](const Float &v) -> Float {
        return v - r2 * grid2d.laplacian(v);
    };
    const ex::KrylovConfig helm_det_cfg {
        .max_iters         = 48,
        .rtol              = 1e-10,
        .atol              = 1e-14,
        .check_convergence = true,
        .check_every       = 4,
        .mode              = ex::KrylovAdjointMode::Detached,
    };

    const ex::TrajectoryCheckpointConfig traj_cfg {
        .t0                      = 0.0,
        .t_end                   = t_total,
        .max_steps               = cfg.steps,
        .segment_steps           = cfg.segment_steps,
        .adaptive_stop           = false,
        .eval_each_step          = true,
        .tier                    = ex::CheckpointTier::Auto,
        .tape_multiplier         = 14.0,
        .memory                  = nullptr,
        .check_live_each_segment = true,
    };

    ex::SimulationState<B> y0 = ex::SimulationState<B>::zeros(schema);
    y0.eval();

    const Scalar inv_ttot  = static_cast<Scalar>(1.0 / std::max(1e-12, t_total));
    const Scalar beta_foc  = Scalar(30.0);
    const Scalar w_shadow  = Scalar(12.0);
    const Scalar w_thermal = Scalar(10.0);
    const Scalar t_lim     = static_cast<Scalar>(cfg.t_limit);
    const Scalar w_bin     = Scalar(0.03);
    const Scalar w_sep     = Scalar(12.0);
    const Scalar w_pars    = Scalar(2.0e-5);
    const Scalar w_ener    = Scalar(4.0e-3);
    const Scalar w_slew    = Scalar(1.0e-5);
    const size_t max_box   = std::max<size_t>(4, std::min(nx, ny) / 8);

    std::ofstream conv_csv(study_dir / "study2_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study2_convergence.csv");
    conv_csv << "epoch,beta,total_loss,phys_loss,target_energy,shadow_energy,focus_ratio,"
             << "peak_temp,fractal_dim,wf_energy\n"
             << std::setprecision(8);

    Study2Summary summary;
    summary.design_dofs = ds.total_dofs();

    for (size_t ep = 0; ep < cfg.epochs; ++ep) {
        const Scalar beta_s = static_cast<Scalar>(sched.beta_at(ep));

        // 1. Detached primal IFS -> Helmholtz -> Heaviside density
        Float rho_tilde_det;
        Float rho_win_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float ifs_raw = ifs.synthesize(ifs_depth, Scalar(12));
            rho_tilde_det = ex::helmholtz_filter_2d(grid2d, ifs_raw, r_min, helm_det_cfg);
            rho_win_det   = ex::heaviside_project<B>(rho_tilde_det, beta_s, Scalar(0.5)) *
                            masks.design_window;
            dr::eval(rho_tilde_det, rho_win_det);
        }

        // 2. Enable gradients on DesignSpace + leaf rho_win for checkpointed trajectory adjoint
        ds.enable_grad();
        Float rho_leaf = dr::detach(rho_win_det);
        dr::enable_grad(rho_leaf);

        // Pass leaf rho + active source/waveform leaves (which are re-evaluated inside step_fn)
        std::array<Float *, 6> traj_params {
            &rho_leaf,
            &sources.pos_x_raw(),
            &sources.pos_y_raw(),
            &sources.sigma_raw(),
            &sources.amp_raw(),
            &waveform.knots_raw(),
        };

        double target_acc = 0.0;
        double shadow_acc = 0.0;

        auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
            Float t_mid  = B::opaque_scalar(t_cur + Scalar(0.5) * dt);
            Float wf_mod = waveform.eval(t_mid);
            Float jz_act = sources.evaluate_field(stag.v_x(), stag.v_y(), &wf_mod);
            return detail::step_coupled_tm_thermal<B>(
                ys, dt, t_cur, stag, pml_fx, pml_fy, pml_v, rho_leaf, jz_act, ids, mat);
        };
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        auto running_loss_fn = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t) -> Float {
            const Float &ez = ys.field(ids.ez);
            Float ez2       = ez * ez;
            Float u_tgt     = dr::sum(masks.target_zone * ez2) * masks.target_norm;
            Float v_shd     = dr::sum(masks.shadow_zone * ez2) * masks.shadow_norm;
            if (!dr::grad_enabled(ez)) {
                dr::eval(u_tgt, v_shd);
                target_acc += static_cast<double>(u_tgt[0]) * static_cast<double>(dt);
                shadow_acc += static_cast<double>(v_shd[0]) * static_cast<double>(dt);
            }
            Float focus_term = Scalar(1) / (Scalar(1) + beta_foc * u_tgt);
            return (dt * inv_ttot) * (focus_term + w_shadow * v_shd);
        };

        auto terminal_loss_fn = [&](const ex::SimulationState<B> &yf, Scalar) -> Float {
            Float exc = dr::maximum(Float(Scalar(0)), yf.field(ids.temp) - t_lim);
            return w_thermal * dr::mean(exc * exc);
        };

        auto res = ex::checkpointed_trajectory_and_backward<B>(
            y0, traj_cfg, step_fn, dt_fn, running_loss_fn, terminal_loss_fn, traj_params);

        Float g_rho = dr::detach(dr::grad(rho_leaf));
        Float t_pk  = dr::max(res.y_final.field(ids.temp));
        dr::eval(g_rho, t_pk);

        // 3. Projection + binarization regularizer -> dL / d(rho_tilde)
        Float rt_leaf = dr::detach(rho_tilde_det);
        dr::enable_grad(rt_leaf);
        Float rn_att  = ex::heaviside_project<B>(rt_leaf, beta_s, Scalar(0.5)) * masks.design_window;
        Float reg_bin = w_bin * ex::binarization_penalty<B>(rn_att);
        Float surr_rt = reg_bin + dr::sum(rn_att * g_rho);
        dr::eval(reg_bin);
        dr::backward(surr_rt);
        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        dr::eval(dL_drt);

        // 4. O(1)-tape Helmholtz IFT into IFS params + hardware source/waveform penalties
        Float lambda = ex::solve_linear_adjoint<B>(helm_matvec, dL_drt, true, helm_det_cfg).solution;
        dr::eval(lambda);

        Float ifs_att   = ifs.synthesize(ifs_depth, Scalar(12));
        Float wf_en     = waveform.energy_penalty();
        Float hw_reg    = w_sep * sources.separation_penalty(Scalar(0.08)) +
                          w_pars * sources.power_parsimony_penalty() +
                          w_ener * wf_en +
                          w_slew * waveform.slew_rate_penalty();
        Float surr_rest = dr::sum(ifs_att * lambda) + hw_reg;
        dr::eval(hw_reg, wf_en);
        dr::backward(surr_rest);

        Float b_ind = ex::soft_boundary_indicator_2d(grid2d, rho_win_det);
        Float d_box = ex::soft_box_dimension_2d<B>(b_ind, nx, ny, 1, max_box);
        dr::eval(d_box);

        const double phys_l  = static_cast<double>(res.loss);
        const double total_l = phys_l + static_cast<double>(reg_bin[0]) + static_cast<double>(hw_reg[0]);
        const double f_ratio = target_acc / std::max(1e-12, target_acc + shadow_acc);
        const double pk_t    = static_cast<double>(t_pk[0]);
        const double dbox_v  = static_cast<double>(d_box[0]);
        const double wf_ev   = static_cast<double>(wf_en[0]);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << total_l << "," << phys_l
                 << "," << target_acc << "," << shadow_acc << "," << f_ratio
                 << "," << pk_t << "," << dbox_v << "," << wf_ev << "\n";

        if (ep == 0)
            summary.init_loss = total_l;
        if (ep + 1 == cfg.epochs) {
            summary.final_loss        = total_l;
            summary.final_focus_ratio = f_ratio;
            summary.final_peak_temp   = pk_t;
            summary.final_fractal_dim = dbox_v;
        }

        if (ep % 10 == 0 || ep + 1 == cfg.epochs) {
            std::cout << "[study2] ep=" << std::setw(3) << ep
                      << " loss=" << std::fixed << std::setprecision(4) << total_l
                      << " focus=" << f_ratio << " Tpk=" << pk_t << " D_B=" << dbox_v << "\n";
        }

        if (ep + 1 < cfg.epochs) {
            const double prog = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, cfg.epochs));
            const double lr_ep = cfg.lr_study2 * (0.2 + 0.8 * 0.5 * (1.0 + std::cos(std::numbers::pi * prog)));
            adam.set_lr(lr_ep);
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();

    // 5. Final evaluation rollout with Slice 11 VTK recording + mid-trajectory snapshot for DiagSession
    Float rho_win_f;
    {
        dr::suspend_grad<Float> no_grad;
        Float ifs_f = ifs.synthesize(ifs_depth, Scalar(12));
        Float rt_f  = ex::helmholtz_filter_2d(grid2d, ifs_f, r_min, helm_det_cfg);
        rho_win_f   = ex::heaviside_project<B>(rt_f, static_cast<Scalar>(cfg.beta_max), Scalar(0.5)) *
                      masks.design_window;
        dr::eval(rho_win_f);
    }

    const size_t expected_frames = (cfg.steps / std::max<size_t>(1, cfg.record_stride)) + 2;
    std::ostringstream setup_js;
    setup_js << "{\"study\":\"study2_ifs_active_codesign\",\"nx\":" << nx << ",\"ny\":" << ny
             << ",\"emitters\":" << n_emitters << ",\"steps\":" << cfg.steps
             << ",\"dt\":" << std::setprecision(12) << dt_d << "}";

    ex::TrajectoryRecorder<B> recorder(
        schema,
        ex::GridExportSpec::from_grid(stag),
        {
            .output_dir                 = vtk_dir,
            .prefix                     = "study2",
            .format                     = ex::RecordFormat::VtkXml,
            .vtk_precision              = ex::VtkPrecision::Float32,
            .stride                     = std::max<size_t>(1, cfg.record_stride),
            .snapshot_every             = 1,
            .expected_frames            = expected_frames,
            .max_in_flight              = 4,
            .async_io                   = true,
            .check_live_disk_each_frame = true,
            .field_filter               = {},
            .setup_json                 = setup_js.str(),
            .memory                     = nullptr,
        });

    ex::SimulationState<B> y_final = y0.detach();
    ex::SimulationState<B> y_mid   = y0.detach();
    Float ez_sq_acc                = B::zeros(n_cells);
    const size_t mid_step          = cfg.steps / 2;

    {
        dr::suspend_grad<Float> no_grad;
        recorder.record_step(0, 0.0, y_final);
        for (size_t s = 0; s < cfg.steps; ++s) {
            Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
            Float t_mid  = B::opaque_scalar(t_cur + Scalar(0.5) * dt_s);
            Float wf_mod = waveform.eval(t_mid);
            Float jz_act = sources.evaluate_field(stag.v_x(), stag.v_y(), &wf_mod);
            y_final      = detail::step_coupled_tm_thermal<B>(
                y_final, dt_s, t_cur, stag, pml_fx, pml_fy, pml_v, rho_win_f, jz_act, ids, mat);
            y_final.eval();
            if (s == mid_step)
                y_mid = y_final.detach();
            ez_sq_acc = ez_sq_acc + y_final.field(ids.ez) * y_final.field(ids.ez);
            dr::eval(ez_sq_acc);
            recorder.record_step(s + 1, static_cast<double>(s + 1) * dt_d, y_final);
        }
    }
    (void) recorder.finish();

    Float ez_rms = dr::sqrt(ez_sq_acc * (Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, cfg.steps))));
    dr::eval(ez_rms);

    // 6. Per-LocO DiagSession attribution report at mid-trajectory
    {
        Float eps_v    = stag.cell_to_vertex(ex::ramp_interpolate<B>(
            rho_win_f, static_cast<Scalar>(mat.eps_void), static_cast<Scalar>(mat.eps_solid),
            static_cast<Scalar>(mat.ramp_q_eps)));
        Float sigma_v  = stag.cell_to_vertex(ex::ramp_interpolate<B>(
            rho_win_f, static_cast<Scalar>(mat.sigma_void), static_cast<Scalar>(mat.sigma_solid),
            static_cast<Scalar>(mat.ramp_q_sig)));
        Float kappa_cc = ex::ramp_interpolate<B>(
            rho_win_f, static_cast<Scalar>(mat.kappa_void), static_cast<Scalar>(mat.kappa_solid),
            static_cast<Scalar>(mat.ramp_q_kap));
        Float kappa_fx = stag.cell_to_fx_harmonic(kappa_cc);
        Float kappa_fy = stag.cell_to_fy_harmonic(kappa_cc);
        dr::eval(eps_v, sigma_v, kappa_fx, kappa_fy);

        ex::CompiledOperator<B> op(schema);
        op.add("maxwell_faraday", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            Vec2 cE = stag.curl_vertex_to_faces(in.field(ids.ez));
            dy.accum_field(ids.hx, -cE.x());
            dy.accum_field(ids.hy, -cE.y());
        });
        op.add("maxwell_ampere", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            Float cH = stag.curl_faces_to_vertex(in.field(ids.hx), in.field(ids.hy));
            dy.accum_field(ids.ez, cH / eps_v);
        });
        op.add("ohmic_pml_loss", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            dy.accum_field(ids.hx, -pml_fx * in.field(ids.hx));
            dy.accum_field(ids.hy, -pml_fy * in.field(ids.hy));
            dy.accum_field(ids.ez, -((sigma_v + pml_v) / eps_v) * in.field(ids.ez));
        });
        op.add("active_emitters", [&](const ex::SubStateView<B> &, ex::SimulationState<B> &dy, const Float &t_op) {
            Float wf_mod = waveform.eval(t_op);
            Float jz_act = sources.evaluate_field(stag.v_x(), stag.v_y(), &wf_mod);
            dy.accum_field(ids.ez, -jz_act / eps_v);
        });
        op.add("thermal_joule_diff", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            Float ez  = in.field(ids.ez);
            Float T   = in.field(ids.temp);
            Vec2 gT   = stag.grad_cell_to_faces(T);
            Float div = stag.div_faces_to_cell(kappa_fx * gT.x(), kappa_fy * gT.y());
            Float qj  = static_cast<Scalar>(mat.joule_gain) * sigma_v * (ez * ez);
            Float rhs = div + qj - static_cast<Scalar>(mat.h_cool) * T;
            dy.accum_field(ids.temp, dr::select(stag.interior_mask(), rhs, Float(Scalar(0))));
        });

        ex::DiagSession<B> diag;
        ex::SimulationState<B> y_att = y_mid.detach();
        y_att.enable_grad();
        ex::SimulationState<B> y_skip = diag.probe_state("identity_skip", y_att);
        const Scalar t_mid_s          = static_cast<Scalar>(static_cast<double>(mid_step) * dt_d);
        ex::SimulationState<B> rhs    = op.eval(y_att, B::opaque_scalar(t_mid_s), &diag);
        ex::SimulationState<B> y_nxt  = y_skip.axpy(B::opaque_scalar(dt_s), rhs);

        Float em2  = y_nxt.field(ids.ez) * y_nxt.field(ids.ez) +
                     y_nxt.field(ids.hx) * y_nxt.field(ids.hx) +
                     y_nxt.field(ids.hy) * y_nxt.field(ids.hy);
        Float u_tg = dr::sum(masks.target_zone * em2) * masks.target_norm;
        Float v_sh = dr::sum(masks.shadow_zone * em2) * masks.shadow_norm;
        Float tnxt = y_nxt.field(ids.temp);
        Float exc  = dr::maximum(Float(Scalar(0)), tnxt - t_lim);
        Float L_dg = Scalar(1) / (Scalar(1) + beta_foc * u_tg) +
                     w_shadow * v_sh + w_thermal * dr::mean(exc * exc) +
                     Scalar(0.5) * dr::mean(tnxt * tnxt);
        dr::backward(L_dg);

        auto report = diag.collect_norms();
        summary.attr_entries = report.entries().size();

        std::ofstream attr_csv(study_dir / "study2_attribution.csv", std::ios::trunc);
        EXIGENCE_CHECK(attr_csv.is_open(), "Failed to open study2_attribution.csv");
        attr_csv << "loco_name,target_name,l2_norm,linf_norm\n" << std::setprecision(8);
        for (const auto &e : report.entries()) {
            attr_csv << e.loco_name << "," << e.target_name << ","
                     << e.l2_norm << "," << e.linf_norm << "\n";
        }
    }

    (void) ex::write_snapshot<B>(
        study_dir / "final_state.exg",
        y_final,
        ex::SnapshotMeta { .time = t_total, .step = cfg.steps, .setup_json = setup_js.str() },
        &ds);

    // Export fields, emitter positions/amplitudes, and waveforms as CSVs
    detail::write_fields_csv(
        study_dir / "study2_fields.csv",
        { "x", "y", "rho_ifs", "ez_final", "ez_rms", "temperature" },
        {
            detail::to_host_double<B>(grid2d.coords_x()),
            detail::to_host_double<B>(grid2d.coords_y()),
            detail::to_host_double<B>(rho_win_f),
            detail::to_host_double<B>(y_final.field(ids.ez)),
            detail::to_host_double<B>(ez_rms),
            detail::to_host_double<B>(y_final.field(ids.temp)),
        });

    detail::write_fields_csv(
        study_dir / "study2_emitters.csv",
        { "emitter_id", "x", "y", "sigma", "amplitude" },
        {
            { 0.0, 1.0, 2.0, 3.0 },
            detail::to_host_double<B>(sources.pos_x()),
            detail::to_host_double<B>(sources.pos_y()),
            detail::to_host_double<B>(sources.sigma()),
            detail::to_host_double<B>(sources.amplitude()),
        });

    // Export combined geometry + active emitter proxy meshes (Slice 12)
    std::vector<ex::NamedFieldRef<B>> plate_fields {
        { "temperature", &y_final.field(ids.temp) },
        { "ez_rms",      &ez_rms },
        { "density",     &rho_win_f },
    };
    auto combined = ex::extract_extruded_plate_2d<B>(
        grid2d, rho_win_f, 0.5, 0.0, 0.06, plate_fields, "ifs_metasurface");
    if (!combined.empty())
        combined.colorize_from_attribute("ez_rms");
    ex::append_source_proxies_2d<B>(combined, sources, 0.03f, 0.45f, "emitter");

    if (!combined.empty()) {
        (void) ex::write_ply_binary(combined, study_dir / "ifs_with_emitters.ply");
        (void) ex::write_obj(combined,        study_dir / "ifs_with_emitters.obj");
        (void) ex::write_stl_binary(combined, study_dir / "ifs_with_emitters.stl");
        (void) ex::write_glb(combined,        study_dir / "ifs_with_emitters.glb");
    }

    auto c_ifs = ex::extract_contours_2d<B>(grid2d, rho_win_f, 0.5, true);
    (void) ex::write_svg(c_ifs, study_dir / "contour_ifs.svg");
    (void) ex::write_dxf(c_ifs, study_dir / "contour_ifs.dxf", "IFS_METASURFACE");

    return summary;
}

} // namespace metasurface
