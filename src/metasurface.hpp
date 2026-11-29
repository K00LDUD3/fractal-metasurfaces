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
    size_t tile_repeats     = 3;     ///< Number of seamless y-periodic coating tiles in Studies 1 & 3
    size_t num_layers       = 4;     ///< Number of material-locked depth layers in Study 3
    bool flush_outer_skin   = true;  ///< Study 3: enforce solid flush aerodynamic outer fairing skin
    double skin_cells       = 2.0;   ///< Study 3: nominal flush outer skin thickness in grid cells
    bool mirror_sym_y       = true;  ///< Study 3: enforce +/-theta mirror symmetry inside each periodic tile
    double mass_limit       = 1.25;  ///< Study 3: hard areal-mass ceiling (dimensionless density index)
    size_t epochs           = 60;
    size_t steps            = 420;
    size_t segment_steps    = 14;
    size_t evo_export_every = 15;
    size_t record_stride    = 10;
    double r_min_cells      = 2.5;
    double beta_init        = 1.5;
    double beta_max         = 12.0;
    double delta_eta        = 0.12;
    double robust_alpha     = 6.0;
    double lr_study1        = 0.08;
    double lr_study2        = 0.06;
    double t_limit          = 0.12;
    double vol_max_window   = 0.50;  ///< Strict window-local solid fill ceiling in Study 1
    std::filesystem::path out_dir = "outputs";
};

struct Study1Summary {
    double init_loss        = 0.0;
    double final_loss       = 0.0;
    double abs_tm0          = 0.0;
    double abs_tm30         = 0.0;
    double abs_tm45         = 0.0;
    double abs_te0          = 0.0;
    double refl_tm0         = 0.0;
    double refl_tm30        = 0.0;
    double refl_tm45        = 0.0;
    double refl_te0         = 0.0;
    double final_vol_frac   = 0.0;
    double final_peak_temp  = 0.0;
    double final_hurst      = 0.0;
    double final_fractal_dim = 0.0;
    size_t design_dofs      = 0;
    size_t open_mesh_edges  = 0;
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

struct MaterialCatalogEntry {
    const char *name;
    double eps_r;
    double sigma;
    double kappa;
    double mass_index;
    double cost_index;
    std::array<float, 3> rgb;
};

struct Study3Summary {
    double init_loss          = 0.0;
    double final_loss         = 0.0;
    double abs_tm0            = 0.0;
    double abs_tm30           = 0.0;
    double abs_tm45           = 0.0;
    double abs_te0            = 0.0;
    double abs_te45           = 0.0;
    double snapped_abs_tm0    = 0.0;
    double snapped_abs_eroded = 0.0;
    double snapped_abs_dilated = 0.0;
    double snapped_abs_mat_lo = 0.0;
    double snapped_abs_mat_hi = 0.0;
    double final_vol_frac     = 0.0;
    double final_grayness     = 0.0;
    double final_discreteness = 0.0;
    double final_areal_mass   = 0.0;
    double final_areal_cost   = 0.0;
    double final_peak_temp    = 0.0;
    double final_fractal_dim  = 0.0;
    std::vector<std::string> selected_layers;
    size_t design_dofs        = 0;
    size_t open_mesh_edges    = 0;
};

namespace detail {

// Physical dimensionless layout constants (L = 1, c = 1, f0 = 6.5 -> lambda0 = 0.15385)
constexpr double kCarrierFreq  = 6.5;
constexpr double kPulseT0      = 0.20;
constexpr double kPulseWidth   = 0.045;
constexpr double kPulseAmp     = 60.0;
constexpr double kSourceX      = 0.20;
constexpr double kRxMinX       = 0.24;
constexpr double kRxMaxX       = 0.28;
constexpr double kCoatMinX     = 0.36;
constexpr double kCoatMaxX     = 0.60; ///< Metal PEC backplate starts at x = 0.60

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
    ex::FieldId f0;   ///< TM: Ez (vertex),  TE: Hz (cell center)
    ex::FieldId f1;   ///< TM: Hx (FX),      TE: Ex (FY)
    ex::FieldId f2;   ///< TM: Hy (FY),      TE: Ey (FX)
    ex::FieldId temp; ///< Temperature rise dT (cell center)
};

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_tm_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0   = sc->add_field("Ez", dof_count, 1),
        .f1   = sc->add_field("Hx", dof_count, 1),
        .f2   = sc->add_field("Hy", dof_count, 1),
        .temp = sc->add_field("T",  dof_count, 1),
    };
    return { std::move(sc), ids };
}

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_te_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0   = sc->add_field("Hz", dof_count, 1),
        .f1   = sc->add_field("Ex", dof_count, 1),
        .f2   = sc->add_field("Ey", dof_count, 1),
        .temp = sc->add_field("T",  dof_count, 1),
    };
    return { std::move(sc), ids };
}

/// Safe CFL timestep covering both 2D Yee EM propagation (c = 1) and explicit thermal diffusion.
inline double compute_safe_dt(double dx, double dy, const CoupledMaterialParams &mat) {
    const double h     = std::min(dx, dy);
    const double dt_em = 0.45 * h / std::sqrt(2.0);
    const double dt_th = 0.18 * (h * h) / std::max(1e-12, mat.kappa_solid);
    return std::min(dt_em, dt_th);
}

/// Precomputed spatial envelope and oblique phase-delay profile for an incident beam at angle `theta_deg`.
template <ex::FieldBackend B>
struct ObliqueBeam {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    double angle_deg = 0.0;
    Float profile;   ///< Spatial Gaussian-in-x, super-Gaussian-in-y sheet at x = kSourceX
    Float delay;     ///< (y - y_src) * sin(theta) time delay for plane-wave tilt
};

template <ex::FieldBackend B>
[[nodiscard]] ObliqueBeam<B> make_oblique_beam(const typename B::Float &x,
                                               const typename B::Float &y,
                                               typename B::Scalar dx,
                                               double angle_deg,
                                               double y_max = 1.0) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const double rad    = angle_deg * (std::numbers::pi / 180.0);
    const double sin_t  = std::sin(rad);
    const double tan_t  = std::tan(rad);
    const double y_mid  = 0.5 * y_max;
    const double rx_mid = 0.5 * (kRxMinX + kRxMaxX);
    // Center the full incident -> back-PEC-reflected lateral span [y_src, y_pec_rx] around y_mid
    // so both front-face and bare-PEC reference reflections land inside rx_monitor without PML walk-off.
    const double walk   = ((kCoatMaxX - kSourceX) + (kCoatMaxX - rx_mid)) * tan_t;
    const double y_src  = (y_max > 1.25)
                              ? (y_mid - 0.5 * walk)
                              : (0.50 - (kCoatMinX - kSourceX) * tan_t);
    const double sig_y  = std::max(0.14, 0.24 - 0.14 * std::abs(sin_t));

    const Scalar sx = Scalar(1.5) * dx;
    Float dx_s      = (x - static_cast<Scalar>(kSourceX)) / sx;
    Float dy_s      = (y - static_cast<Scalar>(y_src)) / static_cast<Scalar>(sig_y);
    Float dy2       = dy_s * dy_s;
    Float dy6       = dy2 * dy2 * dy2;

    ObliqueBeam<B> b;
    b.angle_deg = angle_deg;
    b.profile   = dr::exp(Scalar(-0.5) * dx_s * dx_s) * dr::exp(-dy6);
    b.delay     = (y - static_cast<Scalar>(y_src)) * static_cast<Scalar>(sin_t);
    dr::eval(b.profile, b.delay);
    return b;
}

template <ex::FieldBackend B>
[[nodiscard]] typename B::Float eval_oblique_source(const ObliqueBeam<B> &beam,
                                                    typename B::Scalar t_mid) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    Float t_loc = B::opaque_scalar(t_mid) - beam.delay;
    Float dt0   = t_loc - static_cast<Scalar>(kPulseT0);
    Float tau   = dt0 / static_cast<Scalar>(kPulseWidth);
    const Scalar omega = static_cast<Scalar>(2.0 * std::numbers::pi * kCarrierFreq);
    return static_cast<Scalar>(kPulseAmp) * dr::exp(Scalar(-0.5) * tau * tau) *
           dr::sin(omega * dt0) * beam.profile;
}

/// Coupled 2D TM-Maxwell (Ez on V, Hx on FX, Hy on FY) + conservative Joule thermal step
/// with optional PEC metal backplate mask (`non_pec_v`, `non_pec_cc` = 1 in air/coating, 0 in metal).
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_tm_thermal(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &pml_v,
    const typename B::Float &rho_win,
    const typename B::Float &jz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_v = nullptr,
    const typename B::Float *non_pec_cc = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Ez = y.field(ids.f0);
    const Float &Hx = y.field(ids.f1);
    const Float &Hy = y.field(ids.f2);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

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

    Vec2 curl_E   = stag.curl_vertex_to_faces(Ez);
    Float hx_next = ((Scalar(1) - hdt * pml_fx) * Hx - dt_op * curl_E.x()) /
                    (Scalar(1) + hdt * pml_fx);
    Float hy_next = ((Scalar(1) - hdt * pml_fy) * Hy - dt_op * curl_E.y()) /
                    (Scalar(1) + hdt * pml_fy);

    Float curl_H  = stag.curl_faces_to_vertex(hx_next, hy_next);
    Float gamma_e = (sigma_v + pml_v) / eps_v;
    Float ez_next = ((Scalar(1) - hdt * gamma_e) * Ez + (dt_op / eps_v) * (curl_H - jz_total)) /
                    (Scalar(1) + hdt * gamma_e);
    if (non_pec_v != nullptr)
        ez_next = ez_next * (*non_pec_v);

    Float ez_sq   = Scalar(0.5) * (Ez * Ez + ez_next * ez_next);
    Float q_joule = static_cast<Scalar>(mat.joule_gain) * sigma_v * ez_sq;
    Vec2 grad_T   = stag.grad_cell_to_faces(T);
    Float div_q   = stag.div_faces_to_cell(kappa_fx * grad_T.x(), kappa_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_joule)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(ez_next));
    out.set_field(ids.f1, std::move(hx_next));
    out.set_field(ids.f2, std::move(hy_next));
    out.set_field(ids.temp, std::move(t_next));
    return out;
}

/// Coupled 2D TE-Maxwell (Hz on CC, Ex on FY, Ey on FX) + conservative Joule thermal step
/// with optional PEC metal backplate mask (`non_pec_fx`, `non_pec_fy`, `non_pec_cc`).
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_te_thermal(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_cc,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &rho_win,
    const typename B::Float &mz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_fx = nullptr,
    const typename B::Float *non_pec_fy = nullptr,
    const typename B::Float *non_pec_cc = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Hz = y.field(ids.f0);
    const Float &Ex = y.field(ids.f1); // on FY
    const Float &Ey = y.field(ids.f2); // on FX
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    Float eps_cc   = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.eps_void),
                                             static_cast<Scalar>(mat.eps_solid),
                                             static_cast<Scalar>(mat.ramp_q_eps));
    Float sigma_cc = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.sigma_void),
                                             static_cast<Scalar>(mat.sigma_solid),
                                             static_cast<Scalar>(mat.ramp_q_sig));
    Float kappa_cc = ex::ramp_interpolate<B>(rho_win, static_cast<Scalar>(mat.kappa_void),
                                             static_cast<Scalar>(mat.kappa_solid),
                                             static_cast<Scalar>(mat.ramp_q_kap));

    Float eps_fy   = stag.cell_to_fy(eps_cc);
    Float eps_fx   = stag.cell_to_fx(eps_cc);
    Float sig_fy   = stag.cell_to_fy(sigma_cc);
    Float sig_fx   = stag.cell_to_fx(sigma_cc);
    Float kappa_fx = stag.cell_to_fx_harmonic(kappa_cc);
    Float kappa_fy = stag.cell_to_fy_harmonic(kappa_cc);

    // 1. Ampere update: (Ex on FY, Ey on FX) from dual curl of Hz
    Vec2 curl_H    = stag.curl_cell_to_dual_edges(Hz);
    Float gamma_ex = (sig_fy + pml_fy) / eps_fy;
    Float gamma_ey = (sig_fx + pml_fx) / eps_fx;
    Float ex_next  = ((Scalar(1) - hdt * gamma_ex) * Ex + (dt_op / eps_fy) * curl_H.x()) /
                     (Scalar(1) + hdt * gamma_ex);
    Float ey_next  = ((Scalar(1) - hdt * gamma_ey) * Ey + (dt_op / eps_fx) * curl_H.y()) /
                     (Scalar(1) + hdt * gamma_ey);
    if (non_pec_fy != nullptr)
        ex_next = ex_next * (*non_pec_fy);
    if (non_pec_fx != nullptr)
        ey_next = ey_next * (*non_pec_fx);

    // 2. Faraday update: Hz on CC from dual curl of (Ex, Ey) + magnetic drive Mz
    Float curl_E  = stag.curl_dual_edges_to_cell(ex_next, ey_next);
    Float hz_next = ((Scalar(1) - hdt * pml_cc) * Hz - dt_op * (curl_E + mz_total)) /
                    (Scalar(1) + hdt * pml_cc);
    if (non_pec_cc != nullptr)
        hz_next = hz_next * (*non_pec_cc);

    // 3. Coupled thermal diffusion + Ohmic Joule heating + surface cooling
    Float e2      = Scalar(0.5) * (Ex * Ex + ex_next * ex_next + Ey * Ey + ey_next * ey_next);
    Float q_joule = static_cast<Scalar>(mat.joule_gain) * sigma_cc * e2;
    Vec2 grad_T   = stag.grad_cell_to_faces(T);
    Float div_q   = stag.div_faces_to_cell(kappa_fx * grad_T.x(), kappa_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_joule)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(hz_next));
    out.set_field(ids.f1, std::move(ex_next));
    out.set_field(ids.f2, std::move(ey_next));
    out.set_field(ids.temp, std::move(t_next));
    return out;
}

/// Spatially-varying-solid RAMP helper: void_val + (rho / (1 + q*(1-rho))) * (solid_cc - void_val).
template <ex::FieldBackend B>
[[nodiscard]] typename B::Float ramp_interpolate_field(const typename B::Float &rho,
                                                       typename B::Scalar void_val,
                                                       const typename B::Float &solid_cc,
                                                       typename B::Scalar q) {
    using Scalar = typename B::Scalar;
    typename B::Float w = rho / (Scalar(1) + q * (Scalar(1) - rho));
    return void_val + w * (solid_cc - void_val);
}

/// Coupled 2D TM-Maxwell + thermal step with spatially varying solid material properties per layer.
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_tm_thermal_fields(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &pml_v,
    const typename B::Float &rho_win,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sig_solid_cc,
    const typename B::Float &kap_solid_cc,
    const typename B::Float &jz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_v = nullptr,
    const typename B::Float *non_pec_cc = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Ez = y.field(ids.f0);
    const Float &Hx = y.field(ids.f1);
    const Float &Hy = y.field(ids.f2);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    Float eps_cc   = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.eps_void),
                                               eps_solid_cc, static_cast<Scalar>(mat.ramp_q_eps));
    Float sigma_cc = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.sigma_void),
                                               sig_solid_cc, static_cast<Scalar>(mat.ramp_q_sig));
    Float kappa_cc = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.kappa_void),
                                               kap_solid_cc, static_cast<Scalar>(mat.ramp_q_kap));

    Float eps_v    = stag.cell_to_vertex(eps_cc);
    Float sigma_v  = stag.cell_to_vertex(sigma_cc);
    Float kappa_fx = stag.cell_to_fx_harmonic(kappa_cc);
    Float kappa_fy = stag.cell_to_fy_harmonic(kappa_cc);

    Vec2 curl_E   = stag.curl_vertex_to_faces(Ez);
    Float hx_next = ((Scalar(1) - hdt * pml_fx) * Hx - dt_op * curl_E.x()) /
                    (Scalar(1) + hdt * pml_fx);
    Float hy_next = ((Scalar(1) - hdt * pml_fy) * Hy - dt_op * curl_E.y()) /
                    (Scalar(1) + hdt * pml_fy);

    Float curl_H  = stag.curl_faces_to_vertex(hx_next, hy_next);
    Float gamma_e = (sigma_v + pml_v) / eps_v;
    Float ez_next = ((Scalar(1) - hdt * gamma_e) * Ez + (dt_op / eps_v) * (curl_H - jz_total)) /
                    (Scalar(1) + hdt * gamma_e);
    if (non_pec_v != nullptr)
        ez_next = ez_next * (*non_pec_v);

    Float ez_sq   = Scalar(0.5) * (Ez * Ez + ez_next * ez_next);
    Float q_joule = static_cast<Scalar>(mat.joule_gain) * sigma_v * ez_sq;
    Vec2 grad_T   = stag.grad_cell_to_faces(T);
    Float div_q   = stag.div_faces_to_cell(kappa_fx * grad_T.x(), kappa_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_joule)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(ez_next));
    out.set_field(ids.f1, std::move(hx_next));
    out.set_field(ids.f2, std::move(hy_next));
    out.set_field(ids.temp, std::move(t_next));
    return out;
}

/// Coupled 2D TE-Maxwell + thermal step with spatially varying solid material properties per layer.
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_te_thermal_fields(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_cc,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &rho_win,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sig_solid_cc,
    const typename B::Float &kap_solid_cc,
    const typename B::Float &mz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_fx = nullptr,
    const typename B::Float *non_pec_fy = nullptr,
    const typename B::Float *non_pec_cc = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Hz = y.field(ids.f0);
    const Float &Ex = y.field(ids.f1);
    const Float &Ey = y.field(ids.f2);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    Float eps_cc   = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.eps_void),
                                               eps_solid_cc, static_cast<Scalar>(mat.ramp_q_eps));
    Float sigma_cc = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.sigma_void),
                                               sig_solid_cc, static_cast<Scalar>(mat.ramp_q_sig));
    Float kappa_cc = ramp_interpolate_field<B>(rho_win, static_cast<Scalar>(mat.kappa_void),
                                               kap_solid_cc, static_cast<Scalar>(mat.ramp_q_kap));

    Float eps_fy   = stag.cell_to_fy(eps_cc);
    Float eps_fx   = stag.cell_to_fx(eps_cc);
    Float sig_fy   = stag.cell_to_fy(sigma_cc);
    Float sig_fx   = stag.cell_to_fx(sigma_cc);
    Float kappa_fx = stag.cell_to_fx_harmonic(kappa_cc);
    Float kappa_fy = stag.cell_to_fy_harmonic(kappa_cc);

    Vec2 curl_H    = stag.curl_cell_to_dual_edges(Hz);
    Float gamma_ex = (sig_fy + pml_fy) / eps_fy;
    Float gamma_ey = (sig_fx + pml_fx) / eps_fx;
    Float ex_next  = ((Scalar(1) - hdt * gamma_ex) * Ex + (dt_op / eps_fy) * curl_H.x()) /
                     (Scalar(1) + hdt * gamma_ex);
    Float ey_next  = ((Scalar(1) - hdt * gamma_ey) * Ey + (dt_op / eps_fx) * curl_H.y()) /
                     (Scalar(1) + hdt * gamma_ey);
    if (non_pec_fy != nullptr)
        ex_next = ex_next * (*non_pec_fy);
    if (non_pec_fx != nullptr)
        ey_next = ey_next * (*non_pec_fx);

    Float curl_E  = stag.curl_dual_edges_to_cell(ex_next, ey_next);
    Float hz_next = ((Scalar(1) - hdt * pml_cc) * Hz - dt_op * (curl_E + mz_total)) /
                    (Scalar(1) + hdt * pml_cc);
    if (non_pec_cc != nullptr)
        hz_next = hz_next * (*non_pec_cc);

    Float e2      = Scalar(0.5) * (Ex * Ex + ex_next * ex_next + Ey * Ey + ey_next * ey_next);
    Float q_joule = static_cast<Scalar>(mat.joule_gain) * sigma_cc * e2;
    Vec2 grad_T   = stag.grad_cell_to_faces(T);
    Float div_q   = stag.div_faces_to_cell(kappa_fx * grad_T.x(), kappa_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_joule)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(hz_next));
    out.set_field(ids.f1, std::move(ex_next));
    out.set_field(ids.f2, std::move(ey_next));
    out.set_field(ids.temp, std::move(t_next));
    return out;
}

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
// Study 1: Tileable Periodic Coating on Metal (PEC) Backplate
//          Multi-Angle (0, 30, 45 deg) + Dual-Pol (TM + TE) + Thermal + Robust
// ===========================================================================
template <ex::FieldBackend B>
[[nodiscard]] Study1Summary run_study1_pyramid_absorber(const RunConfig &cfg) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;

    const std::filesystem::path study_dir = cfg.out_dir / "study1";
    const std::filesystem::path evo_dir   = study_dir / "evolution";
    const std::filesystem::path vtk_dir   = study_dir / "trajectory_vtk";
    std::filesystem::create_directories(evo_dir);

    const size_t n_tiles   = std::max<size_t>(1, cfg.tile_repeats);
    const size_t nx        = cfg.nx;
    const size_t ny_tile   = std::max<size_t>(8, cfg.ny / n_tiles);
    const size_t ny        = ny_tile * n_tiles;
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

    // Aligned full-domain nodal grid for exports and fractal diagnostics
    ex::StructuredGrid2D<B> grid2d({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.5 * dx,
        .x_max    = 1.0 - 0.5 * dx,
        .y_min    = 0.5 * dy,
        .y_max    = 1.0 - 0.5 * dy,
        .topology = ex::BoundaryTopology::Clamped,
    });

    // Periodic single-tile grid (nx x ny_tile) so Helmholtz filtering wraps seamlessly in y
    ex::StructuredGrid2D<B> tile_grid({
        .nx       = nx,
        .ny       = ny_tile,
        .x_min    = 0.0,
        .x_max    = 1.0,
        .y_min    = 0.0,
        .y_max    = static_cast<double>(ny_tile) * dy,
        .topology = ex::BoundaryTopology::Periodic,
    });

    // Gather table mapping single unit cell (nx x ny_tile) -> n_tiles seamless copies (nx x ny)
    std::vector<uint32_t> tile_map_h(n_cells);
    for (size_t iy = 0; iy < ny; ++iy) {
        const size_t ty = iy % ny_tile;
        for (size_t ix = 0; ix < nx; ++ix)
            tile_map_h[iy * nx + ix] = static_cast<uint32_t>(ty * nx + ix);
    }
    UInt32 tile_gather_idx = dr::load<UInt32>(tile_map_h.data(), tile_map_h.size());
    dr::eval(tile_gather_idx);

    auto pml = stag.build_pml({
        .pml_cells = pml_cells,
        .sigma_max = 30.0,
        .order     = 3.0,
        .x_min     = true,
        .x_max     = true,
        .y_min     = true,
        .y_max     = true,
    });
    Float pml_cc = pml.sigma_x_cc + pml.sigma_y_cc;
    Float pml_fx = pml.sigma_x_fx + pml.sigma_y_fx;
    Float pml_fy = pml.sigma_x_fy + pml.sigma_y_fy;
    Float pml_v  = pml.sigma_x_v  + pml.sigma_y_v;
    dr::eval(pml_cc, pml_fx, pml_fy, pml_v);

    // Coating window (full periodic y height, x in [kCoatMinX, kCoatMaxX]) and PEC backplate (x >= kCoatMaxX)
    const Float &cx = stag.cc_x();
    const Float &vx = stag.v_x();
    const Float &vy = stag.v_y();
    const Float &cy = stag.cc_y();

    Float coat_win_cc  = dr::select((cx >= Scalar(detail::kCoatMinX)) & (cx < Scalar(detail::kCoatMaxX)),
                                    Float(Scalar(1)), Float(Scalar(0)));
    Float coat_win_tile = dr::select((tile_grid.coords_x() >= Scalar(detail::kCoatMinX)) &
                                     (tile_grid.coords_x() < Scalar(detail::kCoatMaxX)),
                                     Float(Scalar(1)), Float(Scalar(0)));
    Float pec_visual_cc = dr::select((cx >= Scalar(detail::kCoatMaxX)) & (cx < Scalar(detail::kCoatMaxX + 0.05)),
                                     Float(Scalar(1)), Float(Scalar(0)));

    Float non_pec_v  = dr::select(vx < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_cc = dr::select(cx < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fx = dr::select(stag.fx_x() < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fy = dr::select(stag.fy_x() < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));

    // Reflection monitor indices (x in [kRxMinX, kRxMaxX], y in [0.14, 0.86]) for TM (V) and TE (CC)
    auto build_rx_indices = [&](const Float &x_arr, const Float &y_arr) -> std::pair<UInt32, Scalar> {
        Float m = dr::select((x_arr >= Scalar(detail::kRxMinX)) & (x_arr <= Scalar(detail::kRxMaxX)) &
                             (y_arr >= Scalar(0.14)) & (y_arr <= Scalar(0.86)),
                             Float(Scalar(1)), Float(Scalar(0)));
        auto mh = B::to_host(m);
        std::vector<uint32_t> ids_v;
        for (uint32_t i = 0; i < static_cast<uint32_t>(mh.size()); ++i)
            if (mh[i] > Scalar(0.5))
                ids_v.push_back(i);
        UInt32 idx = dr::load<UInt32>(ids_v.data(), ids_v.size());
        dr::eval(idx);
        return { std::move(idx), Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, ids_v.size())) };
    };
    auto [rx_idx_tm, rx_norm_tm] = build_rx_indices(vx, vy);
    auto [rx_idx_te, rx_norm_te] = build_rx_indices(cx, cy);

    // 11 transverse probe indices along x = 0.26, y in [0.20, 0.80] for FFT S11(f) dB spectra
    constexpr size_t kNumProbes = 11;
    std::vector<uint32_t> probe_ids_h(kNumProbes);
    const size_t probe_ix = static_cast<size_t>(std::clamp(
        std::llround(0.26 / dx - 0.5), static_cast<long long>(1), static_cast<long long>(nx - 2)));
    for (size_t p = 0; p < kNumProbes; ++p) {
        double py = 0.20 + 0.60 * static_cast<double>(p) / static_cast<double>(kNumProbes - 1);
        size_t piy = static_cast<size_t>(std::clamp(
            std::llround(py / dy - 0.5), static_cast<long long>(1), static_cast<long long>(ny - 2)));
        probe_ids_h[p] = static_cast<uint32_t>(piy * nx + probe_ix);
    }
    UInt32 probe_idx = dr::load<UInt32>(probe_ids_h.data(), probe_ids_h.size());

    Float tile_cells_f = dr::sum(coat_win_tile);
    dr::eval(coat_win_cc, coat_win_tile, pec_visual_cc, non_pec_v, non_pec_cc,
             non_pec_fx, non_pec_fy, probe_idx, tile_cells_f);
    const Scalar inv_tile_coat_cells = Scalar(1) / std::max(Scalar(1), tile_cells_f[0]);

    const detail::CoupledMaterialParams mat {};
    const auto [tm_schema, tm_ids] = detail::make_tm_schema(n_cells);
    const auto [te_schema, te_ids] = detail::make_te_schema(n_cells);
    const double dt_d              = detail::compute_safe_dt(dx, dy, mat);
    const Scalar dt_s              = static_cast<Scalar>(dt_d);
    const double t_total           = dt_d * static_cast<double>(cfg.steps);

    ex::SimulationState<B> y0_tm = ex::SimulationState<B>::zeros(tm_schema);
    ex::SimulationState<B> y0_te = ex::SimulationState<B>::zeros(te_schema);
    y0_tm.eval();
    y0_te.eval();

    // 1. Multi-angle + dual-pol cases: TM 0, TM 30, TM 45, TE 0
    struct IncidentCase {
        std::string name;
        bool is_te       = false;
        double angle_deg = 0.0;
        detail::ObliqueBeam<B> beam;
        std::vector<Float> free_rx;    ///< Free-space field on rx_monitor (for background subtraction)
        double pec_refl_energy = 1.0;  ///< Exact bare-PEC mirror scattered energy (100% reflection ref)
        Scalar inv_pec_energy  = Scalar(1);
        std::vector<std::array<double, kNumProbes>> free_probes;
        std::vector<std::array<double, kNumProbes>> pec_scat_probes;
    };

    std::vector<IncidentCase> cases(4);
    cases[0].name = "tm_0";  cases[0].is_te = false; cases[0].angle_deg = 0.0;
    cases[1].name = "tm_30"; cases[1].is_te = false; cases[1].angle_deg = 30.0;
    cases[2].name = "tm_45"; cases[2].is_te = false; cases[2].angle_deg = 45.0;
    cases[3].name = "te_0";  cases[3].is_te = true;  cases[3].angle_deg = 0.0;

    {
        dr::suspend_grad<Float> no_grad;
        Float zero_rho = B::zeros(n_cells);
        for (auto &c : cases) {
            c.beam = c.is_te ? detail::make_oblique_beam<B>(cx, cy, stag.dx(), c.angle_deg)
                             : detail::make_oblique_beam<B>(vx, vy, stag.dx(), c.angle_deg);
            c.free_rx.resize(cfg.steps);
            c.free_probes.resize(cfg.steps);
            c.pec_scat_probes.resize(cfg.steps);

            // (a) Free-space rollout (no PEC, no coating): records incident wave at rx_monitor & probes
            ex::SimulationState<B> y_free = c.is_te ? y0_te.detach() : y0_tm.detach();
            for (size_t s = 0; s < cfg.steps; ++s) {
                const Float &f0 = y_free.field(c.is_te ? te_ids.f0 : tm_ids.f0);
                Float rx_val    = dr::gather<Float>(f0, c.is_te ? rx_idx_te : rx_idx_tm);
                Float pr_val    = dr::gather<Float>(f0, probe_idx);
                dr::eval(rx_val, pr_val);
                c.free_rx[s] = std::move(rx_val);
                auto pr_h    = B::to_host(pr_val);
                for (size_t p = 0; p < kNumProbes; ++p)
                    c.free_probes[s][p] = static_cast<double>(pr_h[p]);

                Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
                y_free = c.is_te
                             ? detail::step_coupled_te_thermal<B>(
                                   y_free, dt_s, stag, pml_cc, pml_fx, pml_fy, zero_rho, src, te_ids, mat)
                             : detail::step_coupled_tm_thermal<B>(
                                   y_free, dt_s, stag, pml_fx, pml_fy, pml_v, zero_rho, src, tm_ids, mat);
                y_free.eval();
            }

            // (b) Bare PEC metal plate rollout (no coating): calibrates 100% mirror reflection (0 dB)
            ex::SimulationState<B> y_pec = c.is_te ? y0_te.detach() : y0_tm.detach();
            double e_pec                 = 0.0;
            for (size_t s = 0; s < cfg.steps; ++s) {
                const Float &f0 = y_pec.field(c.is_te ? te_ids.f0 : tm_ids.f0);
                Float rx_scat   = dr::gather<Float>(f0, c.is_te ? rx_idx_te : rx_idx_tm) - c.free_rx[s];
                Float e_s       = dr::sum(rx_scat * rx_scat) * (c.is_te ? rx_norm_te : rx_norm_tm);
                Float pr_val    = dr::gather<Float>(f0, probe_idx);
                dr::eval(e_s, pr_val);
                e_pec += static_cast<double>(e_s[0]) * dt_d;
                auto pr_h = B::to_host(pr_val);
                for (size_t p = 0; p < kNumProbes; ++p)
                    c.pec_scat_probes[s][p] = static_cast<double>(pr_h[p]) - c.free_probes[s][p];

                Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
                y_pec = c.is_te
                            ? detail::step_coupled_te_thermal<B>(
                                  y_pec, dt_s, stag, pml_cc, pml_fx, pml_fy, zero_rho, src, te_ids, mat,
                                  &non_pec_fx, &non_pec_fy, &non_pec_cc)
                            : detail::step_coupled_tm_thermal<B>(
                                  y_pec, dt_s, stag, pml_fx, pml_fy, pml_v, zero_rho, src, tm_ids, mat,
                                  &non_pec_v, &non_pec_cc);
                y_pec.eval();
            }
            c.pec_refl_energy = std::max(1e-12, e_pec);
            c.inv_pec_energy  = static_cast<Scalar>(1.0 / c.pec_refl_energy);
        }
    }

    // 2. Periodic single-tile MultiScalePyramid2D + Helmholtz filter + Adam + Schedule
    const Scalar r_min = static_cast<Scalar>(cfg.r_min_cells * std::min(dx, dy));
    const Scalar r2    = (r_min * r_min) / Scalar(12);
    auto helm_matvec = [&](const Float &v) -> Float {
        return v - r2 * tile_grid.laplacian(v);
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
        .ny              = ny_tile,
        .num_octaves     = 5,
        .fine_downsample = 1,
        .init_hurst      = 0.75,
        .periodic        = true,
        .seed            = 2026ULL,
        .init_noise_std  = 0.35,
    });

    ex::DesignSpace<B> ds;
    pyramid.register_params(ds, "pyr_tile", /*optimize_hurst=*/true, 1.0);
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

    const Scalar t_lim     = static_cast<Scalar>(cfg.t_limit);
    const Scalar w_thermal = Scalar(12.0);

    struct CaseEval {
        double loss       = 0.0;
        double reflectance = 0.0;
        double peak_temp  = 0.0;
        Float grad_rho_full;
        ex::SimulationState<B> y_final;
    };

    auto eval_case_and_grad = [&](const IncidentCase &c, const Float &rho_full_det) -> CaseEval {
        Float rho_leaf = dr::detach(rho_full_det);
        dr::enable_grad(rho_leaf);
        std::array<Float *, 1> leaf_params { &rho_leaf };

        double refl_acc = 0.0;
        const auto &ids_c = c.is_te ? te_ids : tm_ids;
        const auto &rx_id = c.is_te ? rx_idx_te : rx_idx_tm;
        const Scalar rx_n = c.is_te ? rx_norm_te : rx_norm_tm;

        auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
            Float src = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt);
            return c.is_te
                       ? detail::step_coupled_te_thermal<B>(
                             ys, dt, stag, pml_cc, pml_fx, pml_fy, rho_leaf, src, te_ids, mat,
                             &non_pec_fx, &non_pec_fy, &non_pec_cc)
                       : detail::step_coupled_tm_thermal<B>(
                             ys, dt, stag, pml_fx, pml_fy, pml_v, rho_leaf, src, tm_ids, mat,
                             &non_pec_v, &non_pec_cc);
        };
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        auto running_loss_fn = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t step) -> Float {
            const Float &f0 = ys.field(ids_c.f0);
            Float scat      = dr::gather<Float>(f0, rx_id) - c.free_rx[step];
            Float r_step    = dr::sum(scat * scat) * rx_n * dt * c.inv_pec_energy;
            if (!dr::grad_enabled(f0)) {
                dr::eval(r_step);
                refl_acc += static_cast<double>(r_step[0]);
            }
            return r_step;
        };

        auto terminal_loss_fn = [&](const ex::SimulationState<B> &yf, Scalar) -> Float {
            Float exc = dr::maximum(Float(Scalar(0)), yf.field(ids_c.temp) - t_lim);
            return w_thermal * dr::mean(exc * exc);
        };

        auto res = ex::checkpointed_trajectory_and_backward<B>(
            c.is_te ? y0_te : y0_tm, traj_cfg, step_fn, dt_fn, running_loss_fn, terminal_loss_fn, leaf_params);

        Float g_rho = dr::detach(dr::grad(rho_leaf));
        Float t_pk  = dr::max(res.y_final.field(ids_c.temp));
        dr::eval(g_rho, t_pk);

        CaseEval out;
        out.loss          = static_cast<double>(res.loss);
        out.reflectance   = refl_acc;
        out.peak_temp     = static_cast<double>(t_pk[0]);
        out.grad_rho_full = std::move(g_rho);
        out.y_final       = std::move(res.y_final);
        return out;
    };

    std::ofstream conv_csv(study_dir / "study1_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study1_convergence.csv");
    conv_csv << "epoch,beta,total_loss,phys_loss,L_eroded,L_nominal,L_dilated,"
             << "R_tm0,R_tm30,R_tm45,R_te0,A_tm0,A_tm30,A_tm45,A_te0,"
             << "peak_temp,vol_frac,grayness,hurst,fractal_dim\n"
             << std::setprecision(8);

    const Scalar w_bin  = Scalar(0.04);
    const Scalar w_vol  = Scalar(12.0); ///< Window-local squared excess penalty (fixes Entry 2 scaling)
    const Scalar w_tv   = Scalar(0.012);
    const size_t max_box = std::max<size_t>(4, std::min(nx, ny) / 8);

    Study1Summary summary;
    summary.design_dofs = ds.total_dofs();
    size_t evo_frames   = 0;

    for (size_t ep = 0; ep < cfg.epochs; ++ep) {
        const Scalar beta_s = static_cast<Scalar>(sched.beta_at(ep));
        const Scalar eta_s  = Scalar(0.5);
        const Scalar deta_s = static_cast<Scalar>(cfg.delta_eta);

        // 1. Detached primal periodic unit-cell pipeline -> tiled full coating
        Float rho_tilde_tile_det;
        Float re_full_det, rn_full_det, rd_full_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float raw_tile     = ex::sigmoid_unit<B>(pyramid.synthesize());
            rho_tilde_tile_det = ex::helmholtz_filter_2d(tile_grid, raw_tile, r_min, helm_det_cfg);
            auto tri_tile      = ex::robust_project_triplet<B>(rho_tilde_tile_det, beta_s, eta_s, deta_s);
            re_full_det = dr::gather<Float>(tri_tile.eroded,  tile_gather_idx) * coat_win_cc;
            rn_full_det = dr::gather<Float>(tri_tile.nominal, tile_gather_idx) * coat_win_cc;
            rd_full_det = dr::gather<Float>(tri_tile.dilated, tile_gather_idx) * coat_win_cc;
            dr::eval(rho_tilde_tile_det, re_full_det, rn_full_det, rd_full_det);
        }

        // 2. Checkpointed physics adjoints across:
        //    - Multi-angle & dual-pol on nominal: TM 0, TM 30, TM 45, TE 0
        //    - Manufacturing tolerance triplet on TM 0: eroded, dilated
        auto ev_tm0  = eval_case_and_grad(cases[0], rn_full_det);
        auto ev_tm30 = eval_case_and_grad(cases[1], rn_full_det);
        auto ev_tm45 = eval_case_and_grad(cases[2], rn_full_det);
        auto ev_te0  = eval_case_and_grad(cases[3], rn_full_det);
        auto ev_ero  = eval_case_and_grad(cases[0], re_full_det);
        auto ev_dil  = eval_case_and_grad(cases[0], rd_full_det);

        // Combine multi-angle/dual-pol loss (smooth_max over the 4 nominal angle/pol cases)
        // plus fabrication-robust smooth_max over (eroded, nominal, dilated) at TM 0
        const double alpha = cfg.robust_alpha;
        const std::array<double, 4> ang_l { ev_tm0.loss, ev_tm30.loss, ev_tm45.loss, ev_te0.loss };
        const double m_ang = std::max({ ang_l[0], ang_l[1], ang_l[2], ang_l[3] });
        std::array<double, 4> w_ang {};
        double s_ang = 0.0;
        for (size_t k = 0; k < 4; ++k) {
            w_ang[k] = std::exp(alpha * (ang_l[k] - m_ang));
            s_ang += w_ang[k];
        }
        const double L_ang = m_ang + std::log(s_ang / 4.0) / alpha;

        const double m_rob  = std::max(ev_ero.loss, std::max(ev_tm0.loss, ev_dil.loss));
        const double ee     = std::exp(alpha * (ev_ero.loss - m_rob));
        const double en     = std::exp(alpha * (ev_tm0.loss - m_rob));
        const double ed     = std::exp(alpha * (ev_dil.loss - m_rob));
        const double s_rob  = ee + en + ed;
        const double L_rob  = m_rob + std::log(s_rob / 3.0) / alpha;

        // Weighted total physics objective: 0.70 * multi-angle/pol + 0.30 * fabrication-robust
        const double w_a_tot = 0.70;
        const double w_r_tot = 0.30;
        const double L_phys  = w_a_tot * L_ang + w_r_tot * L_rob;

        Float g_nom_full =
            static_cast<Scalar>(w_a_tot * (w_ang[0] / s_ang) + w_r_tot * (en / s_rob)) * ev_tm0.grad_rho_full +
            static_cast<Scalar>(w_a_tot * (w_ang[1] / s_ang)) * ev_tm30.grad_rho_full +
            static_cast<Scalar>(w_a_tot * (w_ang[2] / s_ang)) * ev_tm45.grad_rho_full +
            static_cast<Scalar>(w_a_tot * (w_ang[3] / s_ang)) * ev_te0.grad_rho_full;
        Float g_ero_full = static_cast<Scalar>(w_r_tot * (ee / s_rob)) * ev_ero.grad_rho_full;
        Float g_dil_full = static_cast<Scalar>(w_r_tot * (ed / s_rob)) * ev_dil.grad_rho_full;
        dr::eval(g_nom_full, g_ero_full, g_dil_full);

        // 3. Single-pass tiled projection + window-local regularizers backward -> dL / d(rho_tilde_tile)
        Float rt_leaf = dr::detach(rho_tilde_tile_det);
        dr::enable_grad(rt_leaf);
        auto tri_att    = ex::robust_project_triplet<B>(rt_leaf, beta_s, eta_s, deta_s);
        Float rn_tile_w = tri_att.nominal * coat_win_tile;

        Float re_full_att = dr::gather<Float>(tri_att.eroded,  tile_gather_idx) * coat_win_cc;
        Float rn_full_att = dr::gather<Float>(tri_att.nominal, tile_gather_idx) * coat_win_cc;
        Float rd_full_att = dr::gather<Float>(tri_att.dilated, tile_gather_idx) * coat_win_cc;

        // Exact window-local volume fraction and grayness on the periodic unit cell
        Float vol_win_f  = dr::sum(rn_tile_w) * inv_tile_coat_cells;
        Float vol_exc    = dr::maximum(Float(Scalar(0)), vol_win_f - static_cast<Scalar>(cfg.vol_max_window));
        Float vol_pen    = vol_exc * vol_exc;
        Float gray_win_f = dr::sum(coat_win_tile * Scalar(4) * tri_att.nominal * (Scalar(1) - tri_att.nominal)) *
                           inv_tile_coat_cells;
        Float tv_pen     = ex::total_variation_2d(tile_grid, rn_tile_w);
        Float reg_l      = w_bin * gray_win_f + w_vol * vol_pen + w_tv * tv_pen;

        Float surr_rt = reg_l + dr::sum(re_full_att * g_ero_full) +
                        dr::sum(rn_full_att * g_nom_full) +
                        dr::sum(rd_full_att * g_dil_full);
        dr::eval(reg_l, vol_win_f, gray_win_f);
        dr::backward(surr_rt);

        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        dr::eval(dL_drt);

        // 4. O(1)-tape periodic Helmholtz IFT backward into MultiScalePyramid2D octaves + Hurst H
        Float lambda = ex::solve_linear_adjoint<B>(helm_matvec, dL_drt, true, helm_det_cfg).solution;
        dr::eval(lambda);

        ds.enable_grad();
        Float raw_tile_att = ex::sigmoid_unit<B>(pyramid.synthesize());
        Float surr_geom    = dr::sum(raw_tile_att * lambda);
        dr::backward(surr_geom);

        Float b_ind = ex::soft_boundary_indicator_2d(grid2d, rn_full_det);
        Float d_box = ex::soft_box_dimension_2d<B>(b_ind, nx, ny, 1, max_box);
        dr::eval(d_box);

        const double total_l = L_phys + static_cast<double>(reg_l[0]);
        const double vol_v   = static_cast<double>(vol_win_f[0]);
        const double gray_v  = static_cast<double>(gray_win_f[0]);
        const double hurst_v = static_cast<double>(pyramid.hurst()[0]);
        const double dbox_v  = static_cast<double>(d_box[0]);
        const double pk_t    = std::max({ ev_tm0.peak_temp, ev_tm30.peak_temp, ev_tm45.peak_temp, ev_te0.peak_temp });

        const double a_tm0  = std::clamp(1.0 - ev_tm0.reflectance,  -1.0, 1.0);
        const double a_tm30 = std::clamp(1.0 - ev_tm30.reflectance, -1.0, 1.0);
        const double a_tm45 = std::clamp(1.0 - ev_tm45.reflectance, -1.0, 1.0);
        const double a_te0  = std::clamp(1.0 - ev_te0.reflectance,  -1.0, 1.0);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << total_l << "," << L_phys
                 << "," << ev_ero.loss << "," << ev_tm0.loss << "," << ev_dil.loss
                 << "," << ev_tm0.reflectance << "," << ev_tm30.reflectance
                 << "," << ev_tm45.reflectance << "," << ev_te0.reflectance
                 << "," << a_tm0 << "," << a_tm30 << "," << a_tm45 << "," << a_te0
                 << "," << pk_t << "," << vol_v << "," << gray_v << "," << hurst_v << "," << dbox_v << "\n";

        if (ep == 0)
            summary.init_loss = total_l;
        if (ep + 1 == cfg.epochs) {
            summary.final_loss        = total_l;
            summary.abs_tm0           = a_tm0;
            summary.abs_tm30          = a_tm30;
            summary.abs_tm45          = a_tm45;
            summary.abs_te0           = a_te0;
            summary.refl_tm0          = ev_tm0.reflectance;
            summary.refl_tm30         = ev_tm30.reflectance;
            summary.refl_tm45         = ev_tm45.reflectance;
            summary.refl_te0          = ev_te0.reflectance;
            summary.final_vol_frac    = vol_v;
            summary.final_peak_temp   = pk_t;
            summary.final_hurst       = hurst_v;
            summary.final_fractal_dim = dbox_v;
        }

        if (cfg.evo_export_every > 0 && (ep % cfg.evo_export_every == 0 || ep + 1 == cfg.epochs)) {
            std::vector<ex::NamedFieldRef<B>> ef {
                { "temperature", &ev_tm0.y_final.field(tm_ids.temp) },
                { "density",     &rn_full_det },
            };
            auto m = ex::extract_extruded_plate_2d<B>(
                grid2d, rn_full_det, 0.5, 0.0, 0.06, ef, "fractal_coating");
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
                      << " A(TM0/30/45,TE0)=" << a_tm0 << "/" << a_tm30 << "/" << a_tm45 << "/" << a_te0
                      << " vol=" << vol_v << " Tpk=" << pk_t << " H=" << hurst_v << " D_B=" << dbox_v << "\n";
        }

        if (ep + 1 < cfg.epochs) {
            const double prog  = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, cfg.epochs));
            const double lr_ep = cfg.lr_study1 * (0.2 + 0.8 * 0.5 * (1.0 + std::cos(std::numbers::pi * prog)));
            adam.set_lr(lr_ep);
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();

    // 5. Final evaluation: record VTK trajectory (TM 0 deg) + multi-angle/pol FFT S11 probe waveforms
    Float re_f, rn_f, rd_f;
    {
        dr::suspend_grad<Float> no_grad;
        Float raw_f = ex::sigmoid_unit<B>(pyramid.synthesize());
        Float rt_f  = ex::helmholtz_filter_2d(tile_grid, raw_f, r_min, helm_det_cfg);
        auto tri_f  = ex::robust_project_triplet<B>(
            rt_f, static_cast<Scalar>(cfg.beta_max), Scalar(0.5), static_cast<Scalar>(cfg.delta_eta));
        re_f = dr::gather<Float>(tri_f.eroded,  tile_gather_idx) * coat_win_cc;
        rn_f = dr::gather<Float>(tri_f.nominal, tile_gather_idx) * coat_win_cc;
        rd_f = dr::gather<Float>(tri_f.dilated, tile_gather_idx) * coat_win_cc;
        dr::eval(re_f, rn_f, rd_f);
    }

    const size_t expected_frames = (cfg.steps / std::max<size_t>(1, cfg.record_stride)) + 2;
    std::ostringstream setup_js;
    setup_js << "{\"study\":\"study1_tileable_pec_multiangle\",\"nx\":" << nx << ",\"ny\":" << ny
             << ",\"tile_repeats\":" << n_tiles << ",\"steps\":" << cfg.steps
             << ",\"dt\":" << std::setprecision(12) << dt_d << "}";

    ex::TrajectoryRecorder<B> recorder(
        tm_schema,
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

    std::ofstream s11_csv(study_dir / "study1_s11_probes.csv", std::ios::trunc);
    EXIGENCE_CHECK(s11_csv.is_open(), "Failed to open study1_s11_probes.csv");
    s11_csv << "case,step,t";
    for (size_t p = 0; p < kNumProbes; ++p) s11_csv << ",scat_" << p;
    for (size_t p = 0; p < kNumProbes; ++p) s11_csv << ",pec_" << p;
    s11_csv << "\n" << std::setprecision(8);

    ex::SimulationState<B> y_final_tm0 = y0_tm.detach();
    Float ez_rms_tm0 = B::zeros(n_cells);
    Float ez_rms_tm45 = B::zeros(n_cells);

    {
        dr::suspend_grad<Float> no_grad;
        for (size_t ci = 0; ci < cases.size(); ++ci) {
            const auto &c          = cases[ci];
            const auto &ids_c      = c.is_te ? te_ids : tm_ids;
            ex::SimulationState<B> y = c.is_te ? y0_te.detach() : y0_tm.detach();
            Float sq_acc           = B::zeros(n_cells);

            if (ci == 0)
                recorder.record_step(0, 0.0, y);

            for (size_t s = 0; s < cfg.steps; ++s) {
                const double t_now = static_cast<double>(s) * dt_d;
                const Float &f0    = y.field(ids_c.f0);
                Float pr_val       = dr::gather<Float>(f0, probe_idx);
                dr::eval(pr_val);
                auto pr_h = B::to_host(pr_val);

                s11_csv << c.name << "," << s << "," << t_now;
                for (size_t p = 0; p < kNumProbes; ++p)
                    s11_csv << "," << (static_cast<double>(pr_h[p]) - c.free_probes[s][p]);
                for (size_t p = 0; p < kNumProbes; ++p)
                    s11_csv << "," << c.pec_scat_probes[s][p];
                s11_csv << "\n";

                Scalar t_cur = static_cast<Scalar>(t_now);
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
                y = c.is_te
                        ? detail::step_coupled_te_thermal<B>(
                              y, dt_s, stag, pml_cc, pml_fx, pml_fy, rn_f, src, te_ids, mat,
                              &non_pec_fx, &non_pec_fy, &non_pec_cc)
                        : detail::step_coupled_tm_thermal<B>(
                              y, dt_s, stag, pml_fx, pml_fy, pml_v, rn_f, src, tm_ids, mat,
                              &non_pec_v, &non_pec_cc);
                y.eval();
                sq_acc = sq_acc + y.field(ids_c.f0) * y.field(ids_c.f0);
                dr::eval(sq_acc);
                if (ci == 0)
                    recorder.record_step(s + 1, static_cast<double>(s + 1) * dt_d, y);
            }

            Float rms = dr::sqrt(sq_acc * (Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, cfg.steps))));
            dr::eval(rms);
            if (ci == 0) {
                y_final_tm0 = std::move(y);
                ez_rms_tm0  = std::move(rms);
            } else if (ci == 2) {
                ez_rms_tm45 = std::move(rms);
            }
        }
    }
    s11_csv.close();
    (void) recorder.finish();

    (void) ex::write_snapshot<B>(
        study_dir / "final_state.exg",
        y_final_tm0,
        ex::SnapshotMeta { .time = t_total, .step = cfg.steps, .setup_json = setup_js.str() },
        &ds);

    detail::write_fields_csv(
        study_dir / "study1_fields.csv",
        { "x", "y", "rho_eroded", "rho_nominal", "rho_dilated", "ez_rms_tm0", "ez_rms_tm45", "temperature" },
        {
            detail::to_host_double<B>(grid2d.coords_x()),
            detail::to_host_double<B>(grid2d.coords_y()),
            detail::to_host_double<B>(re_f),
            detail::to_host_double<B>(rn_f),
            detail::to_host_double<B>(rd_f),
            detail::to_host_double<B>(ez_rms_tm0),
            detail::to_host_double<B>(ez_rms_tm45),
            detail::to_host_double<B>(y_final_tm0.field(tm_ids.temp)),
        });

    // Slice 12 watertight 3D coating + separate metal backplate material group
    std::vector<ex::NamedFieldRef<B>> plate_fields {
        { "temperature", &y_final_tm0.field(tm_ids.temp) },
        { "ez_rms",      &ez_rms_tm0 },
        { "density",     &rn_f },
    };
    auto plate = ex::extract_extruded_plate_2d<B>(
        grid2d, rn_f, 0.5, 0.0, 0.06, plate_fields, "fractal_coating", { 0.18f, 0.20f, 0.24f });
    if (!plate.empty()) {
        summary.open_mesh_edges = plate.count_open_edges();
        plate.colorize_from_attribute("temperature");
        auto backplate = ex::extract_extruded_plate_2d<B>(
            grid2d, pec_visual_cc, 0.5, 0.0, 0.06, {}, "metal_backplate", { 0.65f, 0.70f, 0.76f });
        if (!backplate.empty()) {
            backplate.groups[0].metallic  = 0.85f;
            backplate.groups[0].roughness = 0.25f;
            plate.append(backplate);
        }
        (void) ex::write_ply_binary(plate, study_dir / "metasurface_final.ply");
        (void) ex::write_obj(plate,        study_dir / "metasurface_final.obj");
        (void) ex::write_stl_binary(plate, study_dir / "metasurface_final.stl");
        (void) ex::write_glb(plate,        study_dir / "metasurface_final.glb");
    }

    auto c_nom = ex::extract_contours_2d<B>(grid2d, rn_f, 0.5, true);
    auto c_ero = ex::extract_contours_2d<B>(grid2d, re_f, 0.5, true);
    auto c_dil = ex::extract_contours_2d<B>(grid2d, rd_f, 0.5, true);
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

    auto box_mask = [](const Float &x, const Float &y,
                       Scalar x0, Scalar x1, Scalar y0, Scalar y1) -> Float {
        auto m = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1);
        return dr::select(m, Float(Scalar(1)), Float(Scalar(0)));
    };

    Float design_window = box_mask(stag.cc_x(), stag.cc_y(), Scalar(0.36), Scalar(0.64), Scalar(0.18), Scalar(0.82));
    Float target_zone   = box_mask(stag.v_x(),  stag.v_y(),  Scalar(0.74), Scalar(0.84), Scalar(0.58), Scalar(0.78));
    Float shadow_zone   = box_mask(stag.v_x(),  stag.v_y(),  Scalar(0.74), Scalar(0.84), Scalar(0.22), Scalar(0.42));
    Float tg_sum = dr::sum(target_zone);
    Float sh_sum = dr::sum(shadow_zone);
    Float dw_sum = dr::sum(design_window);
    dr::eval(design_window, target_zone, shadow_zone, tg_sum, sh_sum, dw_sum);

    const Scalar target_norm = Scalar(1) / std::max(Scalar(1), tg_sum[0]);
    const Scalar shadow_norm = Scalar(1) / std::max(Scalar(1), sh_sum[0]);
    const Scalar dw_norm     = Scalar(1) / std::max(Scalar(1), dw_sum[0]);

    const detail::CoupledMaterialParams mat {};
    const auto [schema, ids] = detail::make_tm_schema(n_cells);
    const double dt_d        = detail::compute_safe_dt(dx, dy, mat);
    const Scalar dt_s        = static_cast<Scalar>(dt_d);
    const size_t s2_steps    = std::min<size_t>(cfg.steps, 360);
    const double t_total     = dt_d * static_cast<double>(s2_steps);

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
    {
        std::vector<Scalar> kw(n_emitters * 16);
        for (size_t ch = 0; ch < n_emitters; ++ch) {
            for (size_t k = 0; k < 16; ++k) {
                double s  = static_cast<double>(k) / 15.0;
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
        .max_steps               = s2_steps,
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
    const Scalar w_thermal = Scalar(28.0);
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

        Float rho_tilde_det;
        Float rho_win_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float ifs_raw = ifs.synthesize(ifs_depth, Scalar(12));
            rho_tilde_det = ex::helmholtz_filter_2d(grid2d, ifs_raw, r_min, helm_det_cfg);
            rho_win_det   = ex::heaviside_project<B>(rho_tilde_det, beta_s, Scalar(0.5)) * design_window;
            dr::eval(rho_tilde_det, rho_win_det);
        }

        ds.enable_grad();
        Float rho_leaf = dr::detach(rho_win_det);
        dr::enable_grad(rho_leaf);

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
                ys, dt, stag, pml_fx, pml_fy, pml_v, rho_leaf, jz_act, ids, mat);
        };
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        auto running_loss_fn = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t) -> Float {
            const Float &ez = ys.field(ids.f0);
            Float ez2       = ez * ez;
            Float u_tgt     = dr::sum(target_zone * ez2) * target_norm;
            Float v_shd     = dr::sum(shadow_zone * ez2) * shadow_norm;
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

        Float rt_leaf = dr::detach(rho_tilde_det);
        dr::enable_grad(rt_leaf);
        Float rn_att  = ex::heaviside_project<B>(rt_leaf, beta_s, Scalar(0.5)) * design_window;
        Float reg_bin = w_bin * ex::binarization_penalty<B>(rn_att);
        Float surr_rt = reg_bin + dr::sum(rn_att * g_rho);
        dr::eval(reg_bin);
        dr::backward(surr_rt);
        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        dr::eval(dL_drt);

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
            const double prog  = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, cfg.epochs));
            const double lr_ep = cfg.lr_study2 * (0.2 + 0.8 * 0.5 * (1.0 + std::cos(std::numbers::pi * prog)));
            adam.set_lr(lr_ep);
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();

    Float rho_win_f;
    {
        dr::suspend_grad<Float> no_grad;
        Float ifs_f = ifs.synthesize(ifs_depth, Scalar(12));
        Float rt_f  = ex::helmholtz_filter_2d(grid2d, ifs_f, r_min, helm_det_cfg);
        rho_win_f   = ex::heaviside_project<B>(rt_f, static_cast<Scalar>(cfg.beta_max), Scalar(0.5)) * design_window;
        dr::eval(rho_win_f);
    }

    const size_t expected_frames = (s2_steps / std::max<size_t>(1, cfg.record_stride)) + 2;
    std::ostringstream setup_js;
    setup_js << "{\"study\":\"study2_ifs_active_codesign\",\"nx\":" << nx << ",\"ny\":" << ny
             << ",\"emitters\":" << n_emitters << ",\"steps\":" << s2_steps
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
    const size_t mid_step          = s2_steps / 2;

    {
        dr::suspend_grad<Float> no_grad;
        recorder.record_step(0, 0.0, y_final);
        for (size_t s = 0; s < s2_steps; ++s) {
            Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
            Float t_mid  = B::opaque_scalar(t_cur + Scalar(0.5) * dt_s);
            Float wf_mod = waveform.eval(t_mid);
            Float jz_act = sources.evaluate_field(stag.v_x(), stag.v_y(), &wf_mod);
            y_final      = detail::step_coupled_tm_thermal<B>(
                y_final, dt_s, stag, pml_fx, pml_fy, pml_v, rho_win_f, jz_act, ids, mat);
            y_final.eval();
            if (s == mid_step)
                y_mid = y_final.detach();
            ez_sq_acc = ez_sq_acc + y_final.field(ids.f0) * y_final.field(ids.f0);
            dr::eval(ez_sq_acc);
            recorder.record_step(s + 1, static_cast<double>(s + 1) * dt_d, y_final);
        }
    }
    (void) recorder.finish();

    Float ez_rms = dr::sqrt(ez_sq_acc * (Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, s2_steps))));
    dr::eval(ez_rms);

    // Per-LocO DiagSession attribution (includes slab EM energy so ohmic_pml_loss is directly active)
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
            Vec2 cE = stag.curl_vertex_to_faces(in.field(ids.f0));
            dy.accum_field(ids.f1, -cE.x());
            dy.accum_field(ids.f2, -cE.y());
        });
        op.add("maxwell_ampere", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            Float cH = stag.curl_faces_to_vertex(in.field(ids.f1), in.field(ids.f2));
            dy.accum_field(ids.f0, cH / eps_v);
        });
        op.add("ohmic_pml_loss", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            dy.accum_field(ids.f1, -pml_fx * in.field(ids.f1));
            dy.accum_field(ids.f2, -pml_fy * in.field(ids.f2));
            dy.accum_field(ids.f0, -((sigma_v + pml_v) / eps_v) * in.field(ids.f0));
        });
        op.add("active_emitters", [&](const ex::SubStateView<B> &, ex::SimulationState<B> &dy, const Float &t_op) {
            Float wf_mod = waveform.eval(t_op);
            Float jz_act = sources.evaluate_field(stag.v_x(), stag.v_y(), &wf_mod);
            dy.accum_field(ids.f0, -jz_act / eps_v);
        });
        op.add("thermal_joule_diff", [&](const ex::SubStateView<B> &in, ex::SimulationState<B> &dy, const Float &) {
            Float ez  = in.field(ids.f0);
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

        Float em2  = y_nxt.field(ids.f0) * y_nxt.field(ids.f0) +
                     y_nxt.field(ids.f1) * y_nxt.field(ids.f1) +
                     y_nxt.field(ids.f2) * y_nxt.field(ids.f2);
        Float u_tg = dr::sum(target_zone * em2) * target_norm;
        Float v_sh = dr::sum(shadow_zone * em2) * shadow_norm;
        Float u_dw = dr::sum(design_window * em2) * dw_norm;
        Float tnxt = y_nxt.field(ids.temp);
        Float exc  = dr::maximum(Float(Scalar(0)), tnxt - t_lim);
        Float L_dg = Scalar(1) / (Scalar(1) + beta_foc * u_tg) +
                     w_shadow * v_sh + Scalar(0.15) * u_dw +
                     w_thermal * dr::mean(exc * exc) + Scalar(0.5) * dr::mean(tnxt * tnxt);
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
        ex::SnapshotMeta { .time = t_total, .step = s2_steps, .setup_json = setup_js.str() },
        &ds);

    detail::write_fields_csv(
        study_dir / "study2_fields.csv",
        { "x", "y", "rho_ifs", "ez_final", "ez_rms", "temperature" },
        {
            detail::to_host_double<B>(grid2d.coords_x()),
            detail::to_host_double<B>(grid2d.coords_y()),
            detail::to_host_double<B>(rho_win_f),
            detail::to_host_double<B>(y_final.field(ids.f0)),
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

// ===========================================================================
// Study 3: Layer-Locked Multi-Material + Periodic Fractal Co-Design
//          Each depth layer (x = const ply, >= min thickness) selects 1 catalog
//          material via temperature-annealed softmax alongside periodic fractal
//          geometry, mass/cost budgets, multi-angle TM+TE, and tolerance audit.
// ===========================================================================
template <ex::FieldBackend B>
[[nodiscard]] Study3Summary run_study3_layered_multimaterial(const RunConfig &cfg) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;

    const std::filesystem::path study_dir = cfg.out_dir / "study3";
    const std::filesystem::path evo_dir   = study_dir / "evolution";
    const std::filesystem::path vtk_dir   = study_dir / "trajectory_vtk";
    std::filesystem::create_directories(evo_dir);

    constexpr size_t kNumMats = 4;
    // Physically balanced RF/thermal/mass/cost catalog:
    //  - PTFE_Foam:      lightest, cheapest, lowest eps_r (ideal flush front impedance skin)
    //  - Carbon_Epoxy:   lightweight, affordable moderate resistive absorber
    //  - SiC_Ceramic:    strong broadband loss + highest thermal diffusivity (heat spreader)
    //  - Ferrite_Rubber: extreme EM loss + high index, but heavy, costly, and low kappa
    const std::array<MaterialCatalogEntry, kNumMats> catalog {{
        { "PTFE_Foam",      2.0,  0.4, 8.0e-4, 0.9, 1.0, { 0.72f, 0.85f, 0.96f } },
        { "Carbon_Epoxy",   3.6,  7.5, 1.8e-3, 1.5, 1.3, { 0.28f, 0.36f, 0.48f } },
        { "SiC_Ceramic",    6.0, 16.0, 4.0e-3, 2.6, 2.8, { 0.85f, 0.45f, 0.16f } },
        { "Ferrite_Rubber", 9.0, 34.0, 1.2e-3, 4.4, 4.2, { 0.36f, 0.16f, 0.48f } },
    }};

    std::array<Scalar, kNumMats> eps_cat {}, sig_cat {}, kap_cat {}, mass_cat {}, cost_cat {};
    double max_kappa = 0.0;
    for (size_t k = 0; k < kNumMats; ++k) {
        eps_cat[k]  = static_cast<Scalar>(catalog[k].eps_r);
        sig_cat[k]  = static_cast<Scalar>(catalog[k].sigma);
        kap_cat[k]  = static_cast<Scalar>(catalog[k].kappa);
        mass_cat[k] = static_cast<Scalar>(catalog[k].mass_index);
        cost_cat[k] = static_cast<Scalar>(catalog[k].cost_index);
        max_kappa   = std::max(max_kappa, catalog[k].kappa);
    }

    const size_t n_tiles   = std::max<size_t>(1, cfg.tile_repeats);
    const size_t n_layers  = std::max<size_t>(2, cfg.num_layers);
    const size_t nx        = cfg.nx;
    const size_t ny_tile   = std::max<size_t>(8, cfg.ny / n_tiles);
    const size_t ny        = ny_tile * n_tiles;
    const size_t n_cells   = nx * ny;
    const size_t pml_cells = std::max<size_t>(8, nx / 10);
    // Preserve exact square Yee cells (dx == dy) for arbitrary rectangular aperture ny != nx
    const double y_max     = static_cast<double>(ny) / static_cast<double>(nx);

    ex::StaggeredGrid2D<B> stag({
        .nx       = nx,
        .ny       = ny,
        .x_min    = 0.0,
        .x_max    = 1.0,
        .y_min    = 0.0,
        .y_max    = y_max,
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
        .y_max    = y_max - 0.5 * dy,
        .topology = ex::BoundaryTopology::Clamped,
    });

    ex::StructuredGrid2D<B> tile_grid({
        .nx       = nx,
        .ny       = ny_tile,
        .x_min    = 0.0,
        .x_max    = 1.0,
        .y_min    = 0.0,
        .y_max    = static_cast<double>(ny_tile) * dy,
        .topology = ex::BoundaryTopology::Periodic,
    });

    // Map single unit cell (nx x ny_tile) -> n_tiles seamless copies (nx x ny), plus y-mirror symmetry map
    std::vector<uint32_t> tile_map_h(n_cells);
    for (size_t iy = 0; iy < ny; ++iy) {
        const size_t ty = iy % ny_tile;
        for (size_t ix = 0; ix < nx; ++ix)
            tile_map_h[iy * nx + ix] = static_cast<uint32_t>(ty * nx + ix);
    }
    UInt32 tile_gather_idx = dr::load<UInt32>(tile_map_h.data(), tile_map_h.size());

    std::vector<uint32_t> flip_y_h(nx * ny_tile);
    for (size_t iy = 0; iy < ny_tile; ++iy) {
        const size_t fy = ny_tile - 1 - iy;
        for (size_t ix = 0; ix < nx; ++ix)
            flip_y_h[iy * nx + ix] = static_cast<uint32_t>(fy * nx + ix);
    }
    UInt32 tile_flip_y_idx = dr::load<UInt32>(flip_y_h.data(), flip_y_h.size());
    auto symmetrize_tile = [&](const Float &f) -> Float {
        if (!cfg.mirror_sym_y)
            return f;
        return Scalar(0.5) * (f + dr::gather<Float>(f, tile_flip_y_idx));
    };

    // Build fixed-thickness depth-layer index maps for full grid (n_cells) and tile grid (nx * ny_tile)
    const double layer_thick = (detail::kCoatMaxX - detail::kCoatMinX) / static_cast<double>(n_layers);
    auto make_layer_indices = [&](const Float &x_arr) -> UInt32 {
        auto xh = B::to_host(x_arr);
        std::vector<uint32_t> lids(xh.size(), 0u);
        for (size_t i = 0; i < xh.size(); ++i) {
            double xv = static_cast<double>(xh[i]);
            int l = static_cast<int>(std::floor((xv - detail::kCoatMinX) / layer_thick));
            l = std::clamp(l, 0, static_cast<int>(n_layers) - 1);
            lids[i] = static_cast<uint32_t>(l);
        }
        UInt32 out = dr::load<UInt32>(lids.data(), lids.size());
        dr::eval(out);
        return out;
    };
    UInt32 cell_layer_idx = make_layer_indices(stag.cc_x());
    UInt32 tile_layer_idx = make_layer_indices(tile_grid.coords_x());

    auto pml = stag.build_pml({
        .pml_cells = pml_cells,
        .sigma_max = 30.0,
        .order     = 3.0,
        .x_min     = true,
        .x_max     = true,
        .y_min     = true,
        .y_max     = true,
    });
    Float pml_cc = pml.sigma_x_cc + pml.sigma_y_cc;
    Float pml_fx = pml.sigma_x_fx + pml.sigma_y_fx;
    Float pml_fy = pml.sigma_x_fy + pml.sigma_y_fy;
    Float pml_v  = pml.sigma_x_v  + pml.sigma_y_v;

    const Float &cx = stag.cc_x();
    const Float &cy = stag.cc_y();
    const Float &vx = stag.v_x();
    const Float &vy = stag.v_y();

    Float coat_win_cc   = dr::select((cx >= Scalar(detail::kCoatMinX)) & (cx < Scalar(detail::kCoatMaxX)),
                                     Float(Scalar(1)), Float(Scalar(0)));
    Float coat_win_tile = dr::select((tile_grid.coords_x() >= Scalar(detail::kCoatMinX)) &
                                     (tile_grid.coords_x() < Scalar(detail::kCoatMaxX)),
                                     Float(Scalar(1)), Float(Scalar(0)));
    Float pec_visual_cc = dr::select((cx >= Scalar(detail::kCoatMaxX)) & (cx < Scalar(detail::kCoatMaxX + 0.05)),
                                     Float(Scalar(1)), Float(Scalar(0)));

    // Aerodynamic flush outer fairing skin masks on tile grid (nominal = skin_cells, eroded = max(1, s-1), dilated = s+1)
    auto make_skin_mask = [&](double cells_thick) -> Float {
        if (!cfg.flush_outer_skin || cells_thick <= 0.0)
            return B::zeros(nx * ny_tile);
        const double x_end = detail::kCoatMinX + cells_thick * dx;
        return dr::select((tile_grid.coords_x() >= Scalar(detail::kCoatMinX)) &
                          (tile_grid.coords_x() < Scalar(x_end)),
                          Float(Scalar(1)), Float(Scalar(0)));
    };
    Float skin_ero_tile = make_skin_mask(std::max(1.0, cfg.skin_cells - 1.0));
    Float skin_nom_tile = make_skin_mask(cfg.skin_cells);
    Float skin_dil_tile = make_skin_mask(cfg.skin_cells + 1.0);
    dr::eval(skin_ero_tile, skin_nom_tile, skin_dil_tile);

    Float non_pec_v  = dr::select(vx < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_cc = dr::select(cx < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fx = dr::select(stag.fx_x() < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fy = dr::select(stag.fy_x() < Scalar(detail::kCoatMaxX), Float(Scalar(1)), Float(Scalar(0)));

    const double rx_y_min = 0.14;
    const double rx_y_max = std::max(0.86, y_max - 0.14);
    auto build_rx_indices = [&](const Float &x_arr, const Float &y_arr) -> std::pair<UInt32, Scalar> {
        Float m = dr::select((x_arr >= Scalar(detail::kRxMinX)) & (x_arr <= Scalar(detail::kRxMaxX)) &
                             (y_arr >= Scalar(rx_y_min)) & (y_arr <= Scalar(rx_y_max)),
                             Float(Scalar(1)), Float(Scalar(0)));
        auto mh = B::to_host(m);
        std::vector<uint32_t> ids_v;
        for (uint32_t i = 0; i < static_cast<uint32_t>(mh.size()); ++i)
            if (mh[i] > Scalar(0.5))
                ids_v.push_back(i);
        UInt32 idx = dr::load<UInt32>(ids_v.data(), ids_v.size());
        dr::eval(idx);
        return { std::move(idx), Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, ids_v.size())) };
    };
    auto [rx_idx_tm, rx_norm_tm] = build_rx_indices(vx, vy);
    auto [rx_idx_te, rx_norm_te] = build_rx_indices(cx, cy);

    constexpr size_t kNumProbes = 19;
    const double pr_y_min       = 0.18;
    const double pr_y_max       = std::max(0.82, y_max - 0.18);
    std::vector<uint32_t> probe_ids_h(kNumProbes);
    const size_t probe_ix = static_cast<size_t>(std::clamp(
        std::llround(0.26 / dx - 0.5), static_cast<long long>(1), static_cast<long long>(nx - 2)));
    for (size_t p = 0; p < kNumProbes; ++p) {
        double py = pr_y_min + (pr_y_max - pr_y_min) * static_cast<double>(p) / static_cast<double>(kNumProbes - 1);
        size_t piy = static_cast<size_t>(std::clamp(
            std::llround(py / dy - 0.5), static_cast<long long>(1), static_cast<long long>(ny - 2)));
        probe_ids_h[p] = static_cast<uint32_t>(piy * nx + probe_ix);
    }
    UInt32 probe_idx = dr::load<UInt32>(probe_ids_h.data(), probe_ids_h.size());

    Float tile_cells_f = dr::sum(coat_win_tile);
    Float full_cells_f = dr::sum(coat_win_cc);
    dr::eval(tile_gather_idx, tile_flip_y_idx, pml_cc, pml_fx, pml_fy, pml_v, coat_win_cc, coat_win_tile,
             pec_visual_cc, non_pec_v, non_pec_cc, non_pec_fx, non_pec_fy, probe_idx, tile_cells_f, full_cells_f);
    const Scalar inv_tile_coat_cells = Scalar(1) / std::max(Scalar(1), tile_cells_f[0]);
    const Scalar inv_full_coat_cells = Scalar(1) / std::max(Scalar(1), full_cells_f[0]);

    detail::CoupledMaterialParams mat {};
    mat.kappa_solid = max_kappa; // guarantees thermal CFL covers the highest-kappa catalog material
    const auto [tm_schema, tm_ids] = detail::make_tm_schema(n_cells);
    const auto [te_schema, te_ids] = detail::make_te_schema(n_cells);
    const double dt_d              = detail::compute_safe_dt(dx, dy, mat);
    const Scalar dt_s              = static_cast<Scalar>(dt_d);
    const double t_total           = dt_d * static_cast<double>(cfg.steps);

    ex::SimulationState<B> y0_tm = ex::SimulationState<B>::zeros(tm_schema);
    ex::SimulationState<B> y0_te = ex::SimulationState<B>::zeros(te_schema);
    y0_tm.eval();
    y0_te.eval();

    // 1. Reference free-space + bare PEC mirror calibration across TM 0/30/45 deg & TE 0 deg
    struct IncidentCase {
        std::string name;
        bool is_te       = false;
        double angle_deg = 0.0;
        detail::ObliqueBeam<B> beam;
        std::vector<Float> free_rx;
        double pec_refl_energy = 1.0;
        Scalar inv_pec_energy  = Scalar(1);
        std::vector<std::array<double, kNumProbes>> free_probes;
        std::vector<std::array<double, kNumProbes>> pec_scat_probes;
    };

    std::vector<IncidentCase> cases(5);
    cases[0].name = "tm_0";  cases[0].is_te = false; cases[0].angle_deg = 0.0;
    cases[1].name = "tm_30"; cases[1].is_te = false; cases[1].angle_deg = 30.0;
    cases[2].name = "tm_45"; cases[2].is_te = false; cases[2].angle_deg = 45.0;
    cases[3].name = "te_0";  cases[3].is_te = true;  cases[3].angle_deg = 0.0;
    cases[4].name = "te_45"; cases[4].is_te = true;  cases[4].angle_deg = 45.0;

    {
        dr::suspend_grad<Float> no_grad;
        Float zero_rho = B::zeros(n_cells);
        Float one_eps  = B::ones(n_cells);
        Float zero_sig = B::zeros(n_cells);
        Float void_kap = B::full(static_cast<Scalar>(mat.kappa_void), n_cells);
        for (auto &c : cases) {
            c.beam = c.is_te ? detail::make_oblique_beam<B>(cx, cy, stag.dx(), c.angle_deg, y_max)
                             : detail::make_oblique_beam<B>(vx, vy, stag.dx(), c.angle_deg, y_max);
            c.free_rx.resize(cfg.steps);
            c.free_probes.resize(cfg.steps);
            c.pec_scat_probes.resize(cfg.steps);

            ex::SimulationState<B> y_free = c.is_te ? y0_te.detach() : y0_tm.detach();
            for (size_t s = 0; s < cfg.steps; ++s) {
                const Float &f0 = y_free.field(c.is_te ? te_ids.f0 : tm_ids.f0);
                Float rx_val    = dr::gather<Float>(f0, c.is_te ? rx_idx_te : rx_idx_tm);
                Float pr_val    = dr::gather<Float>(f0, probe_idx);
                dr::eval(rx_val, pr_val);
                c.free_rx[s] = std::move(rx_val);
                auto pr_h    = B::to_host(pr_val);
                for (size_t p = 0; p < kNumProbes; ++p)
                    c.free_probes[s][p] = static_cast<double>(pr_h[p]);

                Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
                y_free = c.is_te
                             ? detail::step_coupled_te_thermal_fields<B>(
                                   y_free, dt_s, stag, pml_cc, pml_fx, pml_fy, zero_rho,
                                   one_eps, zero_sig, void_kap, src, te_ids, mat)
                             : detail::step_coupled_tm_thermal_fields<B>(
                                   y_free, dt_s, stag, pml_fx, pml_fy, pml_v, zero_rho,
                                   one_eps, zero_sig, void_kap, src, tm_ids, mat);
                y_free.eval();
            }

            ex::SimulationState<B> y_pec = c.is_te ? y0_te.detach() : y0_tm.detach();
            double e_pec                 = 0.0;
            for (size_t s = 0; s < cfg.steps; ++s) {
                const Float &f0 = y_pec.field(c.is_te ? te_ids.f0 : tm_ids.f0);
                Float rx_scat   = dr::gather<Float>(f0, c.is_te ? rx_idx_te : rx_idx_tm) - c.free_rx[s];
                Float e_s       = dr::sum(rx_scat * rx_scat) * (c.is_te ? rx_norm_te : rx_norm_tm);
                Float pr_val    = dr::gather<Float>(f0, probe_idx);
                dr::eval(e_s, pr_val);
                e_pec += static_cast<double>(e_s[0]) * dt_d;
                auto pr_h = B::to_host(pr_val);
                for (size_t p = 0; p < kNumProbes; ++p)
                    c.pec_scat_probes[s][p] = static_cast<double>(pr_h[p]) - c.free_probes[s][p];

                Scalar t_cur = static_cast<Scalar>(static_cast<double>(s) * dt_d);
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
                y_pec = c.is_te
                            ? detail::step_coupled_te_thermal_fields<B>(
                                  y_pec, dt_s, stag, pml_cc, pml_fx, pml_fy, zero_rho,
                                  one_eps, zero_sig, void_kap, src, te_ids, mat,
                                  &non_pec_fx, &non_pec_fy, &non_pec_cc)
                            : detail::step_coupled_tm_thermal_fields<B>(
                                  y_pec, dt_s, stag, pml_fx, pml_fy, pml_v, zero_rho,
                                  one_eps, zero_sig, void_kap, src, tm_ids, mat,
                                  &non_pec_v, &non_pec_cc);
                y_pec.eval();
            }
            c.pec_refl_energy = std::max(1e-12, e_pec);
            c.inv_pec_energy  = static_cast<Scalar>(1.0 / c.pec_refl_energy);
        }
    }
    std::cout << "[study3] grid=" << nx << "x" << ny << " (Lx=1.00, Ly=" << std::fixed << std::setprecision(2)
              << y_max << "), tiles=" << n_tiles << " (Py=" << std::setprecision(3)
              << (static_cast<double>(ny_tile) * dy * detail::kCarrierFreq) << " lambda0), sym_y="
              << (cfg.mirror_sym_y ? 1 : 0) << ", skin=" << std::setprecision(1)
              << (cfg.flush_outer_skin ? cfg.skin_cells : 0.0) << " cells, E_pec(tm0/30/45,te0/45)="
              << std::setprecision(4) << cases[0].pec_refl_energy << "/" << cases[1].pec_refl_energy << "/"
              << cases[2].pec_refl_energy << "/" << cases[3].pec_refl_energy << "/"
              << cases[4].pec_refl_energy << "\n";

    // 2. DesignSpace: periodic unit-cell pyramid + unbiased per-layer catalog material logits
    const Scalar r_min = static_cast<Scalar>(cfg.r_min_cells * std::min(dx, dy));
    const Scalar r2    = (r_min * r_min) / Scalar(12);
    auto helm_matvec = [&](const Float &v) -> Float {
        return v - r2 * tile_grid.laplacian(v);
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
        .ny              = ny_tile,
        .num_octaves     = (ny_tile >= 20) ? size_t(5) : size_t(4),
        .fine_downsample = 1,
        .init_hurst      = 0.75,
        .periodic        = true,
        .seed            = 3037ULL,
        .init_noise_std  = 0.35,
    });

    // Zero-initialized logits -> unbiased 25% uniform mixture across all 4 materials in every layer
    std::array<Float, kNumMats> mat_logits;
    for (size_t k = 0; k < kNumMats; ++k) {
        mat_logits[k] = B::zeros(n_layers);
        dr::eval(mat_logits[k]);
    }

    ex::DesignSpace<B> ds;
    pyramid.register_params(ds, "pyr_tile", /*optimize_hurst=*/true, 1.0);
    // Slower material lr_scale (0.8 vs 2.2) prevents premature material freeze while geometry is still gray
    for (size_t k = 0; k < kNumMats; ++k)
        ds.add("layer_mat_logit_" + std::to_string(k), mat_logits[k], { n_layers }, 0.8);

    ex::AdamOptimizer<B> adam(ds, {
        .lr            = cfg.lr_study1,
        .beta1         = 0.9,
        .beta2         = 0.999,
        .eps           = 1e-8,
        .weight_decay  = 0.0,
        .max_grad_norm = 5.0,
    });

    // Staged continuation:
    //  - Geometry beta ramps 1.5 -> 20.0 over first ~60% of epochs, then holds crisp
    //  - Material tau stays warm (2.0) for first ~30% (while geometry binarizes), then cools 2.0 -> 0.12
    const size_t beta_ramp_end = std::max<size_t>(1, (cfg.epochs * 3) / 5);
    const size_t tau_hold_end  = std::max<size_t>(1, (cfg.epochs * 3) / 10);
    const size_t tau_cool_end  = std::max<size_t>(tau_hold_end + 1, (cfg.epochs * 4) / 5);
    const double beta_max_s3   = 20.0;
    const double tau_min_s3    = 0.12;
    auto beta_at_ep = [&](size_t ep) -> double {
        double f = std::min(1.0, static_cast<double>(ep) / static_cast<double>(beta_ramp_end));
        return 1.5 * std::pow(beta_max_s3 / 1.5, f);
    };
    auto tau_at_ep = [&](size_t ep) -> double {
        if (ep <= tau_hold_end)
            return 2.0;
        double f = std::min(1.0, static_cast<double>(ep - tau_hold_end) /
                                     static_cast<double>(tau_cool_end - tau_hold_end));
        return 2.0 * std::pow(tau_min_s3 / 2.0, f);
    };

    const ex::TrajectoryCheckpointConfig traj_cfg {
        .t0                      = 0.0,
        .t_end                   = t_total,
        .max_steps               = cfg.steps,
        .segment_steps           = cfg.segment_steps,
        .adaptive_stop           = false,
        .eval_each_step          = true,
        .tier                    = ex::CheckpointTier::Auto,
        .tape_multiplier         = 15.0,
        .memory                  = nullptr,
        .check_live_each_segment = true,
    };

    const Scalar t_lim     = static_cast<Scalar>(cfg.t_limit);
    const Scalar w_th_pk   = Scalar(10.0);
    const Scalar w_th_mean = Scalar(35.0);

    struct CaseEval {
        double loss        = 0.0;
        double reflectance = 0.0;
        double peak_temp   = 0.0;
        Float grad_rho_full;
        Float grad_eps_l;
        Float grad_sig_l;
        Float grad_kap_l;
        ex::SimulationState<B> y_final;
    };

    auto eval_case_and_grad = [&](const IncidentCase &c,
                                  const Float &rho_full_det,
                                  const Float &eps_l_det,
                                  const Float &sig_l_det,
                                  const Float &kap_l_det) -> CaseEval {
        Float rho_leaf = dr::detach(rho_full_det);
        Float eps_leaf = dr::detach(eps_l_det);
        Float sig_leaf = dr::detach(sig_l_det);
        Float kap_leaf = dr::detach(kap_l_det);
        dr::enable_grad(rho_leaf);
        dr::enable_grad(eps_leaf);
        dr::enable_grad(sig_leaf);
        dr::enable_grad(kap_leaf);
        std::array<Float *, 4> leaf_params { &rho_leaf, &eps_leaf, &sig_leaf, &kap_leaf };

        double refl_acc   = 0.0;
        const auto &ids_c = c.is_te ? te_ids : tm_ids;
        const auto &rx_id = c.is_te ? rx_idx_te : rx_idx_tm;
        const Scalar rx_n = c.is_te ? rx_norm_te : rx_norm_tm;

        auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
            Float eps_cc = dr::gather<Float>(eps_leaf, cell_layer_idx);
            Float sig_cc = dr::gather<Float>(sig_leaf, cell_layer_idx);
            Float kap_cc = dr::gather<Float>(kap_leaf, cell_layer_idx);
            Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt);
            return c.is_te
                       ? detail::step_coupled_te_thermal_fields<B>(
                             ys, dt, stag, pml_cc, pml_fx, pml_fy, rho_leaf,
                             eps_cc, sig_cc, kap_cc, src, te_ids, mat,
                             &non_pec_fx, &non_pec_fy, &non_pec_cc)
                       : detail::step_coupled_tm_thermal_fields<B>(
                             ys, dt, stag, pml_fx, pml_fy, pml_v, rho_leaf,
                             eps_cc, sig_cc, kap_cc, src, tm_ids, mat,
                             &non_pec_v, &non_pec_cc);
        };
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        auto running_loss_fn = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t step) -> Float {
            const Float &f0 = ys.field(ids_c.f0);
            Float scat      = dr::gather<Float>(f0, rx_id) - c.free_rx[step];
            Float r_step    = dr::sum(scat * scat) * rx_n * dt * c.inv_pec_energy;
            if (!dr::grad_enabled(f0)) {
                dr::eval(r_step);
                refl_acc += static_cast<double>(r_step[0]);
            }
            return r_step;
        };

        auto terminal_loss_fn = [&](const ex::SimulationState<B> &yf, Scalar) -> Float {
            // Coating-normalized mean exceedance + C2-smooth p=4 peak-hotspot penalty (no air/PML dilution)
            Float exc      = dr::maximum(Float(Scalar(0)), yf.field(ids_c.temp) - t_lim);
            Float e2       = exc * exc;
            Float e4_sum   = dr::sum(e2 * e2);
            constexpr Scalar eps_th = Scalar(1e-8);
            Float pk_term  = dr::sqrt(e4_sum + eps_th * eps_th) - eps_th;
            return w_th_pk * pk_term + w_th_mean * dr::sum(e2) * inv_full_coat_cells;
        };

        auto res = ex::checkpointed_trajectory_and_backward<B>(
            c.is_te ? y0_te : y0_tm, traj_cfg, step_fn, dt_fn, running_loss_fn, terminal_loss_fn, leaf_params);

        Float g_rho = dr::detach(dr::grad(rho_leaf));
        Float g_eps = dr::detach(dr::grad(eps_leaf));
        Float g_sig = dr::detach(dr::grad(sig_leaf));
        Float g_kap = dr::detach(dr::grad(kap_leaf));
        Float t_pk  = dr::max(res.y_final.field(ids_c.temp));
        dr::eval(g_rho, g_eps, g_sig, g_kap, t_pk);

        CaseEval out;
        out.loss          = static_cast<double>(res.loss);
        out.reflectance   = refl_acc;
        out.peak_temp     = static_cast<double>(t_pk[0]);
        out.grad_rho_full = std::move(g_rho);
        out.grad_eps_l    = std::move(g_eps);
        out.grad_sig_l    = std::move(g_sig);
        out.grad_kap_l    = std::move(g_kap);
        out.y_final       = std::move(res.y_final);
        return out;
    };

    std::ofstream conv_csv(study_dir / "study3_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study3_convergence.csv");
    conv_csv << "epoch,beta,tau,total_loss,phys_loss,L_eroded,L_nominal,L_dilated,"
             << "A_tm0,A_tm30,A_tm45,A_te0,A_te45,peak_temp,vol_frac,grayness,discreteness,"
             << "areal_mass,areal_cost,hurst,fractal_dim\n"
             << std::setprecision(8);

    const Scalar vol_cap_s3 = static_cast<Scalar>(cfg.flush_outer_skin
                                                      ? std::max(cfg.vol_max_window, 0.56)
                                                      : cfg.vol_max_window);
    const Scalar w_vol      = Scalar(14.0);
    const Scalar w_tv       = Scalar(0.012);
    const Scalar w_mass_lin = Scalar(0.030);
    const Scalar w_mass_cap = Scalar(1.80);  ///< Hard quadratic penalty above cfg.mass_limit
    const Scalar w_cost     = Scalar(0.025);
    const size_t max_box    = std::max<size_t>(4, std::min(nx, ny) / 8);

    std::ofstream hist_csv(study_dir / "study3_layer_history.csv", std::ios::trunc);
    EXIGENCE_CHECK(hist_csv.is_open(), "Failed to open study3_layer_history.csv");
    hist_csv << "epoch,layer,p_ptfe,p_carbon,p_sic,p_ferrite\n" << std::setprecision(6);

    Study3Summary summary;
    summary.design_dofs = ds.total_dofs();
    size_t evo_frames   = 0;

    auto apply_skin = [](const Float &rho_tile, const Float &skin_mask) -> Float {
        return dr::maximum(rho_tile, skin_mask);
    };

    for (size_t ep = 0; ep < cfg.epochs; ++ep) {
        const Scalar beta_s = static_cast<Scalar>(beta_at_ep(ep));
        const Scalar tau_s  = static_cast<Scalar>(tau_at_ep(ep));
        const Scalar eta_s  = Scalar(0.5);
        const Scalar deta_s = static_cast<Scalar>(cfg.delta_eta);
        const double b_prog = std::min(1.0, static_cast<double>(ep) / static_cast<double>(beta_ramp_end));
        const double t_prog = (ep <= tau_hold_end)
                                  ? 0.0
                                  : std::min(1.0, static_cast<double>(ep - tau_hold_end) /
                                                      static_cast<double>(tau_cool_end - tau_hold_end));
        // Delay simplex discreteness penalty until geometry is mostly formed; gently ramp binarization
        const Scalar w_bin  = static_cast<Scalar>(0.03 + 0.09 * b_prog);
        const Scalar w_disc = static_cast<Scalar>(0.18 * t_prog);

        // 1. Detached primal periodic symmetric geometry (with flush outer fairing skin) + per-layer softmax materials
        Float rho_tilde_tile_det, re_full_det, rn_full_det, rd_full_det;
        Float eps_l_det, sig_l_det, kap_l_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float raw_tile     = symmetrize_tile(ex::sigmoid_unit<B>(pyramid.synthesize()));
            rho_tilde_tile_det = ex::helmholtz_filter_2d(tile_grid, raw_tile, r_min, helm_det_cfg);
            auto tri_tile      = ex::robust_project_triplet<B>(rho_tilde_tile_det, beta_s, eta_s, deta_s);
            Float re_tile      = apply_skin(tri_tile.eroded,  skin_ero_tile);
            Float rn_tile      = apply_skin(tri_tile.nominal, skin_nom_tile);
            Float rd_tile      = apply_skin(tri_tile.dilated, skin_dil_tile);
            re_full_det = dr::gather<Float>(re_tile, tile_gather_idx) * coat_win_cc;
            rn_full_det = dr::gather<Float>(rn_tile, tile_gather_idx) * coat_win_cc;
            rd_full_det = dr::gather<Float>(rd_tile, tile_gather_idx) * coat_win_cc;

            auto w_l  = ex::softmax_material_weights<B>(std::span<const Float>(mat_logits), tau_s);
            eps_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(eps_cat));
            sig_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(sig_cat));
            kap_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(kap_cat));
            dr::eval(rho_tilde_tile_det, re_full_det, rn_full_det, rd_full_det, eps_l_det, sig_l_det, kap_l_det);

            std::array<std::vector<Scalar>, kNumMats> wh;
            for (size_t k = 0; k < kNumMats; ++k)
                wh[k] = B::to_host(w_l[k]);
            for (size_t l = 0; l < n_layers; ++l) {
                hist_csv << ep << "," << l << "," << wh[0][l] << "," << wh[1][l]
                         << "," << wh[2][l] << "," << wh[3][l] << "\n";
            }
        }

        // 2. Checkpointed physics adjoints across 8 branches:
        //    Nominal: TM 0, TM 30, TM 45, TE 0, TE 45 (dual-pol wide-angle)
        //    Fabrication tolerance: eroded TM 0, dilated TM 0, and eroded TM 45
        auto ev_tm0   = eval_case_and_grad(cases[0], rn_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_tm30  = eval_case_and_grad(cases[1], rn_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_tm45  = eval_case_and_grad(cases[2], rn_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_te0   = eval_case_and_grad(cases[3], rn_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_te45  = eval_case_and_grad(cases[4], rn_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_ero   = eval_case_and_grad(cases[0], re_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_dil   = eval_case_and_grad(cases[0], rd_full_det, eps_l_det, sig_l_det, kap_l_det);
        auto ev_ero45 = eval_case_and_grad(cases[2], re_full_det, eps_l_det, sig_l_det, kap_l_det);

        const double alpha = cfg.robust_alpha;
        const std::array<double, 5> ang_l { ev_tm0.loss, ev_tm30.loss, ev_tm45.loss, ev_te0.loss, ev_te45.loss };
        const double m_ang = std::max({ ang_l[0], ang_l[1], ang_l[2], ang_l[3], ang_l[4] });
        std::array<double, 5> w_ang {};
        double s_ang = 0.0;
        for (size_t k = 0; k < 5; ++k) {
            w_ang[k] = std::exp(alpha * (ang_l[k] - m_ang));
            s_ang += w_ang[k];
        }
        const double L_ang = m_ang + std::log(s_ang / 5.0) / alpha;

        const std::array<double, 4> rob_l { ev_ero.loss, ev_tm0.loss, ev_dil.loss, ev_ero45.loss };
        const double m_rob = std::max({ rob_l[0], rob_l[1], rob_l[2], rob_l[3] });
        std::array<double, 4> w_rob {};
        double s_rob = 0.0;
        for (size_t k = 0; k < 4; ++k) {
            w_rob[k] = std::exp(alpha * (rob_l[k] - m_rob));
            s_rob += w_rob[k];
        }
        const double L_rob = m_rob + std::log(s_rob / 4.0) / alpha;

        const double w_a_tot = 0.65;
        const double w_r_tot = 0.35;
        const double L_phys  = w_a_tot * L_ang + w_r_tot * L_rob;

        const Scalar c_tm0   = static_cast<Scalar>(w_a_tot * (w_ang[0] / s_ang) + w_r_tot * (w_rob[1] / s_rob));
        const Scalar c_tm30  = static_cast<Scalar>(w_a_tot * (w_ang[1] / s_ang));
        const Scalar c_tm45  = static_cast<Scalar>(w_a_tot * (w_ang[2] / s_ang));
        const Scalar c_te0   = static_cast<Scalar>(w_a_tot * (w_ang[3] / s_ang));
        const Scalar c_te45  = static_cast<Scalar>(w_a_tot * (w_ang[4] / s_ang));
        const Scalar c_ero   = static_cast<Scalar>(w_r_tot * (w_rob[0] / s_rob));
        const Scalar c_dil   = static_cast<Scalar>(w_r_tot * (w_rob[2] / s_rob));
        const Scalar c_ero45 = static_cast<Scalar>(w_r_tot * (w_rob[3] / s_rob));

        Float g_nom_full = c_tm0 * ev_tm0.grad_rho_full + c_tm30 * ev_tm30.grad_rho_full +
                           c_tm45 * ev_tm45.grad_rho_full + c_te0 * ev_te0.grad_rho_full +
                           c_te45 * ev_te45.grad_rho_full;
        Float g_ero_full = c_ero * ev_ero.grad_rho_full + c_ero45 * ev_ero45.grad_rho_full;
        Float g_dil_full = c_dil * ev_dil.grad_rho_full;

        Float g_eps_l = c_tm0 * ev_tm0.grad_eps_l + c_tm30 * ev_tm30.grad_eps_l +
                        c_tm45 * ev_tm45.grad_eps_l + c_te0 * ev_te0.grad_eps_l +
                        c_te45 * ev_te45.grad_eps_l + c_ero * ev_ero.grad_eps_l +
                        c_dil * ev_dil.grad_eps_l + c_ero45 * ev_ero45.grad_eps_l;
        Float g_sig_l = c_tm0 * ev_tm0.grad_sig_l + c_tm30 * ev_tm30.grad_sig_l +
                        c_tm45 * ev_tm45.grad_sig_l + c_te0 * ev_te0.grad_sig_l +
                        c_te45 * ev_te45.grad_sig_l + c_ero * ev_ero.grad_sig_l +
                        c_dil * ev_dil.grad_sig_l + c_ero45 * ev_ero45.grad_sig_l;
        Float g_kap_l = c_tm0 * ev_tm0.grad_kap_l + c_tm30 * ev_tm30.grad_kap_l +
                        c_tm45 * ev_tm45.grad_kap_l + c_te0 * ev_te0.grad_kap_l +
                        c_te45 * ev_te45.grad_kap_l + c_ero * ev_ero.grad_kap_l +
                        c_dil * ev_dil.grad_kap_l + c_ero45 * ev_ero45.grad_kap_l;
        dr::eval(g_nom_full, g_ero_full, g_dil_full, g_eps_l, g_sig_l, g_kap_l);

        // 3. Joint geometry-projection + flush skin + material-simplex + hard mass cap backward
        ds.enable_grad();
        Float rt_leaf = dr::detach(rho_tilde_tile_det);
        dr::enable_grad(rt_leaf);

        auto tri_att      = ex::robust_project_triplet<B>(rt_leaf, beta_s, eta_s, deta_s);
        Float re_tile_att = apply_skin(tri_att.eroded,  skin_ero_tile);
        Float rn_tile_att = apply_skin(tri_att.nominal, skin_nom_tile);
        Float rd_tile_att = apply_skin(tri_att.dilated, skin_dil_tile);
        Float rn_tile_w   = rn_tile_att * coat_win_tile;
        Float re_full_att = dr::gather<Float>(re_tile_att, tile_gather_idx) * coat_win_cc;
        Float rn_full_att = dr::gather<Float>(rn_tile_att, tile_gather_idx) * coat_win_cc;
        Float rd_full_att = dr::gather<Float>(rd_tile_att, tile_gather_idx) * coat_win_cc;

        auto w_l_att    = ex::softmax_material_weights<B>(std::span<const Float>(mat_logits), tau_s);
        Float eps_l_att = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(eps_cat));
        Float sig_l_att = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(sig_cat));
        Float kap_l_att = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(kap_cat));
        Float mass_l    = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(mass_cat));
        Float cost_l    = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(cost_cat));

        Float mass_tile  = dr::gather<Float>(mass_l, tile_layer_idx);
        Float cost_tile  = dr::gather<Float>(cost_l, tile_layer_idx);
        Float areal_mass = dr::sum(rn_tile_w * mass_tile) * inv_tile_coat_cells;
        Float areal_cost = dr::sum(rn_tile_w * cost_tile) * inv_tile_coat_cells;
        Float mass_exc   = dr::maximum(Float(Scalar(0)), areal_mass - static_cast<Scalar>(cfg.mass_limit));

        Float vol_win_f  = dr::sum(rn_tile_w) * inv_tile_coat_cells;
        Float vol_exc    = dr::maximum(Float(Scalar(0)), vol_win_f - vol_cap_s3);
        Float gray_win_f = dr::sum(coat_win_tile * Scalar(4) * rn_tile_att * (Scalar(1) - rn_tile_att)) *
                           inv_tile_coat_cells;
        Float disc_pen   = ex::simplex_discreteness_penalty<B>(std::span<const Float>(w_l_att));
        Float tv_pen     = ex::total_variation_2d(tile_grid, rn_tile_w);

        Float reg_l = w_bin * gray_win_f + w_vol * (vol_exc * vol_exc) + w_tv * tv_pen +
                      w_disc * disc_pen + w_mass_lin * areal_mass + w_mass_cap * (mass_exc * mass_exc) +
                      w_cost * areal_cost;

        Float surr_joint = reg_l +
                           dr::sum(re_full_att * g_ero_full) +
                           dr::sum(rn_full_att * g_nom_full) +
                           dr::sum(rd_full_att * g_dil_full) +
                           dr::sum(eps_l_att * g_eps_l) +
                           dr::sum(sig_l_att * g_sig_l) +
                           dr::sum(kap_l_att * g_kap_l);
        dr::eval(reg_l, vol_win_f, gray_win_f, disc_pen, areal_mass, areal_cost);
        dr::backward(surr_joint);

        // 4. O(1)-tape periodic Helmholtz IFT backward into MultiScalePyramid2D octaves + Hurst H
        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        dr::eval(dL_drt);
        Float lambda = ex::solve_linear_adjoint<B>(helm_matvec, dL_drt, true, helm_det_cfg).solution;
        dr::eval(lambda);

        Float raw_tile_att = symmetrize_tile(ex::sigmoid_unit<B>(pyramid.synthesize()));
        Float surr_geom    = dr::sum(raw_tile_att * lambda);
        dr::backward(surr_geom);

        Float b_ind = ex::soft_boundary_indicator_2d(grid2d, rn_full_det);
        Float d_box = ex::soft_box_dimension_2d<B>(b_ind, nx, ny, 1, max_box);
        dr::eval(d_box);

        const double total_l = L_phys + static_cast<double>(reg_l[0]);
        const double vol_v   = static_cast<double>(vol_win_f[0]);
        const double gray_v  = static_cast<double>(gray_win_f[0]);
        const double disc_v  = static_cast<double>(disc_pen[0]);
        const double mass_v  = static_cast<double>(areal_mass[0]);
        const double cost_v  = static_cast<double>(areal_cost[0]);
        const double hurst_v = static_cast<double>(pyramid.hurst()[0]);
        const double dbox_v  = static_cast<double>(d_box[0]);
        const double pk_t    = std::max({ ev_tm0.peak_temp, ev_tm30.peak_temp, ev_tm45.peak_temp,
                                          ev_te0.peak_temp, ev_te45.peak_temp });

        const double a_tm0  = std::clamp(1.0 - ev_tm0.reflectance,  -1.0, 1.0);
        const double a_tm30 = std::clamp(1.0 - ev_tm30.reflectance, -1.0, 1.0);
        const double a_tm45 = std::clamp(1.0 - ev_tm45.reflectance, -1.0, 1.0);
        const double a_te0  = std::clamp(1.0 - ev_te0.reflectance,  -1.0, 1.0);
        const double a_te45 = std::clamp(1.0 - ev_te45.reflectance, -1.0, 1.0);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << static_cast<double>(tau_s)
                 << "," << total_l << "," << L_phys
                 << "," << ev_ero.loss << "," << ev_tm0.loss << "," << ev_dil.loss
                 << "," << a_tm0 << "," << a_tm30 << "," << a_tm45 << "," << a_te0 << "," << a_te45
                 << "," << pk_t << "," << vol_v << "," << gray_v << "," << disc_v
                 << "," << mass_v << "," << cost_v << "," << hurst_v << "," << dbox_v << "\n";

        if (ep == 0)
            summary.init_loss = total_l;
        if (ep + 1 == cfg.epochs) {
            summary.final_loss         = total_l;
            summary.abs_tm0            = a_tm0;
            summary.abs_tm30           = a_tm30;
            summary.abs_tm45           = a_tm45;
            summary.abs_te0            = a_te0;
            summary.abs_te45           = a_te45;
            summary.final_vol_frac     = vol_v;
            summary.final_grayness     = gray_v;
            summary.final_discreteness = disc_v;
            summary.final_areal_mass   = mass_v;
            summary.final_areal_cost   = cost_v;
            summary.final_peak_temp    = pk_t;
            summary.final_fractal_dim  = dbox_v;
        }

        if (cfg.evo_export_every > 0 && (ep % cfg.evo_export_every == 0 || ep + 1 == cfg.epochs)) {
            std::vector<ex::NamedFieldRef<B>> ef {
                { "temperature", &ev_tm0.y_final.field(tm_ids.temp) },
                { "density",     &rn_full_det },
            };
            auto m = ex::extract_extruded_plate_2d<B>(
                grid2d, rn_full_det, 0.5, 0.0, 0.06, ef, "layered_coating");
            if (!m.empty()) {
                m.colorize_from_attribute("temperature");
                std::ostringstream fn;
                fn << "geom_" << std::setw(6) << std::setfill('0') << evo_frames << ".ply";
                (void) ex::write_ply_binary(m, evo_dir / fn.str());
                ++evo_frames;
            }
        }

        if (ep % 10 == 0 || ep + 1 == cfg.epochs) {
            std::cout << "[study3] ep=" << std::setw(3) << ep
                      << " loss=" << std::fixed << std::setprecision(4) << total_l
                      << " A(TM0/30/45,TE0/45)=" << a_tm0 << "/" << a_tm30 << "/" << a_tm45
                      << "/" << a_te0 << "/" << a_te45
                      << " vol=" << vol_v << " gray=" << gray_v << " disc=" << disc_v
                      << " mass=" << mass_v << " Tpk=" << pk_t << "\n";
        }

        if (ep + 1 < cfg.epochs) {
            const double lr_prog = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, cfg.epochs));
            const double lr_ep   = cfg.lr_study1 * (0.2 + 0.8 * 0.5 * (1.0 + std::cos(std::numbers::pi * lr_prog)));
            adam.set_lr(lr_ep);
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();
    hist_csv.close();

    // 5. Snap every layer strictly to its argmax single catalog material (exact manufacturable stack!)
    Float re_f, rn_f, rd_f;
    std::vector<size_t> layer_winner(n_layers, 0);
    std::vector<std::array<double, kNumMats>> layer_probs(n_layers);
    std::vector<Scalar> snap_eps(n_layers), snap_sig(n_layers), snap_kap(n_layers);
    {
        dr::suspend_grad<Float> no_grad;
        Float raw_f = symmetrize_tile(ex::sigmoid_unit<B>(pyramid.synthesize()));
        Float rt_f  = ex::helmholtz_filter_2d(tile_grid, raw_f, r_min, helm_det_cfg);
        auto tri_f  = ex::robust_project_triplet<B>(
            rt_f, static_cast<Scalar>(beta_max_s3), Scalar(0.5), static_cast<Scalar>(cfg.delta_eta));
        re_f = dr::gather<Float>(apply_skin(tri_f.eroded,  skin_ero_tile), tile_gather_idx) * coat_win_cc;
        rn_f = dr::gather<Float>(apply_skin(tri_f.nominal, skin_nom_tile), tile_gather_idx) * coat_win_cc;
        rd_f = dr::gather<Float>(apply_skin(tri_f.dilated, skin_dil_tile), tile_gather_idx) * coat_win_cc;
        dr::eval(re_f, rn_f, rd_f);

        auto w_final = ex::softmax_material_weights<B>(
            std::span<const Float>(mat_logits), static_cast<Scalar>(tau_min_s3));
        std::array<std::vector<Scalar>, kNumMats> wh;
        for (size_t k = 0; k < kNumMats; ++k)
            wh[k] = B::to_host(w_final[k]);

        for (size_t l = 0; l < n_layers; ++l) {
            size_t best_k = 0;
            double best_p = -1.0;
            for (size_t k = 0; k < kNumMats; ++k) {
                double p          = static_cast<double>(wh[k][l]);
                layer_probs[l][k] = p;
                if (p > best_p) {
                    best_p = p;
                    best_k = k;
                }
            }
            layer_winner[l] = best_k;
            snap_eps[l]     = eps_cat[best_k];
            snap_sig[l]     = sig_cat[best_k];
            snap_kap[l]     = kap_cat[best_k];
            summary.selected_layers.push_back(catalog[best_k].name);
        }
    }

    // Export layer assignment table (`study3_layers.csv`)
    {
        auto rn_h    = B::to_host(rn_f);
        auto cx_h    = B::to_host(stag.cc_x());
        auto lid_h   = B::to_host(Float(cell_layer_idx));
        std::vector<double> layer_fill_sum(n_layers, 0.0);
        std::vector<size_t> layer_cnt(n_layers, 0);
        for (size_t i = 0; i < n_cells; ++i) {
            double xv = static_cast<double>(cx_h[i]);
            if (xv >= detail::kCoatMinX && xv < detail::kCoatMaxX) {
                size_t l = static_cast<size_t>(std::llround(static_cast<double>(lid_h[i])));
                if (l < n_layers) {
                    layer_fill_sum[l] += static_cast<double>(rn_h[i]);
                    layer_cnt[l] += 1;
                }
            }
        }

        std::ofstream lcsv(study_dir / "study3_layers.csv", std::ios::trunc);
        EXIGENCE_CHECK(lcsv.is_open(), "Failed to open study3_layers.csv");
        lcsv << "layer,x_min,x_max,material,eps_r,sigma,kappa,mass_index,cost_index,"
             << "fill_frac,p_ptfe,p_carbon,p_sic,p_ferrite\n" << std::setprecision(8);
        for (size_t l = 0; l < n_layers; ++l) {
            const auto &m = catalog[layer_winner[l]];
            double ffrac  = (layer_cnt[l] > 0) ? (layer_fill_sum[l] / static_cast<double>(layer_cnt[l])) : 0.0;
            lcsv << l << "," << (detail::kCoatMinX + static_cast<double>(l) * layer_thick)
                 << "," << (detail::kCoatMinX + static_cast<double>(l + 1) * layer_thick)
                 << "," << m.name << "," << m.eps_r << "," << m.sigma << "," << m.kappa
                 << "," << m.mass_index << "," << m.cost_index << "," << ffrac
                 << "," << layer_probs[l][0] << "," << layer_probs[l][1]
                 << "," << layer_probs[l][2] << "," << layer_probs[l][3] << "\n";
        }
    }

    // 6. Snapped discrete-material evaluation: VTK trajectory + S11 probes + manufacturing tolerance audit
    Float eps_snap_cc = dr::gather<Float>(B::from_host(snap_eps), cell_layer_idx);
    Float sig_snap_cc = dr::gather<Float>(B::from_host(snap_sig), cell_layer_idx);
    Float kap_snap_cc = dr::gather<Float>(B::from_host(snap_kap), cell_layer_idx);
    dr::eval(eps_snap_cc, sig_snap_cc, kap_snap_cc);

    auto run_eval_detached = [&](const IncidentCase &c,
                                 const Float &rho_eval,
                                 const Float &eps_eval,
                                 const Float &sig_eval,
                                 const Float &kap_eval,
                                 ex::TrajectoryRecorder<B> *rec_ptr,
                                 std::ofstream *s11_os,
                                 ex::SimulationState<B> *out_final,
                                 Float *out_rms) -> std::pair<double, double> {
        dr::suspend_grad<Float> no_grad;
        const auto &ids_c = c.is_te ? te_ids : tm_ids;
        const auto &rx_id = c.is_te ? rx_idx_te : rx_idx_tm;
        const Scalar rx_n = c.is_te ? rx_norm_te : rx_norm_tm;
        ex::SimulationState<B> y = c.is_te ? y0_te.detach() : y0_tm.detach();
        Float sq_acc             = B::zeros(n_cells);
        double refl_acc          = 0.0;

        if (rec_ptr != nullptr)
            rec_ptr->record_step(0, 0.0, y);

        for (size_t s = 0; s < cfg.steps; ++s) {
            const double t_now = static_cast<double>(s) * dt_d;
            const Float &f0    = y.field(ids_c.f0);
            Float scat         = dr::gather<Float>(f0, rx_id) - c.free_rx[s];
            Float r_step       = dr::sum(scat * scat) * rx_n * dt_s * c.inv_pec_energy;
            dr::eval(r_step);
            refl_acc += static_cast<double>(r_step[0]);

            if (s11_os != nullptr) {
                Float pr_val = dr::gather<Float>(f0, probe_idx);
                dr::eval(pr_val);
                auto pr_h = B::to_host(pr_val);
                (*s11_os) << c.name << "," << s << "," << t_now;
                for (size_t p = 0; p < kNumProbes; ++p)
                    (*s11_os) << "," << (static_cast<double>(pr_h[p]) - c.free_probes[s][p]);
                for (size_t p = 0; p < kNumProbes; ++p)
                    (*s11_os) << "," << c.pec_scat_probes[s][p];
                (*s11_os) << "\n";
            }

            Scalar t_cur = static_cast<Scalar>(t_now);
            Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s);
            y = c.is_te
                    ? detail::step_coupled_te_thermal_fields<B>(
                          y, dt_s, stag, pml_cc, pml_fx, pml_fy, rho_eval,
                          eps_eval, sig_eval, kap_eval, src, te_ids, mat,
                          &non_pec_fx, &non_pec_fy, &non_pec_cc)
                    : detail::step_coupled_tm_thermal_fields<B>(
                          y, dt_s, stag, pml_fx, pml_fy, pml_v, rho_eval,
                          eps_eval, sig_eval, kap_eval, src, tm_ids, mat,
                          &non_pec_v, &non_pec_cc);
            y.eval();
            if (out_rms != nullptr) {
                sq_acc = sq_acc + y.field(ids_c.f0) * y.field(ids_c.f0);
                dr::eval(sq_acc);
            }
            if (rec_ptr != nullptr)
                rec_ptr->record_step(s + 1, static_cast<double>(s + 1) * dt_d, y);
        }

        Float t_pk = dr::max(y.field(ids_c.temp));
        dr::eval(t_pk);
        if (out_rms != nullptr) {
            *out_rms = dr::sqrt(sq_acc * (Scalar(1) / static_cast<Scalar>(std::max<size_t>(1, cfg.steps))));
            dr::eval(*out_rms);
        }
        if (out_final != nullptr)
            *out_final = std::move(y);
        return { std::clamp(1.0 - refl_acc, -1.0, 1.0), static_cast<double>(t_pk[0]) };
    };

    const size_t expected_frames = (cfg.steps / std::max<size_t>(1, cfg.record_stride)) + 2;
    std::ostringstream setup_js;
    setup_js << "{\"study\":\"study3_layered_multimaterial\",\"nx\":" << nx << ",\"ny\":" << ny
             << ",\"tile_repeats\":" << n_tiles << ",\"layers\":" << n_layers
             << ",\"steps\":" << cfg.steps << ",\"dt\":" << std::setprecision(12) << dt_d << "}";

    ex::TrajectoryRecorder<B> recorder(
        tm_schema,
        ex::GridExportSpec::from_grid(stag),
        {
            .output_dir                 = vtk_dir,
            .prefix                     = "study3",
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

    std::ofstream s11_csv(study_dir / "study3_s11_probes.csv", std::ios::trunc);
    EXIGENCE_CHECK(s11_csv.is_open(), "Failed to open study3_s11_probes.csv");
    s11_csv << "case,step,t";
    for (size_t p = 0; p < kNumProbes; ++p) s11_csv << ",scat_" << p;
    for (size_t p = 0; p < kNumProbes; ++p) s11_csv << ",pec_" << p;
    s11_csv << "\n" << std::setprecision(8);

    ex::SimulationState<B> y_final_tm0 = y0_tm.detach();
    Float ez_rms_tm0 = B::zeros(n_cells);
    Float ez_rms_tm45 = B::zeros(n_cells);

    std::array<double, 5> snap_abs_nom {}, snap_tpk_nom {};
    for (size_t ci = 0; ci < cases.size(); ++ci) {
        auto [ab, tp] = run_eval_detached(
            cases[ci], rn_f, eps_snap_cc, sig_snap_cc, kap_snap_cc,
            (ci == 0) ? &recorder : nullptr,
            &s11_csv,
            (ci == 0) ? &y_final_tm0 : nullptr,
            (ci == 0) ? &ez_rms_tm0 : ((ci == 2) ? &ez_rms_tm45 : nullptr));
        snap_abs_nom[ci] = ab;
        snap_tpk_nom[ci] = tp;
    }
    s11_csv.close();
    (void) recorder.finish();

    // Tolerance audit on strictly-snapped discrete stack: eroded, dilated, and +/-10% material batch drift
    Float eps_lo = Scalar(1) + Scalar(0.90) * (eps_snap_cc - Scalar(1));
    Float eps_hi = Scalar(1) + Scalar(1.10) * (eps_snap_cc - Scalar(1));
    Float sig_lo = Scalar(0.90) * sig_snap_cc;
    Float sig_hi = Scalar(1.10) * sig_snap_cc;
    dr::eval(eps_lo, eps_hi, sig_lo, sig_hi);

    std::ofstream tol_csv(study_dir / "study3_tolerance_audit.csv", std::ios::trunc);
    EXIGENCE_CHECK(tol_csv.is_open(), "Failed to open study3_tolerance_audit.csv");
    tol_csv << "variant,case,absorption,peak_temp\n" << std::setprecision(8);

    for (size_t ci = 0; ci < cases.size(); ++ci)
        tol_csv << "nominal," << cases[ci].name << "," << snap_abs_nom[ci] << "," << snap_tpk_nom[ci] << "\n";

    auto audit_variant = [&](const std::string &vname, const Float &r_eval,
                             const Float &e_eval, const Float &s_eval) -> double {
        double tm0_abs = 0.0;
        for (size_t ci = 0; ci < cases.size(); ++ci) {
            auto [ab, tp] = run_eval_detached(
                cases[ci], r_eval, e_eval, s_eval, kap_snap_cc, nullptr, nullptr, nullptr, nullptr);
            tol_csv << vname << "," << cases[ci].name << "," << ab << "," << tp << "\n";
            if (ci == 0)
                tm0_abs = ab;
        }
        return tm0_abs;
    };

    summary.snapped_abs_tm0     = snap_abs_nom[0];
    summary.snapped_abs_eroded  = audit_variant("eroded",   re_f, eps_snap_cc, sig_snap_cc);
    summary.snapped_abs_dilated = audit_variant("dilated",  rd_f, eps_snap_cc, sig_snap_cc);
    summary.snapped_abs_mat_lo  = audit_variant("mat_-10%", rn_f, eps_lo,      sig_lo);
    summary.snapped_abs_mat_hi  = audit_variant("mat_+10%", rn_f, eps_hi,      sig_hi);
    tol_csv.close();

    (void) ex::write_snapshot<B>(
        study_dir / "final_state.exg",
        y_final_tm0,
        ex::SnapshotMeta { .time = t_total, .step = cfg.steps, .setup_json = setup_js.str() },
        &ds);

    // Per-cell discrete material ID field (-1 = air, 0..3 = catalog material, 4 = PEC metal)
    std::vector<double> mat_id_h(n_cells, -1.0);
    {
        auto rn_h  = B::to_host(rn_f);
        auto cx_h  = B::to_host(stag.cc_x());
        auto lid_h = B::to_host(Float(cell_layer_idx));
        for (size_t i = 0; i < n_cells; ++i) {
            double xv = static_cast<double>(cx_h[i]);
            if (xv >= detail::kCoatMaxX) {
                mat_id_h[i] = 4.0;
            } else if (xv >= detail::kCoatMinX && static_cast<double>(rn_h[i]) >= 0.5) {
                size_t l    = static_cast<size_t>(std::llround(static_cast<double>(lid_h[i])));
                mat_id_h[i] = static_cast<double>(layer_winner[std::min(l, n_layers - 1)]);
            }
        }
    }

    detail::write_fields_csv(
        study_dir / "study3_fields.csv",
        { "x", "y", "rho_eroded", "rho_nominal", "rho_dilated", "mat_id", "ez_rms_tm0", "ez_rms_tm45", "temperature" },
        {
            detail::to_host_double<B>(grid2d.coords_x()),
            detail::to_host_double<B>(grid2d.coords_y()),
            detail::to_host_double<B>(re_f),
            detail::to_host_double<B>(rn_f),
            detail::to_host_double<B>(rd_f),
            mat_id_h,
            detail::to_host_double<B>(ez_rms_tm0),
            detail::to_host_double<B>(ez_rms_tm45),
            detail::to_host_double<B>(y_final_tm0.field(tm_ids.temp)),
        });

    // Slice 12 multi-material PBR 3D mesh (one named group per used material + metal_backplate)
    ex::TriangleMesh multi_mesh;
    size_t total_open = 0;
    std::vector<ex::NamedFieldRef<B>> plate_fields {
        { "temperature", &y_final_tm0.field(tm_ids.temp) },
        { "ez_rms",      &ez_rms_tm0 },
    };

    auto lid_h_vec = B::to_host(Float(cell_layer_idx));
    for (size_t k = 0; k < kNumMats; ++k) {
        std::vector<Scalar> mask_k_h(n_cells, Scalar(0));
        bool used_k = false;
        for (size_t i = 0; i < n_cells; ++i) {
            size_t l = static_cast<size_t>(std::llround(static_cast<double>(lid_h_vec[i])));
            if (l < n_layers && layer_winner[l] == k) {
                mask_k_h[i] = Scalar(1);
                used_k      = true;
            }
        }
        if (!used_k)
            continue;
        Float rho_k = rn_f * B::from_host(mask_k_h);
        dr::eval(rho_k);
        auto mk = ex::extract_extruded_plate_2d<B>(
            grid2d, rho_k, 0.5, 0.0, 0.06, plate_fields,
            std::string("mat_") + catalog[k].name, catalog[k].rgb);
        if (!mk.empty()) {
            total_open += mk.count_open_edges();
            multi_mesh.append(mk);
        }
    }
    auto backplate = ex::extract_extruded_plate_2d<B>(
        grid2d, pec_visual_cc, 0.5, 0.0, 0.06, {}, "metal_backplate", { 0.65f, 0.70f, 0.76f });
    if (!backplate.empty()) {
        backplate.groups[0].metallic  = 0.85f;
        backplate.groups[0].roughness = 0.25f;
        multi_mesh.append(backplate);
    }

    summary.open_mesh_edges = total_open;
    if (!multi_mesh.empty()) {
        (void) ex::write_ply_binary(multi_mesh, study_dir / "multimaterial_coating.ply");
        (void) ex::write_obj(multi_mesh,        study_dir / "multimaterial_coating.obj");
        (void) ex::write_stl_binary(multi_mesh, study_dir / "multimaterial_coating.stl");
        (void) ex::write_glb(multi_mesh,        study_dir / "multimaterial_coating.glb");
    }

    auto c_nom = ex::extract_contours_2d<B>(grid2d, rn_f, 0.5, true);
    (void) ex::write_svg(c_nom, study_dir / "contour_nominal.svg");
    (void) ex::write_dxf(c_nom, study_dir / "contour_nominal.dxf", "MULTIMATERIAL_NOMINAL");

    if (evo_frames > 0) {
        (void) ex::write_blender_sequence_loader(
            evo_dir / "load_in_blender.py", "geom", evo_frames, "temperature");
    }

    return summary;
}

} // namespace metasurface
