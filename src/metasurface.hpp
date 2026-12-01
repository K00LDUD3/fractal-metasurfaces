#pragma once

#include "profiles.hpp"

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
    double mass_limit       = 1.55;  ///< Study 3: hard areal-mass ceiling (includes solid core matrix)
    double t_rec_hot        = 310.0; ///< Study 3: hot high-speed aero recovery temperature (deg C)
    double t_back_hot       = 160.0; ///< Study 3: hot soaked metal PEC backplate temperature (deg C)
    double h_aero_conv      = 0.025; ///< Study 3: dimensionless front convective heat-transfer coeff
    double coat_min_x       = 0.36;  ///< Study 3: coating front face x/L (default 0.36; 0.34 for 5-ply broadband)
    double coat_max_x       = 0.60;  ///< Study 3: PEC backplate x/L (default 0.60; 0.64 for 5-ply broadband)
    bool broadband_pulse    = false; ///< Study 3: dual-carrier multi-octave pulse (0.50-1.55 f0 flat spectrum)
    bool weather_ablation   = false; ///< Study 3: train against front-face ablation + rainwater surface film
    bool plasma_robust      = false; ///< Study 3: train against high-altitude stratospheric plasma boundary layer
    double target_pec_cte   = 8.6;   ///< Study 3: target metal PEC backplate CTE in ppm/K (8.6 = Ti-6Al-4V)
    double cte_weight       = 0.0;   ///< Study 3: inter-ply & PEC-bondline CTE compatibility weight (0 disables)
    double cost_weight      = 0.025; ///< Study 3: relative cost-complexity tie-breaker (0 to ignore cost)
    std::string profile_id  = "general";        ///< Study 3: named flight-regime preset (subsonic/transonic/supersonic/hypersonic)
    std::string version_tag = "";               ///< Study 3: optional version tag recorded in metadata/benchmark CSVs
    std::string substrate   = "Ti_6Al_4V";      ///< Study 3: target backing substrate name
    std::string adhesive    = "active_ti_braze";///< Study 3: active adhesive / joining interlayer id
    bool use_polymer_cat    = false;            ///< Study 3: select polymer+magnetic catalog vs high-temp ceramic catalog
    CoreMatrixSpec core     = porous_sio2_core(); ///< Study 3: void-free structural core filler matrix
    double carrier_f0       = 6.5;              ///< Study 3: dimensionless carrier frequency f0 * L / c
    double rad_emissivity   = 0.0;              ///< Study 3: surface radiative cooling emissivity (>0 for high-Mach)
    bool run_benchmarks     = true;             ///< Study 3/4: run in-solver baseline & Rozanov benchmark suite
    bool dielectric_front_skin = false;         ///< Study 4: restrict front skin layer (Layer 0) to low-index dielectric fairings
    double ref_freq_ghz     = 10.0;             ///< Study 3/4: reference center frequency (GHz) for physical mm & kg/m^2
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

struct Study3Summary {
    double init_loss          = 0.0;
    double final_loss         = 0.0;
    double abs_tm0            = 0.0;
    double abs_tm30           = 0.0;
    double abs_tm45           = 0.0;
    double abs_te0            = 0.0;
    double abs_te45           = 0.0;
    double abs_tm0_cool       = 0.0;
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
    double final_peak_temp    = 0.0; ///< Peak physical temperature T_aero + dT_EM (deg C)
    double final_thermal_viol = 0.0; ///< Max positive exceedance above layer T_max (deg C)
    double final_fractal_dim  = 0.0;
    double d_lam0             = 0.0; ///< Coating electrical thickness d / lambda_0
    double d_mm_ref           = 0.0; ///< Physical thickness (mm) at ref_freq_ghz
    double areal_mass_kgm2    = 0.0; ///< Physical areal mass (kg/m^2) at ref_freq_ghz
    double rozanov_eff_pct    = 0.0; ///< Rozanov thickness-bandwidth causality efficiency (%)
    double fbw_10db_pct       = 0.0; ///< Percent of 0.5-1.5 f0 band with S11 <= -10 dB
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
    ex::FieldId jp0       = {};    ///< Optional Drude ADE plasma current: Jpz (TM, V) or Jpx (TE, FY)
    ex::FieldId jp1       = {};    ///< Optional Drude ADE plasma current: Jpy (TE, FX)
    bool has_plasma       = false; ///< Whether schema includes auxiliary Drude plasma current fields
};

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_tm_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0         = sc->add_field("Ez", dof_count, 1),
        .f1         = sc->add_field("Hx", dof_count, 1),
        .f2         = sc->add_field("Hy", dof_count, 1),
        .temp       = sc->add_field("T",  dof_count, 1),
        .has_plasma = false,
    };
    return { std::move(sc), ids };
}

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_te_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0         = sc->add_field("Hz", dof_count, 1),
        .f1         = sc->add_field("Ex", dof_count, 1),
        .f2         = sc->add_field("Ey", dof_count, 1),
        .temp       = sc->add_field("T",  dof_count, 1),
        .has_plasma = false,
    };
    return { std::move(sc), ids };
}

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_tm_plasma_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0         = sc->add_field("Ez",  dof_count, 1),
        .f1         = sc->add_field("Hx",  dof_count, 1),
        .f2         = sc->add_field("Hy",  dof_count, 1),
        .temp       = sc->add_field("T",   dof_count, 1),
        .jp0        = sc->add_field("Jpz", dof_count, 1),
        .has_plasma = true,
    };
    return { std::move(sc), ids };
}

inline std::pair<std::shared_ptr<ex::StateSchema>, CoupledFieldIds>
make_te_plasma_schema(size_t dof_count) {
    auto sc = ex::StateSchema::create();
    CoupledFieldIds ids {
        .f0         = sc->add_field("Hz",  dof_count, 1),
        .f1         = sc->add_field("Ex",  dof_count, 1),
        .f2         = sc->add_field("Ey",  dof_count, 1),
        .temp       = sc->add_field("T",   dof_count, 1),
        .jp0        = sc->add_field("Jpx", dof_count, 1),
        .jp1        = sc->add_field("Jpy", dof_count, 1),
        .has_plasma = true,
    };
    return { std::move(sc), ids };
}

/// US Standard Atmosphere 1976 exact layer model (0-47 km: Troposphere -> Stratopause).
struct IsaAtmosphere {
    double alt_km  = 0.0;
    double t_atm_c = 15.0;    ///< Ambient static air temperature (deg C)
    double p_kpa   = 101.325; ///< Ambient static air pressure (kPa)
    double rho_rel = 1.0;     ///< Air density ratio rho(h) / rho_sea_level
};

inline IsaAtmosphere isa_standard_atmosphere(double alt_km) {
    const double h = std::clamp(alt_km, 0.0, 47.0);
    double t_k     = 288.15;
    double p_kpa   = 101.325;
    if (h <= 11.0) {
        t_k   = 288.15 - 6.5 * h;
        p_kpa = 101.325 * std::pow(t_k / 288.15, 5.255876);
    } else if (h <= 20.0) {
        t_k   = 216.65;
        p_kpa = 22.63206 * std::exp(-0.1576885 * (h - 11.0));
    } else if (h <= 32.0) {
        t_k   = 216.65 + 1.0 * (h - 20.0);
        p_kpa = 5.474889 * std::pow(t_k / 216.65, -34.16319);
    } else {
        t_k   = 228.65 + 2.8 * (h - 32.0);
        p_kpa = 0.8680187 * std::pow(t_k / 228.65, -12.20114);
    }
    const double rho_rel = (p_kpa / 101.325) * (288.15 / t_k);
    return { h, t_k - 273.15, p_kpa, rho_rel };
}

/// Turbulent aerodynamic recovery temperature (gamma = 1.4, Pr^(1/3) recovery factor r = 0.89).
inline double aero_recovery_temp_c(double t_atm_c, double mach) {
    const double t_k = t_atm_c + 273.15;
    return t_k * (1.0 + 0.89 * 0.2 * mach * mach) - 273.15;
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
                                               double y_max = 1.0,
                                               double coat_min_x = kCoatMinX,
                                               double coat_max_x = kCoatMaxX) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const double rad    = angle_deg * (std::numbers::pi / 180.0);
    const double sin_t  = std::sin(rad);
    const double tan_t  = std::tan(rad);
    const double y_mid  = 0.5 * y_max;
    const double rx_mid = 0.5 * (kRxMinX + kRxMaxX);
    // Center the full incident -> back-PEC-reflected lateral span [y_src, y_pec_rx] around y_mid
    // so both front-face and bare-PEC reference reflections land inside rx_monitor without PML walk-off.
    const double walk   = ((coat_max_x - kSourceX) + (coat_max_x - rx_mid)) * tan_t;
    const double y_src  = (y_max > 1.25)
                              ? (y_mid - 0.5 * walk)
                              : (0.50 - (coat_min_x - kSourceX) * tan_t);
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
                                                    typename B::Scalar t_mid,
                                                    bool broadband = false,
                                                    double amp_scale = 1.0,
                                                    double carrier_f0 = kCarrierFreq) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const double f_scale = kCarrierFreq / std::max(0.5, carrier_f0);
    const double t0_eff  = (carrier_f0 < 5.5) ? 0.26 : kPulseT0;
    Float t_loc          = B::opaque_scalar(t_mid) - beam.delay;
    Float dt0            = t_loc - static_cast<Scalar>(t0_eff);
    const Scalar amp     = static_cast<Scalar>(kPulseAmp * amp_scale);
    if (!broadband) {
        Float tau          = dt0 / static_cast<Scalar>(kPulseWidth * f_scale);
        const Scalar omega = static_cast<Scalar>(2.0 * std::numbers::pi * carrier_f0);
        return amp * dr::exp(Scalar(-0.5) * tau * tau) * dr::sin(omega * dt0) * beam.profile;
    }
    // Dual-carrier broadband waveform spanning ~0.48 f0 -> 1.55 f0 (>3:1 octave ratio)
    Float tau_lo      = dt0 / static_cast<Scalar>(0.052 * f_scale);
    Float tau_hi      = dt0 / static_cast<Scalar>(0.036 * f_scale);
    const Scalar w_lo = static_cast<Scalar>(2.0 * std::numbers::pi * (0.70 * carrier_f0));
    const Scalar w_hi = static_cast<Scalar>(2.0 * std::numbers::pi * (1.30 * carrier_f0));
    Float env         = Scalar(0.68) * dr::exp(Scalar(-0.5) * tau_lo * tau_lo) * dr::sin(w_lo * dt0) +
                        Scalar(0.68) * dr::exp(Scalar(-0.5) * tau_hi * tau_hi) * dr::sin(w_hi * dt0);
    return amp * env * beam.profile;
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

/// Void-free structural ceramic core properties (Porous_SiO2_Core: replaces trapped air pockets inside coating).
constexpr double kCoreEpsR        = 1.45;
constexpr double kCoreKappa       = 6.0e-4;
constexpr double kCoreMass        = 0.45;
constexpr double kCoreCost        = 0.70;
constexpr double kCoreTMaxC       = 950.0;
constexpr double kCurieTempC      = 200.0; ///< NiZn ferrite magnetic Curie point (deg C)
constexpr double kCurieIronC      = 770.0; ///< Carbonyl iron (Fe) magnetic Curie point (deg C)
constexpr double kCurieWidthC     = 18.0;  ///< Smooth ferromagnetic transition half-width (deg C)
constexpr double kJouleGainDegC   = 150.0; ///< High-power RF transient heating scale (deg C)

/// Optional regime core matrix, finite-thickness adhesive interlayer, and dual-Curie weighting.
template <ex::FieldBackend B>
struct CoreBondParams {
    double core_eps_r                      = kCoreEpsR;
    double core_kappa                      = kCoreKappa;
    const typename B::Float *bond_em_frac  = nullptr; ///< Sub-cell dielectric adhesive volume fraction at PEC boundary
    const typename B::Float *bond_th_frac  = nullptr; ///< Sub-cell thermal bondline fraction at PEC boundary
    double bond_eps_r                      = 1.0;
    double bond_sigma                      = 0.0;
    double bond_kappa                      = 5.0e-3;
    const typename B::Float *low_curie_mu  = nullptr; ///< Fraction [0,1] of magnetic (mu-1) with Tc=200 C (else 770 C)
    const typename B::Float *low_curie_sm  = nullptr; ///< Fraction [0,1] of magnetic sig_m with Tc=200 C (else 770 C)
};

/// Coupled 2D TM-Maxwell (with mu_r(T), sigma_m(T) Curie roll-off, core matrix & bondline) + thermal step.
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_tm_magnetic_thermal(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &pml_v,
    const typename B::Float &rho_win,
    const typename B::Float &coat_win_cc,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sige_solid_cc,
    const typename B::Float &mu_solid_cc,
    const typename B::Float &sigm_solid_cc,
    const typename B::Float &kap_solid_cc,
    const typename B::Float &t_aero_cc,
    const typename B::Float &jz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_v = nullptr,
    const typename B::Float *non_pec_cc = nullptr,
    const typename B::Float *surf_eps_add = nullptr,
    const typename B::Float *surf_sig_add = nullptr,
    const typename B::Float *plasma_wp2_v = nullptr,
    const typename B::Float *plasma_nu_v = nullptr,
    const CoreBondParams<B> *cb = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Ez = y.field(ids.f0);
    const Float &Hx = y.field(ids.f1);
    const Float &Hy = y.field(ids.f2);
    const Float &T  = y.field(ids.temp); // Transient EM heating dT_EM (deg C above T_aero)

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    // Two-way magnetic Curie roll-off at local physical temperature T_phys = T_aero + dT_EM
    // (detach transient dT_EM inside curie_m to keep backward AD acyclic while preserving exact dL/dT_aero & live forward coupling)
    Float t_phys    = t_aero_cc + dr::detach(T);
    Float c_arg_lo  = dr::clip((t_phys - static_cast<Scalar>(kCurieTempC)) *
                               static_cast<Scalar>(1.0 / kCurieWidthC),
                               Float(Scalar(-40)), Float(Scalar(40)));
    Float curie_lo  = dr::rcp(Scalar(1) + dr::exp(c_arg_lo));
    Float curie_mu  = curie_lo;
    Float curie_sm  = curie_lo;
    if (cb != nullptr && (cb->low_curie_mu != nullptr || cb->low_curie_sm != nullptr)) {
        Float c_arg_hi = dr::clip((t_phys - static_cast<Scalar>(kCurieIronC)) *
                                  static_cast<Scalar>(1.0 / kCurieWidthC),
                                  Float(Scalar(-40)), Float(Scalar(40)));
        Float curie_hi = dr::rcp(Scalar(1) + dr::exp(c_arg_hi));
        if (cb->low_curie_mu != nullptr)
            curie_mu = curie_hi + (*cb->low_curie_mu) * (curie_lo - curie_hi);
        if (cb->low_curie_sm != nullptr)
            curie_sm = curie_hi + (*cb->low_curie_sm) * (curie_lo - curie_hi);
    }
    Float mu_s_eff = Scalar(1) + (mu_solid_cc - Scalar(1)) * curie_mu;
    Float sm_s_eff = sigm_solid_cc * curie_sm;

    // Void-free dual-phase composite inside coating (solid core matrix at rho=0 -> active material at rho=1);
    // free-space air outside coating (coat_win_cc == 0), plus optional weather film & PEC adhesive bondline.
    const double core_eps = (cb != nullptr) ? cb->core_eps_r : kCoreEpsR;
    const double core_kap = (cb != nullptr) ? cb->core_kappa : kCoreKappa;
    const Scalar q_eps = static_cast<Scalar>(mat.ramp_q_eps);
    const Scalar q_sig = static_cast<Scalar>(mat.ramp_q_sig);
    const Scalar q_kap = static_cast<Scalar>(mat.ramp_q_kap);
    Float w_eps    = rho_win / (Scalar(1) + q_eps * (Scalar(1) - rho_win));
    Float w_sig    = rho_win / (Scalar(1) + q_sig * (Scalar(1) - rho_win));
    Float w_kap    = rho_win / (Scalar(1) + q_kap * (Scalar(1) - rho_win));
    Float eps_base = Scalar(1) + coat_win_cc * static_cast<Scalar>(core_eps - 1.0);
    Float kap_base = static_cast<Scalar>(mat.kappa_void) +
                     coat_win_cc * static_cast<Scalar>(core_kap - mat.kappa_void);

    Float eps_cc  = eps_base + w_eps * (eps_solid_cc - eps_base);
    Float sige_cc = w_sig * sige_solid_cc;
    Float mu_cc   = Scalar(1) + w_eps * (mu_s_eff - Scalar(1));
    Float sigm_cc = w_sig * sm_s_eff;
    Float kap_cc  = kap_base + w_kap * (kap_solid_cc - kap_base);

    // Explicit finite-thickness adhesive / bondline interlayer sub-cell homogenization at right PEC wall
    if (cb != nullptr && cb->bond_em_frac != nullptr) {
        const Float &fb = *(cb->bond_em_frac);
        eps_cc  = eps_cc  * (Scalar(1) - fb) + fb * static_cast<Scalar>(cb->bond_eps_r);
        sige_cc = sige_cc * (Scalar(1) - fb) + fb * static_cast<Scalar>(cb->bond_sigma);
        mu_cc   = mu_cc   * (Scalar(1) - fb) + fb;
        sigm_cc = sigm_cc * (Scalar(1) - fb);
    }
    if (cb != nullptr && cb->bond_th_frac != nullptr) {
        const Float &ft = *(cb->bond_th_frac);
        kap_cc = dr::rcp((Scalar(1) - ft) * dr::rcp(dr::maximum(kap_cc, Float(Scalar(1e-8)))) +
                         ft * static_cast<Scalar>(1.0 / std::max(1e-8, cb->bond_kappa)));
    }
    if (surf_eps_add != nullptr)
        eps_cc = eps_cc + (*surf_eps_add);
    if (surf_sig_add != nullptr)
        sige_cc = sige_cc + (*surf_sig_add);

    Float mu_fx   = stag.cell_to_fx(mu_cc);
    Float mu_fy   = stag.cell_to_fy(mu_cc);
    Float sm_fx   = stag.cell_to_fx(sigm_cc);
    Float sm_fy   = stag.cell_to_fy(sigm_cc);
    Float eps_v   = stag.cell_to_vertex(eps_cc);
    Float sige_v  = stag.cell_to_vertex(sige_cc);
    Float kap_fx  = stag.cell_to_fx_harmonic(kap_cc);
    Float kap_fy  = stag.cell_to_fy_harmonic(kap_cc);

    Vec2 curl_E   = stag.curl_vertex_to_faces(Ez);
    Float gam_hx  = (sm_fx + pml_fx) / mu_fx;
    Float gam_hy  = (sm_fy + pml_fy) / mu_fy;
    Float hx_next = ((Scalar(1) - hdt * gam_hx) * Hx - (dt_op / mu_fx) * curl_E.x()) /
                    (Scalar(1) + hdt * gam_hx);
    Float hy_next = ((Scalar(1) - hdt * gam_hy) * Hy - (dt_op / mu_fy) * curl_E.y()) /
                    (Scalar(1) + hdt * gam_hy);

    Float curl_H  = stag.curl_faces_to_vertex(hx_next, hy_next);
    Float gam_e   = (sige_v + pml_v) / eps_v;
    Float jpz_next;
    const bool use_plasma = ids.has_plasma && (plasma_wp2_v != nullptr) && (plasma_nu_v != nullptr);
    Float j_tot   = jz_total;
    if (use_plasma) {
        // Exact leapfrog-trapezoidal Drude ADE: (Jp^{n+1/2} - Jp^{n-1/2})/dt + nu*(Jp^{n+1/2}+Jp^{n-1/2})/2 = wp^2 * E^n
        const Float &Jpz = y.field(ids.jp0);
        Float hdt_nu     = hdt * (*plasma_nu_v);
        jpz_next         = ((Scalar(1) - hdt_nu) * Jpz + dt_op * (*plasma_wp2_v) * Ez) *
                           dr::rcp(Scalar(1) + hdt_nu);
        if (non_pec_v != nullptr)
            jpz_next = jpz_next * (*non_pec_v);
        j_tot = j_tot + jpz_next;
    }
    Float ez_next = ((Scalar(1) - hdt * gam_e) * Ez + (dt_op / eps_v) * (curl_H - j_tot)) /
                    (Scalar(1) + hdt * gam_e);
    if (non_pec_v != nullptr)
        ez_next = ez_next * (*non_pec_v);

    Float e2    = Scalar(0.5) * (Ez * Ez + ez_next * ez_next);
    Float h2    = Scalar(0.5) * (Hx * Hx + hx_next * hx_next + Hy * Hy + hy_next * hy_next);
    Float q_em  = static_cast<Scalar>(kJouleGainDegC) * (sige_cc * e2 + sigm_cc * h2);
    Vec2 grad_T = stag.grad_cell_to_faces(T);
    Float div_q = stag.div_faces_to_cell(kap_fx * grad_T.x(), kap_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_em)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(ez_next));
    out.set_field(ids.f1, std::move(hx_next));
    out.set_field(ids.f2, std::move(hy_next));
    out.set_field(ids.temp, std::move(t_next));
    if (use_plasma)
        out.set_field(ids.jp0, std::move(jpz_next));
    return out;
}

/// Coupled 2D TE-Maxwell (with mu_r(T), sigma_m(T) Curie roll-off & void-free core) + thermal step.
template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_coupled_te_magnetic_thermal(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const ex::StaggeredGrid2D<B> &stag,
    const typename B::Float &pml_cc,
    const typename B::Float &pml_fx,
    const typename B::Float &pml_fy,
    const typename B::Float &rho_win,
    const typename B::Float &coat_win_cc,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sige_solid_cc,
    const typename B::Float &mu_solid_cc,
    const typename B::Float &sigm_solid_cc,
    const typename B::Float &kap_solid_cc,
    const typename B::Float &t_aero_cc,
    const typename B::Float &mz_total,
    const CoupledFieldIds &ids,
    const CoupledMaterialParams &mat,
    const typename B::Float *non_pec_fx = nullptr,
    const typename B::Float *non_pec_fy = nullptr,
    const typename B::Float *non_pec_cc = nullptr,
    const typename B::Float *surf_eps_add = nullptr,
    const typename B::Float *surf_sig_add = nullptr,
    const typename B::Float *plasma_wp2_fy = nullptr,
    const typename B::Float *plasma_nu_fy = nullptr,
    const typename B::Float *plasma_wp2_fx = nullptr,
    const typename B::Float *plasma_nu_fx = nullptr,
    const CoreBondParams<B> *cb = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Vec2   = typename B::Vec2;

    const Float &Hz = y.field(ids.f0);
    const Float &Ex = y.field(ids.f1);
    const Float &Ey = y.field(ids.f2);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    Float t_phys   = t_aero_cc + dr::detach(T);
    Float c_arg_lo = dr::clip((t_phys - static_cast<Scalar>(kCurieTempC)) *
                              static_cast<Scalar>(1.0 / kCurieWidthC),
                              Float(Scalar(-40)), Float(Scalar(40)));
    Float curie_lo = dr::rcp(Scalar(1) + dr::exp(c_arg_lo));
    Float curie_mu = curie_lo;
    Float curie_sm = curie_lo;
    if (cb != nullptr && (cb->low_curie_mu != nullptr || cb->low_curie_sm != nullptr)) {
        Float c_arg_hi = dr::clip((t_phys - static_cast<Scalar>(kCurieIronC)) *
                                  static_cast<Scalar>(1.0 / kCurieWidthC),
                                  Float(Scalar(-40)), Float(Scalar(40)));
        Float curie_hi = dr::rcp(Scalar(1) + dr::exp(c_arg_hi));
        if (cb->low_curie_mu != nullptr)
            curie_mu = curie_hi + (*cb->low_curie_mu) * (curie_lo - curie_hi);
        if (cb->low_curie_sm != nullptr)
            curie_sm = curie_hi + (*cb->low_curie_sm) * (curie_lo - curie_hi);
    }
    Float mu_s_eff = Scalar(1) + (mu_solid_cc - Scalar(1)) * curie_mu;
    Float sm_s_eff = sigm_solid_cc * curie_sm;

    const double core_eps = (cb != nullptr) ? cb->core_eps_r : kCoreEpsR;
    const double core_kap = (cb != nullptr) ? cb->core_kappa : kCoreKappa;
    const Scalar q_eps = static_cast<Scalar>(mat.ramp_q_eps);
    const Scalar q_sig = static_cast<Scalar>(mat.ramp_q_sig);
    const Scalar q_kap = static_cast<Scalar>(mat.ramp_q_kap);
    Float w_eps    = rho_win / (Scalar(1) + q_eps * (Scalar(1) - rho_win));
    Float w_sig    = rho_win / (Scalar(1) + q_sig * (Scalar(1) - rho_win));
    Float w_kap    = rho_win / (Scalar(1) + q_kap * (Scalar(1) - rho_win));
    Float eps_base = Scalar(1) + coat_win_cc * static_cast<Scalar>(core_eps - 1.0);
    Float kap_base = static_cast<Scalar>(mat.kappa_void) +
                     coat_win_cc * static_cast<Scalar>(core_kap - mat.kappa_void);

    Float eps_cc  = eps_base + w_eps * (eps_solid_cc - eps_base);
    Float sige_cc = w_sig * sige_solid_cc;
    Float mu_cc   = Scalar(1) + w_eps * (mu_s_eff - Scalar(1));
    Float sigm_cc = w_sig * sm_s_eff;
    Float kap_cc  = kap_base + w_kap * (kap_solid_cc - kap_base);

    if (cb != nullptr && cb->bond_em_frac != nullptr) {
        const Float &fb = *(cb->bond_em_frac);
        eps_cc  = eps_cc  * (Scalar(1) - fb) + fb * static_cast<Scalar>(cb->bond_eps_r);
        sige_cc = sige_cc * (Scalar(1) - fb) + fb * static_cast<Scalar>(cb->bond_sigma);
        mu_cc   = mu_cc   * (Scalar(1) - fb) + fb;
        sigm_cc = sigm_cc * (Scalar(1) - fb);
    }
    if (cb != nullptr && cb->bond_th_frac != nullptr) {
        const Float &ft = *(cb->bond_th_frac);
        kap_cc = dr::rcp((Scalar(1) - ft) * dr::rcp(dr::maximum(kap_cc, Float(Scalar(1e-8)))) +
                         ft * static_cast<Scalar>(1.0 / std::max(1e-8, cb->bond_kappa)));
    }
    if (surf_eps_add != nullptr)
        eps_cc = eps_cc + (*surf_eps_add);
    if (surf_sig_add != nullptr)
        sige_cc = sige_cc + (*surf_sig_add);

    Float eps_fy  = stag.cell_to_fy(eps_cc);
    Float eps_fx  = stag.cell_to_fx(eps_cc);
    Float sig_fy  = stag.cell_to_fy(sige_cc);
    Float sig_fx  = stag.cell_to_fx(sige_cc);
    Float kap_fx  = stag.cell_to_fx_harmonic(kap_cc);
    Float kap_fy  = stag.cell_to_fy_harmonic(kap_cc);

    Vec2 curl_H    = stag.curl_cell_to_dual_edges(Hz);
    Float gamma_ex = (sig_fy + pml_fy) / eps_fy;
    Float gamma_ey = (sig_fx + pml_fx) / eps_fx;
    Float jpx_next, jpy_next;
    const bool use_plasma = ids.has_plasma && (plasma_wp2_fy != nullptr) && (plasma_nu_fy != nullptr) &&
                            (plasma_wp2_fx != nullptr) && (plasma_nu_fx != nullptr);
    Float rhs_ex = curl_H.x();
    Float rhs_ey = curl_H.y();
    if (use_plasma) {
        const Float &Jpx = y.field(ids.jp0);
        const Float &Jpy = y.field(ids.jp1);
        Float hdt_nux    = hdt * (*plasma_nu_fy);
        Float hdt_nuy    = hdt * (*plasma_nu_fx);
        jpx_next         = ((Scalar(1) - hdt_nux) * Jpx + dt_op * (*plasma_wp2_fy) * Ex) *
                           dr::rcp(Scalar(1) + hdt_nux);
        jpy_next         = ((Scalar(1) - hdt_nuy) * Jpy + dt_op * (*plasma_wp2_fx) * Ey) *
                           dr::rcp(Scalar(1) + hdt_nuy);
        if (non_pec_fy != nullptr)
            jpx_next = jpx_next * (*non_pec_fy);
        if (non_pec_fx != nullptr)
            jpy_next = jpy_next * (*non_pec_fx);
        rhs_ex = rhs_ex - jpx_next;
        rhs_ey = rhs_ey - jpy_next;
    }
    Float ex_next  = ((Scalar(1) - hdt * gamma_ex) * Ex + (dt_op / eps_fy) * rhs_ex) /
                     (Scalar(1) + hdt * gamma_ex);
    Float ey_next  = ((Scalar(1) - hdt * gamma_ey) * Ey + (dt_op / eps_fx) * rhs_ey) /
                     (Scalar(1) + hdt * gamma_ey);
    if (non_pec_fy != nullptr)
        ex_next = ex_next * (*non_pec_fy);
    if (non_pec_fx != nullptr)
        ey_next = ey_next * (*non_pec_fx);

    Float curl_E  = stag.curl_dual_edges_to_cell(ex_next, ey_next);
    Float gam_h   = (sigm_cc + pml_cc) / mu_cc;
    Float hz_next = ((Scalar(1) - hdt * gam_h) * Hz - (dt_op / mu_cc) * (curl_E + mz_total)) /
                    (Scalar(1) + hdt * gam_h);
    if (non_pec_cc != nullptr)
        hz_next = hz_next * (*non_pec_cc);

    Float e2    = Scalar(0.5) * (Ex * Ex + ex_next * ex_next + Ey * Ey + ey_next * ey_next);
    Float h2    = Scalar(0.5) * (Hz * Hz + hz_next * hz_next);
    Float q_em  = static_cast<Scalar>(kJouleGainDegC) * (sige_cc * e2 + sigm_cc * h2);
    Vec2 grad_T = stag.grad_cell_to_faces(T);
    Float div_q = stag.div_faces_to_cell(kap_fx * grad_T.x(), kap_fy * grad_T.y());

    const Scalar hc = static_cast<Scalar>(mat.h_cool);
    Float t_raw     = ((Scalar(1) - hdt * hc) * T + dt_op * (div_q + q_em)) /
                      (Scalar(1) + hdt * hc);
    Float t_next    = dr::select(stag.interior_mask(), t_raw, Float(Scalar(0)));
    if (non_pec_cc != nullptr)
        t_next = t_next * (*non_pec_cc);

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.f0, std::move(hz_next));
    out.set_field(ids.f1, std::move(ex_next));
    out.set_field(ids.f2, std::move(ey_next));
    out.set_field(ids.temp, std::move(t_next));
    if (use_plasma) {
        out.set_field(ids.jp0, std::move(jpx_next));
        out.set_field(ids.jp1, std::move(jpy_next));
    }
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

    constexpr size_t kNumMats = kCatalogSize;
    const auto &catalog       = cfg.use_polymer_cat ? polymer_magnetic_catalog() : ceramic_hightemp_catalog();
    const CoreMatrixSpec &core = cfg.core;
    const AdhesiveSpec &active_adh = find_adhesive(cfg.adhesive);
    const PecSubstrateSpec &active_sub = find_substrate(cfg.substrate);
    const double f0_run = cfg.carrier_f0;

    std::array<Scalar, kNumMats> eps_cat {}, sige_cat {}, mu_cat {}, sigm_cat {}, kap_cat {};
    std::array<Scalar, kNumMats> mass_cat {}, cost_cat {}, tmax_cat {}, cte_cat {};
    std::array<Scalar, kNumMats> dmu_lo_cat {}, sm_lo_cat {}, dmu_all_cat {};
    double max_kappa = std::max(core.kappa, active_adh.kappa);
    for (size_t k = 0; k < kNumMats; ++k) {
        eps_cat[k]     = static_cast<Scalar>(catalog[k].eps_r);
        sige_cat[k]    = static_cast<Scalar>(catalog[k].sigma);
        mu_cat[k]      = static_cast<Scalar>(catalog[k].mu_r);
        sigm_cat[k]    = static_cast<Scalar>(catalog[k].sigma_m);
        kap_cat[k]     = static_cast<Scalar>(catalog[k].kappa);
        mass_cat[k]    = static_cast<Scalar>(catalog[k].mass_index);
        cost_cat[k]    = static_cast<Scalar>(catalog[k].cost_index);
        tmax_cat[k]    = static_cast<Scalar>(catalog[k].t_max_c);
        cte_cat[k]     = static_cast<Scalar>(catalog[k].cte_ppm);
        const bool is_lo_tc = (catalog[k].t_curie_c < 300.0);
        dmu_all_cat[k] = static_cast<Scalar>(std::max(0.0, catalog[k].mu_r - 1.0));
        dmu_lo_cat[k]  = is_lo_tc ? dmu_all_cat[k] : Scalar(0);
        sm_lo_cat[k]   = is_lo_tc ? sigm_cat[k] : Scalar(0);
        max_kappa      = std::max(max_kappa, catalog[k].kappa);
    }

    const double coat_min_x = cfg.coat_min_x;
    const double coat_max_x = cfg.coat_max_x;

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

    // Mimetic periodic staggered tile grid for exact SPD 2D steady-state aerodynamic thermal conduction
    ex::StaggeredGrid2D<B> tile_stag({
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
    const double layer_thick = (coat_max_x - coat_min_x) / static_cast<double>(n_layers);
    auto make_layer_indices = [&](const Float &x_arr) -> UInt32 {
        auto xh = B::to_host(x_arr);
        std::vector<uint32_t> lids(xh.size(), 0u);
        for (size_t i = 0; i < xh.size(); ++i) {
            double xv = static_cast<double>(xh[i]);
            int l = static_cast<int>(std::floor((xv - coat_min_x) / layer_thick));
            l = std::clamp(l, 0, static_cast<int>(n_layers) - 1);
            lids[i] = static_cast<uint32_t>(l);
        }
        UInt32 out = dr::load<UInt32>(lids.data(), lids.size());
        dr::eval(out);
        return out;
    };
    UInt32 cell_layer_idx = make_layer_indices(stag.cc_x());
    UInt32 tile_layer_idx = make_layer_indices(tile_stag.cc_x());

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

    Float coat_win_cc   = dr::select((cx >= Scalar(coat_min_x)) & (cx < Scalar(coat_max_x)),
                                     Float(Scalar(1)), Float(Scalar(0)));
    Float coat_win_tile = dr::select((tile_stag.cc_x() >= Scalar(coat_min_x)) &
                                     (tile_stag.cc_x() < Scalar(coat_max_x)),
                                     Float(Scalar(1)), Float(Scalar(0)));
    Float pec_visual_cc = dr::select((cx >= Scalar(coat_max_x)) & (cx < Scalar(coat_max_x + 0.05)),
                                     Float(Scalar(1)), Float(Scalar(0)));

    // Steady-state 2D aerodynamic heat-conduction masks on tile_stag:
    //   - fx(ix) connects cell ix <-> ix+1, so aero_inner_fx = coat_win_tile guarantees ZERO leakage
    //     across front air-skin face (ix_air -> ix_skin) and FULL conduction across last coating cell -> PEC spar!
    Float aero_inner_fx = coat_win_tile;
    Float aero_inner_fy = coat_win_tile;
    // Exact 1-cell front skin column (minimum ix with coat_win_tile == 1, grid-resolution independent!)
    Float front_bc_mask;
    {
        auto cxh = B::to_host(tile_stag.cc_x());
        double min_x = 1e9;
        for (size_t i = 0; i < cxh.size(); ++i) {
            double xv = static_cast<double>(cxh[i]);
            if (xv >= coat_min_x && xv < coat_max_x)
                min_x = std::min(min_x, xv);
        }
        std::vector<Scalar> fmh(cxh.size(), Scalar(0));
        for (size_t i = 0; i < cxh.size(); ++i) {
            if (std::abs(static_cast<double>(cxh[i]) - min_x) < 0.25 * dx)
                fmh[i] = Scalar(1);
        }
        front_bc_mask = B::from_host(fmh);
    }
    Float front_robin_c = front_bc_mask * static_cast<Scalar>(cfg.h_aero_conv / dx);
    Float pin_bc_c      = (Scalar(1) - coat_win_tile) *
                          static_cast<Scalar>(200.0 * max_kappa / (dx * dx));
    Float aero_rhs_unit = front_robin_c; // Unit driving deltaT = 1 -> scales linearly for any (T_rec - T_back)
    dr::eval(aero_inner_fx, aero_inner_fy, front_bc_mask, front_robin_c, pin_bc_c, aero_rhs_unit);

    // Aerodynamic flush outer fairing skin masks on tile grid (nominal = skin_cells, eroded = max(0, s-1), dilated = s+1)
    auto make_skin_mask = [&](double cells_thick) -> Float {
        if (!cfg.flush_outer_skin || cells_thick <= 0.0)
            return B::zeros(nx * ny_tile);
        const double x_end = coat_min_x + cells_thick * dx;
        return dr::select((tile_stag.cc_x() >= Scalar(coat_min_x)) &
                          (tile_stag.cc_x() < Scalar(x_end)),
                          Float(Scalar(1)), Float(Scalar(0)));
    };
    Float skin_ero_tile = make_skin_mask(std::max(0.0, cfg.skin_cells - 1.0));
    Float skin_nom_tile = make_skin_mask(cfg.skin_cells);
    Float skin_dil_tile = make_skin_mask(cfg.skin_cells + 1.0);
    dr::eval(skin_ero_tile, skin_nom_tile, skin_dil_tile);

    // Directional front-face ablation masks & 1-cell outer weather/fouling surface film mask (full grid)
    auto make_ablated_coat_cc = [&](double cells_removed) -> Float {
        const double x_start = coat_min_x + cells_removed * dx;
        Float m = dr::select((cx >= Scalar(x_start)) & (cx < Scalar(coat_max_x)),
                             Float(Scalar(1)), Float(Scalar(0)));
        dr::eval(m);
        return m;
    };
    Float abl1_coat_cc = make_ablated_coat_cc(1.0);
    Float abl2_coat_cc = make_ablated_coat_cc(2.0);
    Float abl3_coat_cc = make_ablated_coat_cc(3.0);

    // Resolution-independent 1-cell surface boundary strip immediately in front of coat_min_x (rain/dust/soot/salt film)
    Float surf_film_cc;
    {
        auto cxh = B::to_host(cx);
        double max_air_x = -1e9;
        for (size_t i = 0; i < cxh.size(); ++i) {
            double xv = static_cast<double>(cxh[i]);
            if (xv < coat_min_x)
                max_air_x = std::max(max_air_x, xv);
        }
        std::vector<Scalar> sfh(cxh.size(), Scalar(0));
        for (size_t i = 0; i < cxh.size(); ++i) {
            if (std::abs(static_cast<double>(cxh[i]) - max_air_x) < 0.25 * dx)
                sfh[i] = Scalar(1);
        }
        surf_film_cc = B::from_host(sfh);
        dr::eval(surf_film_cc);
    }
    // Effective-medium 0.15 mm continuous freshwater rain film homogenized onto 1 surface cell
    Float rain_eps_add = surf_film_cc * Scalar(4.2);
    Float rain_sig_add = surf_film_cc * Scalar(3.8);
    dr::eval(rain_eps_add, rain_sig_add);

    // Resolution-independent rightmost 1-cell column inside coating immediately adjacent to PEC (adhesive/braze bondline)
    auto make_back_col_mask = [&](const Float &x_arr) -> Float {
        auto xh = B::to_host(x_arr);
        double max_cx = -1e9;
        for (size_t i = 0; i < xh.size(); ++i) {
            double xv = static_cast<double>(xh[i]);
            if (xv >= coat_min_x && xv < coat_max_x)
                max_cx = std::max(max_cx, xv);
        }
        std::vector<Scalar> bm(xh.size(), Scalar(0));
        for (size_t i = 0; i < xh.size(); ++i) {
            if (std::abs(static_cast<double>(xh[i]) - max_cx) < 0.25 * dx)
                bm[i] = Scalar(1);
        }
        Float out = B::from_host(bm);
        dr::eval(out);
        return out;
    };
    Float bond_col_cc   = make_back_col_mask(cx);
    Float bond_col_tile = make_back_col_mask(tile_stag.cc_x());
    const double dx_lam = dx * f0_run;

    struct BondlineState {
        Float em_frac_cc;
        Float th_frac_cc;
        Float th_frac_tile;
        double f_em     = 0.0;
        double f_th     = 0.0;
        double core_eps = 1.45;
        double core_kap = 6.0e-4;
        double bond_eps = 1.0;
        double bond_sig = 0.0;
        double bond_kap = 5.0e-3;

        [[nodiscard]] detail::CoreBondParams<B> view(const Float *low_c_mu = nullptr,
                                                     const Float *low_c_sm = nullptr) const {
            detail::CoreBondParams<B> p;
            p.core_eps_r   = core_eps;
            p.core_kappa   = core_kap;
            p.bond_em_frac = (f_em > 1e-6) ? &em_frac_cc : nullptr;
            p.bond_th_frac = (f_th > 1e-6) ? &th_frac_cc : nullptr;
            p.bond_eps_r   = bond_eps;
            p.bond_sigma   = bond_sig;
            p.bond_kappa   = bond_kap;
            p.low_curie_mu = low_c_mu;
            p.low_curie_sm = low_c_sm;
            return p;
        }
    };
    auto build_bondline_state = [&](const AdhesiveSpec &adh) -> BondlineState {
        BondlineState bs;
        bs.f_th         = std::clamp(adh.thick_lam0 / std::max(1e-9, dx_lam), 0.0, 0.95);
        bs.f_em         = adh.is_conductive ? 0.0 : bs.f_th;
        bs.em_frac_cc   = bond_col_cc   * static_cast<Scalar>(bs.f_em);
        bs.th_frac_cc   = bond_col_cc   * static_cast<Scalar>(bs.f_th);
        bs.th_frac_tile = bond_col_tile * static_cast<Scalar>(bs.f_th);
        dr::eval(bs.em_frac_cc, bs.th_frac_cc, bs.th_frac_tile);
        bs.core_eps = core.eps_r;
        bs.core_kap = core.kappa;
        bs.bond_eps = adh.eps_r;
        bs.bond_sig = adh.sigma;
        bs.bond_kap = adh.kappa;
        return bs;
    };
    BondlineState active_bond = build_bondline_state(active_adh);

    // Smooth 4-cell (~0.27 lambda_0) shock/boundary-layer plasma sheath profile strictly upstream of coat_min_x
    // Peaks ~1.5 cells off the wall (hot shock layer), drops slightly at cooled wall (surface recombination), tapers cleanly to vacuum
    Float plasma_prof_cc;
    {
        auto cxh = B::to_host(cx);
        std::vector<Scalar> pph(cxh.size(), Scalar(0));
        for (size_t i = 0; i < cxh.size(); ++i) {
            double xv = static_cast<double>(cxh[i]);
            double dist_cells = (coat_min_x - xv) / dx;
            if (dist_cells > 0.0 && dist_cells <= 4.0) {
                double z = (dist_cells - 1.5) / 1.15;
                pph[i]   = static_cast<Scalar>(std::exp(-0.5 * z * z));
            }
        }
        plasma_prof_cc = B::from_host(pph);
    }
    Float plasma_prof_v  = stag.cell_to_vertex(plasma_prof_cc);
    Float plasma_prof_fy = stag.cell_to_fy(plasma_prof_cc);
    Float plasma_prof_fx = stag.cell_to_fx(plasma_prof_cc);
    dr::eval(plasma_prof_cc, plasma_prof_v, plasma_prof_fy, plasma_prof_fx);

    struct PlasmaSheathFields {
        bool active = false;
        Float wp2_v, nu_v;
        Float wp2_fy, nu_fy;
        Float wp2_fx, nu_fx;
    };
    const double omega0_rad = 2.0 * std::numbers::pi * f0_run;
    auto build_plasma_sheath = [&](double fp_f0, double nu_w0) -> PlasmaSheathFields {
        PlasmaSheathFields ps;
        if (fp_f0 <= 1e-6)
            return ps;
        ps.active       = true;
        const Scalar wp2_s = static_cast<Scalar>((fp_f0 * omega0_rad) * (fp_f0 * omega0_rad));
        const Scalar nu_s  = static_cast<Scalar>(nu_w0 * omega0_rad);
        ps.wp2_v        = plasma_prof_v  * wp2_s;
        ps.wp2_fy       = plasma_prof_fy * wp2_s;
        ps.wp2_fx       = plasma_prof_fx * wp2_s;
        ps.nu_v         = B::full(nu_s, n_cells);
        ps.nu_fy        = B::full(nu_s, n_cells);
        ps.nu_fx        = B::full(nu_s, n_cells);
        dr::eval(ps.wp2_v, ps.wp2_fy, ps.wp2_fx, ps.nu_v, ps.nu_fy, ps.nu_fx);
        return ps;
    };
    // Stratospheric Mach 3.5 (25 km) collisional plasma sheath used during --plasma-robust training
    PlasmaSheathFields train_plasma = build_plasma_sheath(0.35, 0.20);

    // Layer indices for differentiable right-end PEC bondline & inter-ply CTE grading penalty
    UInt32 back_layer_idx;
    UInt32 ply_lo_idx, ply_hi_idx;
    {
        uint32_t bl = static_cast<uint32_t>(n_layers - 1);
        back_layer_idx = dr::load<UInt32>(&bl, 1);
        std::vector<uint32_t> lo_v(n_layers - 1), hi_v(n_layers - 1);
        for (size_t l = 0; l + 1 < n_layers; ++l) {
            lo_v[l] = static_cast<uint32_t>(l);
            hi_v[l] = static_cast<uint32_t>(l + 1);
        }
        ply_lo_idx = dr::load<UInt32>(lo_v.data(), lo_v.size());
        ply_hi_idx = dr::load<UInt32>(hi_v.data(), hi_v.size());
        dr::eval(back_layer_idx, ply_lo_idx, ply_hi_idx);
    }

    Float non_pec_v  = dr::select(vx < Scalar(coat_max_x), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_cc = dr::select(cx < Scalar(coat_max_x), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fx = dr::select(stag.fx_x() < Scalar(coat_max_x), Float(Scalar(1)), Float(Scalar(0)));
    Float non_pec_fy = dr::select(stag.fy_x() < Scalar(coat_max_x), Float(Scalar(1)), Float(Scalar(0)));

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
    const auto [tm_schema, tm_ids] = detail::make_tm_plasma_schema(n_cells);
    const auto [te_schema, te_ids] = detail::make_te_plasma_schema(n_cells);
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
            c.beam = c.is_te ? detail::make_oblique_beam<B>(cx, cy, stag.dx(), c.angle_deg, y_max, coat_min_x, coat_max_x)
                             : detail::make_oblique_beam<B>(vx, vy, stag.dx(), c.angle_deg, y_max, coat_min_x, coat_max_x);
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
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s, cfg.broadband_pulse, 1.0, f0_run);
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
                Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s, cfg.broadband_pulse, 1.0, f0_run);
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
    std::cout << "[study3] profile=" << cfg.profile_id << " (" << active_sub.name << " + " << active_adh.id
              << ") grid=" << nx << "x" << ny << " (f0=" << std::fixed << std::setprecision(2) << f0_run
              << ", d=" << std::setprecision(3) << ((coat_max_x - coat_min_x) * f0_run) << " lambda0), tiles="
              << n_tiles << " (Py=" << (static_cast<double>(ny_tile) * dy * f0_run) << " lambda0), sym_y="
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
    //  - Material tau stays warm (2.0) for first ~22% (while geometry forms), then cools 2.0 -> 0.12
    const size_t beta_ramp_end = std::max<size_t>(1, (cfg.epochs * 3) / 5);
    const size_t tau_hold_end  = std::max<size_t>(1, (cfg.epochs * 22) / 100);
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

    const Scalar w_th_pk   = Scalar(6.0);
    const Scalar w_th_mean = Scalar(4.0);
    const double t_rec_hot  = cfg.t_rec_hot;
    const double t_back_hot = cfg.t_back_hot;
    const double t_rec_cool  = 45.0;
    const double t_back_cool = 25.0;
    const Scalar q_kap_s     = static_cast<Scalar>(mat.ramp_q_kap);

    // Exact SPD 2D steady-state aerodynamic heat-conduction solver on tile_stag
    const ex::KrylovConfig aero_cg_cfg {
        .max_iters         = 128,
        .rtol              = 1e-10,
        .atol              = 1e-14,
        .check_convergence = true,
        .check_every       = 8,
        .mode              = ex::KrylovAdjointMode::Detached,
    };

    auto make_kap_tile_bond = [&](const Float &rho_tile, const Float &kap_l,
                                  const BondlineState &bs) -> Float {
        Float w_k    = rho_tile / (Scalar(1) + q_kap_s * (Scalar(1) - rho_tile));
        Float k_sol  = dr::gather<Float>(kap_l, tile_layer_idx);
        Float k_base = static_cast<Scalar>(mat.kappa_void) +
                       coat_win_tile * static_cast<Scalar>(core.kappa - mat.kappa_void);
        Float k_out  = k_base + w_k * (k_sol - k_base);
        if (bs.f_th > 1e-6) {
            k_out = dr::rcp((Scalar(1) - bs.th_frac_tile) * dr::rcp(dr::maximum(k_out, Float(Scalar(1e-8)))) +
                            bs.th_frac_tile * static_cast<Scalar>(1.0 / std::max(1e-8, bs.bond_kap)));
        }
        return k_out;
    };
    auto make_kap_tile = [&](const Float &rho_tile, const Float &kap_l) -> Float {
        return make_kap_tile_bond(rho_tile, kap_l, active_bond);
    };

    auto apply_aero_L_h = [&](const Float &u_tile, const Float &kap_tile, double h_aero_val,
                              double h_rad_val = 0.0) -> Float {
        Float k_fx = tile_stag.cell_to_fx_harmonic(kap_tile) * aero_inner_fx;
        Float k_fy = tile_stag.cell_to_fy_harmonic(kap_tile) * aero_inner_fy;
        typename B::Vec2 g_u = tile_stag.grad_cell_to_faces(u_tile);
        Float diff  = -tile_stag.div_faces_to_cell(k_fx * g_u.x(), k_fy * g_u.y());
        Float f_rob = front_bc_mask * static_cast<Scalar>((h_aero_val + h_rad_val) / dx);
        return diff + f_rob * u_tile + pin_bc_c * u_tile;
    };

    auto apply_aero_L = [&](const Float &u_tile, const Float &kap_tile) -> Float {
        return apply_aero_L_h(u_tile, kap_tile, cfg.h_aero_conv, 0.0);
    };

    auto solve_aero_u1_h = [&](const Float &kap_tile_det, double h_aero_val,
                               double t_rec_ref = 0.0, double t_back_ref = 0.0,
                               double t_atm_ref = -50.0) -> Float {
        double h_rad = 0.0;
        Float u1     = B::zeros(nx * ny_tile);
        const int n_it = (cfg.rad_emissivity > 1e-4 && t_rec_ref > 250.0) ? 3 : 1;
        for (int it = 0; it < n_it; ++it) {
            auto mv  = [&](const Float &v) -> Float { return apply_aero_L_h(v, kap_tile_det, h_aero_val, h_rad); };
            // Radiative cooling pulls front wall toward ambient sky t_atm_ref
            double rad_rhs_scale = (t_rec_ref > t_back_ref + 1.0)
                                       ? ((t_atm_ref - t_back_ref) / (t_rec_ref - t_back_ref))
                                       : 0.0;
            Float rh = front_bc_mask * static_cast<Scalar>((h_aero_val + h_rad * rad_rhs_scale) / dx);
            u1       = ex::solve_linear_adjoint<B>(mv, rh, true, aero_cg_cfg).solution;
            dr::eval(u1);
            if (n_it > 1) {
                Float u_f = dr::max(u1 * front_bc_mask);
                dr::eval(u_f);
                double tw_c = t_back_ref + (t_rec_ref - t_back_ref) * static_cast<double>(u_f[0]);
                double tw_k = std::max(220.0, tw_c + 273.15);
                double ta_k = std::max(180.0, t_atm_ref + 273.15);
                // Stefan-Boltzmann radiative heat-transfer coeff mapped to solver dimensionless h_aero units (1 W/m^2K = 2.083e-4)
                double h_rad_wm2k = cfg.rad_emissivity * 5.6703744e-8 *
                                    (tw_k * tw_k + ta_k * ta_k) * (tw_k + ta_k);
                h_rad = h_rad_wm2k * (0.025 / 120.0);
            }
        }
        return u1;
    };

    auto solve_aero_u1 = [&](const Float &kap_tile_det) -> Float {
        auto mv = [&](const Float &v) -> Float { return apply_aero_L(v, kap_tile_det); };
        Float u1 = ex::solve_linear_adjoint<B>(mv, aero_rhs_unit, true, aero_cg_cfg).solution;
        dr::eval(u1);
        return u1;
    };

    auto build_t_aero_full = [&](const Float &u1_tile, double t_rec, double t_back) -> Float {
        Float t_tile = static_cast<Scalar>(t_back) + static_cast<Scalar>(t_rec - t_back) * u1_tile;
        return dr::gather<Float>(t_tile, tile_gather_idx) * coat_win_cc;
    };

    // Per-material expected thermal service-ceiling violation:
    //   V_th(x, y) = rho * sum_k w_{k, l(x)} * max(0, T_phys - T_max_k) / 50 C
    auto eval_thermal_violation_loss = [&](const Float &rho_c,
                                           const Float &t_phys_c,
                                           const std::array<Float, kNumMats> &w_l_cur) -> Float {
        Float v_deg = B::zeros(n_cells);
        for (size_t k = 0; k < kNumMats; ++k) {
            Float wk_cc = dr::gather<Float>(w_l_cur[k], cell_layer_idx);
            Float ov_k  = dr::maximum(Float(Scalar(0)), t_phys_c - tmax_cat[k]);
            v_deg       = v_deg + wk_cc * ov_k;
        }
        // Scale-invariant coating-normalized p=4 RMS + p=2 mean exceedance (no sqrt(N_coat) explosion!)
        Float ov_core = dr::maximum(Float(Scalar(0)), t_phys_c - static_cast<Scalar>(core.t_max_c));
        Float exc_n   = (rho_c * v_deg + coat_win_cc * (Scalar(1) - rho_c) * ov_core) * Scalar(1.0 / 50.0);
        Float e2      = exc_n * exc_n;
        Float e4_mean = dr::sum(e2 * e2) * inv_full_coat_cells;
        constexpr Scalar eps_th = Scalar(1e-8);
        Float pk_term = dr::sqrt(e4_mean + eps_th * eps_th) - eps_th;
        return w_th_pk * pk_term + w_th_mean * dr::sum(e2) * inv_full_coat_cells;
    };

    // Helper computing detached layer-wise low-Curie (Tc = 200 C) magnetic fraction [0, 1] for dual-Curie accuracy
    auto build_low_curie_fracs = [&](const std::array<Float, kNumMats> &w_l) -> std::pair<Float, Float> {
        Float dmu_all = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(dmu_all_cat));
        Float dmu_lo  = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(dmu_lo_cat));
        Float sm_all  = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(sigm_cat));
        Float sm_lo   = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(sm_lo_cat));
        Float fmu_cc  = dr::gather<Float>(dmu_lo / dr::maximum(dmu_all, Float(Scalar(1e-6))), cell_layer_idx);
        Float fsm_cc  = dr::gather<Float>(sm_lo  / dr::maximum(sm_all,  Float(Scalar(1e-6))), cell_layer_idx);
        dr::eval(fmu_cc, fsm_cc);
        return { std::move(fmu_cc), std::move(fsm_cc) };
    };

    struct CaseEval {
        double loss         = 0.0;
        double reflectance  = 0.0;
        double peak_temp    = 0.0; ///< Peak physical temperature (deg C)
        double thermal_viol = 0.0; ///< Max expected exceedance above T_max (deg C)
        Float grad_rho_full;
        Float grad_eps_l;
        Float grad_sige_l;
        Float grad_mu_l;
        Float grad_sigm_l;
        Float grad_kap_l;
        Float grad_taero_full;
        Float t_em_final;
        ex::SimulationState<B> y_final;
    };

    auto eval_case_and_grad = [&](const IncidentCase &c,
                                  const Float &rho_full_det,
                                  const Float &eps_l_det,
                                  const Float &sige_l_det,
                                  const Float &mu_l_det,
                                  const Float &sigm_l_det,
                                  const Float &kap_l_det,
                                  const Float &taero_full_det,
                                  const std::array<Float, kNumMats> &w_l_det,
                                  const Float *coat_override = nullptr,
                                  const Float *surf_eps = nullptr,
                                  const Float *surf_sig = nullptr,
                                  const PlasmaSheathFields *plasma = nullptr,
                                  const detail::CoreBondParams<B> *cb_override = nullptr) -> CaseEval {
        const Float &active_coat = (coat_override != nullptr) ? (*coat_override) : coat_win_cc;
        const bool p_on          = (plasma != nullptr && plasma->active);
        auto [fmu_cc, fsm_cc]    = build_low_curie_fracs(w_l_det);
        detail::CoreBondParams<B> cb_def = active_bond.view(&fmu_cc, &fsm_cc);
        const detail::CoreBondParams<B> *cb_ptr = (cb_override != nullptr) ? cb_override : &cb_def;
        Float rho_leaf   = dr::detach(rho_full_det);
        Float eps_leaf   = dr::detach(eps_l_det);
        Float sige_leaf  = dr::detach(sige_l_det);
        Float mu_leaf    = dr::detach(mu_l_det);
        Float sigm_leaf  = dr::detach(sigm_l_det);
        Float kap_leaf   = dr::detach(kap_l_det);
        Float taero_leaf = dr::detach(taero_full_det);
        dr::enable_grad(rho_leaf);
        dr::enable_grad(eps_leaf);
        dr::enable_grad(sige_leaf);
        dr::enable_grad(mu_leaf);
        dr::enable_grad(sigm_leaf);
        dr::enable_grad(kap_leaf);
        dr::enable_grad(taero_leaf);
        std::array<Float *, 7> leaf_params {
            &rho_leaf, &eps_leaf, &sige_leaf, &mu_leaf, &sigm_leaf, &kap_leaf, &taero_leaf
        };

        double refl_acc   = 0.0;
        const auto &ids_c = c.is_te ? te_ids : tm_ids;
        const auto &rx_id = c.is_te ? rx_idx_te : rx_idx_tm;
        const Scalar rx_n = c.is_te ? rx_norm_te : rx_norm_tm;

        auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
            Float eps_cc  = dr::gather<Float>(eps_leaf,  cell_layer_idx);
            Float sige_cc = dr::gather<Float>(sige_leaf, cell_layer_idx);
            Float mu_cc   = dr::gather<Float>(mu_leaf,   cell_layer_idx);
            Float sigm_cc = dr::gather<Float>(sigm_leaf, cell_layer_idx);
            Float kap_cc  = dr::gather<Float>(kap_leaf,  cell_layer_idx);
            Float src     = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt, cfg.broadband_pulse, 1.0, f0_run);
            return c.is_te
                       ? detail::step_coupled_te_magnetic_thermal<B>(
                             ys, dt, stag, pml_cc, pml_fx, pml_fy, rho_leaf, active_coat,
                             eps_cc, sige_cc, mu_cc, sigm_cc, kap_cc, taero_leaf, src, te_ids, mat,
                             &non_pec_fx, &non_pec_fy, &non_pec_cc, surf_eps, surf_sig,
                             p_on ? &plasma->wp2_fy : nullptr, p_on ? &plasma->nu_fy : nullptr,
                             p_on ? &plasma->wp2_fx : nullptr, p_on ? &plasma->nu_fx : nullptr, cb_ptr)
                       : detail::step_coupled_tm_magnetic_thermal<B>(
                             ys, dt, stag, pml_fx, pml_fy, pml_v, rho_leaf, active_coat,
                             eps_cc, sige_cc, mu_cc, sigm_cc, kap_cc, taero_leaf, src, tm_ids, mat,
                             &non_pec_v, &non_pec_cc, surf_eps, surf_sig,
                             p_on ? &plasma->wp2_v : nullptr, p_on ? &plasma->nu_v : nullptr, cb_ptr);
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
            Float t_phys_f = taero_leaf + yf.field(ids_c.temp);
            return eval_thermal_violation_loss(rho_leaf, t_phys_f, w_l_det);
        };

        auto res = ex::checkpointed_trajectory_and_backward<B>(
            c.is_te ? y0_te : y0_tm, traj_cfg, step_fn, dt_fn, running_loss_fn, terminal_loss_fn, leaf_params);

        Float g_rho   = dr::detach(dr::grad(rho_leaf));
        Float g_eps   = dr::detach(dr::grad(eps_leaf));
        Float g_sige  = dr::detach(dr::grad(sige_leaf));
        Float g_mu    = dr::detach(dr::grad(mu_leaf));
        Float g_sigm  = dr::detach(dr::grad(sigm_leaf));
        Float g_kap   = dr::detach(dr::grad(kap_leaf));
        Float g_taero = dr::detach(dr::grad(taero_leaf));

        Float t_em_f  = dr::detach(res.y_final.field(ids_c.temp));
        Float t_phys  = (taero_full_det + t_em_f) * coat_win_cc;
        Float t_pk    = dr::max(t_phys);
        Float v_deg   = B::zeros(n_cells);
        for (size_t k = 0; k < kNumMats; ++k) {
            Float wk_cc = dr::gather<Float>(w_l_det[k], cell_layer_idx);
            v_deg       = v_deg + wk_cc * dr::maximum(Float(Scalar(0)), t_phys - tmax_cat[k]);
        }
        Float v_max = dr::max(rho_full_det * v_deg);
        dr::eval(g_rho, g_eps, g_sige, g_mu, g_sigm, g_kap, g_taero, t_em_f, t_pk, v_max);

        CaseEval out;
        out.loss            = static_cast<double>(res.loss);
        out.reflectance     = refl_acc;
        out.peak_temp       = static_cast<double>(t_pk[0]);
        out.thermal_viol    = static_cast<double>(v_max[0]);
        out.grad_rho_full   = std::move(g_rho);
        out.grad_eps_l      = std::move(g_eps);
        out.grad_sige_l     = std::move(g_sige);
        out.grad_mu_l       = std::move(g_mu);
        out.grad_sigm_l     = std::move(g_sigm);
        out.grad_kap_l      = std::move(g_kap);
        out.grad_taero_full = std::move(g_taero);
        out.t_em_final      = std::move(t_em_f);
        out.y_final         = std::move(res.y_final);
        return out;
    };

    std::ofstream conv_csv(study_dir / "study3_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study3_convergence.csv");
    conv_csv << "epoch,beta,tau,total_loss,phys_loss,L_eroded,L_nominal,L_dilated,"
             << "A_tm0,A_tm30,A_tm45,A_te0,A_te45,A_tm0_cool,peak_temp,thermal_viol,"
             << "vol_frac,grayness,discreteness,areal_mass,areal_cost,hurst,fractal_dim\n"
             << std::setprecision(8);

    const Scalar vol_cap_s3 = static_cast<Scalar>(cfg.flush_outer_skin
                                                      ? std::max(cfg.vol_max_window, 0.56)
                                                      : cfg.vol_max_window);
    const Scalar w_vol      = Scalar(14.0);
    const Scalar w_tv       = Scalar(0.012);
    const Scalar w_mass_lin = Scalar(0.030);
    const Scalar w_mass_cap = Scalar(1.80);  ///< Hard quadratic penalty above cfg.mass_limit
    const Scalar w_cost     = static_cast<Scalar>(cfg.cost_weight);
    const size_t max_box    = std::max<size_t>(4, std::min(nx, ny) / 8);

    std::ofstream hist_csv(study_dir / "study3_layer_history.csv", std::ios::trunc);
    EXIGENCE_CHECK(hist_csv.is_open(), "Failed to open study3_layer_history.csv");
    hist_csv << "epoch,layer";
    for (size_t k = 0; k < kNumMats; ++k)
        hist_csv << ",p_" << catalog[k].name;
    hist_csv << "\n" << std::setprecision(6);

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
        const Scalar w_bin  = static_cast<Scalar>(0.03 + 0.09 * b_prog);
        const Scalar w_disc = static_cast<Scalar>(0.18 * t_prog);

        // 1. Detached primal symmetric geometry + softmax materials + 2D steady-state aero-thermal soak
        Float rho_tilde_tile_det, rn_tile_det, re_full_det, rn_full_det, rd_full_det;
        Float eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det;
        Float kap_tile_det, u1_tile_det, taero_hot_det, taero_cool_det;
        std::array<Float, kNumMats> w_l_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float raw_tile     = symmetrize_tile(ex::sigmoid_unit<B>(pyramid.synthesize()));
            rho_tilde_tile_det = ex::helmholtz_filter_2d(tile_grid, raw_tile, r_min, helm_det_cfg);
            auto tri_tile      = ex::robust_project_triplet<B>(rho_tilde_tile_det, beta_s, eta_s, deta_s);
            Float re_tile      = apply_skin(tri_tile.eroded,  skin_ero_tile);
            rn_tile_det        = apply_skin(tri_tile.nominal, skin_nom_tile);
            Float rd_tile      = apply_skin(tri_tile.dilated, skin_dil_tile);
            re_full_det = dr::gather<Float>(re_tile,     tile_gather_idx) * coat_win_cc;
            rn_full_det = dr::gather<Float>(rn_tile_det, tile_gather_idx) * coat_win_cc;
            rd_full_det = dr::gather<Float>(rd_tile,     tile_gather_idx) * coat_win_cc;

            auto w_vec = ex::softmax_material_weights<B>(std::span<const Float>(mat_logits), tau_s);
            for (size_t k = 0; k < kNumMats; ++k)
                w_l_det[k] = std::move(w_vec[k]);
            eps_l_det  = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(eps_cat));
            sige_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(sige_cat));
            mu_l_det   = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(mu_cat));
            sigm_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(sigm_cat));
            kap_l_det  = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(kap_cat));
            kap_tile_det = make_kap_tile(rn_tile_det, kap_l_det);
            dr::eval(rho_tilde_tile_det, rn_tile_det, re_full_det, rn_full_det, rd_full_det,
                     eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, kap_tile_det);

            u1_tile_det    = solve_aero_u1(kap_tile_det);
            taero_hot_det  = build_t_aero_full(u1_tile_det, t_rec_hot,  t_back_hot);
            taero_cool_det = build_t_aero_full(u1_tile_det, t_rec_cool, t_back_cool);
            dr::eval(taero_hot_det, taero_cool_det);

            std::array<std::vector<Scalar>, kNumMats> wh;
            for (size_t k = 0; k < kNumMats; ++k)
                wh[k] = B::to_host(w_l_det[k]);
            for (size_t l = 0; l < n_layers; ++l) {
                hist_csv << ep << "," << l << "," << wh[0][l] << "," << wh[1][l]
                         << "," << wh[2][l] << "," << wh[3][l] << "," << wh[4][l] << "," << wh[5][l] << "\n";
            }
        }

        // 2. Checkpointed physics adjoints across 9 (+2 weather/ablation, +1 stratospheric plasma) branches:
        //    Hot nominal: TM 0, TM 30, TM 45, TE 0, TE 45 + Cool cruise: TM 0
        //    Tolerance & operational robustness: eroded TM 0, dilated TM 0, eroded TM 45
        //      + (optional) 2-cell front-ablated TM 0 (hot) + freshwater rain film TM 0 (cool)
        //      + (optional) stratospheric Mach 3.5 ionized plasma sheath TM 0 (hot, fp/f0=0.35, nu/w0=0.20)
        auto ev_tm0   = eval_case_and_grad(cases[0], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_tm30  = eval_case_and_grad(cases[1], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_tm45  = eval_case_and_grad(cases[2], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_te0   = eval_case_and_grad(cases[3], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_te45  = eval_case_and_grad(cases[4], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_cool  = eval_case_and_grad(cases[0], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_cool_det, w_l_det);
        auto ev_ero   = eval_case_and_grad(cases[0], re_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_dil   = eval_case_and_grad(cases[0], rd_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);
        auto ev_ero45 = eval_case_and_grad(cases[2], re_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_det,  w_l_det);

        CaseEval ev_abl2 {}, ev_rain {}, ev_plasma {};
        Float rn_abl2_det = rn_full_det * abl2_coat_cc;
        Float ta_abl2_det = taero_hot_det * abl2_coat_cc;
        if (cfg.weather_ablation) {
            dr::eval(rn_abl2_det, ta_abl2_det);
            ev_abl2 = eval_case_and_grad(cases[0], rn_abl2_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                         ta_abl2_det, w_l_det, &abl2_coat_cc);
            ev_rain = eval_case_and_grad(cases[0], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                         taero_cool_det, w_l_det, nullptr, &rain_eps_add, &rain_sig_add);
        }
        if (cfg.plasma_robust) {
            ev_plasma = eval_case_and_grad(cases[0], rn_full_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                           taero_hot_det, w_l_det, nullptr, nullptr, nullptr, &train_plasma);
        }

        const double alpha = cfg.robust_alpha;
        const std::array<double, 6> ang_l { ev_tm0.loss, ev_tm30.loss, ev_tm45.loss, ev_te0.loss, ev_te45.loss, ev_cool.loss };
        const double m_ang = *std::max_element(ang_l.begin(), ang_l.end());
        std::array<double, 6> w_ang {};
        double s_ang = 0.0;
        for (size_t k = 0; k < 6; ++k) {
            w_ang[k] = std::exp(alpha * (ang_l[k] - m_ang));
            s_ang += w_ang[k];
        }
        const double L_ang = m_ang + std::log(s_ang / 6.0) / alpha;

        std::vector<double> rob_l { ev_ero.loss, ev_tm0.loss, ev_dil.loss, ev_ero45.loss };
        size_t idx_abl2 = 0, idx_rain = 0, idx_plasma = 0;
        if (cfg.weather_ablation) {
            idx_abl2 = rob_l.size(); rob_l.push_back(ev_abl2.loss);
            idx_rain = rob_l.size(); rob_l.push_back(ev_rain.loss);
        }
        if (cfg.plasma_robust) {
            idx_plasma = rob_l.size(); rob_l.push_back(ev_plasma.loss);
        }
        const double m_rob = *std::max_element(rob_l.begin(), rob_l.end());
        std::vector<double> w_rob(rob_l.size(), 0.0);
        double s_rob = 0.0;
        for (size_t k = 0; k < rob_l.size(); ++k) {
            w_rob[k] = std::exp(alpha * (rob_l[k] - m_rob));
            s_rob += w_rob[k];
        }
        const double L_rob = m_rob + std::log(s_rob / static_cast<double>(rob_l.size())) / alpha;

        const double w_a_tot = 0.62;
        const double w_r_tot = 0.38;
        const double L_phys  = w_a_tot * L_ang + w_r_tot * L_rob;

        const Scalar c_tm0    = static_cast<Scalar>(w_a_tot * (w_ang[0] / s_ang) + w_r_tot * (w_rob[1] / s_rob));
        const Scalar c_tm30   = static_cast<Scalar>(w_a_tot * (w_ang[1] / s_ang));
        const Scalar c_tm45   = static_cast<Scalar>(w_a_tot * (w_ang[2] / s_ang));
        const Scalar c_te0    = static_cast<Scalar>(w_a_tot * (w_ang[3] / s_ang));
        const Scalar c_te45   = static_cast<Scalar>(w_a_tot * (w_ang[4] / s_ang));
        const Scalar c_cool   = static_cast<Scalar>(w_a_tot * (w_ang[5] / s_ang));
        const Scalar c_ero    = static_cast<Scalar>(w_r_tot * (w_rob[0] / s_rob));
        const Scalar c_dil    = static_cast<Scalar>(w_r_tot * (w_rob[2] / s_rob));
        const Scalar c_ero45  = static_cast<Scalar>(w_r_tot * (w_rob[3] / s_rob));
        const Scalar c_abl2   = cfg.weather_ablation ? static_cast<Scalar>(w_r_tot * (w_rob[idx_abl2] / s_rob)) : Scalar(0);
        const Scalar c_rain   = cfg.weather_ablation ? static_cast<Scalar>(w_r_tot * (w_rob[idx_rain] / s_rob)) : Scalar(0);
        const Scalar c_plasma = cfg.plasma_robust    ? static_cast<Scalar>(w_r_tot * (w_rob[idx_plasma] / s_rob)) : Scalar(0);

        std::vector<const CaseEval *> all_ev {
            &ev_tm0, &ev_tm30, &ev_tm45, &ev_te0, &ev_te45, &ev_cool, &ev_ero, &ev_dil, &ev_ero45
        };
        std::vector<Scalar> all_c {
            c_tm0, c_tm30, c_tm45, c_te0, c_te45, c_cool, c_ero, c_dil, c_ero45
        };
        std::vector<double> all_dt_drive {
            t_rec_hot - t_back_hot, t_rec_hot - t_back_hot, t_rec_hot - t_back_hot,
            t_rec_hot - t_back_hot, t_rec_hot - t_back_hot, t_rec_cool - t_back_cool,
            t_rec_hot - t_back_hot, t_rec_hot - t_back_hot, t_rec_hot - t_back_hot
        };
        std::vector<const Float *> all_rho {
            &rn_full_det, &rn_full_det, &rn_full_det, &rn_full_det, &rn_full_det,
            &rn_full_det, &re_full_det, &rd_full_det, &re_full_det
        };
        std::vector<const Float *> all_ta {
            &taero_hot_det, &taero_hot_det, &taero_hot_det, &taero_hot_det, &taero_hot_det,
            &taero_cool_det, &taero_hot_det, &taero_hot_det, &taero_hot_det
        };
        if (cfg.weather_ablation) {
            all_ev.push_back(&ev_abl2);       all_ev.push_back(&ev_rain);
            all_c.push_back(c_abl2);          all_c.push_back(c_rain);
            all_dt_drive.push_back(t_rec_hot - t_back_hot);
            all_dt_drive.push_back(t_rec_cool - t_back_cool);
            all_rho.push_back(&rn_abl2_det);  all_rho.push_back(&rn_full_det);
            all_ta.push_back(&ta_abl2_det);   all_ta.push_back(&taero_cool_det);
        }
        if (cfg.plasma_robust) {
            all_ev.push_back(&ev_plasma);
            all_c.push_back(c_plasma);
            all_dt_drive.push_back(t_rec_hot - t_back_hot);
            all_rho.push_back(&rn_full_det);
            all_ta.push_back(&taero_hot_det);
        }

        Float g_nom_full = c_tm0 * ev_tm0.grad_rho_full + c_tm30 * ev_tm30.grad_rho_full +
                           c_tm45 * ev_tm45.grad_rho_full + c_te0 * ev_te0.grad_rho_full +
                           c_te45 * ev_te45.grad_rho_full + c_cool * ev_cool.grad_rho_full;
        if (cfg.weather_ablation) {
            g_nom_full = g_nom_full + c_abl2 * (ev_abl2.grad_rho_full * abl2_coat_cc) +
                         c_rain * ev_rain.grad_rho_full;
        }
        if (cfg.plasma_robust) {
            g_nom_full = g_nom_full + c_plasma * ev_plasma.grad_rho_full;
        }
        Float g_ero_full = c_ero * ev_ero.grad_rho_full + c_ero45 * ev_ero45.grad_rho_full;
        Float g_dil_full = c_dil * ev_dil.grad_rho_full;

        Float g_eps_l  = B::zeros(n_layers);
        Float g_sige_l = B::zeros(n_layers);
        Float g_mu_l   = B::zeros(n_layers);
        Float g_sigm_l = B::zeros(n_layers);
        Float g_kap_l  = B::zeros(n_layers);
        Float g_u1_full = B::zeros(n_cells);
        for (size_t b = 0; b < all_ev.size(); ++b) {
            g_eps_l   = g_eps_l   + all_c[b] * all_ev[b]->grad_eps_l;
            g_sige_l  = g_sige_l  + all_c[b] * all_ev[b]->grad_sige_l;
            g_mu_l    = g_mu_l    + all_c[b] * all_ev[b]->grad_mu_l;
            g_sigm_l  = g_sigm_l  + all_c[b] * all_ev[b]->grad_sigm_l;
            g_kap_l   = g_kap_l   + all_c[b] * all_ev[b]->grad_kap_l;
            g_u1_full = g_u1_full + all_c[b] * static_cast<Scalar>(all_dt_drive[b]) *
                                    (all_ev[b]->grad_taero_full * coat_win_cc);
        }
        dr::eval(g_nom_full, g_ero_full, g_dil_full, g_eps_l, g_sige_l, g_mu_l, g_sigm_l, g_kap_l, g_u1_full);

        // Pull g_u1_full -> tile_stag and solve exact steady-state aero-thermal IFT adjoint L(kap) * lam_th = g_u1_tile
        Float lam_th_tile;
        {
            Float u1_leaf = dr::detach(u1_tile_det);
            dr::enable_grad(u1_leaf);
            Float u1_full_tmp = dr::gather<Float>(u1_leaf, tile_gather_idx);
            Float pull_u1     = dr::sum(u1_full_tmp * g_u1_full);
            dr::backward(pull_u1);
            Float g_u1_tile = dr::detach(dr::grad(u1_leaf));
            dr::eval(g_u1_tile);
            auto mv = [&](const Float &v) -> Float { return apply_aero_L(v, kap_tile_det); };
            lam_th_tile = ex::solve_linear_adjoint<B>(mv, g_u1_tile, true, aero_cg_cfg).solution;
            dr::eval(lam_th_tile);
        }

        // 3. Joint geometry-projection + flush skin + material-simplex + aero-thermal IFT + T_max + mass cap backward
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

        auto w_vec_att = ex::softmax_material_weights<B>(std::span<const Float>(mat_logits), tau_s);
        std::array<Float, kNumMats> w_l_att;
        for (size_t k = 0; k < kNumMats; ++k)
            w_l_att[k] = std::move(w_vec_att[k]);

        Float eps_l_att  = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(eps_cat));
        Float sige_l_att = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(sige_cat));
        Float mu_l_att   = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(mu_cat));
        Float sigm_l_att = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(sigm_cat));
        Float kap_l_att  = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(kap_cat));
        Float mass_l     = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(mass_cat));
        Float cost_l     = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(cost_cat));

        // Void-free monolithic areal mass & cost: solid active material + regime solid core matrix
        Float mass_tile  = dr::gather<Float>(mass_l, tile_layer_idx);
        Float cost_tile  = dr::gather<Float>(cost_l, tile_layer_idx);
        Float core_w     = coat_win_tile * (Scalar(1) - rn_tile_att);
        Float areal_mass = dr::sum(rn_tile_w * mass_tile + core_w * static_cast<Scalar>(core.mass_index)) *
                           inv_tile_coat_cells;
        Float areal_cost = dr::sum(rn_tile_w * cost_tile + core_w * static_cast<Scalar>(core.cost_index)) *
                           inv_tile_coat_cells;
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

        // Differentiable right-end PEC bondline & inter-ply thermo-elastic CTE compatibility regularization
        if (cfg.cte_weight > 0.0) {
            Float cte_l    = ex::mix_material_property<B>(std::span<const Float>(w_l_att), std::span<const Scalar>(cte_cat));
            Float cte_back = dr::gather<Float>(cte_l, back_layer_idx);
            Float d_pec    = (cte_back - static_cast<Scalar>(cfg.target_pec_cte)) * Scalar(0.25);
            Float d_ply    = (dr::gather<Float>(cte_l, ply_hi_idx) - dr::gather<Float>(cte_l, ply_lo_idx)) * Scalar(0.25);
            Float cte_pen  = d_pec * d_pec + Scalar(0.35) * dr::mean(d_ply * d_ply);
            reg_l          = reg_l + static_cast<Scalar>(cfg.cte_weight) * cte_pen;
        }

        // Exact explicit d(L_th)/d(w_l) holding detached (rho, T_phys) fixed (avoids double-counting FDTD grads)
        Float th_w_surr = B::zeros(1);
        for (size_t b = 0; b < all_ev.size(); ++b) {
            th_w_surr = th_w_surr + all_c[b] *
                        eval_thermal_violation_loss(*all_rho[b], *all_ta[b] + all_ev[b]->t_em_final, w_l_att);
        }

        // Exact steady-state aero-thermal IFT surrogate: -lam_th^T L(kap_tile_att) u1_det
        Float kap_tile_att = make_kap_tile(rn_tile_att, kap_l_att);
        Float aero_ift_surr = -dr::sum(lam_th_tile * apply_aero_L(u1_tile_det, kap_tile_att));

        Float surr_joint = reg_l + th_w_surr + aero_ift_surr +
                           dr::sum(re_full_att * g_ero_full) +
                           dr::sum(rn_full_att * g_nom_full) +
                           dr::sum(rd_full_att * g_dil_full) +
                           dr::sum(eps_l_att  * g_eps_l) +
                           dr::sum(sige_l_att * g_sige_l) +
                           dr::sum(mu_l_att   * g_mu_l) +
                           dr::sum(sigm_l_att * g_sigm_l) +
                           dr::sum(kap_l_att  * g_kap_l);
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
        const double th_viol = std::max({ ev_tm0.thermal_viol, ev_tm30.thermal_viol, ev_tm45.thermal_viol,
                                          ev_te0.thermal_viol, ev_te45.thermal_viol });

        const double a_tm0  = std::clamp(1.0 - ev_tm0.reflectance,  -1.0, 1.0);
        const double a_tm30 = std::clamp(1.0 - ev_tm30.reflectance, -1.0, 1.0);
        const double a_tm45 = std::clamp(1.0 - ev_tm45.reflectance, -1.0, 1.0);
        const double a_te0  = std::clamp(1.0 - ev_te0.reflectance,  -1.0, 1.0);
        const double a_te45 = std::clamp(1.0 - ev_te45.reflectance, -1.0, 1.0);
        const double a_cool = std::clamp(1.0 - ev_cool.reflectance, -1.0, 1.0);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << static_cast<double>(tau_s)
                 << "," << total_l << "," << L_phys
                 << "," << ev_ero.loss << "," << ev_tm0.loss << "," << ev_dil.loss
                 << "," << a_tm0 << "," << a_tm30 << "," << a_tm45 << "," << a_te0 << "," << a_te45
                 << "," << a_cool << "," << pk_t << "," << th_viol
                 << "," << vol_v << "," << gray_v << "," << disc_v
                 << "," << mass_v << "," << cost_v << "," << hurst_v << "," << dbox_v << "\n" << std::flush;

        if (ep == 0)
            summary.init_loss = total_l;
        if (ep + 1 == cfg.epochs) {
            summary.final_loss         = total_l;
            summary.abs_tm0            = a_tm0;
            summary.abs_tm30           = a_tm30;
            summary.abs_tm45           = a_tm45;
            summary.abs_te0            = a_te0;
            summary.abs_te45           = a_te45;
            summary.abs_tm0_cool       = a_cool;
            summary.final_vol_frac     = vol_v;
            summary.final_grayness     = gray_v;
            summary.final_discreteness = disc_v;
            summary.final_areal_mass   = mass_v;
            summary.final_areal_cost   = cost_v;
            summary.final_peak_temp    = pk_t;
            summary.final_thermal_viol = th_viol;
            summary.final_fractal_dim  = dbox_v;
        }

        if (cfg.evo_export_every > 0 && (ep % cfg.evo_export_every == 0 || ep + 1 == cfg.epochs)) {
            Float t_tot_evo = (taero_hot_det + ev_tm0.t_em_final) * coat_win_cc;
            dr::eval(t_tot_evo);
            std::vector<ex::NamedFieldRef<B>> ef {
                { "temperature", &t_tot_evo },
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

        if (ep % 5 == 0 || ep + 1 == cfg.epochs) {
            std::cout << "[study3] ep=" << std::setw(3) << ep
                      << " loss=" << std::fixed << std::setprecision(4) << total_l
                      << " A(TM0/30/45,TE0/45,cool)=" << a_tm0 << "/" << a_tm30 << "/" << a_tm45
                      << "/" << a_te0 << "/" << a_te45 << "/" << a_cool
                      << " vol=" << vol_v << " gray=" << gray_v << " disc=" << disc_v
                      << " mass=" << mass_v << " Tpk=" << std::setprecision(1) << pk_t
                      << "C viol=" << th_viol << "C\n" << std::flush;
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

    // 5. Snap every layer strictly to its argmax single catalog material (exact manufacturable void-free stack!)
    Float rn_tile_f, re_f, rn_f, rd_f;
    std::vector<size_t> layer_winner(n_layers, 0);
    std::vector<std::array<double, kNumMats>> layer_probs(n_layers);
    std::vector<Scalar> snap_eps(n_layers), snap_sige(n_layers), snap_mu(n_layers), snap_sigm(n_layers), snap_kap(n_layers);
    {
        dr::suspend_grad<Float> no_grad;
        Float raw_f = symmetrize_tile(ex::sigmoid_unit<B>(pyramid.synthesize()));
        Float rt_f  = ex::helmholtz_filter_2d(tile_grid, raw_f, r_min, helm_det_cfg);
        auto tri_f  = ex::robust_project_triplet<B>(
            rt_f, static_cast<Scalar>(beta_max_s3), Scalar(0.5), static_cast<Scalar>(cfg.delta_eta));
        rn_tile_f = apply_skin(tri_f.nominal, skin_nom_tile);
        re_f = dr::gather<Float>(apply_skin(tri_f.eroded,  skin_ero_tile), tile_gather_idx) * coat_win_cc;
        rn_f = dr::gather<Float>(rn_tile_f,                                tile_gather_idx) * coat_win_cc;
        rd_f = dr::gather<Float>(apply_skin(tri_f.dilated, skin_dil_tile), tile_gather_idx) * coat_win_cc;
        dr::eval(rn_tile_f, re_f, rn_f, rd_f);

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
            snap_sige[l]    = sige_cat[best_k];
            snap_mu[l]      = mu_cat[best_k];
            snap_sigm[l]    = sigm_cat[best_k];
            snap_kap[l]     = kap_cat[best_k];
            summary.selected_layers.push_back(catalog[best_k].name);
        }
    }

    // 6. Snapped discrete-material evaluation: aero-thermal soak + VTK + S11 + tolerance audit + Curie sweep
    Float snap_kap_l  = B::from_host(snap_kap);
    Float eps_snap_cc = dr::gather<Float>(B::from_host(snap_eps),  cell_layer_idx);
    Float sig_snap_cc = dr::gather<Float>(B::from_host(snap_sige), cell_layer_idx);
    Float mu_snap_cc  = dr::gather<Float>(B::from_host(snap_mu),   cell_layer_idx);
    Float sm_snap_cc  = dr::gather<Float>(B::from_host(snap_sigm), cell_layer_idx);
    Float kap_snap_cc = dr::gather<Float>(snap_kap_l,              cell_layer_idx);
    Float kap_tile_f  = make_kap_tile(rn_tile_f, snap_kap_l);
    std::vector<Scalar> snap_lo_tc(n_layers, Scalar(0));
    for (size_t l = 0; l < n_layers; ++l)
        snap_lo_tc[l] = (catalog[layer_winner[l]].t_curie_c < 300.0) ? Scalar(1) : Scalar(0);
    Float snap_lo_tc_cc = dr::gather<Float>(B::from_host(snap_lo_tc), cell_layer_idx);
    Float all_ones_cc   = B::ones(n_cells);
    dr::eval(eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, kap_tile_f, snap_lo_tc_cc, all_ones_cc);
    Float u1_tile_snap  = solve_aero_u1_h(kap_tile_f, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0);
    Float taero_hot_f   = build_t_aero_full(u1_tile_snap, t_rec_hot, t_back_hot);
    dr::eval(taero_hot_f);
    detail::CoreBondParams<B> snap_cb_def = active_bond.view(&snap_lo_tc_cc, &snap_lo_tc_cc);

    auto run_eval_detached = [&](const IncidentCase &c,
                                 const Float &rho_eval,
                                 const Float &eps_eval,
                                 const Float &sige_eval,
                                 const Float &mu_eval,
                                 const Float &sigm_eval,
                                 const Float &kap_eval,
                                 const Float &taero_eval,
                                 ex::TrajectoryRecorder<B> *rec_ptr,
                                 std::ofstream *s11_os,
                                 ex::SimulationState<B> *out_final,
                                 Float *out_rms,
                                 double amp_scale = 1.0,
                                 double *out_peak_e = nullptr,
                                 const Float *coat_override = nullptr,
                                 const Float *surf_eps = nullptr,
                                 const Float *surf_sig = nullptr,
                                 const PlasmaSheathFields *plasma = nullptr,
                                 const detail::CoreBondParams<B> *cb_override = nullptr,
                                 std::vector<std::array<double, kNumProbes>> *scat_probes_out = nullptr) -> std::pair<double, double> {
        dr::suspend_grad<Float> no_grad;
        const Float &active_coat = (coat_override != nullptr) ? (*coat_override) : coat_win_cc;
        const bool p_on          = (plasma != nullptr && plasma->active);
        const detail::CoreBondParams<B> *cb_ptr = (cb_override != nullptr) ? cb_override : &snap_cb_def;
        const auto &ids_c = c.is_te ? te_ids : tm_ids;
        const auto &rx_id = c.is_te ? rx_idx_te : rx_idx_tm;
        const Scalar rx_n = c.is_te ? rx_norm_te : rx_norm_tm;
        const Scalar amp_s = static_cast<Scalar>(amp_scale);
        const Scalar inv_a2 = static_cast<Scalar>(1.0 / (amp_scale * amp_scale));
        ex::SimulationState<B> y = c.is_te ? y0_te.detach() : y0_tm.detach();
        Float sq_acc             = B::zeros(n_cells);
        double refl_acc          = 0.0;
        double peak_e_val        = 0.0;
        if (scat_probes_out != nullptr)
            scat_probes_out->resize(cfg.steps);

        if (rec_ptr != nullptr)
            rec_ptr->record_step(0, 0.0, y);

        for (size_t s = 0; s < cfg.steps; ++s) {
            const double t_now = static_cast<double>(s) * dt_d;
            const Float &f0    = y.field(ids_c.f0);
            Float scat         = dr::gather<Float>(f0, rx_id) - amp_s * c.free_rx[s];
            Float r_step       = dr::sum(scat * scat) * rx_n * dt_s * c.inv_pec_energy * inv_a2;
            dr::eval(r_step);
            refl_acc += static_cast<double>(r_step[0]);

            if (s11_os != nullptr || scat_probes_out != nullptr) {
                Float pr_val = dr::gather<Float>(f0, probe_idx);
                dr::eval(pr_val);
                auto pr_h = B::to_host(pr_val);
                if (scat_probes_out != nullptr) {
                    for (size_t p = 0; p < kNumProbes; ++p)
                        (*scat_probes_out)[s][p] = static_cast<double>(pr_h[p]) - amp_scale * c.free_probes[s][p];
                }
                if (s11_os != nullptr) {
                    (*s11_os) << c.name << "," << s << "," << t_now;
                    for (size_t p = 0; p < kNumProbes; ++p)
                        (*s11_os) << "," << (static_cast<double>(pr_h[p]) - amp_scale * c.free_probes[s][p]);
                    for (size_t p = 0; p < kNumProbes; ++p)
                        (*s11_os) << "," << (amp_scale * c.pec_scat_probes[s][p]);
                    (*s11_os) << "\n";
                }
            }

            Scalar t_cur = static_cast<Scalar>(t_now);
            Float src    = detail::eval_oblique_source<B>(c.beam, t_cur + Scalar(0.5) * dt_s,
                                                          cfg.broadband_pulse, amp_scale, f0_run);
            y = c.is_te
                    ? detail::step_coupled_te_magnetic_thermal<B>(
                          y, dt_s, stag, pml_cc, pml_fx, pml_fy, rho_eval, active_coat,
                          eps_eval, sige_eval, mu_eval, sigm_eval, kap_eval, taero_eval, src, te_ids, mat,
                          &non_pec_fx, &non_pec_fy, &non_pec_cc, surf_eps, surf_sig,
                          p_on ? &plasma->wp2_fy : nullptr, p_on ? &plasma->nu_fy : nullptr,
                          p_on ? &plasma->wp2_fx : nullptr, p_on ? &plasma->nu_fx : nullptr, cb_ptr)
                    : detail::step_coupled_tm_magnetic_thermal<B>(
                          y, dt_s, stag, pml_fx, pml_fy, pml_v, rho_eval, active_coat,
                          eps_eval, sige_eval, mu_eval, sigm_eval, kap_eval, taero_eval, src, tm_ids, mat,
                          &non_pec_v, &non_pec_cc, surf_eps, surf_sig,
                          p_on ? &plasma->wp2_v : nullptr, p_on ? &plasma->nu_v : nullptr, cb_ptr);
            y.eval();
            if (out_peak_e != nullptr) {
                Float em = dr::max(dr::abs(y.field(ids_c.f0)) * coat_win_cc);
                dr::eval(em);
                peak_e_val = std::max(peak_e_val, static_cast<double>(em[0]));
            }
            if (out_rms != nullptr) {
                sq_acc = sq_acc + y.field(ids_c.f0) * y.field(ids_c.f0);
                dr::eval(sq_acc);
            }
            if (rec_ptr != nullptr)
                rec_ptr->record_step(s + 1, static_cast<double>(s + 1) * dt_d, y);
        }

        Float t_phys_f = (taero_eval + y.field(ids_c.temp)) * coat_win_cc;
        Float t_pk     = dr::max(t_phys_f);
        dr::eval(t_pk);
        if (out_peak_e != nullptr)
            *out_peak_e = peak_e_val;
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
             << ",\"t_rec_hot\":" << t_rec_hot << ",\"t_back_hot\":" << t_back_hot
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

    std::vector<std::array<double, kNumProbes>> opt_tm0_probes;
    std::array<double, 5> snap_abs_nom {}, snap_tpk_nom {};
    for (size_t ci = 0; ci < cases.size(); ++ci) {
        auto [ab, tp] = run_eval_detached(
            cases[ci], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, taero_hot_f,
            (ci == 0) ? &recorder : nullptr,
            &s11_csv,
            (ci == 0) ? &y_final_tm0 : nullptr,
            (ci == 0) ? &ez_rms_tm0 : ((ci == 2) ? &ez_rms_tm45 : nullptr),
            1.0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
            (ci == 0) ? &opt_tm0_probes : nullptr);
        snap_abs_nom[ci] = ab;
        snap_tpk_nom[ci] = tp;
    }
    s11_csv.close();
    (void) recorder.finish();

    // Export run metadata CSV (`study3_meta.csv`) for metadata-driven plotting & cross-track tracking
    {
        std::ofstream mcsv(study_dir / "study3_meta.csv", std::ios::trunc);
        EXIGENCE_CHECK(mcsv.is_open(), "Failed to open study3_meta.csv");
        mcsv << "key,value\n"
             << "version_tag," << (cfg.version_tag.empty() ? cfg.profile_id : cfg.version_tag) << "\n"
             << "profile_id," << cfg.profile_id << "\n"
             << "carrier_f0," << f0_run << "\n"
             << "nx," << nx << "\n"
             << "ny," << ny << "\n"
             << "coat_min_x," << coat_min_x << "\n"
             << "coat_max_x," << coat_max_x << "\n"
             << "d_lam0," << ((coat_max_x - coat_min_x) * f0_run) << "\n"
             << "core_name," << core.name << "\n"
             << "core_eps_r," << core.eps_r << "\n"
             << "substrate," << active_sub.name << "\n"
             << "adhesive," << active_adh.id << "\n"
             << "adhesive_label," << active_adh.label << "\n"
             << "mass_limit," << cfg.mass_limit << "\n"
             << "t_rec_hot," << t_rec_hot << "\n"
             << "t_back_hot," << t_back_hot << "\n"
             << "ref_freq_ghz," << cfg.ref_freq_ghz << "\n"
             << "rad_emissivity," << cfg.rad_emissivity << "\n";
        for (size_t k = 0; k < kNumMats; ++k)
            mcsv << "mat_" << k << "," << catalog[k].name << "\n";
    }

    // Total physical temperature field at hot Mach 2.5 TM 0 deg (deg C)
    Float t_phys_final = (taero_hot_f + y_final_tm0.field(tm_ids.temp)) * coat_win_cc;
    dr::eval(t_phys_final);

    // Export layer assignment table (`study3_layers.csv`) with exact per-layer peak physical temperature
    {
        auto rn_h    = B::to_host(rn_f);
        auto cx_h    = B::to_host(stag.cc_x());
        auto lid_h   = B::to_host(Float(cell_layer_idx));
        auto tp_h    = B::to_host(t_phys_final);
        std::vector<double> layer_fill_sum(n_layers, 0.0);
        std::vector<double> layer_tpk(n_layers, 0.0);
        std::vector<size_t> layer_cnt(n_layers, 0);
        for (size_t i = 0; i < n_cells; ++i) {
            double xv = static_cast<double>(cx_h[i]);
            if (xv >= coat_min_x && xv < coat_max_x) {
                size_t l = static_cast<size_t>(std::llround(static_cast<double>(lid_h[i])));
                if (l < n_layers) {
                    layer_fill_sum[l] += static_cast<double>(rn_h[i]);
                    layer_tpk[l] = std::max(layer_tpk[l], static_cast<double>(tp_h[i]));
                    layer_cnt[l] += 1;
                }
            }
        }

        std::ofstream lcsv(study_dir / "study3_layers.csv", std::ios::trunc);
        EXIGENCE_CHECK(lcsv.is_open(), "Failed to open study3_layers.csv");
        lcsv << "layer,x_min,x_max,material,eps_r,sigma,mu_r,sigma_m,kappa,mass_index,cost_index,"
             << "t_max_c,t_curie_c,cte_ppm,fill_frac,peak_temp_c";
        for (size_t k = 0; k < kNumMats; ++k)
            lcsv << ",p_" << catalog[k].name;
        lcsv << "\n" << std::setprecision(8);
        for (size_t l = 0; l < n_layers; ++l) {
            const auto &m = catalog[layer_winner[l]];
            double ffrac  = (layer_cnt[l] > 0) ? (layer_fill_sum[l] / static_cast<double>(layer_cnt[l])) : 0.0;
            lcsv << l << "," << (coat_min_x + static_cast<double>(l) * layer_thick)
                 << "," << (coat_min_x + static_cast<double>(l + 1) * layer_thick)
                 << "," << m.name << "," << m.eps_r << "," << m.sigma << "," << m.mu_r << "," << m.sigma_m
                 << "," << m.kappa << "," << m.mass_index << "," << m.cost_index
                 << "," << m.t_max_c << "," << m.t_curie_c << "," << m.cte_ppm
                 << "," << ffrac << "," << layer_tpk[l]
                 << "," << layer_probs[l][0] << "," << layer_probs[l][1]
                 << "," << layer_probs[l][2] << "," << layer_probs[l][3]
                 << "," << layer_probs[l][4] << "," << layer_probs[l][5] << "\n";
        }
    }

    // Tolerance audit on strictly-snapped discrete stack at hot Mach 2.5: eroded, dilated, and +/-10% drift
    Float eps_lo = Scalar(1) + Scalar(0.90) * (eps_snap_cc - Scalar(1));
    Float eps_hi = Scalar(1) + Scalar(1.10) * (eps_snap_cc - Scalar(1));
    Float sig_lo = Scalar(0.90) * sig_snap_cc;
    Float sig_hi = Scalar(1.10) * sig_snap_cc;
    Float mu_lo  = Scalar(1) + Scalar(0.90) * (mu_snap_cc - Scalar(1));
    Float mu_hi  = Scalar(1) + Scalar(1.10) * (mu_snap_cc - Scalar(1));
    Float sm_lo  = Scalar(0.90) * sm_snap_cc;
    Float sm_hi  = Scalar(1.10) * sm_snap_cc;
    dr::eval(eps_lo, eps_hi, sig_lo, sig_hi, mu_lo, mu_hi, sm_lo, sm_hi);

    std::ofstream tol_csv(study_dir / "study3_tolerance_audit.csv", std::ios::trunc);
    EXIGENCE_CHECK(tol_csv.is_open(), "Failed to open study3_tolerance_audit.csv");
    tol_csv << "variant,case,absorption,peak_temp\n" << std::setprecision(8);

    for (size_t ci = 0; ci < cases.size(); ++ci)
        tol_csv << "nominal," << cases[ci].name << "," << snap_abs_nom[ci] << "," << snap_tpk_nom[ci] << "\n";

    auto audit_variant = [&](const std::string &vname, const Float &r_eval,
                             const Float &e_eval, const Float &s_eval,
                             const Float &m_eval, const Float &sm_eval) -> double {
        double tm0_abs = 0.0;
        for (size_t ci = 0; ci < cases.size(); ++ci) {
            auto [ab, tp] = run_eval_detached(
                cases[ci], r_eval, e_eval, s_eval, m_eval, sm_eval, kap_snap_cc, taero_hot_f,
                nullptr, nullptr, nullptr, nullptr);
            tol_csv << vname << "," << cases[ci].name << "," << ab << "," << tp << "\n";
            if (ci == 0)
                tm0_abs = ab;
        }
        return tm0_abs;
    };

    summary.snapped_abs_tm0     = snap_abs_nom[0];
    summary.snapped_abs_eroded  = audit_variant("eroded",   re_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc);
    summary.snapped_abs_dilated = audit_variant("dilated",  rd_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc);
    summary.snapped_abs_mat_lo  = audit_variant("mat_-10%", rn_f, eps_lo,      sig_lo,      mu_lo,      sm_lo);
    summary.snapped_abs_mat_hi  = audit_variant("mat_+10%", rn_f, eps_hi,      sig_hi,      mu_hi,      sm_hi);
    tol_csv.close();

    // 7. Thermal & Curie-cliff flight-envelope sweep (T_rec = 25 -> 450 C) + High-Amplitude HPM stress audit
    {
        // Ferrite control stack on identical geometry: [Quartz_Polyimide | SiC_f_SiO2 | NiZn_Ferrite x ...]
        std::vector<size_t> ctrl_layers(n_layers, kNumMats - 1);
        ctrl_layers[0] = 1;
        if (n_layers >= 3) ctrl_layers[1] = 2;
        std::vector<Scalar> ce(n_layers), cs(n_layers), cm(n_layers), csm(n_layers), ck(n_layers);
        for (size_t l = 0; l < n_layers; ++l) {
            ce[l]  = eps_cat[ctrl_layers[l]];
            cs[l]  = sige_cat[ctrl_layers[l]];
            cm[l]  = mu_cat[ctrl_layers[l]];
            csm[l] = sigm_cat[ctrl_layers[l]];
            ck[l]  = kap_cat[ctrl_layers[l]];
        }
        Float ck_l      = B::from_host(ck);
        Float ce_cc     = dr::gather<Float>(B::from_host(ce),  cell_layer_idx);
        Float cs_cc     = dr::gather<Float>(B::from_host(cs),  cell_layer_idx);
        Float cm_cc     = dr::gather<Float>(B::from_host(cm),  cell_layer_idx);
        Float csm_cc    = dr::gather<Float>(B::from_host(csm), cell_layer_idx);
        Float ck_cc     = dr::gather<Float>(ck_l,              cell_layer_idx);
        Float ck_tile   = make_kap_tile(rn_tile_f, ck_l);
        dr::eval(ce_cc, cs_cc, cm_cc, csm_cc, ck_cc, ck_tile);
        Float u1_ctrl   = solve_aero_u1(ck_tile);

        const std::array<std::pair<double, double>, 7> sweep_pts {{
            {  25.0,  25.0 },
            { 100.0,  60.0 },
            { 180.0, 100.0 },
            { 240.0, 130.0 },
            { 310.0, 160.0 },
            { 380.0, 195.0 },
            { 450.0, 230.0 },
        }};

        std::ofstream sw_csv(study_dir / "study3_thermal_sweep.csv", std::ios::trunc);
        EXIGENCE_CHECK(sw_csv.is_open(), "Failed to open study3_thermal_sweep.csv");
        sw_csv << "design,t_rec_c,t_back_c,abs_tm0,abs_tm45,peak_temp_c,max_viol_c,ferro_order_min\n"
               << std::setprecision(6);

        auto eval_sweep_design = [&](const std::string &dname,
                                     const std::vector<size_t> &lw,
                                     const Float &e_cc, const Float &s_cc,
                                     const Float &m_cc, const Float &sm_cc,
                                     const Float &k_cc, const Float &u1_t) {
            std::vector<Scalar> tm_vec(n_layers), ltc_vec(n_layers, Scalar(0));
            bool has_ferro = false;
            for (size_t l = 0; l < n_layers; ++l) {
                tm_vec[l] = tmax_cat[lw[l]];
                if (catalog[lw[l]].t_curie_c < 300.0) {
                    ltc_vec[l] = Scalar(1);
                    has_ferro  = true;
                }
            }
            Float tmax_cc_d = dr::gather<Float>(B::from_host(tm_vec),  cell_layer_idx);
            Float ltc_cc_d  = dr::gather<Float>(B::from_host(ltc_vec), cell_layer_idx);
            dr::eval(tmax_cc_d, ltc_cc_d);
            auto cb_d       = active_bond.view(&ltc_cc_d, &ltc_cc_d);

            for (const auto &[tr, tb] : sweep_pts) {
                Float ta_f = build_t_aero_full(u1_t, tr, tb);
                dr::eval(ta_f);
                ex::SimulationState<B> yf0 = y0_tm.detach();
                auto [a0, tp0] = run_eval_detached(
                    cases[0], rn_f, e_cc, s_cc, m_cc, sm_cc, k_cc, ta_f, nullptr, nullptr, &yf0, nullptr,
                    1.0, nullptr, nullptr, nullptr, nullptr, nullptr, &cb_d);
                auto [a45, tp45] = run_eval_detached(
                    cases[2], rn_f, e_cc, s_cc, m_cc, sm_cc, k_cc, ta_f, nullptr, nullptr, nullptr, nullptr,
                    1.0, nullptr, nullptr, nullptr, nullptr, nullptr, &cb_d);
                Float t_tot_s = (ta_f + yf0.field(tm_ids.temp)) * coat_win_cc;
                Float v_s     = dr::max(rn_f * dr::maximum(Float(Scalar(0)), t_tot_s - tmax_cc_d));
                double f_min  = 1.0;
                if (has_ferro) {
                    Float arg_f  = dr::clip((t_tot_s - static_cast<Scalar>(detail::kCurieTempC)) *
                                            static_cast<Scalar>(1.0 / detail::kCurieWidthC),
                                            Float(Scalar(-40)), Float(Scalar(40)));
                    Float fm_cc  = dr::rcp(Scalar(1) + dr::exp(arg_f));
                    Float is_mag = dr::select((m_cc > Scalar(1.01)) & (rn_f > Scalar(0.5)), fm_cc, Float(Scalar(1)));
                    Float fmin_v = dr::min(is_mag);
                    dr::eval(v_s, fmin_v);
                    f_min = static_cast<double>(fmin_v[0]);
                } else {
                    dr::eval(v_s);
                }
                sw_csv << dname << "," << tr << "," << tb << "," << a0 << "," << a45 << ","
                       << std::max(tp0, tp45) << "," << static_cast<double>(v_s[0]) << "," << f_min << "\n";
            }
        };

        eval_sweep_design("optimized",       layer_winner, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, u1_tile_snap);
        eval_sweep_design("ferrite_control", ctrl_layers,  ce_cc,       cs_cc,       cm_cc,      csm_cc,     ck_cc,       u1_ctrl);
        sw_csv.close();

        // High-Amplitude / HPM Radar Stress Audit (amp_scale = 0.5x, 1.0x, 2.0x, 3.0x -> 0.25x to 9x power!)
        std::ofstream amp_csv(study_dir / "study3_amplitude_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(amp_csv.is_open(), "Failed to open study3_amplitude_audit.csv");
        amp_csv << "design,amp_scale,power_scale,abs_tm0,abs_tm45,peak_e_field,peak_dt_em_c,peak_temp_c,max_viol_c\n"
                << std::setprecision(6);

        auto eval_amp = [&](const std::string &dname,
                            const std::vector<size_t> &lw,
                            const Float &e_cc, const Float &s_cc,
                            const Float &m_cc, const Float &sm_cc,
                            const Float &k_cc, const Float &u1_t,
                            double tr_amp, double tb_amp) {
            std::vector<Scalar> tm_vec(n_layers), ltc_vec(n_layers, Scalar(0));
            for (size_t l = 0; l < n_layers; ++l) {
                tm_vec[l]  = tmax_cat[lw[l]];
                ltc_vec[l] = (catalog[lw[l]].t_curie_c < 300.0) ? Scalar(1) : Scalar(0);
            }
            Float tmax_cc_d = dr::gather<Float>(B::from_host(tm_vec),  cell_layer_idx);
            Float ltc_cc_d  = dr::gather<Float>(B::from_host(ltc_vec), cell_layer_idx);
            Float ta_f      = build_t_aero_full(u1_t, tr_amp, tb_amp);
            dr::eval(tmax_cc_d, ltc_cc_d, ta_f);
            auto cb_d       = active_bond.view(&ltc_cc_d, &ltc_cc_d);

            for (double as : { 0.5, 1.0, 2.0, 3.0 }) {
                ex::SimulationState<B> yf0 = y0_tm.detach();
                double pk_e = 0.0;
                auto [a0, tp0] = run_eval_detached(
                    cases[0], rn_f, e_cc, s_cc, m_cc, sm_cc, k_cc, ta_f, nullptr, nullptr, &yf0, nullptr, as, &pk_e,
                    nullptr, nullptr, nullptr, nullptr, &cb_d);
                auto [a45, tp45] = run_eval_detached(
                    cases[2], rn_f, e_cc, s_cc, m_cc, sm_cc, k_cc, ta_f, nullptr, nullptr, nullptr, nullptr, as, nullptr,
                    nullptr, nullptr, nullptr, nullptr, &cb_d);
                Float dt_em_pk = dr::max(yf0.field(tm_ids.temp) * coat_win_cc);
                Float t_tot_s  = (ta_f + yf0.field(tm_ids.temp)) * coat_win_cc;
                Float v_s      = dr::max(rn_f * dr::maximum(Float(Scalar(0)), t_tot_s - tmax_cc_d));
                dr::eval(dt_em_pk, v_s);
                amp_csv << dname << "," << as << "," << (as * as) << "," << a0 << "," << a45 << ","
                        << pk_e << "," << static_cast<double>(dt_em_pk[0]) << ","
                        << std::max(tp0, tp45) << "," << static_cast<double>(v_s[0]) << "\n";
            }
        };

        eval_amp("optimized_hot",      layer_winner, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, u1_tile_snap, t_rec_hot, t_back_hot);
        eval_amp("ferrite_near_curie", ctrl_layers,  ce_cc,       cs_cc,       cm_cc,      csm_cc,     ck_cc,       u1_ctrl,      180.0,     100.0);
        amp_csv.close();

        // 8. Directional Air-Friction Ablation & Dynamic Weather Fouling Audit (8 states x 5 angles/pols = 40 tests)
        std::ofstream wa_csv(study_dir / "study3_weather_ablation_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(wa_csv.is_open(), "Failed to open study3_weather_ablation_audit.csv");
        wa_csv << "scenario,category,param,case,absorption,peak_temp_c\n" << std::setprecision(6);

        Float ta_cool_f = build_t_aero_full(u1_tile_snap, 25.0, 25.0);
        dr::eval(ta_cool_f);

        auto run_wa = [&](const std::string &scen, const std::string &cat, double param,
                          const Float &rho_m, const Float &coat_m, const Float &ta_m,
                          double d_eps, double d_sig) {
            Float se = surf_film_cc * static_cast<Scalar>(d_eps);
            Float ss = surf_film_cc * static_cast<Scalar>(d_sig);
            const bool has_film = (d_eps > 0.0 || d_sig > 0.0);
            if (has_film)
                dr::eval(se, ss);
            for (size_t ci = 0; ci < cases.size(); ++ci) {
                auto [ab, tp] = run_eval_detached(
                    cases[ci], rho_m, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, ta_m,
                    nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, &coat_m,
                    has_film ? &se : nullptr, has_film ? &ss : nullptr);
                wa_csv << scen << "," << cat << "," << param << "," << cases[ci].name << ","
                       << ab << "," << tp << "\n";
            }
        };

        // Progressive front-face air-friction ablation (0 -> 3 cells = 0 -> 0.203 lambda_0)
        run_wa("clean",          "ablation", 0.0, rn_f,                coat_win_cc,  taero_hot_f,                 0.0, 0.0);
        run_wa("abl_1cell",      "ablation", 1.0, rn_f * abl1_coat_cc, abl1_coat_cc, taero_hot_f * abl1_coat_cc,  0.0, 0.0);
        run_wa("abl_2cell",      "ablation", 2.0, rn_f * abl2_coat_cc, abl2_coat_cc, taero_hot_f * abl2_coat_cc,  0.0, 0.0);
        run_wa("abl_3cell",      "ablation", 3.0, rn_f * abl3_coat_cc, abl3_coat_cc, taero_hot_f * abl3_coat_cc,  0.0, 0.0);
        // Dynamic weather & surface contamination (effective-medium thin films on 1 outer surface cell)
        run_wa("dirty_dust",     "weather",  1.0, rn_f, coat_win_cc, taero_hot_f, 0.9, 0.2); // 0.5 mm dry desert silica
        run_wa("wet_rain",       "weather",  2.0, rn_f, coat_win_cc, ta_cool_f,   4.2, 3.8); // 0.15 mm freshwater rain
        run_wa("dirty_mud_soot", "weather",  3.0, rn_f, coat_win_cc, ta_cool_f,   3.0, 6.0); // 0.4 mm wet mud + jet soot
        run_wa("wet_salt",       "weather",  4.0, rn_f, coat_win_cc, ta_cool_f,   5.6, 9.5); // 0.20 mm maritime seawater
        wa_csv.close();

        // 9. US Standard Atmosphere (0-42 km) + High-Altitude Collisional Drude Plasma Boundary-Layer Audit
        {
            std::ofstream atm_csv(study_dir / "study3_atmosphere_plasma_audit.csv", std::ios::trunc);
            EXIGENCE_CHECK(atm_csv.is_open(), "Failed to open study3_atmosphere_plasma_audit.csv");
            atm_csv << "category,label,alt_km,mach,t_atm_c,p_kpa,rho_rel,dp_burst_kpa,t_rec_c,t_back_c,"
                    << "h_aero,fp_f0,nu_w0,case,absorption,peak_temp_c,max_viol_c\n"
                    << std::setprecision(6);

            std::vector<Scalar> tm_opt_vec(n_layers);
            for (size_t l = 0; l < n_layers; ++l)
                tm_opt_vec[l] = tmax_cat[layer_winner[l]];
            Float tmax_opt_cc = dr::gather<Float>(B::from_host(tm_opt_vec), cell_layer_idx);
            dr::eval(tmax_opt_cc);

            struct FlightLayerPoint {
                const char *label;
                double alt_km;
                double mach;
                double t_back_c;
                double fp_f0;
                double nu_w0;
            };
            const std::array<FlightLayerPoint, 5> flight_pts {{
                { "0km_SeaLevel_M0.8",      0.0, 0.8,  35.0, 0.00, 1.00 },
                { "3km_Troposphere_M1.6",   3.0, 1.6,  75.0, 0.00, 0.85 },
                { "11km_Tropopause_M2.4",  11.0, 2.4, 100.0, 0.05, 0.80 },
                { "25km_Stratosphere_M3.5",25.0, 3.5, 210.0, 0.35, 0.20 },
                { "42km_Stratopause_M4.8", 42.0, 4.8, 320.0, 0.65, 0.04 },
            }};
            // Anchor h_aero scaling so 25 km, M=3.5 (rho_rel=0.03270) equals cfg.h_aero_conv
            const double rho_ref_25km = detail::isa_standard_atmosphere(25.0).rho_rel;
            const std::array<size_t, 3> probe_cases { 0, 2, 3 }; // TM 0, TM 45, TE 0

            for (const auto &fp : flight_pts) {
                auto isa        = detail::isa_standard_atmosphere(fp.alt_km);
                double t_rec_c  = detail::aero_recovery_temp_c(isa.t_atm_c, fp.mach);
                double dp_kpa   = std::max(0.0, 101.325 - isa.p_kpa);
                // Turbulent convective coeff scales ~ sqrt(rho) * M^1.2 (capped to keep low-alt laminar/turbulent realistic)
                double h_alt    = std::clamp(
                    cfg.h_aero_conv * std::sqrt(isa.rho_rel / std::max(1e-9, rho_ref_25km)) *
                        std::pow(fp.mach / 3.5, 1.2),
                    0.003, 0.060);
                Float u1_alt    = solve_aero_u1_h(kap_tile_f, h_alt, t_rec_c, fp.t_back_c, isa.t_atm_c);
                Float ta_alt    = build_t_aero_full(u1_alt, t_rec_c, fp.t_back_c);
                dr::eval(ta_alt);
                auto ps         = build_plasma_sheath(fp.fp_f0, fp.nu_w0);

                for (size_t ci : probe_cases) {
                    ex::SimulationState<B> yf_c = cases[ci].is_te ? y0_te.detach() : y0_tm.detach();
                    auto [ab, tp] = run_eval_detached(
                        cases[ci], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, ta_alt,
                        nullptr, nullptr, &yf_c, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr,
                        ps.active ? &ps : nullptr);
                    const auto &ids_c = cases[ci].is_te ? te_ids : tm_ids;
                    Float t_tot_a     = (ta_alt + yf_c.field(ids_c.temp)) * coat_win_cc;
                    Float v_a         = dr::max(rn_f * dr::maximum(Float(Scalar(0)), t_tot_a - tmax_opt_cc));
                    dr::eval(v_a);
                    atm_csv << "altitude," << fp.label << "," << fp.alt_km << "," << fp.mach << ","
                            << isa.t_atm_c << "," << isa.p_kpa << "," << isa.rho_rel << "," << dp_kpa << ","
                            << t_rec_c << "," << fp.t_back_c << "," << h_alt << "," << fp.fp_f0 << ","
                            << fp.nu_w0 << "," << cases[ci].name << "," << ab << "," << tp << ","
                            << static_cast<double>(v_a[0]) << "\n";
                }
            }

            // Dedicated ADE-FDTD Drude Plasma Density Sweep (fp/f0 = 0.0 -> 1.0) in collisional vs rarefied regimes
            const std::array<std::pair<const char *, double>, 2> p_regimes {{
                { "plasma_collisional", 0.25 }, // ~25 km stratosphere collisional plasma
                { "plasma_rarefied",    0.04 }, // ~42 km upper stratosphere low-collision plasma
            }};
            for (const auto &[rname, nu_r] : p_regimes) {
                for (double fp_r : { 0.0, 0.2, 0.4, 0.6, 0.8, 1.0 }) {
                    auto ps = build_plasma_sheath(fp_r, nu_r);
                    std::ostringstream lbl;
                    lbl << rname << "_fp" << std::fixed << std::setprecision(1) << fp_r;
                    for (size_t ci : probe_cases) {
                        auto [ab, tp] = run_eval_detached(
                            cases[ci], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc,
                            taero_hot_f, nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr,
                            nullptr, ps.active ? &ps : nullptr);
                        atm_csv << rname << "," << lbl.str() << "," << (nu_r > 0.1 ? 25.0 : 42.0) << ",3.5,"
                                << -51.5 << "," << (nu_r > 0.1 ? 2.55 : 0.22) << ",0.0327,98.78,"
                                << t_rec_hot << "," << t_back_hot << "," << cfg.h_aero_conv << ","
                                << fp_r << "," << nu_r << "," << cases[ci].name << "," << ab << "," << tp << ",0\n";
                    }
                }
            }
            atm_csv.close();
        }

        // 10. Right-End PEC Backplate Metal Adhesion & Thermo-Elastic CTE Compatibility Audit
        {
            const auto &metals = substrate_catalog();
            struct ThermalRegime {
                const char *name;
                double t_back_c;
            };
            const std::array<ThermalRegime, 3> regimes {{
                { "subsonic_0km_T35C",   35.0 },
                { "mach35_25km_T210C",  210.0 },
                { "mach48_42km_T320C",  320.0 },
            }};

            std::ofstream pec_csv(study_dir / "study3_pec_adhesion_audit.csv", std::ios::trunc);
            EXIGENCE_CHECK(pec_csv.is_open(), "Failed to open study3_pec_adhesion_audit.csv");
            pec_csv << "design,metal,regime,back_ply_mat,ply_cte_ppm,metal_cte_ppm,delta_cte_ppm,"
                    << "t_back_c,dt_cycle_k,mismatch_strain_ppm,shear_stress_mpa,tau_allow_mpa,"
                    << "safety_factor,metal_tmax_c,thermal_margin_c,density_gcc,status,bond_method\n"
                    << std::setprecision(6);

            const auto &opt_back = catalog[layer_winner[n_layers - 1]];
            const auto &ref_back = ceramic_hightemp_catalog()[3]; // SiC_CMC ceramic baseline (CTE = 4.2 ppm/K)
            const std::array<std::pair<const char *, const MaterialCatalogEntry *>, 2> designs {{
                { "optimized_v9",     &opt_back },
                { "sic_cmc_baseline", &ref_back },
            }};
            constexpr double kNuBond = 0.30;
            constexpr double kEtaLag = 3.0; // Volkersen tile-edge shear-lag factor sqrt(t_coat / t_bond)

            for (const auto &[dname, ply] : designs) {
                for (const auto &m : metals) {
                    for (const auto &reg : regimes) {
                        const double dt_cyc     = std::max(15.0, reg.t_back_c - 20.0);
                        const double d_cte      = std::abs(ply->cte_ppm - m.cte_ppm);
                        const double eps_ppm    = d_cte * dt_cyc;
                        const double g_eff_mpa  = (m.e_bond_eff_gpa * 1000.0) / (2.0 * (1.0 + kNuBond));
                        const double tau_mpa    = g_eff_mpa * (eps_ppm * 1e-6) * kEtaLag;
                        const double sf         = m.tau_allow_mpa / std::max(1e-6, tau_mpa);
                        const double t_lim_eff  = std::min(m.tmax_c, m.t_bond_max_c);
                        const double t_margin   = t_lim_eff - reg.t_back_c;
                        const char *status      = "PASS";
                        if (t_margin < 0.0)
                            status = "THERMAL_FAIL";
                        else if (sf < 1.0)
                            status = "BOND_FAIL";
                        else if (sf < 1.5)
                            status = "MARGINAL";

                        pec_csv << dname << "," << m.name << "," << reg.name << "," << ply->name << ","
                                << ply->cte_ppm << "," << m.cte_ppm << "," << d_cte << ","
                                << reg.t_back_c << "," << dt_cyc << "," << eps_ppm << ","
                                << tau_mpa << "," << m.tau_allow_mpa << "," << sf << ","
                                << m.tmax_c << "," << t_margin << "," << m.density_gcc << ","
                                << status << "," << m.bond_method << "\n";
                    }
                }
            }
            pec_csv.close();
        }

        // 11. In-Solver 4-Baseline Benchmark Suite & Exact Rozanov Causality Thickness-Bandwidth Efficiency
        //     Compares identical-thickness, identical-grid configurations:
        //       (1) optimized periodic stack, (2) flat planar ply-averaged cascade,
        //       (3) best homogeneous Dallenbach slab, (4) classical 3-sheet graded Jaumann absorber.
        if (cfg.run_benchmarks) {
            const double d_lam0        = (coat_max_x - coat_min_x) * f0_run;
            const double lam0_mm       = 299.792458 / std::max(0.1, cfg.ref_freq_ghz);
            const double d_mm_ref      = d_lam0 * lam0_mm;
            summary.d_lam0             = d_lam0;
            summary.d_mm_ref           = d_mm_ref;
            summary.areal_mass_kgm2    = summary.final_areal_mass * d_mm_ref;

            constexpr size_t kNumFreqBins = 65;
            std::array<double, kNumFreqBins> fn_bins {};
            for (size_t fi = 0; fi < kNumFreqBins; ++fi)
                fn_bins[fi] = 0.46 + (1.54 - 0.46) * static_cast<double>(fi) / static_cast<double>(kNumFreqBins - 1);

            // Precompute bare-PEC probe DFT power across the 65 normalized frequency bins
            std::array<double, kNumFreqBins> p_pec_bins {};
            double p_pec_max = 1e-30;
            for (size_t fi = 0; fi < kNumFreqBins; ++fi) {
                const double w = 2.0 * std::numbers::pi * (fn_bins[fi] * f0_run);
                double psum    = 0.0;
                for (size_t p = 0; p < kNumProbes; ++p) {
                    double re = 0.0, im = 0.0;
                    for (size_t s = 0; s < cfg.steps; ++s) {
                        const double ang = w * (static_cast<double>(s) * dt_d);
                        const double v   = cases[0].pec_scat_probes[s][p];
                        re += v * std::cos(ang);
                        im -= v * std::sin(ang);
                    }
                    psum += re * re + im * im;
                }
                p_pec_bins[fi] = std::max(1e-30, psum);
                p_pec_max      = std::max(p_pec_max, p_pec_bins[fi]);
            }

            struct SpectralStats {
                double s11_min_db      = 0.0;
                double s11_mean_db     = 0.0;
                double pct_band_10db   = 0.0;
                double fbw_10db_pct    = 0.0;
                double d_rozanov_lam0  = 0.0;
                double rozanov_eff_pct = 0.0;
                std::array<double, kNumFreqBins> s11_db {};
            };

            auto compute_spectral_stats = [&](const std::vector<std::array<double, kNumProbes>> &scat_pr,
                                              double mu_s_eff) -> SpectralStats {
                SpectralStats st;
                st.s11_min_db = 10.0;
                double sum_db = 0.0;
                size_t cnt_b  = 0;
                size_t cnt_10 = 0;
                std::array<double, kNumFreqBins> abs_ln_r {};
                std::array<bool, kNumFreqBins> active_b {};

                for (size_t fi = 0; fi < kNumFreqBins; ++fi) {
                    const double w = 2.0 * std::numbers::pi * (fn_bins[fi] * f0_run);
                    double psum    = 0.0;
                    for (size_t p = 0; p < kNumProbes; ++p) {
                        double re = 0.0, im = 0.0;
                        for (size_t s = 0; s < cfg.steps; ++s) {
                            const double ang = w * (static_cast<double>(s) * dt_d);
                            const double v   = scat_pr[s][p];
                            re += v * std::cos(ang);
                            im -= v * std::sin(ang);
                        }
                        psum += re * re + im * im;
                    }
                    const double ratio = std::clamp(psum / p_pec_bins[fi], 1e-6, 10.0);
                    const double db    = 10.0 * std::log10(ratio);
                    st.s11_db[fi]      = db;
                    const double r_amp = std::clamp(std::sqrt(ratio), 1e-3, 1.0);
                    abs_ln_r[fi]       = std::abs(std::log(r_amp));
                    active_b[fi]       = (p_pec_bins[fi] >= 0.02 * p_pec_max);
                    if (fn_bins[fi] >= 0.50 && fn_bins[fi] <= 1.50) {
                        st.s11_min_db = std::min(st.s11_min_db, db);
                        sum_db += db;
                        ++cnt_b;
                        if (db <= -10.0)
                            ++cnt_10;
                    }
                }
                st.s11_mean_db   = sum_db / static_cast<double>(std::max<size_t>(1, cnt_b));
                st.pct_band_10db = 100.0 * static_cast<double>(cnt_10) / static_cast<double>(std::max<size_t>(1, cnt_b));

                // Widest contiguous -10 dB fractional bandwidth FBW = 2(f_hi - f_lo)/(f_hi + f_lo)
                double best_fbw = 0.0;
                size_t i = 0;
                while (i < kNumFreqBins) {
                    if (active_b[i] && st.s11_db[i] <= -10.0) {
                        size_t j = i;
                        while (j + 1 < kNumFreqBins && active_b[j + 1] && st.s11_db[j + 1] <= -10.0)
                            ++j;
                        const double flo = fn_bins[i];
                        const double fhi = fn_bins[j];
                        best_fbw = std::max(best_fbw, 200.0 * (fhi - flo) / std::max(1e-6, fhi + flo));
                        i = j + 1;
                    } else {
                        ++i;
                    }
                }
                st.fbw_10db_pct = best_fbw;

                // Exact Rozanov integral: d_Rozanov / lam0 = (1 / (2 pi^2 mu_s_eff)) * int |ln|R(lam)|| d(lam/lam0)
                double integ = 0.0;
                for (size_t fi = 0; fi + 1 < kNumFreqBins; ++fi) {
                    if (active_b[fi] && active_b[fi + 1]) {
                        const double d_lam = (1.0 / fn_bins[fi]) - (1.0 / fn_bins[fi + 1]);
                        integ += 0.5 * (abs_ln_r[fi] + abs_ln_r[fi + 1]) * d_lam;
                    }
                }
                st.d_rozanov_lam0  = integ / (2.0 * std::numbers::pi * std::numbers::pi * std::max(1.0, mu_s_eff));
                st.rozanov_eff_pct = 100.0 * st.d_rozanov_lam0 / std::max(1e-6, d_lam0);
                return st;
            };

            auto compute_mu_eff = [&](const Float &rho_b, const Float &mu_s_b, const detail::CoreBondParams<B> &cbp) -> double {
                const Scalar q_e = static_cast<Scalar>(mat.ramp_q_eps);
                Float w_e        = rho_b / (Scalar(1) + q_e * (Scalar(1) - rho_b));
                Float mu_loc     = Scalar(1) + w_e * (mu_s_b - Scalar(1));
                if (cbp.bond_em_frac != nullptr)
                    mu_loc = mu_loc * (Scalar(1) - (*cbp.bond_em_frac)) + (*cbp.bond_em_frac);
                Float m_avg = dr::sum(mu_loc * coat_win_cc) * inv_full_coat_cells;
                dr::eval(m_avg);
                return std::max(1.0, static_cast<double>(m_avg[0]));
            };

            std::ofstream bcsv(study_dir / "study3_benchmark.csv", std::ios::trunc);
            EXIGENCE_CHECK(bcsv.is_open(), "Failed to open study3_benchmark.csv");
            bcsv << "method,detail,d_lam0,d_mm_ref,areal_density_gcc,areal_mass_kgm2,"
                 << "abs_tm0,abs_tm30,abs_tm45,abs_te0,abs_te45,"
                 << "s11_min_db,s11_mean_db,pct_band_10db,fbw_10db_pct,"
                 << "mu_s_eff,d_rozanov_lam0,rozanov_eff_pct\n"
                 << std::setprecision(6);

            std::ofstream bs11_csv(study_dir / "study3_benchmark_s11.csv", std::ios::trunc);
            EXIGENCE_CHECK(bs11_csv.is_open(), "Failed to open study3_benchmark_s11.csv");
            bs11_csv << "method,f_norm,s11_db\n" << std::setprecision(6);

            auto record_bench = [&](const std::string &mname, const std::string &det,
                                    double adens_gcc, double mu_eff,
                                    const std::array<double, 5> &ab5,
                                    const std::vector<std::array<double, kNumProbes>> &pr0) {
                auto st = compute_spectral_stats(pr0, mu_eff);
                bcsv << mname << "," << det << "," << d_lam0 << "," << d_mm_ref << ","
                     << adens_gcc << "," << (adens_gcc * d_mm_ref) << ","
                     << ab5[0] << "," << ab5[1] << "," << ab5[2] << "," << ab5[3] << "," << ab5[4] << ","
                     << st.s11_min_db << "," << st.s11_mean_db << "," << st.pct_band_10db << ","
                     << st.fbw_10db_pct << "," << mu_eff << "," << st.d_rozanov_lam0 << ","
                     << st.rozanov_eff_pct << "\n";
                for (size_t fi = 0; fi < kNumFreqBins; ++fi)
                    bs11_csv << mname << "," << fn_bins[fi] << "," << st.s11_db[fi] << "\n";
                if (mname == "optimized") {
                    summary.rozanov_eff_pct = st.rozanov_eff_pct;
                    summary.fbw_10db_pct    = st.pct_band_10db;
                }
            };

            // Baseline 1: Converged optimized periodic multi-material design
            const double mu_opt = compute_mu_eff(rn_f, mu_snap_cc, snap_cb_def);
            record_bench("optimized", cfg.profile_id + "_periodic", summary.final_areal_mass,
                         mu_opt, snap_abs_nom, opt_tm0_probes);

            // Baseline 2: Flat planar cascade (exact same per-layer materials & fill fractions, zero 2D patterning)
            {
                auto rn_h  = B::to_host(rn_f);
                auto cx_h  = B::to_host(cx);
                auto lid_h = B::to_host(Float(cell_layer_idx));
                std::vector<double> lsum(n_layers, 0.0);
                std::vector<size_t> lcnt(n_layers, 0);
                for (size_t i = 0; i < n_cells; ++i) {
                    double xv = static_cast<double>(cx_h[i]);
                    if (xv >= coat_min_x && xv < coat_max_x) {
                        size_t l = std::min(n_layers - 1, static_cast<size_t>(std::llround(static_cast<double>(lid_h[i]))));
                        lsum[l] += static_cast<double>(rn_h[i]);
                        lcnt[l] += 1;
                    }
                }
                std::vector<Scalar> flat_h(n_cells, Scalar(0));
                for (size_t i = 0; i < n_cells; ++i) {
                    double xv = static_cast<double>(cx_h[i]);
                    if (xv >= coat_min_x && xv < coat_max_x) {
                        size_t l  = std::min(n_layers - 1, static_cast<size_t>(std::llround(static_cast<double>(lid_h[i]))));
                        flat_h[i] = static_cast<Scalar>(lcnt[l] > 0 ? lsum[l] / static_cast<double>(lcnt[l]) : 0.0);
                    }
                }
                Float rho_flat = B::from_host(flat_h);
                dr::eval(rho_flat);
                std::array<double, 5> ab_flat {};
                std::vector<std::array<double, kNumProbes>> pr_flat;
                for (size_t ci = 0; ci < cases.size(); ++ci) {
                    auto [ab, tp] = run_eval_detached(
                        cases[ci], rho_flat, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc,
                        taero_hot_f, nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr,
                        nullptr, nullptr, &snap_cb_def, (ci == 0) ? &pr_flat : nullptr);
                    ab_flat[ci] = ab;
                }
                record_bench("flat_planar_cascade", "same_plies_no_2d_pattern", summary.final_areal_mass,
                             compute_mu_eff(rho_flat, mu_snap_cc, snap_cb_def), ab_flat, pr_flat);
            }

            // Baseline 3: Best single-material homogeneous Dallenbach slab across active catalog
            {
                size_t best_k   = 0;
                double best_tm0 = -1e9;
                for (size_t k = 0; k < kNumMats; ++k) {
                    Float ek  = B::full(eps_cat[k],  n_cells);
                    Float sk  = B::full(sige_cat[k], n_cells);
                    Float mk  = B::full(mu_cat[k],   n_cells);
                    Float smk = B::full(sigm_cat[k], n_cells);
                    Float kk  = B::full(kap_cat[k],  n_cells);
                    Float ltc = B::full((catalog[k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0), n_cells);
                    dr::eval(ek, sk, mk, smk, kk, ltc);
                    auto cb_k = active_bond.view(&ltc, &ltc);
                    auto [ab, tp] = run_eval_detached(
                        cases[0], coat_win_cc, ek, sk, mk, smk, kk, taero_hot_f,
                        nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr,
                        nullptr, nullptr, &cb_k);
                    if (ab > best_tm0) {
                        best_tm0 = ab;
                        best_k   = k;
                    }
                }
                Float ek  = B::full(eps_cat[best_k],  n_cells);
                Float sk  = B::full(sige_cat[best_k], n_cells);
                Float mk  = B::full(mu_cat[best_k],   n_cells);
                Float smk = B::full(sigm_cat[best_k], n_cells);
                Float kk  = B::full(kap_cat[best_k],  n_cells);
                Float ltc = B::full((catalog[best_k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0), n_cells);
                dr::eval(ek, sk, mk, smk, kk, ltc);
                auto cb_k = active_bond.view(&ltc, &ltc);
                std::array<double, 5> ab_dal {};
                std::vector<std::array<double, kNumProbes>> pr_dal;
                for (size_t ci = 0; ci < cases.size(); ++ci) {
                    auto [ab, tp] = run_eval_detached(
                        cases[ci], coat_win_cc, ek, sk, mk, smk, kk, taero_hot_f,
                        nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr,
                        nullptr, nullptr, &cb_k, (ci == 0) ? &pr_dal : nullptr);
                    ab_dal[ci] = ab;
                }
                record_bench("dallenbach_uniform", catalog[best_k].name, catalog[best_k].mass_index,
                             compute_mu_eff(coat_win_cc, mk, cb_k), ab_dal, pr_dal);
            }

            // Baseline 4: Classical 3-sheet graded resistive Jaumann absorber over lossless core spacer
            {
                auto cxh = B::to_host(cx);
                const double d_tot = coat_max_x - coat_min_x;
                const std::array<double, 3> sx_pos { coat_min_x + 0.5 * dx,
                                                     coat_min_x + d_tot / 3.0,
                                                     coat_min_x + 2.0 * d_tot / 3.0 };
                const std::array<double, 3> s_vals { 4.5, 11.0, 24.0 };
                std::vector<Scalar> jr_h(n_cells, Scalar(0));
                std::vector<Scalar> js_h(n_cells, Scalar(0));
                for (size_t i = 0; i < n_cells; ++i) {
                    double xv = static_cast<double>(cxh[i]);
                    for (size_t sh = 0; sh < 3; ++sh) {
                        if (std::abs(xv - sx_pos[sh]) <= 0.55 * dx) {
                            jr_h[i] = Scalar(1);
                            js_h[i] = static_cast<Scalar>(s_vals[sh]);
                        }
                    }
                }
                Float j_rho = B::from_host(jr_h);
                Float j_sig = B::from_host(js_h);
                Float j_eps = B::full(static_cast<Scalar>(core.eps_r), n_cells);
                Float j_mu  = B::ones(n_cells);
                Float j_sm  = B::zeros(n_cells);
                Float j_kap = B::full(static_cast<Scalar>(core.kappa), n_cells);
                dr::eval(j_rho, j_sig, j_eps, j_mu, j_sm, j_kap);
                auto cb_j = active_bond.view();
                std::array<double, 5> ab_jau {};
                std::vector<std::array<double, kNumProbes>> pr_jau;
                for (size_t ci = 0; ci < cases.size(); ++ci) {
                    auto [ab, tp] = run_eval_detached(
                        cases[ci], j_rho, j_eps, j_sig, j_mu, j_sm, j_kap, taero_hot_f,
                        nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr,
                        nullptr, nullptr, &cb_j, (ci == 0) ? &pr_jau : nullptr);
                    ab_jau[ci] = ab;
                }
                record_bench("jaumann_3sheet", "3_resistive_sheets_core_spacer", core.mass_index + 0.15,
                             1.0, ab_jau, pr_jau);
            }
            bcsv.close();
            bs11_csv.close();
        }

        // 12. Explicit 6-Adhesive / Joining Interlayer Audit on Active Regime Substrate (EM + Thermal + Shear)
        {
            std::ofstream acsv(study_dir / "study3_bondline_audit.csv", std::ios::trunc);
            EXIGENCE_CHECK(acsv.is_open(), "Failed to open study3_bondline_audit.csv");
            acsv << "adhesive_id,label,substrate,is_conductive,thick_lam0,eps_r,kappa,"
                 << "abs_tm0,abs_tm45,t_bond_peak_c,t_max_bond_c,thermal_margin_c,"
                 << "shear_stress_mpa,tau_allow_mpa,safety_factor,moisture,status\n"
                 << std::setprecision(6);

            const auto &opt_back = catalog[layer_winner[n_layers - 1]];
            const double dt_cyc  = std::max(15.0, t_back_hot - 20.0);
            const double d_cte   = std::abs(opt_back.cte_ppm - active_sub.cte_ppm);
            constexpr double kNu = 0.30;
            constexpr double kLag = 3.0;

            for (const auto &adh : adhesive_catalog()) {
                BondlineState bs   = build_bondline_state(adh);
                Float kap_t_b      = make_kap_tile_bond(rn_tile_f, snap_kap_l, bs);
                dr::eval(kap_t_b);
                Float u1_b         = solve_aero_u1_h(kap_t_b, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0);
                Float ta_b         = build_t_aero_full(u1_b, t_rec_hot, t_back_hot);
                dr::eval(ta_b);
                auto cb_b          = bs.view(&snap_lo_tc_cc, &snap_lo_tc_cc);
                ex::SimulationState<B> yf_b = y0_tm.detach();
                auto [a0_b, tp0_b] = run_eval_detached(
                    cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, ta_b,
                    nullptr, nullptr, &yf_b, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, nullptr, &cb_b);
                auto [a45_b, tp45_b] = run_eval_detached(
                    cases[2], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, ta_b,
                    nullptr, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, nullptr, &cb_b);
                Float t_bond_field = (ta_b + yf_b.field(tm_ids.temp)) * bond_col_cc;
                Float tb_pk_f      = dr::max(t_bond_field);
                dr::eval(tb_pk_f);
                const double t_bond_pk = static_cast<double>(tb_pk_f[0]);
                const double t_margin  = std::min(adh.t_max_c, active_sub.tmax_c) - t_bond_pk;
                const double g_eff_mpa = (adh.e_gpa * 1000.0) / (2.0 * (1.0 + kNu));
                const double tau_mpa   = g_eff_mpa * (d_cte * dt_cyc * 1e-6) * kLag;
                const double sf        = adh.tau_allow_mpa / std::max(1e-6, tau_mpa);
                const char *status     = "PASS";
                if (adh.t_process_c > active_sub.t_proc_max_c)
                    status = "PROC_FAIL";
                else if (t_margin < 0.0)
                    status = "THERMAL_FAIL";
                else if (sf < 1.0)
                    status = "BOND_FAIL";
                else if (sf < 1.5)
                    status = "MARGINAL";

                acsv << adh.id << "," << adh.label << "," << active_sub.name << ","
                     << (adh.is_conductive ? 1 : 0) << "," << adh.thick_lam0 << ","
                     << adh.eps_r << "," << adh.kappa << "," << a0_b << "," << a45_b << ","
                     << t_bond_pk << "," << adh.t_max_c << "," << t_margin << ","
                     << tau_mpa << "," << adh.tau_allow_mpa << "," << sf << ","
                     << adh.moisture << "," << status << "\n";
            }
            acsv.close();
        }
    }

    (void) ex::write_snapshot<B>(
        study_dir / "final_state.exg",
        y_final_tm0,
        ex::SnapshotMeta { .time = t_total, .step = cfg.steps, .setup_json = setup_js.str() },
        &ds);

    // Per-cell discrete material ID field (-2 = air, -1 = solid Porous_SiO2_Core, 0..4 = 5 catalog materials, 5 = PEC)
    std::vector<double> mat_id_h(n_cells, -2.0);
    {
        auto rn_h  = B::to_host(rn_f);
        auto cx_h  = B::to_host(stag.cc_x());
        auto lid_h = B::to_host(Float(cell_layer_idx));
        for (size_t i = 0; i < n_cells; ++i) {
            double xv = static_cast<double>(cx_h[i]);
            if (xv >= coat_max_x) {
                mat_id_h[i] = static_cast<double>(kNumMats);
            } else if (xv >= coat_min_x) {
                if (static_cast<double>(rn_h[i]) >= 0.5) {
                    size_t l    = static_cast<size_t>(std::llround(static_cast<double>(lid_h[i])));
                    mat_id_h[i] = static_cast<double>(layer_winner[std::min(l, n_layers - 1)]);
                } else {
                    mat_id_h[i] = -1.0; // Solid void-free Porous_SiO2_Core matrix
                }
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
            detail::to_host_double<B>(t_phys_final),
        });

    // Slice 12 void-free multi-material PBR 3D mesh (catalog layers + Porous_SiO2_Core + metal_backplate)
    ex::TriangleMesh multi_mesh;
    size_t total_open = 0;
    std::vector<ex::NamedFieldRef<B>> plate_fields {
        { "temperature", &t_phys_final },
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
    // Void-free core matrix filler mesh (replaces hollow air pockets)
    Float core_fill = coat_win_cc * (Scalar(1) - rn_f);
    dr::eval(core_fill);
    auto m_core = ex::extract_extruded_plate_2d<B>(
        grid2d, core_fill, 0.5, 0.0, 0.06, plate_fields,
        std::string("core_") + core.name, core.rgb);
    if (!m_core.empty()) {
        total_open += m_core.count_open_edges();
        multi_mesh.append(m_core);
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
