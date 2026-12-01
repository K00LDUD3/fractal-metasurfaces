#pragma once

#include "metasurface.hpp"

#include <chrono>
#include <complex>
#include <numeric>

namespace metasurface {

struct Study4Summary {
    double init_loss          = 0.0;
    double final_loss         = 0.0;
    double abs_0              = 0.0;
    double abs_30_s           = 0.0;
    double abs_30_p           = 0.0;
    double abs_45_p0_s        = 0.0;
    double abs_45_p0_p        = 0.0;
    double abs_45_p45_s       = 0.0;
    double abs_45_p45_p       = 0.0;
    double snapped_abs_0      = 0.0;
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
    double final_thermal_viol = 0.0;
    double final_hurst        = 0.0;
    double d_lam0             = 0.0;
    double d_mm_ref           = 0.0;
    double pitch_lam0         = 0.0;
    double pitch_mm_ref       = 0.0;
    double areal_mass_kgm2    = 0.0;
    double rozanov_eff_pct    = 0.0;
    double fbw_10db_pct       = 0.0;
    std::vector<std::string> selected_layers;
    size_t design_dofs        = 0;
    size_t open_mesh_edges    = 0;
};

namespace detail3d {

// ===========================================================================
// 1. 3D Yee Staggered Grid (x clamped + CPML, y & z periodic / Bloch-Floquet)
//    Row-major flat index matching ex::StructuredGrid3D: (iz * ny + iy) * nx + ix
// ===========================================================================

template <ex::FieldBackend B>
struct YeeGrid3D {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;
    using Mask   = typename B::Mask;

    size_t nx = 0, ny = 0, nz = 0, n_cells = 0;
    double dx = 0.0, dy = 0.0, dz = 0.0;
    Scalar inv_dx = Scalar(0), inv_dy = Scalar(0), inv_dz = Scalar(0);

    UInt32 xm_idx, xp_idx, ym_idx, yp_idx, zm_idx, zp_idx;
    UInt32 xm_ym_idx, xm_zm_idx, ym_zm_idx;
    Mask x_is_0, x_is_last;
    Mask y_is_0, y_is_last;
    Mask z_is_0, z_is_last;

    Float cc_x, cc_y, cc_z;

    YeeGrid3D(size_t nx_, size_t ny_, size_t nz_, double dx_)
        : nx(nx_), ny(ny_), nz(nz_), n_cells(nx_ * ny_ * nz_),
          dx(dx_), dy(dx_), dz(dx_),
          inv_dx(static_cast<Scalar>(1.0 / dx_)),
          inv_dy(static_cast<Scalar>(1.0 / dx_)),
          inv_dz(static_cast<Scalar>(1.0 / dx_)) {
        const uint32_t nx32  = static_cast<uint32_t>(nx);
        const uint32_t ny32  = static_cast<uint32_t>(ny);
        const uint32_t nz32  = static_cast<uint32_t>(nz);
        const uint32_t nxy32 = nx32 * ny32;

        UInt32 flat = B::arange_u32(n_cells);
        UInt32 iz   = flat / nxy32;
        UInt32 rem  = flat - iz * nxy32;
        UInt32 iy   = rem / nx32;
        UInt32 ix   = rem - iy * nx32;

        x_is_0    = (ix == 0u);
        x_is_last = (ix == (nx32 - 1u));
        y_is_0    = (iy == 0u);
        y_is_last = (iy == (ny32 - 1u));
        z_is_0    = (iz == 0u);
        z_is_last = (iz == (nz32 - 1u));

        UInt32 ix_m = dr::select(ix > 0u, ix - 1u, UInt32(0u));
        UInt32 ix_p = dr::minimum(ix + 1u, UInt32(nx32 - 1u));
        UInt32 iy_m = (iy + (ny32 - 1u)) % ny32;
        UInt32 iy_p = (iy + 1u) % ny32;
        UInt32 iz_m = (iz + (nz32 - 1u)) % nz32;
        UInt32 iz_p = (iz + 1u) % nz32;

        xm_idx    = (iz * ny32 + iy) * nx32 + ix_m;
        xp_idx    = (iz * ny32 + iy) * nx32 + ix_p;
        ym_idx    = (iz * ny32 + iy_m) * nx32 + ix;
        yp_idx    = (iz * ny32 + iy_p) * nx32 + ix;
        zm_idx    = (iz_m * ny32 + iy) * nx32 + ix;
        zp_idx    = (iz_p * ny32 + iy) * nx32 + ix;

        xm_ym_idx = (iz * ny32 + iy_m) * nx32 + ix_m;
        xm_zm_idx = (iz_m * ny32 + iy) * nx32 + ix_m;
        ym_zm_idx = (iz_m * ny32 + iy_m) * nx32 + ix;

        cc_x = (Float(ix) + Scalar(0.5)) * static_cast<Scalar>(dx);
        cc_y = (Float(iy) + Scalar(0.5)) * static_cast<Scalar>(dy);
        cc_z = (Float(iz) + Scalar(0.5)) * static_cast<Scalar>(dz);

        dr::eval(xm_idx, xp_idx, ym_idx, yp_idx, zm_idx, zp_idx,
                 xm_ym_idx, xm_zm_idx, ym_zm_idx,
                 x_is_0, x_is_last, y_is_0, y_is_last, z_is_0, z_is_last,
                 cc_x, cc_y, cc_z);
    }

    // Exact staggered material averages from cell center (ix+1/2, iy+1/2, iz+1/2)
    [[nodiscard]] Float cell_to_ex(const Float &f) const {
        return Scalar(0.25) * (f + dr::gather<Float>(f, ym_idx) +
                               dr::gather<Float>(f, zm_idx) +
                               dr::gather<Float>(f, ym_zm_idx));
    }
    [[nodiscard]] Float cell_to_ey(const Float &f) const {
        return Scalar(0.25) * (f + dr::gather<Float>(f, xm_idx) +
                               dr::gather<Float>(f, zm_idx) +
                               dr::gather<Float>(f, xm_zm_idx));
    }
    [[nodiscard]] Float cell_to_ez(const Float &f) const {
        return Scalar(0.25) * (f + dr::gather<Float>(f, xm_idx) +
                               dr::gather<Float>(f, ym_idx) +
                               dr::gather<Float>(f, xm_ym_idx));
    }
    [[nodiscard]] Float cell_to_hx(const Float &f) const {
        return Scalar(0.5) * (f + dr::gather<Float>(f, xm_idx));
    }
    [[nodiscard]] Float cell_to_hy(const Float &f) const {
        return Scalar(0.5) * (f + dr::gather<Float>(f, ym_idx));
    }
    [[nodiscard]] Float cell_to_hz(const Float &f) const {
        return Scalar(0.5) * (f + dr::gather<Float>(f, zm_idx));
    }

    // Conservative harmonic face averages for 3D FVM heat conduction (+x, +y, +z faces of cell i)
    [[nodiscard]] static Float harmonic2(const Float &a, const Float &b) {
        return (Scalar(2) * a * b) / dr::maximum(a + b, Float(Scalar(1e-12)));
    }
    [[nodiscard]] Float cell_to_fx_harm(const Float &f) const {
        return harmonic2(f, dr::gather<Float>(f, xp_idx));
    }
    [[nodiscard]] Float cell_to_fy_harm(const Float &f) const {
        return harmonic2(f, dr::gather<Float>(f, yp_idx));
    }
    [[nodiscard]] Float cell_to_fz_harm(const Float &f) const {
        return harmonic2(f, dr::gather<Float>(f, zp_idx));
    }

    // Conservative 3D thermal flux divergence (x clamped zero-flux at outer walls, y & z periodic)
    [[nodiscard]] Float thermal_div(const Float &T, const Float &kap_cc) const {
        Float kx = cell_to_fx_harm(kap_cc);
        Float ky = cell_to_fy_harm(kap_cc);
        Float kz = cell_to_fz_harm(kap_cc);

        Float fx = dr::select(x_is_last, Float(Scalar(0)),
                              kx * (dr::gather<Float>(T, xp_idx) - T) * inv_dx);
        Float fy = ky * (dr::gather<Float>(T, yp_idx) - T) * inv_dy;
        Float fz = kz * (dr::gather<Float>(T, zp_idx) - T) * inv_dz;

        Float fx_m = dr::select(x_is_0, Float(Scalar(0)), dr::gather<Float>(fx, xm_idx));
        Float fy_m = dr::gather<Float>(fy, ym_idx);
        Float fz_m = dr::gather<Float>(fz, zm_idx);

        return (fx - fx_m) * inv_dx + (fy - fy_m) * inv_dy + (fz - fz_m) * inv_dz;
    }
};

// ===========================================================================
// 2. Exact 1D x-Only CFS-PML (Roden & Gedney 2000) for All-Angle 3D Absorption
// ===========================================================================

template <ex::FieldBackend B>
struct CpmlX {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    Float inv_ke, be, ce;
    Float inv_kh, bh, ch;
};

template <ex::FieldBackend B>
[[nodiscard]] CpmlX<B> build_cpml_x(const YeeGrid3D<B> &g,
                                    size_t n_pml,
                                    double dt,
                                    double f0,
                                    bool right_pml) {
    using Scalar = typename B::Scalar;
    const double m        = 3.0;
    const double kmax     = 5.0;
    const double sig_max  = 0.85 * (m + 1.0) / g.dx;
    const double alp_max  = 0.04 * (2.0 * std::numbers::pi * f0);

    std::vector<Scalar> ike(g.n_cells, Scalar(1)), be(g.n_cells, Scalar(0)), ce(g.n_cells, Scalar(0));
    std::vector<Scalar> ikh(g.n_cells, Scalar(1)), bh(g.n_cells, Scalar(0)), ch(g.n_cells, Scalar(0));

    auto eval_u = [&](double u, Scalar &inv_k, Scalar &b_out, Scalar &c_out) {
        if (u <= 0.0) {
            inv_k = Scalar(1);
            b_out = Scalar(0);
            c_out = Scalar(0);
            return;
        }
        u = std::clamp(u, 0.0, 1.0);
        const double um  = std::pow(u, m);
        const double sig = sig_max * um;
        const double kap = 1.0 + (kmax - 1.0) * um;
        const double alp = alp_max * (1.0 - u);
        const double b   = std::exp(-((sig / kap) + alp) * dt);
        const double den = sig * kap + kap * kap * alp;
        const double c   = (den > 1e-18) ? (sig * (b - 1.0) / den) : 0.0;
        inv_k = static_cast<Scalar>(1.0 / kap);
        b_out = static_cast<Scalar>(b);
        c_out = static_cast<Scalar>(c);
    };

    const double np = static_cast<double>(n_pml);
    for (size_t iz = 0; iz < g.nz; ++iz) {
        for (size_t iy = 0; iy < g.ny; ++iy) {
            for (size_t ix = 0; ix < g.nx; ++ix) {
                const size_t idx = (iz * g.ny + iy) * g.nx + ix;
                double ue = 0.0, uh = 0.0;
                if (ix < n_pml) {
                    ue = (np - static_cast<double>(ix)) / np;
                    uh = (np - (static_cast<double>(ix) + 0.5)) / np;
                } else if (right_pml && ix >= g.nx - n_pml) {
                    const double x0 = static_cast<double>(g.nx - n_pml);
                    ue = (static_cast<double>(ix) - x0) / np;
                    uh = ((static_cast<double>(ix) + 0.5) - x0) / np;
                }
                eval_u(ue, ike[idx], be[idx], ce[idx]);
                eval_u(uh, ikh[idx], bh[idx], ch[idx]);
            }
        }
    }

    CpmlX<B> out;
    out.inv_ke = B::from_host(ike);
    out.be     = B::from_host(be);
    out.ce     = B::from_host(ce);
    out.inv_kh = B::from_host(ikh);
    out.bh     = B::from_host(bh);
    out.ch     = B::from_host(ch);
    dr::eval(out.inv_ke, out.be, out.ce, out.inv_kh, out.bh, out.ch);
    return out;
}

// ===========================================================================
// 3. Real 3D Vector Maxwell + 3D Thermal + 3D ADE Drude Plasma Stepper
//    (Used for 0 deg broadband 3:1 spectrum, tolerances, weather, plasma, benchmarks)
// ===========================================================================

struct Real3DFieldIds {
    ex::FieldId ex, ey, ez;
    ex::FieldId hx, hy, hz;
    ex::FieldId psi_ey, psi_ez, psi_hy, psi_hz;
    ex::FieldId temp;
    ex::FieldId jpx, jpy, jpz;
};

template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_3d_em_thermal_real(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const YeeGrid3D<B> &g,
    const CpmlX<B> &pml,
    const typename B::Float &rho_win,
    const typename B::Float &coat_win_cc,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sige_solid_cc,
    const typename B::Float &mu_solid_cc,
    const typename B::Float &sigm_solid_cc,
    const typename B::Float &kap_solid_cc,
    const typename B::Float &t_aero_cc,
    const typename B::Float &jy_src,
    const typename B::Float &jz_src,
    const Real3DFieldIds &ids,
    const detail::CoupledMaterialParams &mat,
    const typename B::Float *non_pec_ex = nullptr,
    const typename B::Float *non_pec_ey = nullptr,
    const typename B::Float *non_pec_ez = nullptr,
    const typename B::Float *non_pec_cc = nullptr,
    const typename B::Float *surf_eps_add = nullptr,
    const typename B::Float *surf_sig_add = nullptr,
    const typename B::Float *plasma_wp2_cc = nullptr,
    const typename B::Float *plasma_nu_cc = nullptr,
    const detail::CoreBondParams<B> *cb = nullptr,
    int thermal_substeps = 2) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const Float &Ex = y.field(ids.ex);
    const Float &Ey = y.field(ids.ey);
    const Float &Ez = y.field(ids.ez);
    const Float &Hx = y.field(ids.hx);
    const Float &Hy = y.field(ids.hy);
    const Float &Hz = y.field(ids.hz);
    const Float &T  = y.field(ids.temp);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    // 1. Material mixing with Dual-Curie magnetic roll-off & explicit bondline homogenization
    Float t_phys   = t_aero_cc + dr::detach(T);
    Float c_arg_lo = dr::clip((t_phys - static_cast<Scalar>(detail::kCurieTempC)) *
                              static_cast<Scalar>(1.0 / detail::kCurieWidthC),
                              Float(Scalar(-40)), Float(Scalar(40)));
    Float curie_lo = dr::rcp(Scalar(1) + dr::exp(c_arg_lo));
    Float curie_mu = curie_lo;
    Float curie_sm = curie_lo;
    if (cb != nullptr && (cb->low_curie_mu != nullptr || cb->low_curie_sm != nullptr)) {
        Float c_arg_hi = dr::clip((t_phys - static_cast<Scalar>(detail::kCurieIronC)) *
                                  static_cast<Scalar>(1.0 / detail::kCurieWidthC),
                                  Float(Scalar(-40)), Float(Scalar(40)));
        Float curie_hi = dr::rcp(Scalar(1) + dr::exp(c_arg_hi));
        if (cb->low_curie_mu != nullptr)
            curie_mu = curie_hi + (*cb->low_curie_mu) * (curie_lo - curie_hi);
        if (cb->low_curie_sm != nullptr)
            curie_sm = curie_hi + (*cb->low_curie_sm) * (curie_lo - curie_hi);
    }
    Float mu_s_eff = Scalar(1) + (mu_solid_cc - Scalar(1)) * curie_mu;
    Float sm_s_eff = sigm_solid_cc * curie_sm;

    const double core_eps = (cb != nullptr) ? cb->core_eps_r : detail::kCoreEpsR;
    const double core_kap = (cb != nullptr) ? cb->core_kappa : detail::kCoreKappa;
    const Scalar q_eps    = static_cast<Scalar>(mat.ramp_q_eps);
    const Scalar q_sig    = static_cast<Scalar>(mat.ramp_q_sig);
    const Scalar q_kap    = static_cast<Scalar>(mat.ramp_q_kap);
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
        eps_cc  = eps_cc  * (Scalar(1) - fb) + fb * B::opaque_scalar(static_cast<Scalar>(cb->bond_eps_r));
        sige_cc = sige_cc * (Scalar(1) - fb) + fb * B::opaque_scalar(static_cast<Scalar>(cb->bond_sigma));
        mu_cc   = mu_cc   * (Scalar(1) - fb) + fb;
        sigm_cc = sigm_cc * (Scalar(1) - fb);
    }
    if (cb != nullptr && cb->bond_th_frac != nullptr) {
        const Float &ft = *(cb->bond_th_frac);
        kap_cc = dr::rcp((Scalar(1) - ft) * dr::rcp(dr::maximum(kap_cc, Float(Scalar(1e-8)))) +
                         ft * B::opaque_scalar(static_cast<Scalar>(1.0 / std::max(1e-8, cb->bond_kappa))));
    }
    if (surf_eps_add != nullptr)
        eps_cc = eps_cc + (*surf_eps_add);
    if (surf_sig_add != nullptr)
        sige_cc = sige_cc + (*surf_sig_add);

    Float mu_hx = g.cell_to_hx(mu_cc);
    Float mu_hy = g.cell_to_hy(mu_cc);
    Float mu_hz = g.cell_to_hz(mu_cc);
    Float sm_hx = g.cell_to_hx(sigm_cc);
    Float sm_hy = g.cell_to_hy(sigm_cc);
    Float sm_hz = g.cell_to_hz(sigm_cc);

    Float eps_ex = g.cell_to_ex(eps_cc);
    Float eps_ey = g.cell_to_ey(eps_cc);
    Float eps_ez = g.cell_to_ez(eps_cc);
    Float sig_ex = g.cell_to_ex(sige_cc);
    Float sig_ey = g.cell_to_ey(sige_cc);
    Float sig_ez = g.cell_to_ez(sige_cc);

    // 2. Faraday update: H^{n+1/2} from curl(E^n) with exact 1D x-CPML
    Float dEz_dy = (dr::gather<Float>(Ez, g.yp_idx) - Ez) * g.inv_dy;
    Float dEy_dz = (dr::gather<Float>(Ey, g.zp_idx) - Ey) * g.inv_dz;
    Float curlE_x = dEz_dy - dEy_dz;

    Float dEx_dz = (dr::gather<Float>(Ex, g.zp_idx) - Ex) * g.inv_dz;
    Float dEz_dx = dr::select(g.x_is_last, -Ez, dr::gather<Float>(Ez, g.xp_idx) - Ez) * g.inv_dx;
    Float psi_hy_next = pml.bh * y.field(ids.psi_hy) + pml.ch * dEz_dx;
    Float curlE_y = dEx_dz - (pml.inv_kh * dEz_dx + psi_hy_next);

    Float dEy_dx = dr::select(g.x_is_last, -Ey, dr::gather<Float>(Ey, g.xp_idx) - Ey) * g.inv_dx;
    Float dEx_dy = (dr::gather<Float>(Ex, g.yp_idx) - Ex) * g.inv_dy;
    Float psi_hz_next = pml.bh * y.field(ids.psi_hz) + pml.ch * dEy_dx;
    Float curlE_z = (pml.inv_kh * dEy_dx + psi_hz_next) - dEx_dy;

    Float gh_x = sm_hx / mu_hx;
    Float gh_y = sm_hy / mu_hy;
    Float gh_z = sm_hz / mu_hz;
    Float hx_next = ((Scalar(1) - hdt * gh_x) * Hx - (dt_op / mu_hx) * curlE_x) / (Scalar(1) + hdt * gh_x);
    Float hy_next = ((Scalar(1) - hdt * gh_y) * Hy - (dt_op / mu_hy) * curlE_y) / (Scalar(1) + hdt * gh_y);
    Float hz_next = ((Scalar(1) - hdt * gh_z) * Hz - (dt_op / mu_hz) * curlE_z) / (Scalar(1) + hdt * gh_z);

    // 3. Optional 3D ADE Drude plasma current Jp^{n+1/2}
    const bool has_plasma = (plasma_wp2_cc != nullptr && plasma_nu_cc != nullptr);
    Float jpx_next = y.field(ids.jpx);
    Float jpy_next = y.field(ids.jpy);
    Float jpz_next = y.field(ids.jpz);
    if (has_plasma) {
        Float wp2_x = g.cell_to_ex(*plasma_wp2_cc), nu_x = g.cell_to_ex(*plasma_nu_cc);
        Float wp2_y = g.cell_to_ey(*plasma_wp2_cc), nu_y = g.cell_to_ey(*plasma_nu_cc);
        Float wp2_z = g.cell_to_ez(*plasma_wp2_cc), nu_z = g.cell_to_ez(*plasma_nu_cc);
        jpx_next = ((Scalar(1) - hdt * nu_x) * jpx_next + dt_op * wp2_x * Ex) / (Scalar(1) + hdt * nu_x);
        jpy_next = ((Scalar(1) - hdt * nu_y) * jpy_next + dt_op * wp2_y * Ey) / (Scalar(1) + hdt * nu_y);
        jpz_next = ((Scalar(1) - hdt * nu_z) * jpz_next + dt_op * wp2_z * Ez) / (Scalar(1) + hdt * nu_z);
    }

    // 4. Ampere update: E^{n+1} from curl(H^{n+1/2}) with exact 1D x-CPML
    Float dHz_dy = (hz_next - dr::gather<Float>(hz_next, g.ym_idx)) * g.inv_dy;
    Float dHy_dz = (hy_next - dr::gather<Float>(hy_next, g.zm_idx)) * g.inv_dz;
    Float curlH_x = dHz_dy - dHy_dz;

    Float dHx_dz = (hx_next - dr::gather<Float>(hx_next, g.zm_idx)) * g.inv_dz;
    Float dHz_dx = dr::select(g.x_is_0, Float(Scalar(0)),
                              hz_next - dr::gather<Float>(hz_next, g.xm_idx)) * g.inv_dx;
    Float psi_ey_next = pml.be * y.field(ids.psi_ey) + pml.ce * dHz_dx;
    Float curlH_y = dHx_dz - (pml.inv_ke * dHz_dx + psi_ey_next);

    Float dHy_dx = dr::select(g.x_is_0, Float(Scalar(0)),
                              hy_next - dr::gather<Float>(hy_next, g.xm_idx)) * g.inv_dx;
    Float dHx_dy = (hx_next - dr::gather<Float>(hx_next, g.ym_idx)) * g.inv_dy;
    Float psi_ez_next = pml.be * y.field(ids.psi_ez) + pml.ce * dHy_dx;
    Float curlH_z = (pml.inv_ke * dHy_dx + psi_ez_next) - dHx_dy;

    Float ge_x = sig_ex / eps_ex;
    Float ge_y = sig_ey / eps_ey;
    Float ge_z = sig_ez / eps_ez;
    Float rx_rhs = has_plasma ? (curlH_x - jpx_next) : curlH_x;
    Float ry_rhs = has_plasma ? (curlH_y - jy_src - jpy_next) : (curlH_y - jy_src);
    Float rz_rhs = has_plasma ? (curlH_z - jz_src - jpz_next) : (curlH_z - jz_src);

    Float ex_next = ((Scalar(1) - hdt * ge_x) * Ex + (dt_op / eps_ex) * rx_rhs) / (Scalar(1) + hdt * ge_x);
    Float ey_next = ((Scalar(1) - hdt * ge_y) * Ey + (dt_op / eps_ey) * ry_rhs) / (Scalar(1) + hdt * ge_y);
    Float ez_next = ((Scalar(1) - hdt * ge_z) * Ez + (dt_op / eps_ez) * rz_rhs) / (Scalar(1) + hdt * ge_z);

    // Clamp tangential E = 0 at left x = 0 outer CPML wall and inside metal PEC backplate
    ey_next = dr::select(g.x_is_0, Float(Scalar(0)), ey_next);
    ez_next = dr::select(g.x_is_0, Float(Scalar(0)), ez_next);
    if (non_pec_ex != nullptr) ex_next = ex_next * (*non_pec_ex);
    if (non_pec_ey != nullptr) ey_next = ey_next * (*non_pec_ey);
    if (non_pec_ez != nullptr) ez_next = ez_next * (*non_pec_ez);

    // 5. Coupled 3D Joule + magnetic-hysteresis heating (sub-stepped for unconditional 3D stability)
    Float e_sq_cc = Scalar(0.5) * (Ex * Ex + ex_next * ex_next +
                                   Ey * Ey + ey_next * ey_next +
                                   Ez * Ez + ez_next * ez_next);
    Float h_sq_cc = Scalar(0.5) * (Hx * Hx + hx_next * hx_next +
                                   Hy * Hy + hy_next * hy_next +
                                   Hz * Hz + hz_next * hz_next);
    Float q_em = static_cast<Scalar>(mat.joule_gain) * (sige_cc * e_sq_cc + sigm_cc * h_sq_cc) * coat_win_cc;

    const Scalar hc     = static_cast<Scalar>(mat.h_cool);
    const int n_sub     = std::max(1, thermal_substeps);
    Float dt_th         = dt_op * static_cast<Scalar>(1.0 / static_cast<double>(n_sub));
    Float hdt_th        = Scalar(0.5) * dt_th;
    Float t_cur         = T;
    for (int sub = 0; sub < n_sub; ++sub) {
        Float div_q = g.thermal_div(t_cur, kap_cc);
        Float t_raw = ((Scalar(1) - hdt_th * hc) * t_cur + dt_th * (div_q + q_em)) /
                      (Scalar(1) + hdt_th * hc);
        t_cur = dr::select(g.x_is_0 | g.x_is_last, Float(Scalar(0)), t_raw);
        if (non_pec_cc != nullptr)
            t_cur = t_cur * (*non_pec_cc);
    }

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.ex, std::move(ex_next));
    out.set_field(ids.ey, std::move(ey_next));
    out.set_field(ids.ez, std::move(ez_next));
    out.set_field(ids.hx, std::move(hx_next));
    out.set_field(ids.hy, std::move(hy_next));
    out.set_field(ids.hz, std::move(hz_next));
    out.set_field(ids.psi_ey, std::move(psi_ey_next));
    out.set_field(ids.psi_ez, std::move(psi_ez_next));
    out.set_field(ids.psi_hy, std::move(psi_hy_next));
    out.set_field(ids.psi_hz, std::move(psi_hz_next));
    out.set_field(ids.temp, std::move(t_cur));
    out.set_field(ids.jpx, std::move(jpx_next));
    out.set_field(ids.jpy, std::move(jpy_next));
    out.set_field(ids.jpz, std::move(jpz_next));
    return out;
}

// ===========================================================================
// 4. Complex 3D Bloch-Periodic Oblique Vector Maxwell Stepper
//    Exact phase-shifted wrap exp(+/- i Phi_y, +/- i Phi_z) across y & z!
// ===========================================================================

struct Bloch3DFieldIds {
    ex::FieldId ex_r, ey_r, ez_r, hx_r, hy_r, hz_r;
    ex::FieldId ex_i, ey_i, ez_i, hx_i, hy_i, hz_i;
    ex::FieldId pey_r, pez_r, phy_r, phz_r;
    ex::FieldId pey_i, pez_i, phy_i, phz_i;
};

struct BlochPhase {
    double cos_py = 1.0, sin_py = 0.0;
    double cos_pz = 1.0, sin_pz = 0.0;
};

template <ex::FieldBackend B>
[[nodiscard]] ex::SimulationState<B> step_3d_bloch_oblique(
    const ex::SimulationState<B> &y,
    typename B::Scalar dt,
    const YeeGrid3D<B> &g,
    const CpmlX<B> &pml,
    const BlochPhase &bp,
    const typename B::Float &rho_win,
    const typename B::Float &coat_win_cc,
    const typename B::Float &eps_solid_cc,
    const typename B::Float &sige_solid_cc,
    const typename B::Float &mu_solid_cc,
    const typename B::Float &sigm_solid_cc,
    const typename B::Float &t_aero_cc,
    const typename B::Float &jyr_src,
    const typename B::Float &jyi_src,
    const typename B::Float &jzr_src,
    const typename B::Float &jzi_src,
    const Bloch3DFieldIds &ids,
    const detail::CoupledMaterialParams &mat,
    const typename B::Float *non_pec_ex = nullptr,
    const typename B::Float *non_pec_ey = nullptr,
    const typename B::Float *non_pec_ez = nullptr,
    const typename B::Float *surf_eps_add = nullptr,
    const typename B::Float *surf_sig_add = nullptr,
    const detail::CoreBondParams<B> *cb = nullptr) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;

    const Float &Exr = y.field(ids.ex_r), &Exi = y.field(ids.ex_i);
    const Float &Eyr = y.field(ids.ey_r), &Eyi = y.field(ids.ey_i);
    const Float &Ezr = y.field(ids.ez_r), &Ezi = y.field(ids.ez_i);
    const Float &Hxr = y.field(ids.hx_r), &Hxi = y.field(ids.hx_i);
    const Float &Hyr = y.field(ids.hy_r), &Hyi = y.field(ids.hy_i);
    const Float &Hzr = y.field(ids.hz_r), &Hzi = y.field(ids.hz_i);

    Float dt_op = B::opaque_scalar(dt);
    Float hdt   = Scalar(0.5) * dt_op;

    // 1. Real-valued effective tensors (identical Dual-Curie & bondline physics)
    Float c_arg_lo = dr::clip((t_aero_cc - static_cast<Scalar>(detail::kCurieTempC)) *
                              static_cast<Scalar>(1.0 / detail::kCurieWidthC),
                              Float(Scalar(-40)), Float(Scalar(40)));
    Float curie_lo = dr::rcp(Scalar(1) + dr::exp(c_arg_lo));
    Float curie_mu = curie_lo;
    Float curie_sm = curie_lo;
    if (cb != nullptr && (cb->low_curie_mu != nullptr || cb->low_curie_sm != nullptr)) {
        Float c_arg_hi = dr::clip((t_aero_cc - static_cast<Scalar>(detail::kCurieIronC)) *
                                  static_cast<Scalar>(1.0 / detail::kCurieWidthC),
                                  Float(Scalar(-40)), Float(Scalar(40)));
        Float curie_hi = dr::rcp(Scalar(1) + dr::exp(c_arg_hi));
        if (cb->low_curie_mu != nullptr)
            curie_mu = curie_hi + (*cb->low_curie_mu) * (curie_lo - curie_hi);
        if (cb->low_curie_sm != nullptr)
            curie_sm = curie_hi + (*cb->low_curie_sm) * (curie_lo - curie_hi);
    }
    Float mu_s_eff = Scalar(1) + (mu_solid_cc - Scalar(1)) * curie_mu;
    Float sm_s_eff = sigm_solid_cc * curie_sm;

    const double core_eps = (cb != nullptr) ? cb->core_eps_r : detail::kCoreEpsR;
    const Scalar q_eps    = static_cast<Scalar>(mat.ramp_q_eps);
    const Scalar q_sig    = static_cast<Scalar>(mat.ramp_q_sig);
    Float w_eps    = rho_win / (Scalar(1) + q_eps * (Scalar(1) - rho_win));
    Float w_sig    = rho_win / (Scalar(1) + q_sig * (Scalar(1) - rho_win));
    Float eps_base = Scalar(1) + coat_win_cc * static_cast<Scalar>(core_eps - 1.0);

    Float eps_cc  = eps_base + w_eps * (eps_solid_cc - eps_base);
    Float sige_cc = w_sig * sige_solid_cc;
    Float mu_cc   = Scalar(1) + w_eps * (mu_s_eff - Scalar(1));
    Float sigm_cc = w_sig * sm_s_eff;

    if (cb != nullptr && cb->bond_em_frac != nullptr) {
        const Float &fb = *(cb->bond_em_frac);
        eps_cc  = eps_cc  * (Scalar(1) - fb) + fb * B::opaque_scalar(static_cast<Scalar>(cb->bond_eps_r));
        sige_cc = sige_cc * (Scalar(1) - fb) + fb * B::opaque_scalar(static_cast<Scalar>(cb->bond_sigma));
        mu_cc   = mu_cc   * (Scalar(1) - fb) + fb;
        sigm_cc = sigm_cc * (Scalar(1) - fb);
    }
    if (surf_eps_add != nullptr)
        eps_cc = eps_cc + (*surf_eps_add);
    if (surf_sig_add != nullptr)
        sige_cc = sige_cc + (*surf_sig_add);

    Float mu_hx = g.cell_to_hx(mu_cc), mu_hy = g.cell_to_hy(mu_cc), mu_hz = g.cell_to_hz(mu_cc);
    Float sm_hx = g.cell_to_hx(sigm_cc), sm_hy = g.cell_to_hy(sigm_cc), sm_hz = g.cell_to_hz(sigm_cc);
    Float eps_ex = g.cell_to_ex(eps_cc), eps_ey = g.cell_to_ey(eps_cc), eps_ez = g.cell_to_ez(eps_cc);
    Float sig_ex = g.cell_to_ex(sige_cc), sig_ey = g.cell_to_ey(sige_cc), sig_ez = g.cell_to_ez(sige_cc);

    Float cy = B::opaque_scalar(static_cast<Scalar>(bp.cos_py));
    Float sy = B::opaque_scalar(static_cast<Scalar>(bp.sin_py));
    Float cz = B::opaque_scalar(static_cast<Scalar>(bp.cos_pz));
    Float sz = B::opaque_scalar(static_cast<Scalar>(bp.sin_pz));

    // Helper: forward Bloch-shifted gather (iy+1 wraps with e^{+i Phi_y}, iz+1 wraps with e^{+i Phi_z})
    auto gather_yp = [&](const Float &fr, const Float &fi) -> std::pair<Float, Float> {
        Float gr = dr::gather<Float>(fr, g.yp_idx);
        Float gi = dr::gather<Float>(fi, g.yp_idx);
        return { dr::select(g.y_is_last, cy * gr - sy * gi, gr),
                 dr::select(g.y_is_last, sy * gr + cy * gi, gi) };
    };
    auto gather_zp = [&](const Float &fr, const Float &fi) -> std::pair<Float, Float> {
        Float gr = dr::gather<Float>(fr, g.zp_idx);
        Float gi = dr::gather<Float>(fi, g.zp_idx);
        return { dr::select(g.z_is_last, cz * gr - sz * gi, gr),
                 dr::select(g.z_is_last, sz * gr + cz * gi, gi) };
    };
    // Helper: backward Bloch-shifted gather (iy-1 wraps with e^{-i Phi_y}, iz-1 wraps with e^{-i Phi_z})
    auto gather_ym = [&](const Float &fr, const Float &fi) -> std::pair<Float, Float> {
        Float gr = dr::gather<Float>(fr, g.ym_idx);
        Float gi = dr::gather<Float>(fi, g.ym_idx);
        return { dr::select(g.y_is_0, cy * gr + sy * gi, gr),
                 dr::select(g.y_is_0, -sy * gr + cy * gi, gi) };
    };
    auto gather_zm = [&](const Float &fr, const Float &fi) -> std::pair<Float, Float> {
        Float gr = dr::gather<Float>(fr, g.zm_idx);
        Float gi = dr::gather<Float>(fi, g.zm_idx);
        return { dr::select(g.z_is_0, cz * gr + sz * gi, gr),
                 dr::select(g.z_is_0, -sz * gr + cz * gi, gi) };
    };

    // 2. Faraday update (complex)
    auto [Ezr_yp, Ezi_yp] = gather_yp(Ezr, Ezi);
    auto [Eyr_zp, Eyi_zp] = gather_zp(Eyr, Eyi);
    Float cEx_r = (Ezr_yp - Ezr) * g.inv_dy - (Eyr_zp - Eyr) * g.inv_dz;
    Float cEx_i = (Ezi_yp - Ezi) * g.inv_dy - (Eyi_zp - Eyi) * g.inv_dz;

    auto [Exr_zp, Exi_zp] = gather_zp(Exr, Exi);
    Float dEzr_dx = dr::select(g.x_is_last, -Ezr, dr::gather<Float>(Ezr, g.xp_idx) - Ezr) * g.inv_dx;
    Float dEzi_dx = dr::select(g.x_is_last, -Ezi, dr::gather<Float>(Ezi, g.xp_idx) - Ezi) * g.inv_dx;
    Float phy_r_n = pml.bh * y.field(ids.phy_r) + pml.ch * dEzr_dx;
    Float phy_i_n = pml.bh * y.field(ids.phy_i) + pml.ch * dEzi_dx;
    Float cEy_r   = (Exr_zp - Exr) * g.inv_dz - (pml.inv_kh * dEzr_dx + phy_r_n);
    Float cEy_i   = (Exi_zp - Exi) * g.inv_dz - (pml.inv_kh * dEzi_dx + phy_i_n);

    auto [Exr_yp, Exi_yp] = gather_yp(Exr, Exi);
    Float dEyr_dx = dr::select(g.x_is_last, -Eyr, dr::gather<Float>(Eyr, g.xp_idx) - Eyr) * g.inv_dx;
    Float dEyi_dx = dr::select(g.x_is_last, -Eyi, dr::gather<Float>(Eyi, g.xp_idx) - Eyi) * g.inv_dx;
    Float phz_r_n = pml.bh * y.field(ids.phz_r) + pml.ch * dEyr_dx;
    Float phz_i_n = pml.bh * y.field(ids.phz_i) + pml.ch * dEyi_dx;
    Float cEz_r   = (pml.inv_kh * dEyr_dx + phz_r_n) - (Exr_yp - Exr) * g.inv_dy;
    Float cEz_i   = (pml.inv_kh * dEyi_dx + phz_i_n) - (Exi_yp - Exi) * g.inv_dy;

    Float gh_x = sm_hx / mu_hx, gh_y = sm_hy / mu_hy, gh_z = sm_hz / mu_hz;
    Float cx_h = Scalar(1) / (Scalar(1) + hdt * gh_x), ax_h = (Scalar(1) - hdt * gh_x) * cx_h, bx_h = (dt_op / mu_hx) * cx_h;
    Float cy_h = Scalar(1) / (Scalar(1) + hdt * gh_y), ay_h = (Scalar(1) - hdt * gh_y) * cy_h, by_h = (dt_op / mu_hy) * cy_h;
    Float cz_h = Scalar(1) / (Scalar(1) + hdt * gh_z), az_h = (Scalar(1) - hdt * gh_z) * cz_h, bz_h = (dt_op / mu_hz) * cz_h;

    Float hxr_n = ax_h * Hxr - bx_h * cEx_r;
    Float hxi_n = ax_h * Hxi - bx_h * cEx_i;
    Float hyr_n = ay_h * Hyr - by_h * cEy_r;
    Float hyi_n = ay_h * Hyi - by_h * cEy_i;
    Float hzr_n = az_h * Hzr - bz_h * cEz_r;
    Float hzi_n = az_h * Hzi - bz_h * cEz_i;

    // 3. Ampere update (complex)
    auto [hzr_ym, hzi_ym] = gather_ym(hzr_n, hzi_n);
    auto [hyr_zm, hyi_zm] = gather_zm(hyr_n, hyi_n);
    Float cHx_r = (hzr_n - hzr_ym) * g.inv_dy - (hyr_n - hyr_zm) * g.inv_dz;
    Float cHx_i = (hzi_n - hzi_ym) * g.inv_dy - (hyi_n - hyi_zm) * g.inv_dz;

    auto [hxr_zm, hxi_zm] = gather_zm(hxr_n, hxi_n);
    Float dHzr_dx = dr::select(g.x_is_0, Float(Scalar(0)), hzr_n - dr::gather<Float>(hzr_n, g.xm_idx)) * g.inv_dx;
    Float dHzi_dx = dr::select(g.x_is_0, Float(Scalar(0)), hzi_n - dr::gather<Float>(hzi_n, g.xm_idx)) * g.inv_dx;
    Float pey_r_n = pml.be * y.field(ids.pey_r) + pml.ce * dHzr_dx;
    Float pey_i_n = pml.be * y.field(ids.pey_i) + pml.ce * dHzi_dx;
    Float cHy_r   = (hxr_n - hxr_zm) * g.inv_dz - (pml.inv_ke * dHzr_dx + pey_r_n);
    Float cHy_i   = (hxi_n - hxi_zm) * g.inv_dz - (pml.inv_ke * dHzi_dx + pey_i_n);

    auto [hxr_ym, hxi_ym] = gather_ym(hxr_n, hxi_n);
    Float dHyr_dx = dr::select(g.x_is_0, Float(Scalar(0)), hyr_n - dr::gather<Float>(hyr_n, g.xm_idx)) * g.inv_dx;
    Float dHyi_dx = dr::select(g.x_is_0, Float(Scalar(0)), hyi_n - dr::gather<Float>(hyi_n, g.xm_idx)) * g.inv_dx;
    Float pez_r_n = pml.be * y.field(ids.pez_r) + pml.ce * dHyr_dx;
    Float pez_i_n = pml.be * y.field(ids.pez_i) + pml.ce * dHyi_dx;
    Float cHz_r   = (pml.inv_ke * dHyr_dx + pez_r_n) - (hxr_n - hxr_ym) * g.inv_dy;
    Float cHz_i   = (pml.inv_ke * dHyi_dx + pez_i_n) - (hxi_n - hxi_ym) * g.inv_dy;

    Float ge_x = sig_ex / eps_ex, ge_y = sig_ey / eps_ey, ge_z = sig_ez / eps_ez;
    Float cx_e = Scalar(1) / (Scalar(1) + hdt * ge_x), ax_e = (Scalar(1) - hdt * ge_x) * cx_e, bx_e = (dt_op / eps_ex) * cx_e;
    Float cy_e = Scalar(1) / (Scalar(1) + hdt * ge_y), ay_e = (Scalar(1) - hdt * ge_y) * cy_e, by_e = (dt_op / eps_ey) * cy_e;
    Float cz_e = Scalar(1) / (Scalar(1) + hdt * ge_z), az_e = (Scalar(1) - hdt * ge_z) * cz_e, bz_e = (dt_op / eps_ez) * cz_e;

    Float exr_n = ax_e * Exr + bx_e * cHx_r;
    Float exi_n = ax_e * Exi + bx_e * cHx_i;
    Float eyr_n = ay_e * Eyr + by_e * (cHy_r - jyr_src);
    Float eyi_n = ay_e * Eyi + by_e * (cHy_i - jyi_src);
    Float ezr_n = az_e * Ezr + bz_e * (cHz_r - jzr_src);
    Float ezi_n = az_e * Ezi + bz_e * (cHz_i - jzi_src);

    eyr_n = dr::select(g.x_is_0, Float(Scalar(0)), eyr_n);
    eyi_n = dr::select(g.x_is_0, Float(Scalar(0)), eyi_n);
    ezr_n = dr::select(g.x_is_0, Float(Scalar(0)), ezr_n);
    ezi_n = dr::select(g.x_is_0, Float(Scalar(0)), ezi_n);

    if (non_pec_ex != nullptr) { exr_n = exr_n * (*non_pec_ex); exi_n = exi_n * (*non_pec_ex); }
    if (non_pec_ey != nullptr) { eyr_n = eyr_n * (*non_pec_ey); eyi_n = eyi_n * (*non_pec_ey); }
    if (non_pec_ez != nullptr) { ezr_n = ezr_n * (*non_pec_ez); ezi_n = ezi_n * (*non_pec_ez); }

    ex::SimulationState<B> out = y.clone_zeros();
    out.set_field(ids.ex_r, std::move(exr_n)); out.set_field(ids.ex_i, std::move(exi_n));
    out.set_field(ids.ey_r, std::move(eyr_n)); out.set_field(ids.ey_i, std::move(eyi_n));
    out.set_field(ids.ez_r, std::move(ezr_n)); out.set_field(ids.ez_i, std::move(ezi_n));
    out.set_field(ids.hx_r, std::move(hxr_n)); out.set_field(ids.hx_i, std::move(hxi_n));
    out.set_field(ids.hy_r, std::move(hyr_n)); out.set_field(ids.hy_i, std::move(hyi_n));
    out.set_field(ids.hz_r, std::move(hzr_n)); out.set_field(ids.hz_i, std::move(hzi_n));
    out.set_field(ids.pey_r, std::move(pey_r_n)); out.set_field(ids.pey_i, std::move(pey_i_n));
    out.set_field(ids.pez_r, std::move(pez_r_n)); out.set_field(ids.pez_i, std::move(pez_i_n));
    out.set_field(ids.phy_r, std::move(phy_r_n)); out.set_field(ids.phy_i, std::move(phy_i_n));
    out.set_field(ids.phz_r, std::move(phz_r_n)); out.set_field(ids.phz_i, std::move(phz_i_n));
    return out;
}

// ===========================================================================
// 5. 3D Multi-Scale Pyramid + Coating Subvolume Grid (D4 Symmetry, Helmholtz, Thermal)
// ===========================================================================

template <ex::FieldBackend B>
[[nodiscard]] typename B::Float sample_trilinear_3d(
    const typename B::Float &field,
    size_t nx, size_t ny, size_t nz,
    const typename B::Float &u,
    const typename B::Float &v,
    const typename B::Float &w) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using Int32  = typename B::Int32;
    using UInt32 = typename B::UInt32;

    // x is clamped [0, nx-1], y & z are periodic [0, ny), [0, nz)
    Float fx = dr::clip(u * static_cast<Scalar>(nx - 1), Float(Scalar(0)), Float(static_cast<Scalar>(nx - 1)));
    Float fy = v * static_cast<Scalar>(ny);
    Float fz = w * static_cast<Scalar>(nz);

    Float fx0 = dr::floor(dr::detach(fx));
    Float fy0 = dr::floor(dr::detach(fy));
    Float fz0 = dr::floor(dr::detach(fz));
    Float wx  = fx - fx0;
    Float wy  = fy - fy0;
    Float wz  = fz - fz0;

    const int32_t nxi = static_cast<int32_t>(nx);
    const int32_t nyi = static_cast<int32_t>(ny);
    const int32_t nzi = static_cast<int32_t>(nz);
    const uint32_t nx32  = static_cast<uint32_t>(nx);
    const uint32_t ny32  = static_cast<uint32_t>(ny);
    const uint32_t nz32  = static_cast<uint32_t>(nz);
    const uint32_t nxy32 = nx32 * ny32;

    Int32 ix0_i = Int32(fx0);
    Int32 iy0_i = Int32(fy0);
    Int32 iz0_i = Int32(fz0);

    UInt32 ix0 = UInt32(dr::clip(ix0_i, 0, nxi - 1));
    UInt32 ix1 = UInt32(dr::clip(ix0_i + 1, 0, nxi - 1));
    UInt32 iy0 = UInt32(((iy0_i % nyi) + nyi) % nyi);
    UInt32 iy1 = (iy0 + 1u) % ny32;
    UInt32 iz0 = UInt32(((iz0_i % nzi) + nzi) % nzi);
    UInt32 iz1 = (iz0 + 1u) % nz32;

    auto g3 = [&](const UInt32 &ix, const UInt32 &iy, const UInt32 &iz) -> Float {
        return dr::gather<Float>(field, iz * nxy32 + iy * nx32 + ix);
    };

    Float c000 = g3(ix0, iy0, iz0), c100 = g3(ix1, iy0, iz0);
    Float c010 = g3(ix0, iy1, iz0), c110 = g3(ix1, iy1, iz0);
    Float c001 = g3(ix0, iy0, iz1), c101 = g3(ix1, iy0, iz1);
    Float c011 = g3(ix0, iy1, iz1), c111 = g3(ix1, iy1, iz1);

    Float c00 = dr::fmadd(wx, c100 - c000, c000);
    Float c10 = dr::fmadd(wx, c110 - c010, c010);
    Float c01 = dr::fmadd(wx, c101 - c001, c001);
    Float c11 = dr::fmadd(wx, c111 - c011, c011);

    Float c0 = dr::fmadd(wy, c10 - c00, c00);
    Float c1 = dr::fmadd(wy, c11 - c01, c01);
    return dr::fmadd(wz, c1 - c0, c0);
}

template <ex::FieldBackend B>
class MultiScalePyramid3D {
public:
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;

    MultiScalePyramid3D(size_t nx, size_t ny, size_t nz, size_t num_octaves = 3,
                        double init_hurst = 0.75, uint64_t seed = 20260401ULL,
                        double init_noise_std = 0.14)
        : m_nx(nx), m_ny(ny), m_nz(nz) {
        std::vector<std::array<size_t, 3>> dims;
        size_t div = 1;
        for (size_t k = 0; k < num_octaves; ++k) {
            size_t ox = std::max<size_t>(2, (m_nx + div - 1) / div);
            size_t oy = std::max<size_t>(2, (m_ny + div - 1) / div);
            size_t oz = std::max<size_t>(2, (m_nz + div - 1) / div);
            if (!dims.empty() && dims.back()[0] == ox && dims.back()[1] == oy && dims.back()[2] == oz)
                break;
            dims.push_back({ ox, oy, oz });
            div <<= 1;
        }
        std::reverse(dims.begin(), dims.end());
        m_dims = std::move(dims);

        const size_t n_fine  = m_nx * m_ny * m_nz;
        const uint32_t nx32  = static_cast<uint32_t>(m_nx);
        const uint32_t ny32  = static_cast<uint32_t>(m_ny);
        const uint32_t nxy32 = nx32 * ny32;
        UInt32 flat = B::arange_u32(n_fine);
        UInt32 iz   = flat / nxy32;
        UInt32 rem  = flat - iz * nxy32;
        UInt32 iy   = rem / nx32;
        UInt32 ix   = rem - iy * nx32;

        m_u = Float(ix) / static_cast<Scalar>(std::max<size_t>(1, m_nx - 1));
        m_v = Float(iy) / static_cast<Scalar>(m_ny);
        m_w = Float(iz) / static_cast<Scalar>(m_nz);
        m_hurst = B::full(static_cast<Scalar>(init_hurst), 1);
        dr::eval(m_u, m_v, m_w, m_hurst);

        for (size_t l = 0; l < m_dims.size(); ++l) {
            const size_t cnt = m_dims[l][0] * m_dims[l][1] * m_dims[l][2];
            Float z = B::normal(cnt, Scalar(0), static_cast<Scalar>(init_noise_std),
                                seed + l * 0x9E3779B97F4A7C15ULL);
            // Gentle graded-dome warm start on the coarsest octave (narrower near front x=0, wider near back x=1)
            if (l == 0) {
                auto zh = B::to_host(z);
                const size_t ox = m_dims[0][0], oy = m_dims[0][1], oz = m_dims[0][2];
                for (size_t k = 0; k < oz; ++k) {
                    double cz = std::cos(2.0 * std::numbers::pi * (static_cast<double>(k) + 0.5) / static_cast<double>(oz));
                    for (size_t j = 0; j < oy; ++j) {
                        double cy = std::cos(2.0 * std::numbers::pi * (static_cast<double>(j) + 0.5) / static_cast<double>(oy));
                        double r_dome = -0.35 * (cy + cz); // positive at unit-cell center (y=z=0.5)
                        for (size_t i = 0; i < ox; ++i) {
                            double depth = static_cast<double>(i) / static_cast<double>(std::max<size_t>(1, ox - 1));
                            double bias  = -0.35 + 0.85 * depth + 0.45 * r_dome;
                            zh[(k * oy + j) * ox + i] += static_cast<Scalar>(bias);
                        }
                    }
                }
                z = B::from_host(zh);
            }
            dr::eval(z);
            m_octaves.push_back(std::move(z));
        }
    }

    void register_params(ex::DesignSpace<B> &ds, const std::string &prefix = "pyr3d", double lr_scale = 1.0) {
        for (size_t l = 0; l < m_octaves.size(); ++l) {
            ds.add(prefix + "_oct" + std::to_string(l), m_octaves[l],
                   { m_dims[l][2], m_dims[l][1], m_dims[l][0] }, lr_scale);
        }
        ds.add_bounded(prefix + "_hurst", m_hurst, Scalar(0.10), Scalar(2.5), { 1 }, lr_scale * 0.25);
    }

    [[nodiscard]] Float &hurst() noexcept { return m_hurst; }
    [[nodiscard]] const Float &hurst() const noexcept { return m_hurst; }

    [[nodiscard]] Float synthesize() const {
        const size_t L   = m_octaves.size();
        const Scalar ln2 = static_cast<Scalar>(std::log(2.0));
        Float w_sq_sum   = B::zeros(1);
        std::vector<Float> weights;
        weights.reserve(L);
        for (size_t l = 0; l < L; ++l) {
            Float wl = dr::exp(-static_cast<Scalar>(l) * ln2 * m_hurst);
            w_sq_sum = w_sq_sum + wl * wl;
            weights.push_back(std::move(wl));
        }
        Float inv_norm = Scalar(1) / dr::sqrt(w_sq_sum);

        Float out = B::zeros(m_nx * m_ny * m_nz);
        for (size_t l = 0; l < L; ++l) {
            Float up = (m_dims[l][0] == m_nx && m_dims[l][1] == m_ny && m_dims[l][2] == m_nz)
                           ? m_octaves[l]
                           : sample_trilinear_3d<B>(m_octaves[l], m_dims[l][0], m_dims[l][1], m_dims[l][2],
                                                    m_u, m_v, m_w);
            out = dr::fmadd(weights[l] * inv_norm, up, out);
        }
        return out;
    }

private:
    size_t m_nx = 0, m_ny = 0, m_nz = 0;
    Float m_u, m_v, m_w, m_hurst;
    std::vector<std::array<size_t, 3>> m_dims;
    std::vector<Float> m_octaves;
};

template <ex::FieldBackend B>
struct CoatGrid3D {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;
    using Mask   = typename B::Mask;

    size_t nx = 0, ny = 0, nz = 0, n_cells = 0;
    double dx = 0.0;
    Scalar inv_dx = Scalar(0), inv_dx2 = Scalar(0);

    UInt32 xm_idx, xp_idx, ym_idx, yp_idx, zm_idx, zp_idx;
    Mask x_is_0, x_is_last;
    Float front_mask, back_mask;
    std::array<UInt32, 8> d4_idx;

    CoatGrid3D(size_t nx_, size_t ny_, size_t nz_, double dx_)
        : nx(nx_), ny(ny_), nz(nz_), n_cells(nx_ * ny_ * nz_),
          dx(dx_),
          inv_dx(static_cast<Scalar>(1.0 / dx_)),
          inv_dx2(static_cast<Scalar>(1.0 / (dx_ * dx_))) {
        EXIGENCE_CHECK(ny == nz, "CoatGrid3D exact D4 symmetry requires ny == nz.");
        const uint32_t nx32  = static_cast<uint32_t>(nx);
        const uint32_t ny32  = static_cast<uint32_t>(ny);
        const uint32_t nz32  = static_cast<uint32_t>(nz);
        const uint32_t nxy32 = nx32 * ny32;

        UInt32 flat = B::arange_u32(n_cells);
        UInt32 iz   = flat / nxy32;
        UInt32 rem  = flat - iz * nxy32;
        UInt32 iy   = rem / nx32;
        UInt32 ix   = rem - iy * nx32;

        x_is_0    = (ix == 0u);
        x_is_last = (ix == (nx32 - 1u));
        front_mask = dr::select(x_is_0,    Float(Scalar(1)), Float(Scalar(0)));
        back_mask  = dr::select(x_is_last, Float(Scalar(1)), Float(Scalar(0)));

        UInt32 ix_m = dr::select(ix > 0u, ix - 1u, UInt32(0u));
        UInt32 ix_p = dr::minimum(ix + 1u, UInt32(nx32 - 1u));
        UInt32 iy_m = (iy + (ny32 - 1u)) % ny32;
        UInt32 iy_p = (iy + 1u) % ny32;
        UInt32 iz_m = (iz + (nz32 - 1u)) % nz32;
        UInt32 iz_p = (iz + 1u) % nz32;

        xm_idx = (iz * ny32 + iy) * nx32 + ix_m;
        xp_idx = (iz * ny32 + iy) * nx32 + ix_p;
        ym_idx = (iz * ny32 + iy_m) * nx32 + ix;
        yp_idx = (iz * ny32 + iy_p) * nx32 + ix;
        zm_idx = (iz_m * ny32 + iy) * nx32 + ix;
        zp_idx = (iz_p * ny32 + iy) * nx32 + ix;

        // Exact 8-fold square dihedral group D4 on every x slice
        for (int g = 0; g < 8; ++g) {
            std::vector<uint32_t> tbl(n_cells);
            for (size_t z = 0; z < nz; ++z) {
                for (size_t y = 0; y < ny; ++y) {
                    size_t ty = y, tz = z;
                    if (g & 1) ty = ny - 1 - ty;
                    if (g & 2) tz = nz - 1 - tz;
                    if (g & 4) std::swap(ty, tz);
                    for (size_t x = 0; x < nx; ++x)
                        tbl[(z * ny + y) * nx + x] = static_cast<uint32_t>((tz * ny + ty) * nx + x);
                }
            }
            d4_idx[static_cast<size_t>(g)] = dr::load<UInt32>(tbl.data(), tbl.size());
            dr::eval(d4_idx[static_cast<size_t>(g)]);
        }
        dr::eval(xm_idx, xp_idx, ym_idx, yp_idx, zm_idx, zp_idx, x_is_0, x_is_last, front_mask, back_mask);
    }

    [[nodiscard]] Float symmetrize_d4(const Float &f) const {
        Float acc = dr::gather<Float>(f, d4_idx[0]);
        for (size_t g = 1; g < 8; ++g)
            acc = acc + dr::gather<Float>(f, d4_idx[g]);
        return Scalar(0.125) * acc;
    }

    // Exact SPD 7-point Laplacian: homogeneous Neumann in x (clamped), periodic in y & z
    [[nodiscard]] Float laplacian(const Float &u) const {
        Float ul = dr::gather<Float>(u, xm_idx);
        Float ur = dr::gather<Float>(u, xp_idx);
        Float ud = dr::gather<Float>(u, ym_idx);
        Float uu = dr::gather<Float>(u, yp_idx);
        Float ub = dr::gather<Float>(u, zm_idx);
        Float uf = dr::gather<Float>(u, zp_idx);
        return (ul + ur + ud + uu + ub + uf - Scalar(6) * u) * inv_dx2;
    }

    // Exact SPD 3D steady-state thermal operator on the coating volume:
    //   -div(kap grad u) + front_robin * u + back_bondline_dirichlet * u
    [[nodiscard]] Float apply_thermal_spd(const Float &u,
                                          const Float &kap_cc,
                                          double h_front_total,
                                          double bond_th_frac,
                                          double bond_kappa) const {
        auto harm = [](const Float &a, const Float &b) -> Float {
            return (Scalar(2) * a * b) / dr::maximum(a + b, Float(Scalar(1e-12)));
        };
        Float kx = harm(kap_cc, dr::gather<Float>(kap_cc, xp_idx));
        Float ky = harm(kap_cc, dr::gather<Float>(kap_cc, yp_idx));
        Float kz = harm(kap_cc, dr::gather<Float>(kap_cc, zp_idx));

        Float fx = dr::select(x_is_last, Float(Scalar(0)), kx * (dr::gather<Float>(u, xp_idx) - u) * inv_dx);
        Float fy = ky * (dr::gather<Float>(u, yp_idx) - u) * inv_dx;
        Float fz = kz * (dr::gather<Float>(u, zp_idx) - u) * inv_dx;

        Float fx_m = dr::select(x_is_0, Float(Scalar(0)), dr::gather<Float>(fx, xm_idx));
        Float fy_m = dr::gather<Float>(fy, ym_idx);
        Float fz_m = dr::gather<Float>(fz, zm_idx);

        Float neg_div = -((fx - fx_m) + (fy - fy_m) + (fz - fz_m)) * inv_dx;

        // Back-face conductance to metal PEC backplate (at u = 0 => T = T_back) through series bondline
        Float k_back_eff = kap_cc;
        if (bond_th_frac > 1e-6) {
            const Scalar ft = static_cast<Scalar>(std::clamp(bond_th_frac, 0.0, 0.95));
            k_back_eff = dr::rcp((Scalar(1) - ft) * dr::rcp(dr::maximum(kap_cc, Float(Scalar(1e-8)))) +
                                 ft * static_cast<Scalar>(1.0 / std::max(1e-8, bond_kappa)));
        }
        Float back_cond  = back_mask * (Scalar(2) * k_back_eff * inv_dx2);
        Float front_cond = front_mask * static_cast<Scalar>(h_front_total / dx);
        return neg_div + (front_cond + back_cond) * u;
    }
};

} // namespace detail3d

// ===========================================================================
// Study 4: Full 3D Periodic / Bloch-Floquet D4-Isotropic Multi-Material Co-Design
// ===========================================================================

template <ex::FieldBackend B>
[[nodiscard]] Study4Summary run_study4_3d_periodic_absorber(const RunConfig &cfg) {
    using Scalar = typename B::Scalar;
    using Float  = typename B::Float;
    using UInt32 = typename B::UInt32;

    const auto t_start_wall = std::chrono::steady_clock::now();
    const std::filesystem::path study_dir = cfg.out_dir / "study4";
    std::filesystem::create_directories(study_dir);

    constexpr size_t kNumMats = kCatalogSize;
    const auto &catalog       = cfg.use_polymer_cat ? polymer_magnetic_catalog() : ceramic_hightemp_catalog();
    const CoreMatrixSpec &core         = cfg.core;
    const AdhesiveSpec &active_adh     = find_adhesive(cfg.adhesive);
    const PecSubstrateSpec &active_sub = find_substrate(cfg.substrate);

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

    // 1. 3D Periodic/Bloch Unit-Cell Grid Geometry
    //    Exact electrical thickness match to active flight-regime profile:
    //    d_lam0 = (cfg.coat_max_x - cfg.coat_min_x) * cfg.carrier_f0 (e.g. 0.440 lambda_0 = 13.2 mm @ 10 GHz)
    const size_t n_layers        = std::max<size_t>(2, cfg.num_layers);
    const double d_lam0          = (cfg.coat_max_x - cfg.coat_min_x) * cfg.carrier_f0;
    const size_t cells_per_layer = (d_lam0 > 0.78) ? 5 : 4;
    const size_t coat_nx         = n_layers * cells_per_layer; // 16 (sub), 20 (super), 25 (hyper)
    const size_t ny              = 16;
    const size_t nz              = 16;
    const size_t n_pml           = 10;
    const size_t src_ix          = 12;
    const size_t rx_ix           = 16;
    const size_t plasma_ix_min   = 20;
    const size_t coat_ix_min     = 24;
    const size_t coat_ix_max     = coat_ix_min + coat_nx;
    const size_t nx              = coat_ix_max + 16;
    const size_t n_cells         = nx * ny * nz;
    const size_t n_coat_cells    = coat_nx * ny * nz;

    const double dx         = 1.0 / 96.0;
    const double f0_3d      = d_lam0 / (static_cast<double>(coat_nx) * dx);
    const double T0_3d      = 1.0 / f0_3d;
    const double pitch_lam0 = static_cast<double>(ny) * dx * f0_3d;
    const double lam0_mm    = 299.792458 / std::max(0.1, cfg.ref_freq_ghz);
    const double d_mm_ref   = d_lam0 * lam0_mm;
    const double pitch_mm   = pitch_lam0 * lam0_mm;
    const double dt_d       = 0.48 * dx; // 83.1% of 3D Courant limit dx/sqrt(3)
    const Scalar dt_s       = static_cast<Scalar>(dt_d);
    const size_t steps_tr   = 560;
    const size_t seg_tr     = 10;
    const int th_substeps   = (max_kappa * dt_d / (dx * dx) > 0.11) ? 3 : 2;

    std::cout << "[study4-3d] grid=" << nx << "x" << ny << "x" << nz << " (" << n_cells << " voxels)"
              << ", coat=" << coat_nx << "x" << ny << "x" << nz << " (" << n_layers << " plies x "
              << cells_per_layer << " vox), f0=" << std::fixed << std::setprecision(3) << f0_3d
              << ", d=" << d_lam0 << " lam0 (" << d_mm_ref << " mm @ " << cfg.ref_freq_ghz << " GHz)"
              << ", pitch=" << pitch_lam0 << " lam0 (" << pitch_mm << " mm)"
              << ", vox/lam0=" << (1.0 / (dx * f0_3d))
              << ", steps=" << steps_tr << " (" << (static_cast<double>(steps_tr) * dt_d / T0_3d) << " T0)"
              << ", dielectric_front_skin=" << (cfg.dielectric_front_skin ? "ON" : "OFF") << "\n";

    detail3d::YeeGrid3D<B> g(nx, ny, nz, dx);
    detail3d::CoatGrid3D<B> cg(coat_nx, ny, nz, dx);

    auto pml_left = detail3d::build_cpml_x<B>(g, n_pml, dt_d, f0_3d, false);
    auto pml_both = detail3d::build_cpml_x<B>(g, n_pml, dt_d, f0_3d, true);

    // Build gather/scatter index maps between full 3D grid (nx*ny*nz) and coating volume (coat_nx*ny*nz)
    std::vector<uint32_t> full_to_coat_h(n_cells, 0u);
    std::vector<uint32_t> coat_to_full_h(n_coat_cells, 0u);
    std::vector<uint32_t> full_layer_h(n_cells, 0u);
    std::vector<uint32_t> coat_layer_h(n_coat_cells, 0u);
    std::vector<Scalar> coat_win_h(n_cells, Scalar(0));
    std::vector<Scalar> non_pec_h(n_cells, Scalar(1));
    std::vector<Scalar> bond_col_full_h(n_cells, Scalar(0));
    std::vector<Scalar> surf_film_h(n_cells, Scalar(0));
    std::vector<Scalar> abl1_h(n_cells, Scalar(0));
    std::vector<Scalar> abl2_h(n_cells, Scalar(0));
    std::vector<Scalar> abl3_h(n_cells, Scalar(0));
    std::vector<Scalar> plasma_mask_h(n_cells, Scalar(0));
    std::vector<uint32_t> rx_idx_h;
    rx_idx_h.reserve(ny * nz);

    for (size_t iz = 0; iz < nz; ++iz) {
        for (size_t iy = 0; iy < ny; ++iy) {
            for (size_t ix = 0; ix < nx; ++ix) {
                const size_t fi = (iz * ny + iy) * nx + ix;
                if (ix == rx_ix)
                    rx_idx_h.push_back(static_cast<uint32_t>(fi));
                if (ix >= plasma_ix_min && ix < coat_ix_min)
                    plasma_mask_h[fi] = Scalar(1);
                if (ix >= coat_ix_min && ix < coat_ix_max) {
                    const size_t cix = ix - coat_ix_min;
                    const size_t ci  = (iz * ny + iy) * coat_nx + cix;
                    const size_t l   = std::min(n_layers - 1, cix / cells_per_layer);
                    full_to_coat_h[fi] = static_cast<uint32_t>(ci);
                    coat_to_full_h[ci] = static_cast<uint32_t>(fi);
                    full_layer_h[fi]   = static_cast<uint32_t>(l);
                    coat_layer_h[ci]   = static_cast<uint32_t>(l);
                    coat_win_h[fi]     = Scalar(1);
                    if (cix >= 1) abl1_h[fi] = Scalar(1);
                    if (cix >= 2) abl2_h[fi] = Scalar(1);
                    if (cix >= 3) abl3_h[fi] = Scalar(1);
                    if (cix == 0) surf_film_h[fi] = Scalar(1);
                    if (ix + 1 == coat_ix_max) bond_col_full_h[fi] = Scalar(1);
                } else if (ix >= coat_ix_max) {
                    non_pec_h[fi]    = Scalar(0);
                    full_layer_h[fi] = static_cast<uint32_t>(n_layers - 1);
                }
            }
        }
    }

    UInt32 full_to_coat_idx = dr::load<UInt32>(full_to_coat_h.data(), full_to_coat_h.size());
    UInt32 coat_to_full_idx = dr::load<UInt32>(coat_to_full_h.data(), coat_to_full_h.size());
    UInt32 full_layer_idx   = dr::load<UInt32>(full_layer_h.data(), full_layer_h.size());
    UInt32 coat_layer_idx   = dr::load<UInt32>(coat_layer_h.data(), coat_layer_h.size());
    UInt32 rx_idx           = dr::load<UInt32>(rx_idx_h.data(), rx_idx_h.size());
    Float coat_win_cc       = B::from_host(coat_win_h);
    Float non_pec_mask      = B::from_host(non_pec_h);
    Float bond_col_full     = B::from_host(bond_col_full_h);
    Float surf_film_cc      = B::from_host(surf_film_h);
    Float abl1_coat_cc      = B::from_host(abl1_h);
    Float abl2_coat_cc      = B::from_host(abl2_h);
    Float abl3_coat_cc      = B::from_host(abl3_h);
    Float plasma_mask_cc    = B::from_host(plasma_mask_h);
    dr::eval(full_to_coat_idx, coat_to_full_idx, full_layer_idx, coat_layer_idx, rx_idx,
             coat_win_cc, non_pec_mask, bond_col_full, surf_film_cc,
             abl1_coat_cc, abl2_coat_cc, abl3_coat_cc, plasma_mask_cc);

    auto embed_coat_to_full = [&](const Float &coat_field) -> Float {
        return dr::gather<Float>(coat_field, full_to_coat_idx) * coat_win_cc;
    };

    // Outer flush aerodynamic fairing skin masks on coating subvolume (nominal = 1 cell, eroded = 0, dilated = 2)
    auto make_skin_coat = [&](int cells_thick) -> Float {
        std::vector<Scalar> sh(n_coat_cells, Scalar(0));
        if (cfg.flush_outer_skin && cells_thick > 0) {
            for (size_t iz = 0; iz < nz; ++iz)
                for (size_t iy = 0; iy < ny; ++iy)
                    for (int ix = 0; ix < std::min<int>(cells_thick, static_cast<int>(coat_nx)); ++ix)
                        sh[(iz * ny + iy) * coat_nx + static_cast<size_t>(ix)] = Scalar(1);
        }
        Float out = B::from_host(sh);
        dr::eval(out);
        return out;
    };
    const int skin_n   = cfg.flush_outer_skin ? std::max(0, static_cast<int>(std::llround(cfg.skin_cells))) : 0;
    Float skin_ero_c   = make_skin_coat(std::max(0, skin_n - 1));
    Float skin_nom_c   = make_skin_coat(skin_n);
    Float skin_dil_c   = make_skin_coat(skin_n + 1);

    // Explicit finite-thickness adhesive bondline helper (identical physics to Study 3)
    struct Bondline3D {
        double em_frac_val = 0.0;
        double th_frac_val = 0.0;
        Float em_frac_full;
        Float th_frac_full;
        double eps_r = 1.0, sigma = 0.0, kappa = 5.0e-3;
        bool is_conductive = true;

        [[nodiscard]] detail::CoreBondParams<B> view(const Float *low_c_mu = nullptr,
                                                     const Float *low_c_sm = nullptr,
                                                     const CoreMatrixSpec &core_ref = syntactic_foam_core()) const {
            detail::CoreBondParams<B> p;
            p.core_eps_r   = core_ref.eps_r;
            p.core_kappa   = core_ref.kappa;
            p.bond_em_frac = (!is_conductive && em_frac_val > 1e-6) ? &em_frac_full : nullptr;
            p.bond_th_frac = (th_frac_val > 1e-6) ? &th_frac_full : nullptr;
            p.bond_eps_r   = eps_r;
            p.bond_sigma   = sigma;
            p.bond_kappa   = kappa;
            p.low_curie_mu = low_c_mu;
            p.low_curie_sm = low_c_sm;
            return p;
        }
    };
    auto build_bondline = [&](const AdhesiveSpec &adh) -> Bondline3D {
        Bondline3D bs;
        bs.eps_r         = adh.eps_r;
        bs.sigma         = adh.sigma;
        bs.kappa         = adh.kappa;
        bs.is_conductive = adh.is_conductive;
        const double cell_lam0 = dx * f0_3d;
        const double raw_f     = std::clamp(adh.thick_lam0 / std::max(1e-6, cell_lam0), 0.0, 0.90);
        bs.th_frac_val   = raw_f;
        bs.em_frac_val   = adh.is_conductive ? 0.0 : raw_f;
        bs.em_frac_full  = bond_col_full * static_cast<Scalar>(bs.em_frac_val);
        bs.th_frac_full  = bond_col_full * static_cast<Scalar>(bs.th_frac_val);
        dr::eval(bs.em_frac_full, bs.th_frac_full);
        return bs;
    };
    Bondline3D active_bond = build_bondline(active_adh);

    // Drude plasma sheath builder on 3D grid
    struct Plasma3D {
        bool active = false;
        Float wp2_cc, nu_cc;
    };
    auto build_plasma_3d = [&](double fp_over_f0, double nu_over_w0) -> Plasma3D {
        Plasma3D ps;
        ps.active = (fp_over_f0 > 1e-5);
        const double w0  = 2.0 * std::numbers::pi * f0_3d;
        const double wp2 = (fp_over_f0 * w0) * (fp_over_f0 * w0);
        const double nu  = nu_over_w0 * w0;
        ps.wp2_cc = plasma_mask_cc * static_cast<Scalar>(wp2);
        ps.nu_cc  = plasma_mask_cc * static_cast<Scalar>(nu);
        dr::eval(ps.wp2_cc, ps.nu_cc);
        return ps;
    };
    Plasma3D train_plasma = build_plasma_3d(cfg.plasma_robust ? 0.35 : 0.0, 0.20);

    // 2. State Schemas (Real 3D Maxwell + Thermal + Plasma AND Complex 3D Bloch Oblique)
    auto real_schema = ex::StateSchema::create();
    detail3d::Real3DFieldIds r_ids {
        .ex     = real_schema->add_field("Ex",     n_cells, 1),
        .ey     = real_schema->add_field("Ey",     n_cells, 1),
        .ez     = real_schema->add_field("Ez",     n_cells, 1),
        .hx     = real_schema->add_field("Hx",     n_cells, 1),
        .hy     = real_schema->add_field("Hy",     n_cells, 1),
        .hz     = real_schema->add_field("Hz",     n_cells, 1),
        .psi_ey = real_schema->add_field("psi_ey", n_cells, 1),
        .psi_ez = real_schema->add_field("psi_ez", n_cells, 1),
        .psi_hy = real_schema->add_field("psi_hy", n_cells, 1),
        .psi_hz = real_schema->add_field("psi_hz", n_cells, 1),
        .temp   = real_schema->add_field("T",      n_cells, 1),
        .jpx    = real_schema->add_field("Jpx",    n_cells, 1),
        .jpy    = real_schema->add_field("Jpy",    n_cells, 1),
        .jpz    = real_schema->add_field("Jpz",    n_cells, 1),
    };
    ex::SimulationState<B> y0_real(real_schema);

    auto bloch_schema = ex::StateSchema::create();
    detail3d::Bloch3DFieldIds b_ids {
        .ex_r  = bloch_schema->add_field("Ex_r",  n_cells, 1),
        .ey_r  = bloch_schema->add_field("Ey_r",  n_cells, 1),
        .ez_r  = bloch_schema->add_field("Ez_r",  n_cells, 1),
        .hx_r  = bloch_schema->add_field("Hx_r",  n_cells, 1),
        .hy_r  = bloch_schema->add_field("Hy_r",  n_cells, 1),
        .hz_r  = bloch_schema->add_field("Hz_r",  n_cells, 1),
        .ex_i  = bloch_schema->add_field("Ex_i",  n_cells, 1),
        .ey_i  = bloch_schema->add_field("Ey_i",  n_cells, 1),
        .ez_i  = bloch_schema->add_field("Ez_i",  n_cells, 1),
        .hx_i  = bloch_schema->add_field("Hx_i",  n_cells, 1),
        .hy_i  = bloch_schema->add_field("Hy_i",  n_cells, 1),
        .hz_i  = bloch_schema->add_field("Hz_i",  n_cells, 1),
        .pey_r = bloch_schema->add_field("pey_r", n_cells, 1),
        .pez_r = bloch_schema->add_field("pez_r", n_cells, 1),
        .phy_r = bloch_schema->add_field("phy_r", n_cells, 1),
        .phz_r = bloch_schema->add_field("phz_r", n_cells, 1),
        .pey_i = bloch_schema->add_field("pey_i", n_cells, 1),
        .pez_i = bloch_schema->add_field("pez_i", n_cells, 1),
        .phy_i = bloch_schema->add_field("phy_i", n_cells, 1),
        .phz_i = bloch_schema->add_field("phz_i", n_cells, 1),
    };
    ex::SimulationState<B> y0_bloch(bloch_schema);

    detail::CoupledMaterialParams mat;
    mat.joule_gain = 1.65;
    mat.h_cool     = 0.30;
    mat.ramp_q_eps = 2.0;
    mat.ramp_q_sig = 3.0;
    mat.ramp_q_kap = 2.0;

    // 3. Incident Wave Case Descriptor (supports BOTH Real 0 deg Broadband AND Complex Oblique Bloch)
    struct Incident3D {
        std::string name;
        double theta_deg = 0.0;
        double phi_deg   = 0.0;
        bool is_ppol     = false;
        bool is_bloch    = false;
        size_t n_steps   = 560;
        double tau_t0    = 0.34;
        double t0_t0     = 1.40;
        detail3d::BlochPhase bp;

        // Spatial source masks on full 3D grid (at ix = src_ix)
        Float sy_r, sy_i, sz_r, sz_i;

        // Precomputed free-space incident fields on rx_idx (size ny*nz) for each step
        std::vector<Float> free_ex_r, free_ey_r, free_ez_r;
        std::vector<Float> free_ex_i, free_ey_i, free_ez_i;
        // Precomputed bare-PEC scattered mean field on Rx for broadband S11 DFT
        std::vector<double> pec_scat_mean;
        std::vector<double> free_mean;
        Scalar inv_pec_energy = Scalar(1);
        double pec_energy     = 1.0;
    };

    auto eval_real_pulse = [&](double t, bool broadband, double amp_scale = 1.0) -> double {
        const double amp = 60.0 * amp_scale;
        const double t0  = 1.40 * T0_3d;
        const double dt0 = t - t0;
        const double ramp = (t < 0.25 * t0) ? std::pow(std::sin(0.5 * std::numbers::pi * t / (0.25 * t0)), 2) : 1.0;
        if (!broadband) {
            const double tau = 0.30 * T0_3d;
            return amp * ramp * std::exp(-0.5 * (dt0 / tau) * (dt0 / tau)) *
                   std::sin(2.0 * std::numbers::pi * f0_3d * dt0);
        }
        // Dual-carrier 3:1 broadband pulse spanning 0.48 f0 -> 1.55 f0 (exact match to Study 3!)
        const double tau_lo = 0.338 * T0_3d;
        const double tau_hi = 0.234 * T0_3d;
        const double w_lo   = 2.0 * std::numbers::pi * (0.70 * f0_3d);
        const double w_hi   = 2.0 * std::numbers::pi * (1.30 * f0_3d);
        return amp * ramp * (0.68 * std::exp(-0.5 * (dt0 / tau_lo) * (dt0 / tau_lo)) * std::sin(w_lo * dt0) +
                             0.68 * std::exp(-0.5 * (dt0 / tau_hi) * (dt0 / tau_hi)) * std::sin(w_hi * dt0));
    };

    auto eval_bloch_pulse = [&](double t, double tau_t0, double t0_t0, double amp_scale = 1.0) -> std::pair<double, double> {
        const double amp  = 60.0 * amp_scale;
        const double tau  = tau_t0 * T0_3d;
        const double t0   = t0_t0 * T0_3d;
        const double dt0  = t - t0;
        const double ramp = (t < 0.35 * t0) ? std::pow(std::sin(0.5 * std::numbers::pi * t / (0.35 * t0)), 2) : 1.0;
        const double env  = amp * ramp * std::exp(-0.5 * (dt0 / tau) * (dt0 / tau));
        const double ang  = 2.0 * std::numbers::pi * f0_3d * dt0;
        // Analytic positive-frequency carrier exp(-i * omega_0 * (t - t0))
        return { env * std::cos(ang), -env * std::sin(ang) };
    };

    Float zero_cc = B::zeros(n_cells);
    Float one_cc  = B::ones(n_cells);
    dr::eval(zero_cc, one_cc);

    auto make_and_calibrate_case = [&](const std::string &name, double theta_deg, double phi_deg,
                                       bool is_ppol, bool force_bloch, size_t n_steps) -> Incident3D {
        Incident3D c;
        c.name      = name;
        c.theta_deg = theta_deg;
        c.phi_deg   = phi_deg;
        c.is_ppol   = is_ppol;
        c.is_bloch  = force_bloch || (theta_deg > 1e-4);
        c.n_steps   = n_steps;

        const double th  = theta_deg * (std::numbers::pi / 180.0);
        const double ph  = phi_deg   * (std::numbers::pi / 180.0);
        const double k0  = 2.0 * std::numbers::pi * f0_3d;
        const double ky  = k0 * std::sin(th) * std::cos(ph);
        const double kz  = k0 * std::sin(th) * std::sin(ph);
        const double Py  = static_cast<double>(ny) * dx;
        const double Pz  = static_cast<double>(nz) * dx;
        c.bp.cos_py = std::cos(ky * Py);
        c.bp.sin_py = std::sin(ky * Py);
        c.bp.cos_pz = std::cos(kz * Pz);
        c.bp.sin_pz = std::sin(kz * Pz);

        // Pulse width strictly above oblique Bloch cutoff f_cut = f0 * sin(theta)
        if (c.is_bloch) {
            if (theta_deg <= 20.0) { c.tau_t0 = 0.55; c.t0_t0 = 1.60; }
            else if (theta_deg <= 35.0) { c.tau_t0 = 0.68; c.t0_t0 = 1.85; }
            else if (theta_deg <= 48.0) { c.tau_t0 = 0.90; c.t0_t0 = 2.30; }
            else { c.tau_t0 = 1.20; c.t0_t0 = 2.95; }
        }

        // Tangential sheet polarization vector at ix = src_ix
        // s-pol: (0, -sin phi, cos phi)   p-pol: (0, cos phi, sin phi)
        const double py_pol = is_ppol ? std::cos(ph) : -std::sin(ph);
        const double pz_pol = is_ppol ? std::sin(ph) :  std::cos(ph);

        std::vector<Scalar> syr(n_cells, Scalar(0)), syi(n_cells, Scalar(0));
        std::vector<Scalar> szr(n_cells, Scalar(0)), szi(n_cells, Scalar(0));
        for (size_t iz = 0; iz < nz; ++iz) {
            for (size_t iy = 0; iy < ny; ++iy) {
                const size_t fi = (iz * ny + iy) * nx + src_ix;
                const double ay = ky * (static_cast<double>(iy) + 0.5) * dx + kz * static_cast<double>(iz) * dx;
                const double az = ky * static_cast<double>(iy) * dx + kz * (static_cast<double>(iz) + 0.5) * dx;
                syr[fi] = static_cast<Scalar>(py_pol * std::cos(ay));
                syi[fi] = static_cast<Scalar>(py_pol * std::sin(ay));
                szr[fi] = static_cast<Scalar>(pz_pol * std::cos(az));
                szi[fi] = static_cast<Scalar>(pz_pol * std::sin(az));
            }
        }
        c.sy_r = B::from_host(syr);
        c.sy_i = B::from_host(syi);
        c.sz_r = B::from_host(szr);
        c.sz_i = B::from_host(szi);
        dr::eval(c.sy_r, c.sy_i, c.sz_r, c.sz_i);

        // Calibrate free-space reference (both-side CPML, no PEC) and bare-PEC reference (left CPML + PEC)
        dr::suspend_grad<Float> no_grad;
        c.free_ex_r.reserve(n_steps); c.free_ey_r.reserve(n_steps); c.free_ez_r.reserve(n_steps);
        if (c.is_bloch) {
            c.free_ex_i.reserve(n_steps); c.free_ey_i.reserve(n_steps); c.free_ez_i.reserve(n_steps);
        }
        c.pec_scat_mean.resize(n_steps, 0.0);
        c.free_mean.resize(n_steps, 0.0);

        const Scalar inv_rx = static_cast<Scalar>(1.0 / static_cast<double>(ny * nz));
        double pec_e_acc    = 0.0;

        if (!c.is_bloch) {
            ex::SimulationState<B> yf = y0_real.detach();
            ex::SimulationState<B> yp = y0_real.detach();
            for (size_t s = 0; s < n_steps; ++s) {
                Float fex = dr::gather<Float>(yf.field(r_ids.ex), rx_idx);
                Float fey = dr::gather<Float>(yf.field(r_ids.ey), rx_idx);
                Float fez = dr::gather<Float>(yf.field(r_ids.ez), rx_idx);
                Float pex = dr::gather<Float>(yp.field(r_ids.ex), rx_idx) - fex;
                Float pey = dr::gather<Float>(yp.field(r_ids.ey), rx_idx) - fey;
                Float pez = dr::gather<Float>(yp.field(r_ids.ez), rx_idx) - fez;
                Float e_s = dr::sum(pex * pex + pey * pey + pez * pez) * inv_rx * dt_s;
                // Co-pol average waveform on Rx for exact broadband S11 DFT
                Float p_co = is_ppol ? (dr::sum(pey) * inv_rx) : (dr::sum(pez) * inv_rx);
                Float f_co = is_ppol ? (dr::sum(fey) * inv_rx) : (dr::sum(fez) * inv_rx);
                dr::eval(fex, fey, fez, e_s, p_co, f_co);

                c.free_ex_r.push_back(std::move(fex));
                c.free_ey_r.push_back(std::move(fey));
                c.free_ez_r.push_back(std::move(fez));
                pec_e_acc += static_cast<double>(e_s[0]);
                c.pec_scat_mean[s] = static_cast<double>(p_co[0]);
                c.free_mean[s]     = static_cast<double>(f_co[0]);

                const double sv = eval_real_pulse((static_cast<double>(s) + 0.5) * dt_d, cfg.broadband_pulse, 1.0);
                Float sv_op = B::opaque_scalar(static_cast<Scalar>(sv));
                Float jy = c.sy_r * sv_op;
                Float jz = c.sz_r * sv_op;
                yf = detail3d::step_3d_em_thermal_real<B>(
                    yf, dt_s, g, pml_both, zero_cc, zero_cc, one_cc, zero_cc, one_cc, zero_cc, one_cc,
                    zero_cc, jy, jz, r_ids, mat, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                    nullptr, nullptr, nullptr, 1);
                yp = detail3d::step_3d_em_thermal_real<B>(
                    yp, dt_s, g, pml_left, zero_cc, zero_cc, one_cc, zero_cc, one_cc, zero_cc, one_cc,
                    zero_cc, jy, jz, r_ids, mat, &non_pec_mask, &non_pec_mask, &non_pec_mask, &non_pec_mask,
                    nullptr, nullptr, nullptr, nullptr, nullptr, 1);
                yf.eval();
                yp.eval();
            }
        } else {
            ex::SimulationState<B> yf = y0_bloch.detach();
            ex::SimulationState<B> yp = y0_bloch.detach();
            for (size_t s = 0; s < n_steps; ++s) {
                Float fexr = dr::gather<Float>(yf.field(b_ids.ex_r), rx_idx);
                Float feyr = dr::gather<Float>(yf.field(b_ids.ey_r), rx_idx);
                Float fezr = dr::gather<Float>(yf.field(b_ids.ez_r), rx_idx);
                Float fexi = dr::gather<Float>(yf.field(b_ids.ex_i), rx_idx);
                Float feyi = dr::gather<Float>(yf.field(b_ids.ey_i), rx_idx);
                Float fezi = dr::gather<Float>(yf.field(b_ids.ez_i), rx_idx);

                Float pexr = dr::gather<Float>(yp.field(b_ids.ex_r), rx_idx) - fexr;
                Float peyr = dr::gather<Float>(yp.field(b_ids.ey_r), rx_idx) - feyr;
                Float pezr = dr::gather<Float>(yp.field(b_ids.ez_r), rx_idx) - fezr;
                Float pexi = dr::gather<Float>(yp.field(b_ids.ex_i), rx_idx) - fexi;
                Float peyi = dr::gather<Float>(yp.field(b_ids.ey_i), rx_idx) - feyi;
                Float pezi = dr::gather<Float>(yp.field(b_ids.ez_i), rx_idx) - fezi;

                Float e_s = dr::sum(pexr * pexr + pexi * pexi +
                                    peyr * peyr + peyi * peyi +
                                    pezr * pezr + pezi * pezi) * inv_rx * dt_s;
                dr::eval(fexr, feyr, fezr, fexi, feyi, fezi, e_s);
                c.free_ex_r.push_back(std::move(fexr));
                c.free_ey_r.push_back(std::move(feyr));
                c.free_ez_r.push_back(std::move(fezr));
                c.free_ex_i.push_back(std::move(fexi));
                c.free_ey_i.push_back(std::move(feyi));
                c.free_ez_i.push_back(std::move(fezi));
                pec_e_acc += static_cast<double>(e_s[0]);

                auto [sr, si] = eval_bloch_pulse((static_cast<double>(s) + 0.5) * dt_d, c.tau_t0, c.t0_t0, 1.0);
                Float srs = B::opaque_scalar(static_cast<Scalar>(sr));
                Float sis = B::opaque_scalar(static_cast<Scalar>(si));
                Float jyr = c.sy_r * srs - c.sy_i * sis;
                Float jyi = c.sy_r * sis + c.sy_i * srs;
                Float jzr = c.sz_r * srs - c.sz_i * sis;
                Float jzi = c.sz_r * sis + c.sz_i * srs;

                yf = detail3d::step_3d_bloch_oblique<B>(
                    yf, dt_s, g, pml_both, c.bp, zero_cc, zero_cc, one_cc, zero_cc, one_cc, zero_cc,
                    zero_cc, jyr, jyi, jzr, jzi, b_ids, mat);
                yp = detail3d::step_3d_bloch_oblique<B>(
                    yp, dt_s, g, pml_left, c.bp, zero_cc, zero_cc, one_cc, zero_cc, one_cc, zero_cc,
                    zero_cc, jyr, jyi, jzr, jzi, b_ids, mat, &non_pec_mask, &non_pec_mask, &non_pec_mask);
                yf.eval();
                yp.eval();
            }
        }
        c.pec_energy     = std::max(1e-12, pec_e_acc);
        c.inv_pec_energy = static_cast<Scalar>(1.0 / c.pec_energy);
        return c;
    };

    // Build 7 primary training/audit cases:
    //   0: 0 deg broadband s-pol (exact = p-pol by D4 symmetry!)
    //   1: 30 deg phi=0 s-pol    2: 30 deg phi=0 p-pol
    //   3: 45 deg phi=0 s-pol    4: 45 deg phi=0 p-pol
    //   5: 45 deg phi=45 s-pol   6: 45 deg phi=45 p-pol
    std::vector<Incident3D> cases;
    cases.reserve(7);
    cases.push_back(make_and_calibrate_case("0deg_broadband", 0.0,  0.0, false, false, steps_tr));
    cases.push_back(make_and_calibrate_case("30deg_p0_s",    30.0,  0.0, false, true,  steps_tr));
    cases.push_back(make_and_calibrate_case("30deg_p0_p",    30.0,  0.0, true,  true,  steps_tr));
    cases.push_back(make_and_calibrate_case("45deg_p0_s",    45.0,  0.0, false, true,  steps_tr));
    cases.push_back(make_and_calibrate_case("45deg_p0_p",    45.0,  0.0, true,  true,  steps_tr));
    cases.push_back(make_and_calibrate_case("45deg_p45_s",   45.0, 45.0, false, true,  steps_tr));
    cases.push_back(make_and_calibrate_case("45deg_p45_p",   45.0, 45.0, true,  true,  steps_tr));

    std::cout << "[study4-3d] calibrated bare-PEC E_pec:";
    for (const auto &c : cases)
        std::cout << " " << c.name << "=" << std::scientific << std::setprecision(2) << c.pec_energy;
    std::cout << std::fixed << "\n";

    // 4. Design Space: 3D Multi-Scale Pyramid + Layer-Locked Material Logits
    detail3d::MultiScalePyramid3D<B> pyramid(coat_nx, ny, nz, 3, 0.75, 20260401ULL, 0.14);
    std::array<Float, kNumMats> mat_logits;
    for (size_t k = 0; k < kNumMats; ++k) {
        mat_logits[k] = B::zeros(n_layers);
        dr::eval(mat_logits[k]);
    }
    // Optional Layer 0 dielectric-fairing mask (forbids heavy magnetic/lossy absorber on exposed outer skin!)
    std::array<Float, kNumMats> layer0_bias;
    for (size_t k = 0; k < kNumMats; ++k) {
        std::vector<Scalar> bh(n_layers, Scalar(0));
        if (cfg.dielectric_front_skin) {
            const bool is_fairing = (catalog[k].mu_r <= 1.01 && catalog[k].eps_r <= 2.6 && catalog[k].sigma <= 0.5);
            if (!is_fairing)
                bh[0] = static_cast<Scalar>(-1e4);
        }
        layer0_bias[k] = B::from_host(bh);
        dr::eval(layer0_bias[k]);
    }
    auto compute_layer_weights = [&](const std::array<Float, kNumMats> &logits, Scalar tau) -> std::array<Float, kNumMats> {
        std::array<Float, kNumMats> biased;
        for (size_t k = 0; k < kNumMats; ++k)
            biased[k] = logits[k] + layer0_bias[k];
        auto wv = ex::softmax_material_weights<B>(std::span<const Float>(biased), tau);
        std::array<Float, kNumMats> out;
        for (size_t k = 0; k < kNumMats; ++k)
            out[k] = std::move(wv[k]);
        return out;
    };

    ex::DesignSpace<B> ds;
    pyramid.register_params(ds, "pyr3d", 1.0);
    for (size_t k = 0; k < kNumMats; ++k)
        ds.add("mat_logit_" + std::to_string(k), mat_logits[k], { n_layers }, 2.2);
    ex::AdamOptimizer<B> adam(ds, { .lr = 0.085 });

    // 5. 3D Helmholtz Filter & 3D Steady-State Aero-Thermal Helpers
    const Scalar r_min  = static_cast<Scalar>(cfg.r_min_cells * dx);
    const Scalar r2_hlm = (r_min * r_min) / Scalar(12);
    const ex::KrylovConfig cg_cfg { .max_iters = 64, .rtol = 1e-10 };
    auto helm_matvec = [&](const Float &v) -> Float { return v - r2_hlm * cg.laplacian(v); };

    const double t_rec_hot   = cfg.t_rec_hot;
    const double t_back_hot  = cfg.t_back_hot;
    const double t_rec_cool  = std::min(25.0, t_rec_hot);
    const double t_back_cool = std::min(20.0, t_back_hot);

    auto make_kap_coat = [&](const Float &rho_coat, const Float &kap_l) -> Float {
        const Scalar q_k = static_cast<Scalar>(mat.ramp_q_kap);
        Float w_k   = rho_coat / (Scalar(1) + q_k * (Scalar(1) - rho_coat));
        Float ks_c  = dr::gather<Float>(kap_l, coat_layer_idx);
        return static_cast<Scalar>(core.kappa) + w_k * (ks_c - static_cast<Scalar>(core.kappa));
    };

    auto solve_aero_u1_3d_rad = [&](const Float &kap_coat_det, double h_aero_val,
                                    double t_rec_ref, double t_back_ref, double t_atm_ref,
                                    const Bondline3D &bond) -> std::pair<Float, double> {
        double h_rad = 0.0;
        Float u1     = B::zeros(n_coat_cells);
        const int n_it = (cfg.rad_emissivity > 1e-4 && t_rec_ref > 250.0) ? 4 : 1;
        for (int it = 0; it < n_it; ++it) {
            auto mv = [&](const Float &v) -> Float {
                return cg.apply_thermal_spd(v, kap_coat_det, h_aero_val + h_rad, bond.th_frac_val, bond.kappa);
            };
            double rad_rhs_scale = (t_rec_ref > t_back_ref + 1.0)
                                       ? ((t_atm_ref - t_back_ref) / (t_rec_ref - t_back_ref))
                                       : 0.0;
            Float rhs = cg.front_mask * static_cast<Scalar>((h_aero_val + h_rad * rad_rhs_scale) / dx);
            u1        = ex::solve_linear_adjoint<B>(mv, rhs, true, cg_cfg).solution;
            dr::eval(u1);
            if (n_it > 1) {
                Float uf = dr::max(u1 * cg.front_mask);
                dr::eval(uf);
                double tw_c = t_back_ref + (t_rec_ref - t_back_ref) * static_cast<double>(uf[0]);
                double tw_k = std::max(220.0, tw_c + 273.15);
                double ta_k = std::max(180.0, t_atm_ref + 273.15);
                double h_rad_wm2k = cfg.rad_emissivity * 5.6703744e-8 *
                                    (tw_k * tw_k + ta_k * ta_k) * (tw_k + ta_k);
                h_rad = h_rad_wm2k * (0.025 / 120.0);
            }
        }
        return { std::move(u1), h_rad };
    };
    auto solve_aero_u1_3d = [&](const Float &kap_coat_det, double h_aero_val,
                                double t_rec_ref, double t_back_ref, double t_atm_ref,
                                const Bondline3D &bond) -> Float {
        return solve_aero_u1_3d_rad(kap_coat_det, h_aero_val, t_rec_ref, t_back_ref, t_atm_ref, bond).first;
    };

    auto build_taero_full = [&](const Float &u1_coat, double t_rec, double t_back) -> Float {
        Float t_c = static_cast<Scalar>(t_back) + static_cast<Scalar>(t_rec - t_back) * u1_coat;
        return embed_coat_to_full(t_c);
    };

    auto build_low_curie_fracs = [&](const std::array<Float, kNumMats> &w_l) -> std::pair<Float, Float> {
        Float dmu_all = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(dmu_all_cat));
        Float dmu_lo  = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(dmu_lo_cat));
        Float sm_all  = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(sigm_cat));
        Float sm_lo   = ex::mix_material_property<B>(std::span<const Float>(w_l), std::span<const Scalar>(sm_lo_cat));
        Float fmu_cc  = dr::gather<Float>(dmu_lo / dr::maximum(dmu_all, Float(Scalar(1e-6))), full_layer_idx);
        Float fsm_cc  = dr::gather<Float>(sm_lo  / dr::maximum(sm_all,  Float(Scalar(1e-6))), full_layer_idx);
        dr::eval(fmu_cc, fsm_cc);
        return { std::move(fmu_cc), std::move(fsm_cc) };
    };

    const Scalar inv_coat_n = static_cast<Scalar>(1.0 / static_cast<double>(n_coat_cells));
    const Scalar inv_rx_n   = static_cast<Scalar>(1.0 / static_cast<double>(ny * nz));
    const Scalar w_th_pk    = Scalar(2.0);
    const Scalar w_th_mean  = Scalar(1.0);

    auto eval_thermal_viol_loss = [&](const Float &rho_full, const Float &t_phys_full,
                                      const std::array<Float, kNumMats> &w_l) -> Float {
        Float v_deg = B::zeros(n_cells);
        for (size_t k = 0; k < kNumMats; ++k) {
            Float wk_cc = dr::gather<Float>(w_l[k], full_layer_idx);
            v_deg = v_deg + wk_cc * dr::maximum(Float(Scalar(0)), t_phys_full - tmax_cat[k]);
        }
        Float ov_core = dr::maximum(Float(Scalar(0)), t_phys_full - static_cast<Scalar>(core.t_max_c));
        Float exc_n   = (rho_full * v_deg + coat_win_cc * (Scalar(1) - rho_full) * ov_core) * Scalar(1.0 / 50.0);
        Float e2      = exc_n * exc_n;
        Float e4_mean = dr::sum(e2 * e2) * inv_coat_n;
        constexpr Scalar eps_th = Scalar(1e-8);
        return w_th_pk * (dr::sqrt(e4_mean + eps_th * eps_th) - eps_th) + w_th_mean * dr::sum(e2) * inv_coat_n;
    };

    // Rainwater surface film (1 front cell)
    Float rain_eps_add = surf_film_cc * Scalar(4.2);
    Float rain_sig_add = surf_film_cc * Scalar(3.8);
    dr::eval(rain_eps_add, rain_sig_add);

    // 6. Checkpointed Physics Adjoint Evaluation (both Real 3D & Complex 3D Bloch!)
    struct Eval3D {
        double loss = 0.0, refl = 0.0, peak_temp = 0.0, thermal_viol = 0.0;
        Float g_rho_coat, g_eps_l, g_sige_l, g_mu_l, g_sigm_l, g_kap_l, g_taero_coat;
    };

    const ex::TrajectoryCheckpointConfig traj_cfg {
        .t0                      = 0.0,
        .t_end                   = static_cast<double>(steps_tr) * dt_d,
        .max_steps               = steps_tr,
        .segment_steps           = seg_tr,
        .adaptive_stop           = false,
        .eval_each_step          = true,
        .tier                    = ex::CheckpointTier::Auto,
        .tape_multiplier         = 14.0,
        .memory                  = nullptr,
        .check_live_each_segment = true,
    };

    auto eval_case_and_grad = [&](const Incident3D &c,
                                  const Float &rho_coat_det,
                                  const Float &eps_l_det, const Float &sige_l_det,
                                  const Float &mu_l_det,  const Float &sigm_l_det,
                                  const Float &kap_l_det, const Float &taero_coat_det,
                                  const std::array<Float, kNumMats> &w_l_det,
                                  const Float *coat_override = nullptr,
                                  const Float *surf_eps = nullptr,
                                  const Float *surf_sig = nullptr,
                                  const Plasma3D *plasma = nullptr) -> Eval3D {
        const Float &active_coat = (coat_override != nullptr) ? (*coat_override) : coat_win_cc;
        const bool p_on          = (plasma != nullptr && plasma->active);
        auto [fmu_cc, fsm_cc]    = build_low_curie_fracs(w_l_det);
        detail::CoreBondParams<B> cb = active_bond.view(&fmu_cc, &fsm_cc, core);

        Float rho_c_leaf   = dr::detach(rho_coat_det);
        Float eps_leaf     = dr::detach(eps_l_det);
        Float sige_leaf    = dr::detach(sige_l_det);
        Float mu_leaf      = dr::detach(mu_l_det);
        Float sigm_leaf    = dr::detach(sigm_l_det);
        Float kap_leaf     = dr::detach(kap_l_det);
        Float taero_c_leaf = dr::detach(taero_coat_det);

        dr::enable_grad(rho_c_leaf);
        dr::enable_grad(eps_leaf);
        dr::enable_grad(sige_leaf);
        dr::enable_grad(mu_leaf);
        dr::enable_grad(sigm_leaf);
        dr::enable_grad(kap_leaf);
        dr::enable_grad(taero_c_leaf);

        std::array<Float *, 7> leaves_real {
            &rho_c_leaf, &eps_leaf, &sige_leaf, &mu_leaf, &sigm_leaf, &kap_leaf, &taero_c_leaf
        };
        std::array<Float *, 6> leaves_bloch {
            &rho_c_leaf, &eps_leaf, &sige_leaf, &mu_leaf, &sigm_leaf, &taero_c_leaf
        };

        double refl_acc = 0.0;
        auto dt_fn = [&](const ex::SimulationState<B> &, Scalar) -> Scalar { return dt_s; };

        Eval3D out;
        if (!c.is_bloch) {
            auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
                Float rho_f   = embed_coat_to_full(rho_c_leaf) * active_coat;
                Float ta_f    = embed_coat_to_full(taero_c_leaf) * active_coat;
                Float eps_cc  = dr::gather<Float>(eps_leaf,  full_layer_idx);
                Float sige_cc = dr::gather<Float>(sige_leaf, full_layer_idx);
                Float mu_cc   = dr::gather<Float>(mu_leaf,   full_layer_idx);
                Float sigm_cc = dr::gather<Float>(sigm_leaf, full_layer_idx);
                Float kap_cc  = dr::gather<Float>(kap_leaf,  full_layer_idx);
                const double sv = eval_real_pulse(static_cast<double>(t_cur) + 0.5 * static_cast<double>(dt),
                                                  cfg.broadband_pulse, 1.0);
                Float sv_op = B::opaque_scalar(static_cast<Scalar>(sv));
                Float jy = c.sy_r * sv_op;
                Float jz = c.sz_r * sv_op;
                return detail3d::step_3d_em_thermal_real<B>(
                    ys, dt, g, pml_left, rho_f, active_coat, eps_cc, sige_cc, mu_cc, sigm_cc, kap_cc,
                    ta_f, jy, jz, r_ids, mat, &non_pec_mask, &non_pec_mask, &non_pec_mask, &non_pec_mask,
                    surf_eps, surf_sig, p_on ? &plasma->wp2_cc : nullptr, p_on ? &plasma->nu_cc : nullptr,
                    &cb, th_substeps);
            };
            auto run_loss = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t step) -> Float {
                Float sx = dr::gather<Float>(ys.field(r_ids.ex), rx_idx) - c.free_ex_r[step];
                Float sy = dr::gather<Float>(ys.field(r_ids.ey), rx_idx) - c.free_ey_r[step];
                Float sz = dr::gather<Float>(ys.field(r_ids.ez), rx_idx) - c.free_ez_r[step];
                Float rs = dr::sum(sx * sx + sy * sy + sz * sz) * inv_rx_n * B::opaque_scalar(dt) * B::opaque_scalar(c.inv_pec_energy);
                if (!dr::grad_enabled(ys.field(r_ids.ez))) {
                    dr::eval(rs);
                    refl_acc += static_cast<double>(rs[0]);
                }
                return rs;
            };
            auto term_loss = [&](const ex::SimulationState<B> &yf, Scalar) -> Float {
                Float rho_f  = dr::detach(embed_coat_to_full(rho_c_leaf) * active_coat);
                Float t_phys = (embed_coat_to_full(taero_c_leaf) * active_coat) + yf.field(r_ids.temp);
                return eval_thermal_viol_loss(rho_f, t_phys, w_l_det);
            };

            auto res = ex::checkpointed_trajectory_and_backward<B>(
                y0_real, traj_cfg, step_fn, dt_fn, run_loss, term_loss, leaves_real);
            out.loss = static_cast<double>(res.loss);
            out.refl = refl_acc;

            Float t_phys = (embed_coat_to_full(taero_coat_det) + dr::detach(res.y_final.field(r_ids.temp))) * coat_win_cc;
            Float t_pk   = dr::max(t_phys);
            Float v_deg  = B::zeros(n_cells);
            for (size_t k = 0; k < kNumMats; ++k)
                v_deg = v_deg + dr::gather<Float>(w_l_det[k], full_layer_idx) *
                                    dr::maximum(Float(Scalar(0)), t_phys - tmax_cat[k]);
            Float v_max  = dr::max(embed_coat_to_full(rho_coat_det) * v_deg);
            dr::eval(t_pk, v_max);
            out.peak_temp    = static_cast<double>(t_pk[0]);
            out.thermal_viol = static_cast<double>(v_max[0]);
            out.g_kap_l      = dr::detach(dr::grad(kap_leaf));
        } else {
            auto step_fn = [&](const ex::SimulationState<B> &ys, Scalar dt, Scalar t_cur) {
                Float rho_f   = embed_coat_to_full(rho_c_leaf) * active_coat;
                Float ta_f    = embed_coat_to_full(taero_c_leaf) * active_coat;
                Float eps_cc  = dr::gather<Float>(eps_leaf,  full_layer_idx);
                Float sige_cc = dr::gather<Float>(sige_leaf, full_layer_idx);
                Float mu_cc   = dr::gather<Float>(mu_leaf,   full_layer_idx);
                Float sigm_cc = dr::gather<Float>(sigm_leaf, full_layer_idx);
                auto [sr, si] = eval_bloch_pulse(static_cast<double>(t_cur) + 0.5 * static_cast<double>(dt),
                                                 c.tau_t0, c.t0_t0, 1.0);
                Float srs = B::opaque_scalar(static_cast<Scalar>(sr));
                Float sis = B::opaque_scalar(static_cast<Scalar>(si));
                Float jyr = c.sy_r * srs - c.sy_i * sis;
                Float jyi = c.sy_r * sis + c.sy_i * srs;
                Float jzr = c.sz_r * srs - c.sz_i * sis;
                Float jzi = c.sz_r * sis + c.sz_i * srs;
                return detail3d::step_3d_bloch_oblique<B>(
                    ys, dt, g, pml_left, c.bp, rho_f, active_coat, eps_cc, sige_cc, mu_cc, sigm_cc,
                    ta_f, jyr, jyi, jzr, jzi, b_ids, mat,
                    &non_pec_mask, &non_pec_mask, &non_pec_mask, surf_eps, surf_sig, &cb);
            };
            auto run_loss = [&](const ex::SimulationState<B> &ys, Scalar, Scalar dt, size_t step) -> Float {
                Float sxr = dr::gather<Float>(ys.field(b_ids.ex_r), rx_idx) - c.free_ex_r[step];
                Float syr = dr::gather<Float>(ys.field(b_ids.ey_r), rx_idx) - c.free_ey_r[step];
                Float szr = dr::gather<Float>(ys.field(b_ids.ez_r), rx_idx) - c.free_ez_r[step];
                Float sxi = dr::gather<Float>(ys.field(b_ids.ex_i), rx_idx) - c.free_ex_i[step];
                Float syi = dr::gather<Float>(ys.field(b_ids.ey_i), rx_idx) - c.free_ey_i[step];
                Float szi = dr::gather<Float>(ys.field(b_ids.ez_i), rx_idx) - c.free_ez_i[step];
                Float rs  = dr::sum(sxr * sxr + sxi * sxi + syr * syr + syi * syi + szr * szr + szi * szi) *
                            inv_rx_n * B::opaque_scalar(dt) * B::opaque_scalar(c.inv_pec_energy);
                if (!dr::grad_enabled(ys.field(b_ids.ez_r))) {
                    dr::eval(rs);
                    refl_acc += static_cast<double>(rs[0]);
                }
                return rs;
            };
            auto term_loss = [&](const ex::SimulationState<B> &, Scalar) -> Float { return B::zeros(1); };

            auto res = ex::checkpointed_trajectory_and_backward<B>(
                y0_bloch, traj_cfg, step_fn, dt_fn, run_loss, term_loss, leaves_bloch);
            out.loss    = static_cast<double>(res.loss);
            out.refl    = refl_acc;
            out.g_kap_l = B::zeros(n_layers);
        }

        out.g_rho_coat   = dr::detach(dr::grad(rho_c_leaf));
        out.g_eps_l      = dr::detach(dr::grad(eps_leaf));
        out.g_sige_l     = dr::detach(dr::grad(sige_leaf));
        out.g_mu_l       = dr::detach(dr::grad(mu_leaf));
        out.g_sigm_l     = dr::detach(dr::grad(sigm_leaf));
        out.g_taero_coat = dr::detach(dr::grad(taero_c_leaf));
        dr::eval(out.g_rho_coat, out.g_eps_l, out.g_sige_l, out.g_mu_l, out.g_sigm_l, out.g_kap_l, out.g_taero_coat);
        return out;
    };

    // 7. Optimization Schedule (50 epochs default; staged beta 1.5 -> 18, tau 2.0 -> 0.10)
    const size_t n_ep = cfg.epochs;
    const size_t beta_ramp_end = std::max<size_t>(1, static_cast<size_t>(0.78 * static_cast<double>(n_ep)));
    const size_t tau_hold_end  = static_cast<size_t>(0.18 * static_cast<double>(n_ep));
    const size_t tau_cool_end  = std::max<size_t>(tau_hold_end + 1, static_cast<size_t>(0.82 * static_cast<double>(n_ep)));

    auto beta_at_ep = [&](size_t ep) -> double {
        double f = std::min(1.0, static_cast<double>(ep) / static_cast<double>(beta_ramp_end));
        return cfg.beta_init * std::pow(18.0 / cfg.beta_init, f);
    };
    auto tau_at_ep = [&](size_t ep) -> double {
        if (ep <= tau_hold_end) return 2.0;
        double f = std::min(1.0, static_cast<double>(ep - tau_hold_end) /
                                     static_cast<double>(tau_cool_end - tau_hold_end));
        return 2.0 * std::pow(0.10 / 2.0, f);
    };

    Study4Summary summary;
    summary.design_dofs  = ds.total_dofs();
    summary.d_lam0       = d_lam0;
    summary.d_mm_ref     = d_mm_ref;
    summary.pitch_lam0   = pitch_lam0;
    summary.pitch_mm_ref = pitch_mm;

    // Fast exact re-audit path when --epochs 0 is passed (MUST run BEFORE opening/truncating conv_csv & hist_csv!)
    if (n_ep == 0 && std::filesystem::exists(study_dir / "study4_volume.csv") &&
        std::filesystem::exists(study_dir / "study4_layers.csv")) {
        std::vector<size_t> lw_loaded(n_layers, 0);
        {
            std::ifstream lf(study_dir / "study4_layers.csv");
            std::string line;
            std::getline(lf, line);
            while (std::getline(lf, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::string tok;
                std::vector<std::string> cols;
                while (std::getline(ss, tok, ',')) cols.push_back(tok);
                if (cols.size() >= 6) {
                    size_t l = static_cast<size_t>(std::stoul(cols[0]));
                    size_t m = static_cast<size_t>(std::stoul(cols[5]));
                    if (l < n_layers && m < kNumMats) lw_loaded[l] = m;
                }
            }
        }
        std::vector<Scalar> rn_c_h(n_coat_cells, Scalar(0));
        {
            std::ifstream vf(study_dir / "study4_volume.csv");
            std::string line;
            std::getline(vf, line);
            while (std::getline(vf, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::string tok;
                std::vector<std::string> cols;
                while (std::getline(ss, tok, ',')) cols.push_back(tok);
                if (cols.size() >= 10) {
                    size_t cix = static_cast<size_t>(std::stoul(cols[0]));
                    size_t iy  = static_cast<size_t>(std::stoul(cols[1]));
                    size_t iz  = static_cast<size_t>(std::stoul(cols[2]));
                    rn_c_h[(iz * ny + iy) * coat_nx + cix] = static_cast<Scalar>(std::stod(cols[8]));
                }
            }
        }
        dr::suspend_grad<Float> no_grad;
        Float rn_c_l = B::from_host(rn_c_h);
        Float rn_f_l = embed_coat_to_full(rn_c_l);
        std::vector<Scalar> se_l(n_layers), ss_l(n_layers), smu_l(n_layers), ssm_l(n_layers), sk_l(n_layers), slo_l(n_layers), tm_l(n_layers);
        for (size_t l = 0; l < n_layers; ++l) {
            const size_t k = lw_loaded[l];
            se_l[l] = eps_cat[k]; ss_l[l] = sige_cat[k]; smu_l[l] = mu_cat[k];
            ssm_l[l] = sigm_cat[k]; sk_l[l] = kap_cat[k]; tm_l[l] = tmax_cat[k];
            slo_l[l] = (catalog[k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0);
        }
        Float sk_f = B::from_host(sk_l);
        Float ec = dr::gather<Float>(B::from_host(se_l), full_layer_idx);
        Float sc = dr::gather<Float>(B::from_host(ss_l), full_layer_idx);
        Float mc = dr::gather<Float>(B::from_host(smu_l), full_layer_idx);
        Float smc = dr::gather<Float>(B::from_host(ssm_l), full_layer_idx);
        Float kc = dr::gather<Float>(sk_f, full_layer_idx);
        Float ltc = dr::gather<Float>(B::from_host(slo_l), full_layer_idx);
        Float tmc = dr::gather<Float>(B::from_host(tm_l), full_layer_idx);
        Float kap_c_l = make_kap_coat(rn_c_l, sk_f);
        dr::eval(rn_c_l, rn_f_l, ec, sc, mc, smc, kc, ltc, tmc, kap_c_l);
        Float u1_l = solve_aero_u1_3d(kap_c_l, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0, active_bond);
        Float ta_l = build_taero_full(u1_l, t_rec_hot, t_back_hot);
        dr::eval(ta_l);
        auto cb_l = active_bond.view(&ltc, &ltc, core);

        std::ofstream amp_csv(study_dir / "study4_amplitude_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(amp_csv.is_open(), "Failed to open study4_amplitude_audit.csv");
        amp_csv << "amp_scale,power_scale,case,absorption,peak_temp_c,max_viol_c\n" << std::setprecision(6);
        for (double as : { 1.0, 5.0, 15.0, 30.0 }) {
            ex::SimulationState<B> y = y0_real.detach();
            double refl = 0.0;
            Float amp_op = B::opaque_scalar(static_cast<Scalar>(as));
            for (size_t s = 0; s < cases[0].n_steps; ++s) {
                Float sx = dr::gather<Float>(y.field(r_ids.ex), rx_idx) - amp_op * cases[0].free_ex_r[s];
                Float sy = dr::gather<Float>(y.field(r_ids.ey), rx_idx) - amp_op * cases[0].free_ey_r[s];
                Float sz = dr::gather<Float>(y.field(r_ids.ez), rx_idx) - amp_op * cases[0].free_ez_r[s];
                Float rs = dr::sum(sx * sx + sy * sy + sz * sz) * inv_rx_n * B::opaque_scalar(dt_s) * B::opaque_scalar(cases[0].inv_pec_energy);
                dr::eval(rs);
                refl += static_cast<double>(rs[0]);
                const double sv = eval_real_pulse((static_cast<double>(s) + 0.5) * dt_d, cfg.broadband_pulse, as);
                Float sv_op = B::opaque_scalar(static_cast<Scalar>(sv));
                y = detail3d::step_3d_em_thermal_real<B>(
                    y, dt_s, g, pml_left, rn_f_l, coat_win_cc, ec, sc, mc, smc, kc, ta_l,
                    cases[0].sy_r * sv_op, cases[0].sz_r * sv_op, r_ids, mat,
                    &non_pec_mask, &non_pec_mask, &non_pec_mask, &non_pec_mask,
                    nullptr, nullptr, nullptr, nullptr, &cb_l, th_substeps);
                y.eval();
            }
            Float tf = (ta_l + y.field(r_ids.temp)) * coat_win_cc;
            Float tp = dr::max(tf);
            Float vm = dr::max(rn_f_l * dr::maximum(Float(Scalar(0)), tf - tmc));
            dr::eval(tp, vm);
            double ab = std::clamp(1.0 - refl / (as * as), -1.0, 1.0);
            amp_csv << as << "," << (as * as) << "," << cases[0].name << "," << ab << ","
                    << static_cast<double>(tp[0]) << "," << static_cast<double>(vm[0]) << "\n";
        }
        amp_csv.close();
        std::cout << "[study4-3d] refreshed study4_amplitude_audit.csv via exact 3D FDTD replay\n";
        return summary;
    }

    std::ofstream conv_csv(study_dir / "study4_convergence.csv", std::ios::trunc);
    EXIGENCE_CHECK(conv_csv.is_open(), "Failed to open study4_convergence.csv");
    conv_csv << "epoch,beta,tau,total_loss,phys_loss,L_eroded,L_nominal,L_dilated,"
             << "A_0,A_30s,A_30p,A_45s_p0,A_45p_p0,A_45s_p45,A_45p_p45,"
             << "peak_temp,thermal_viol,vol_frac,grayness,discreteness,areal_mass,areal_cost,hurst\n"
             << std::setprecision(8);

    std::ofstream hist_csv(study_dir / "study4_layer_history.csv", std::ios::trunc);
    EXIGENCE_CHECK(hist_csv.is_open(), "Failed to open study4_layer_history.csv");
    hist_csv << "epoch,layer";
    for (size_t k = 0; k < kNumMats; ++k)
        hist_csv << ",p_" << catalog[k].name;
    hist_csv << "\n" << std::setprecision(6);

    const Scalar vol_cap    = Scalar(0.62);
    const Scalar w_vol      = Scalar(12.0);
    const Scalar w_tv       = Scalar(0.010);
    const Scalar w_mass_lin = Scalar(0.025);
    const Scalar w_mass_cap = Scalar(1.80);
    const Scalar w_cost     = static_cast<Scalar>(cfg.cost_weight);
    auto apply_skin = [](const Float &rho_c, const Float &skin_m) -> Float {
        return dr::maximum(rho_c, skin_m);
    };

    for (size_t ep = 0; ep < n_ep; ++ep) {
        const auto ep_t0    = std::chrono::steady_clock::now();
        const Scalar beta_s = static_cast<Scalar>(beta_at_ep(ep));
        const Scalar tau_s  = static_cast<Scalar>(tau_at_ep(ep));
        const Scalar eta_s  = Scalar(0.5);
        const Scalar deta_s = static_cast<Scalar>(cfg.delta_eta);
        const double b_prog = std::min(1.0, static_cast<double>(ep) / static_cast<double>(beta_ramp_end));
        const double t_prog = (ep <= tau_hold_end)
                                  ? 0.0
                                  : std::min(1.0, static_cast<double>(ep - tau_hold_end) /
                                                      static_cast<double>(tau_cool_end - tau_hold_end));
        const Scalar w_bin  = static_cast<Scalar>(0.025 + 0.085 * b_prog);
        const Scalar w_disc = static_cast<Scalar>(0.18 * t_prog);

        // 1. Detached D4-symmetric 3D geometry + softmax layer materials + 3D steady-state thermal soak
        Float rt_det, re_det, rn_det, rd_det;
        Float eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det;
        Float kap_c_det, u1_c_det, taero_hot_c, taero_cool_c;
        double h_rad_ep = 0.0;
        std::array<Float, kNumMats> w_l_det;
        {
            dr::suspend_grad<Float> no_grad;
            Float raw_c = cg.symmetrize_d4(ex::sigmoid_unit<B>(pyramid.synthesize()));
            rt_det      = ex::solve_cg<B>(helm_matvec, raw_c, cg_cfg).solution;
            auto tri    = ex::robust_project_triplet<B>(rt_det, beta_s, eta_s, deta_s);
            re_det      = apply_skin(tri.eroded,  skin_ero_c);
            rn_det      = apply_skin(tri.nominal, skin_nom_c);
            rd_det      = apply_skin(tri.dilated, skin_dil_c);

            w_l_det    = compute_layer_weights(mat_logits, tau_s);
            eps_l_det  = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(eps_cat));
            sige_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(sige_cat));
            mu_l_det   = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(mu_cat));
            sigm_l_det = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(sigm_cat));
            kap_l_det  = ex::mix_material_property<B>(std::span<const Float>(w_l_det), std::span<const Scalar>(kap_cat));
            kap_c_det  = make_kap_coat(rn_det, kap_l_det);
            dr::eval(rt_det, re_det, rn_det, rd_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, kap_c_det);

            auto [u1_tmp, hr_tmp] = solve_aero_u1_3d_rad(kap_c_det, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0, active_bond);
            u1_c_det     = std::move(u1_tmp);
            h_rad_ep     = hr_tmp;
            taero_hot_c  = static_cast<Scalar>(t_back_hot)  + static_cast<Scalar>(t_rec_hot - t_back_hot) * u1_c_det;
            taero_cool_c = static_cast<Scalar>(t_back_cool) + static_cast<Scalar>(t_rec_cool - t_back_cool) * u1_c_det;
            dr::eval(taero_hot_c, taero_cool_c);

            std::array<std::vector<Scalar>, kNumMats> wh;
            for (size_t k = 0; k < kNumMats; ++k)
                wh[k] = B::to_host(w_l_det[k]);
            for (size_t l = 0; l < n_layers; ++l) {
                hist_csv << ep << "," << l;
                for (size_t k = 0; k < kNumMats; ++k)
                    hist_csv << "," << wh[k][l];
                hist_csv << "\n";
            }
        }

        // 2. Checkpointed 3D physics adjoints across 9 (+2 weather/ablation, +1 plasma) branches
        auto ev_0     = eval_case_and_grad(cases[0], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_30s   = eval_case_and_grad(cases[1], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_30p   = eval_case_and_grad(cases[2], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_45s0  = eval_case_and_grad(cases[3], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_45p0  = eval_case_and_grad(cases[4], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_45s45 = eval_case_and_grad(cases[5], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_45p45 = eval_case_and_grad(cases[6], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_ero   = eval_case_and_grad(cases[0], re_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);
        auto ev_dil   = eval_case_and_grad(cases[0], rd_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det, taero_hot_c, w_l_det);

        Eval3D ev_abl2 {}, ev_rain {}, ev_plasma {};
        if (cfg.weather_ablation) {
            ev_abl2 = eval_case_and_grad(cases[0], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                         taero_hot_c, w_l_det, &abl2_coat_cc);
            ev_rain = eval_case_and_grad(cases[0], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                         taero_cool_c, w_l_det, nullptr, &rain_eps_add, &rain_sig_add);
        }
        if (cfg.plasma_robust) {
            ev_plasma = eval_case_and_grad(cases[0], rn_det, eps_l_det, sige_l_det, mu_l_det, sigm_l_det, kap_l_det,
                                           taero_hot_c, w_l_det, nullptr, nullptr, nullptr, &train_plasma);
        }

        // Smooth minimax aggregation over angular/azimuthal/pol branches + robustness branches
        const double alpha = cfg.robust_alpha;
        const std::array<double, 7> ang_l {
            ev_0.loss, ev_30s.loss, ev_30p.loss, ev_45s0.loss, ev_45p0.loss, ev_45s45.loss, ev_45p45.loss
        };
        const double m_ang = *std::max_element(ang_l.begin(), ang_l.end());
        std::array<double, 7> w_ang {};
        double s_ang = 0.0;
        for (size_t k = 0; k < 7; ++k) {
            w_ang[k] = std::exp(alpha * (ang_l[k] - m_ang));
            s_ang += w_ang[k];
        }
        const double L_ang = m_ang + std::log(s_ang / 7.0) / alpha;

        std::vector<double> rob_l { ev_ero.loss, ev_0.loss, ev_dil.loss };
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

        const double w_a_tot = 0.65;
        const double w_r_tot = 0.35;
        const double L_phys  = w_a_tot * L_ang + w_r_tot * L_rob;

        const Scalar c_0     = static_cast<Scalar>(w_a_tot * (w_ang[0] / s_ang) + w_r_tot * (w_rob[1] / s_rob));
        const Scalar c_30s   = static_cast<Scalar>(w_a_tot * (w_ang[1] / s_ang));
        const Scalar c_30p   = static_cast<Scalar>(w_a_tot * (w_ang[2] / s_ang));
        const Scalar c_45s0  = static_cast<Scalar>(w_a_tot * (w_ang[3] / s_ang));
        const Scalar c_45p0  = static_cast<Scalar>(w_a_tot * (w_ang[4] / s_ang));
        const Scalar c_45s45 = static_cast<Scalar>(w_a_tot * (w_ang[5] / s_ang));
        const Scalar c_45p45 = static_cast<Scalar>(w_a_tot * (w_ang[6] / s_ang));
        const Scalar c_ero   = static_cast<Scalar>(w_r_tot * (w_rob[0] / s_rob));
        const Scalar c_dil   = static_cast<Scalar>(w_r_tot * (w_rob[2] / s_rob));
        const Scalar c_abl2  = cfg.weather_ablation ? static_cast<Scalar>(w_r_tot * (w_rob[idx_abl2] / s_rob)) : Scalar(0);
        const Scalar c_rain  = cfg.weather_ablation ? static_cast<Scalar>(w_r_tot * (w_rob[idx_rain] / s_rob)) : Scalar(0);
        const Scalar c_plas  = cfg.plasma_robust    ? static_cast<Scalar>(w_r_tot * (w_rob[idx_plasma] / s_rob)) : Scalar(0);

        Float dL_drn = c_0 * ev_0.g_rho_coat + c_30s * ev_30s.g_rho_coat + c_30p * ev_30p.g_rho_coat +
                       c_45s0 * ev_45s0.g_rho_coat + c_45p0 * ev_45p0.g_rho_coat +
                       c_45s45 * ev_45s45.g_rho_coat + c_45p45 * ev_45p45.g_rho_coat;
        Float dL_dre = c_ero * ev_ero.g_rho_coat;
        Float dL_drd = c_dil * ev_dil.g_rho_coat;

        Float dL_deps = c_0 * ev_0.g_eps_l + c_30s * ev_30s.g_eps_l + c_30p * ev_30p.g_eps_l +
                        c_45s0 * ev_45s0.g_eps_l + c_45p0 * ev_45p0.g_eps_l +
                        c_45s45 * ev_45s45.g_eps_l + c_45p45 * ev_45p45.g_eps_l +
                        c_ero * ev_ero.g_eps_l + c_dil * ev_dil.g_eps_l;
        Float dL_dsig = c_0 * ev_0.g_sige_l + c_30s * ev_30s.g_sige_l + c_30p * ev_30p.g_sige_l +
                        c_45s0 * ev_45s0.g_sige_l + c_45p0 * ev_45p0.g_sige_l +
                        c_45s45 * ev_45s45.g_sige_l + c_45p45 * ev_45p45.g_sige_l +
                        c_ero * ev_ero.g_sige_l + c_dil * ev_dil.g_sige_l;
        Float dL_dmu  = c_0 * ev_0.g_mu_l + c_30s * ev_30s.g_mu_l + c_30p * ev_30p.g_mu_l +
                        c_45s0 * ev_45s0.g_mu_l + c_45p0 * ev_45p0.g_mu_l +
                        c_45s45 * ev_45s45.g_mu_l + c_45p45 * ev_45p45.g_mu_l +
                        c_ero * ev_ero.g_mu_l + c_dil * ev_dil.g_mu_l;
        Float dL_dsm  = c_0 * ev_0.g_sigm_l + c_30s * ev_30s.g_sigm_l + c_30p * ev_30p.g_sigm_l +
                        c_45s0 * ev_45s0.g_sigm_l + c_45p0 * ev_45p0.g_sigm_l +
                        c_45s45 * ev_45s45.g_sigm_l + c_45p45 * ev_45p45.g_sigm_l +
                        c_ero * ev_ero.g_sigm_l + c_dil * ev_dil.g_sigm_l;
        Float dL_dkap = c_0 * ev_0.g_kap_l + c_ero * ev_ero.g_kap_l + c_dil * ev_dil.g_kap_l;

        Float dL_du1 = static_cast<Scalar>(t_rec_hot - t_back_hot) * (
            c_0 * ev_0.g_taero_coat + c_30s * ev_30s.g_taero_coat + c_30p * ev_30p.g_taero_coat +
            c_45s0 * ev_45s0.g_taero_coat + c_45p0 * ev_45p0.g_taero_coat +
            c_45s45 * ev_45s45.g_taero_coat + c_45p45 * ev_45p45.g_taero_coat +
            c_ero * ev_ero.g_taero_coat + c_dil * ev_dil.g_taero_coat);

        if (cfg.weather_ablation) {
            dL_drn  = dL_drn  + c_abl2 * ev_abl2.g_rho_coat + c_rain * ev_rain.g_rho_coat;
            dL_deps = dL_deps + c_abl2 * ev_abl2.g_eps_l    + c_rain * ev_rain.g_eps_l;
            dL_dsig = dL_dsig + c_abl2 * ev_abl2.g_sige_l   + c_rain * ev_rain.g_sige_l;
            dL_dmu  = dL_dmu  + c_abl2 * ev_abl2.g_mu_l     + c_rain * ev_rain.g_mu_l;
            dL_dsm  = dL_dsm  + c_abl2 * ev_abl2.g_sigm_l   + c_rain * ev_rain.g_sigm_l;
            dL_dkap = dL_dkap + c_abl2 * ev_abl2.g_kap_l    + c_rain * ev_rain.g_kap_l;
            dL_du1  = dL_du1  + static_cast<Scalar>(t_rec_hot - t_back_hot) * c_abl2 * ev_abl2.g_taero_coat
                              + static_cast<Scalar>(t_rec_cool - t_back_cool) * c_rain * ev_rain.g_taero_coat;
        }
        if (cfg.plasma_robust) {
            dL_drn  = dL_drn  + c_plas * ev_plasma.g_rho_coat;
            dL_deps = dL_deps + c_plas * ev_plasma.g_eps_l;
            dL_dsig = dL_dsig + c_plas * ev_plasma.g_sige_l;
            dL_dmu  = dL_dmu  + c_plas * ev_plasma.g_mu_l;
            dL_dsm  = dL_dsm  + c_plas * ev_plasma.g_sigm_l;
            dL_dkap = dL_dkap + c_plas * ev_plasma.g_kap_l;
            dL_du1  = dL_du1  + static_cast<Scalar>(t_rec_hot - t_back_hot) * c_plas * ev_plasma.g_taero_coat;
        }
        dr::eval(dL_drn, dL_dre, dL_drd, dL_deps, dL_dsig, dL_dmu, dL_dsm, dL_dkap, dL_du1);

        // 3. Exact O(1)-tape 3D steady-state thermal IFT adjoint (including radiative cooling h_rad_ep!)
        auto aero_mv = [&](const Float &v) -> Float {
            return cg.apply_thermal_spd(v, kap_c_det, cfg.h_aero_conv + h_rad_ep, active_bond.th_frac_val, active_bond.kappa);
        };
        Float lam_th = ex::solve_linear_adjoint<B>(aero_mv, dL_du1, true, cg_cfg).solution;
        dr::eval(lam_th);

        // 4. Differentiable regularization + chain rule into rho_tilde & material logits
        Float rt_leaf = dr::detach(rt_det);
        dr::enable_grad(rt_leaf);
        std::array<Float, kNumMats> lg_leaf;
        for (size_t k = 0; k < kNumMats; ++k) {
            lg_leaf[k] = dr::detach(mat_logits[k]);
            dr::enable_grad(lg_leaf[k]);
        }

        auto tri_a = ex::robust_project_triplet<B>(rt_leaf, beta_s, eta_s, deta_s);
        Float re_a = apply_skin(tri_a.eroded,  skin_ero_c);
        Float rn_a = apply_skin(tri_a.nominal, skin_nom_c);
        Float rd_a = apply_skin(tri_a.dilated, skin_dil_c);

        auto w_a    = compute_layer_weights(lg_leaf, tau_s);
        Float eps_a = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(eps_cat));
        Float sig_a = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(sige_cat));
        Float mu_a  = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(mu_cat));
        Float sm_a  = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(sigm_cat));
        Float kap_a = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(kap_cat));
        Float m_a   = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(mass_cat));
        Float c_a   = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(cost_cat));
        Float cte_a = ex::mix_material_property<B>(std::span<const Float>(w_a), std::span<const Scalar>(cte_cat));

        Float kap_c_a   = make_kap_coat(rn_a, kap_a);
        Float th_ift    = -dr::sum(lam_th * cg.apply_thermal_spd(u1_c_det, kap_c_a, cfg.h_aero_conv + h_rad_ep,
                                                                  active_bond.th_frac_val, active_bond.kappa));

        Float vol_f     = dr::sum(rn_a) * inv_coat_n;
        Float vol_over  = dr::maximum(Float(Scalar(0)), vol_f - vol_cap);
        Float gray_f    = dr::sum(Scalar(4) * rn_a * (Scalar(1) - rn_a)) * inv_coat_n;
        Float grad_x    = dr::select(cg.x_is_last, Float(Scalar(0)), dr::gather<Float>(rn_a, cg.xp_idx) - rn_a);
        Float grad_y    = dr::gather<Float>(rn_a, cg.yp_idx) - rn_a;
        Float grad_z    = dr::gather<Float>(rn_a, cg.zp_idx) - rn_a;
        Float tv_f      = dr::sum(dr::sqrt(grad_x * grad_x + grad_y * grad_y + grad_z * grad_z + Float(Scalar(1e-8)))) * inv_coat_n;

        Float m_cc_a    = dr::gather<Float>(m_a, coat_layer_idx);
        Float c_cc_a    = dr::gather<Float>(c_a, coat_layer_idx);
        Float areal_m   = dr::sum(rn_a * m_cc_a + (Scalar(1) - rn_a) * static_cast<Scalar>(core.mass_index)) * inv_coat_n;
        Float areal_c   = dr::sum(rn_a * c_cc_a + (Scalar(1) - rn_a) * static_cast<Scalar>(core.cost_index)) * inv_coat_n;
        Float m_over    = dr::maximum(Float(Scalar(0)), areal_m - static_cast<Scalar>(cfg.mass_limit));

        Float disc_sum  = B::zeros(1);
        for (size_t k = 0; k < kNumMats; ++k)
            disc_sum = disc_sum + dr::sum(w_a[k] * w_a[k]);
        Float disc_f = disc_sum * static_cast<Scalar>(1.0 / static_cast<double>(n_layers));

        // Optional CTE compatibility penalty (for non-elastomeric high-temp tracks)
        Float cte_pen = B::zeros(1);
        if (cfg.cte_weight > 0.0) {
            std::vector<uint32_t> i0(n_layers - 1), i1(n_layers - 1);
            for (size_t l = 0; l + 1 < n_layers; ++l) { i0[l] = static_cast<uint32_t>(l); i1[l] = static_cast<uint32_t>(l + 1); }
            Float dc_int = (dr::gather<Float>(cte_a, dr::load<UInt32>(i1.data(), i1.size())) -
                            dr::gather<Float>(cte_a, dr::load<UInt32>(i0.data(), i0.size()))) * Scalar(0.1);
            UInt32 back_i = dr::full<UInt32>(static_cast<uint32_t>(n_layers - 1), 1);
            Float dc_pec  = (dr::gather<Float>(cte_a, back_i) - static_cast<Scalar>(cfg.target_pec_cte)) * Scalar(0.1);
            cte_pen = static_cast<Scalar>(cfg.cte_weight) * (dr::sum(dc_int * dc_int) + Scalar(2.5) * dr::sum(dc_pec * dc_pec));
        }

        Float th_mat_pen = eval_thermal_viol_loss(dr::detach(embed_coat_to_full(rn_a)),
                                                  embed_coat_to_full(taero_hot_c), w_a);

        Float reg_l = w_vol * vol_over * vol_over + w_bin * gray_f + w_tv * tv_f +
                      w_mass_lin * areal_m + w_mass_cap * m_over * m_over +
                      w_cost * areal_c + w_disc * (Scalar(1) - disc_f) + cte_pen +
                      Scalar(2.5) * th_mat_pen;

        Float surr = dr::sum(re_a * dL_dre + rn_a * dL_drn + rd_a * dL_drd) +
                     dr::sum(eps_a * dL_deps + sig_a * dL_dsig + mu_a * dL_dmu +
                             sm_a * dL_dsm + kap_a * dL_dkap) +
                     th_ift + reg_l;
        dr::backward(surr);

        Float dL_drt = dr::detach(dr::grad(rt_leaf));
        std::array<Float, kNumMats> dL_dlg;
        for (size_t k = 0; k < kNumMats; ++k)
            dL_dlg[k] = dr::detach(dr::grad(lg_leaf[k]));
        dr::eval(dL_drt, reg_l, vol_f, gray_f, disc_f, areal_m, areal_c);

        // 5. Exact O(1)-tape 3D Helmholtz IFT backward into 3D Pyramid octaves + Hurst H + material logits
        Float lam_h = ex::solve_linear_adjoint<B>(helm_matvec, dL_drt, true, cg_cfg).solution;
        dr::eval(lam_h);

        ds.enable_grad();
        Float raw_att  = cg.symmetrize_d4(ex::sigmoid_unit<B>(pyramid.synthesize()));
        Float surr_tot = dr::sum(raw_att * lam_h);
        for (size_t k = 0; k < kNumMats; ++k)
            surr_tot = surr_tot + dr::sum(mat_logits[k] * dL_dlg[k]);
        dr::backward(surr_tot);

        const double total_l = L_phys + static_cast<double>(reg_l[0]);
        const double a0      = std::clamp(1.0 - ev_0.refl,     -1.0, 1.0);
        const double a30s    = std::clamp(1.0 - ev_30s.refl,   -1.0, 1.0);
        const double a30p    = std::clamp(1.0 - ev_30p.refl,   -1.0, 1.0);
        const double a45s0   = std::clamp(1.0 - ev_45s0.refl,  -1.0, 1.0);
        const double a45p0   = std::clamp(1.0 - ev_45p0.refl,  -1.0, 1.0);
        const double a45s45  = std::clamp(1.0 - ev_45s45.refl, -1.0, 1.0);
        const double a45p45  = std::clamp(1.0 - ev_45p45.refl, -1.0, 1.0);
        const double vol_v   = static_cast<double>(vol_f[0]);
        const double gray_v  = static_cast<double>(gray_f[0]);
        const double disc_v  = static_cast<double>(disc_f[0]);
        const double mass_v  = static_cast<double>(areal_m[0]);
        const double cost_v  = static_cast<double>(areal_c[0]);
        const double hurst_v = static_cast<double>(pyramid.hurst()[0]);

        conv_csv << ep << "," << static_cast<double>(beta_s) << "," << static_cast<double>(tau_s) << ","
                 << total_l << "," << L_phys << "," << ev_ero.loss << "," << ev_0.loss << "," << ev_dil.loss << ","
                 << a0 << "," << a30s << "," << a30p << "," << a45s0 << "," << a45p0 << ","
                 << a45s45 << "," << a45p45 << "," << ev_0.peak_temp << "," << ev_0.thermal_viol << ","
                 << vol_v << "," << gray_v << "," << disc_v << "," << mass_v << "," << cost_v << "," << hurst_v << "\n";

        if (ep == 0) summary.init_loss = total_l;
        if (ep + 1 == n_ep) {
            summary.final_loss         = total_l;
            summary.abs_0              = a0;
            summary.abs_30_s           = a30s;
            summary.abs_30_p           = a30p;
            summary.abs_45_p0_s        = a45s0;
            summary.abs_45_p0_p        = a45p0;
            summary.abs_45_p45_s       = a45s45;
            summary.abs_45_p45_p       = a45p45;
            summary.final_vol_frac     = vol_v;
            summary.final_grayness     = gray_v;
            summary.final_discreteness = disc_v;
            summary.final_areal_mass   = mass_v;
            summary.final_areal_cost   = cost_v;
            summary.areal_mass_kgm2    = mass_v * d_mm_ref;
            summary.final_peak_temp    = ev_0.peak_temp;
            summary.final_thermal_viol = ev_0.thermal_viol;
            summary.final_hurst        = hurst_v;
        }

        const double ep_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - ep_t0).count();
        if (ep == 0 || ep % 5 == 0 || ep + 1 == n_ep) {
            std::cout << "[study4-3d] ep=" << std::setw(2) << ep
                      << " (" << std::fixed << std::setprecision(1) << ep_sec << "s)"
                      << " loss=" << std::setprecision(4) << total_l
                      << " A(0|30s/p|45p0s/p|45p45s/p)=" << std::setprecision(3)
                      << a0 << "|" << a30s << "/" << a30p << "|"
                      << a45s0 << "/" << a45p0 << "|" << a45s45 << "/" << a45p45
                      << " vol=" << vol_v << " gray=" << gray_v << " disc=" << disc_v
                      << " mass=" << mass_v << " Tpk=" << std::setprecision(1) << ev_0.peak_temp << "C\n" << std::flush;
        }

        if (ep + 1 < n_ep) {
            const double prog = static_cast<double>(ep + 1) / static_cast<double>(std::max<size_t>(1, n_ep));
            adam.set_lr(0.085 * (0.18 + 0.82 * 0.5 * (1.0 + std::cos(std::numbers::pi * prog))));
            adam.step();
        } else {
            ds.detach_in_place();
        }
    }
    conv_csv.close();
    hist_csv.close();

    // =======================================================================
    // 8. Post-Training Discrete Snapped Evaluation, 3D Polar Hemisphere Scan,
    //    Environmental/Curie/Bondline/Benchmark Audits & 3D Watertight Meshes
    // =======================================================================
    Float re_c, rn_c, rd_c;
    Float re_f, rn_f, rd_f;
    std::vector<size_t> layer_winner(n_layers, 0);
    std::array<Float, kNumMats> w_final_soft;
    Float eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, lo_tc_snap_cc;
    Float snap_kap_l, kap_c_f, u1_c_f, taero_hot_f, taero_cool_f;
    {
        dr::suspend_grad<Float> no_grad;
        Float raw_c = cg.symmetrize_d4(ex::sigmoid_unit<B>(pyramid.synthesize()));
        Float rt_c  = ex::solve_cg<B>(helm_matvec, raw_c, cg_cfg).solution;
        auto tri    = ex::robust_project_triplet<B>(rt_c, Scalar(18.0), Scalar(0.5), static_cast<Scalar>(cfg.delta_eta));
        re_c = apply_skin(tri.eroded,  skin_ero_c);
        rn_c = apply_skin(tri.nominal, skin_nom_c);
        rd_c = apply_skin(tri.dilated, skin_dil_c);
        re_f = embed_coat_to_full(re_c);
        rn_f = embed_coat_to_full(rn_c);
        rd_f = embed_coat_to_full(rd_c);

        w_final_soft = compute_layer_weights(mat_logits, Scalar(0.10));
        std::array<std::vector<Scalar>, kNumMats> wh;
        for (size_t k = 0; k < kNumMats; ++k) wh[k] = B::to_host(w_final_soft[k]);

        std::vector<Scalar> se_l(n_layers), ss_l(n_layers), smu_l(n_layers), ssm_l(n_layers), sk_l(n_layers), slo_l(n_layers);
        summary.selected_layers.clear();
        for (size_t l = 0; l < n_layers; ++l) {
            size_t best_k = 0;
            double best_p = -1.0;
            for (size_t k = 0; k < kNumMats; ++k) {
                double pv = static_cast<double>(wh[k][l]);
                if (pv > best_p) { best_p = pv; best_k = k; }
            }
            layer_winner[l] = best_k;
            summary.selected_layers.push_back(catalog[best_k].name);
            se_l[l]  = eps_cat[best_k];
            ss_l[l]  = sige_cat[best_k];
            smu_l[l] = mu_cat[best_k];
            ssm_l[l] = sigm_cat[best_k];
            sk_l[l]  = kap_cat[best_k];
            slo_l[l] = (catalog[best_k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0);
        }
        snap_kap_l    = B::from_host(sk_l);
        eps_snap_cc   = dr::gather<Float>(B::from_host(se_l),  full_layer_idx);
        sig_snap_cc   = dr::gather<Float>(B::from_host(ss_l),  full_layer_idx);
        mu_snap_cc    = dr::gather<Float>(B::from_host(smu_l), full_layer_idx);
        sm_snap_cc    = dr::gather<Float>(B::from_host(ssm_l), full_layer_idx);
        kap_snap_cc   = dr::gather<Float>(snap_kap_l,          full_layer_idx);
        lo_tc_snap_cc = dr::gather<Float>(B::from_host(slo_l), full_layer_idx);
        kap_c_f       = make_kap_coat(rn_c, snap_kap_l);
        dr::eval(re_c, rn_c, rd_c, re_f, rn_f, rd_f, snap_kap_l,
                 eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc, kap_snap_cc, lo_tc_snap_cc, kap_c_f);

        u1_c_f       = solve_aero_u1_3d(kap_c_f, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0, active_bond);
        taero_hot_f  = build_taero_full(u1_c_f, t_rec_hot, t_back_hot);
        taero_cool_f = build_taero_full(u1_c_f, t_rec_cool, t_back_cool);
        dr::eval(taero_hot_f, taero_cool_f);
    }

    detail::CoreBondParams<B> snap_cb_def = active_bond.view(&lo_tc_snap_cc, &lo_tc_snap_cc, core);

    // Detached forward evaluation helper (supports Real 3D & Complex 3D Bloch, RMS field capture, waveform capture)
    auto run_eval_3d = [&](const Incident3D &c,
                           const Float &rho_full,
                           const Float &eps_cc, const Float &sig_cc,
                           const Float &mu_cc,  const Float &sm_cc,
                           const Float &kap_cc, const Float &ta_full,
                           Float *out_erms = nullptr,
                           Float *out_temp = nullptr,
                           std::vector<double> *out_scat_wave = nullptr,
                           double amp_scale = 1.0,
                           const Float *coat_ovr = nullptr,
                           const Float *surf_e = nullptr,
                           const Float *surf_s = nullptr,
                           const Plasma3D *plasma = nullptr,
                           const detail::CoreBondParams<B> *cb_ovr = nullptr) -> std::pair<double, double> {
        dr::suspend_grad<Float> no_grad;
        const Float &active_coat = (coat_ovr != nullptr) ? (*coat_ovr) : coat_win_cc;
        const detail::CoreBondParams<B> *cb_p = (cb_ovr != nullptr) ? cb_ovr : &snap_cb_def;
        const bool p_on = (plasma != nullptr && plasma->active);

        if (out_scat_wave != nullptr) out_scat_wave->assign(c.n_steps, 0.0);
        Float e2_acc = B::zeros(n_cells);
        double refl  = 0.0;
        double pk_t  = 0.0;

        const Scalar amp_s = static_cast<Scalar>(amp_scale);
        Float amp_op       = B::opaque_scalar(amp_s);
        if (!c.is_bloch) {
            ex::SimulationState<B> y = y0_real.detach();
            for (size_t s = 0; s < c.n_steps; ++s) {
                Float sx = dr::gather<Float>(y.field(r_ids.ex), rx_idx) - amp_op * c.free_ex_r[s];
                Float sy = dr::gather<Float>(y.field(r_ids.ey), rx_idx) - amp_op * c.free_ey_r[s];
                Float sz = dr::gather<Float>(y.field(r_ids.ez), rx_idx) - amp_op * c.free_ez_r[s];
                Float rs = dr::sum(sx * sx + sy * sy + sz * sz) * inv_rx_n * B::opaque_scalar(dt_s) * B::opaque_scalar(c.inv_pec_energy);
                if (out_scat_wave != nullptr) {
                    Float sco = c.is_ppol ? (dr::sum(sy) * inv_rx_n) : (dr::sum(sz) * inv_rx_n);
                    dr::eval(rs, sco);
                    (*out_scat_wave)[s] = static_cast<double>(sco[0]);
                } else {
                    dr::eval(rs);
                }
                refl += static_cast<double>(rs[0]);

                const double sv = eval_real_pulse((static_cast<double>(s) + 0.5) * dt_d, cfg.broadband_pulse, amp_scale);
                Float sv_op = B::opaque_scalar(static_cast<Scalar>(sv));
                Float jy = c.sy_r * sv_op;
                Float jz = c.sz_r * sv_op;
                y = detail3d::step_3d_em_thermal_real<B>(
                    y, dt_s, g, pml_left, rho_full, active_coat, eps_cc, sig_cc, mu_cc, sm_cc, kap_cc,
                    ta_full, jy, jz, r_ids, mat, &non_pec_mask, &non_pec_mask, &non_pec_mask, &non_pec_mask,
                    surf_e, surf_s, p_on ? &plasma->wp2_cc : nullptr, p_on ? &plasma->nu_cc : nullptr,
                    cb_p, th_substeps);
                y.eval();
                if (out_erms != nullptr) {
                    e2_acc = e2_acc + y.field(r_ids.ex) * y.field(r_ids.ex) +
                             y.field(r_ids.ey) * y.field(r_ids.ey) +
                             y.field(r_ids.ez) * y.field(r_ids.ez);
                    dr::eval(e2_acc);
                }
            }
            Float t_phys = (ta_full + y.field(r_ids.temp)) * active_coat;
            Float tpk_f  = dr::max(t_phys);
            dr::eval(t_phys, tpk_f);
            pk_t = static_cast<double>(tpk_f[0]);
            if (out_temp != nullptr) *out_temp = std::move(t_phys);
        } else {
            ex::SimulationState<B> y = y0_bloch.detach();
            for (size_t s = 0; s < c.n_steps; ++s) {
                Float sxr = dr::gather<Float>(y.field(b_ids.ex_r), rx_idx) - amp_op * c.free_ex_r[s];
                Float syr = dr::gather<Float>(y.field(b_ids.ey_r), rx_idx) - amp_op * c.free_ey_r[s];
                Float szr = dr::gather<Float>(y.field(b_ids.ez_r), rx_idx) - amp_op * c.free_ez_r[s];
                Float sxi = dr::gather<Float>(y.field(b_ids.ex_i), rx_idx) - amp_op * c.free_ex_i[s];
                Float syi = dr::gather<Float>(y.field(b_ids.ey_i), rx_idx) - amp_op * c.free_ey_i[s];
                Float szi = dr::gather<Float>(y.field(b_ids.ez_i), rx_idx) - amp_op * c.free_ez_i[s];
                Float rs  = dr::sum(sxr * sxr + sxi * sxi + syr * syr + syi * syi + szr * szr + szi * szi) *
                            inv_rx_n * B::opaque_scalar(dt_s) * B::opaque_scalar(c.inv_pec_energy);
                dr::eval(rs);
                refl += static_cast<double>(rs[0]);

                auto [sr, si] = eval_bloch_pulse((static_cast<double>(s) + 0.5) * dt_d, c.tau_t0, c.t0_t0, amp_scale);
                Float srs = B::opaque_scalar(static_cast<Scalar>(sr));
                Float sis = B::opaque_scalar(static_cast<Scalar>(si));
                Float jyr = c.sy_r * srs - c.sy_i * sis;
                Float jyi = c.sy_r * sis + c.sy_i * srs;
                Float jzr = c.sz_r * srs - c.sz_i * sis;
                Float jzi = c.sz_r * sis + c.sz_i * srs;
                y = detail3d::step_3d_bloch_oblique<B>(
                    y, dt_s, g, pml_left, c.bp, rho_full, active_coat, eps_cc, sig_cc, mu_cc, sm_cc,
                    ta_full, jyr, jyi, jzr, jzi, b_ids, mat,
                    &non_pec_mask, &non_pec_mask, &non_pec_mask, surf_e, surf_s, cb_p);
                y.eval();
                if (out_erms != nullptr) {
                    e2_acc = e2_acc +
                             y.field(b_ids.ex_r) * y.field(b_ids.ex_r) + y.field(b_ids.ex_i) * y.field(b_ids.ex_i) +
                             y.field(b_ids.ey_r) * y.field(b_ids.ey_r) + y.field(b_ids.ey_i) * y.field(b_ids.ey_i) +
                             y.field(b_ids.ez_r) * y.field(b_ids.ez_r) + y.field(b_ids.ez_i) * y.field(b_ids.ez_i);
                    dr::eval(e2_acc);
                }
            }
            Float tpk_f = dr::max(ta_full * active_coat);
            dr::eval(tpk_f);
            pk_t = static_cast<double>(tpk_f[0]);
        }

        if (out_erms != nullptr) {
            *out_erms = dr::sqrt(e2_acc * static_cast<Scalar>(1.0 / static_cast<double>(c.n_steps)));
            dr::eval(*out_erms);
        }
        return { std::clamp(1.0 - refl / (amp_scale * amp_scale), -1.0, 1.0), pk_t };
    };

    // 8a. Snapped nominal evaluation + 3D RMS fields + broadband S11 waveforms + D4 p-pol parity check
    Float erms_0, erms_45_p0, erms_45_p45, t_phys_final;
    std::vector<double> opt_wave_0_s, opt_wave_0_p;
    std::array<double, 7> snap_abs_nom {};

    {
        auto [a0, tp0] = run_eval_3d(cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                     kap_snap_cc, taero_hot_f, &erms_0, &t_phys_final, &opt_wave_0_s);
        snap_abs_nom[0]          = a0;
        summary.snapped_abs_0    = a0;
        summary.final_peak_temp  = tp0;

        // Verify exact 0 deg s-pol == p-pol isotropy from D4 symmetry!
        auto case_0_p = make_and_calibrate_case("0deg_broadband_p", 0.0, 0.0, true, false, steps_tr);
        auto [a0p, tp0p] = run_eval_3d(case_0_p, rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                       kap_snap_cc, taero_hot_f, nullptr, nullptr, &opt_wave_0_p);
        std::cout << "[study4-3d] D4 isotropy check at 0 deg: s-pol=" << std::setprecision(6) << a0
                  << ", p-pol=" << a0p << " (|diff|=" << std::scientific << std::abs(a0 - a0p) << std::fixed << ")\n";

        for (size_t ci = 1; ci < cases.size(); ++ci) {
            Float *rms_ptr = (ci == 3) ? &erms_45_p0 : ((ci == 5) ? &erms_45_p45 : nullptr);
            auto [ab, tp]  = run_eval_3d(cases[ci], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                         kap_snap_cc, taero_hot_f, rms_ptr);
            snap_abs_nom[ci] = ab;
        }

        // Write broadband S11 probe waveforms CSV
        std::ofstream s11_csv(study_dir / "study4_s11_probes.csv", std::ios::trunc);
        EXIGENCE_CHECK(s11_csv.is_open(), "Failed to open study4_s11_probes.csv");
        s11_csv << "case,step,t,scat,pec\n" << std::setprecision(8);
        for (size_t s = 0; s < steps_tr; ++s) {
            const double t_now = static_cast<double>(s) * dt_d;
            s11_csv << "0deg_s," << s << "," << t_now << "," << opt_wave_0_s[s] << "," << cases[0].pec_scat_mean[s] << "\n";
            s11_csv << "0deg_p," << s << "," << t_now << "," << opt_wave_0_p[s] << "," << case_0_p.pec_scat_mean[s] << "\n";
        }
        s11_csv.close();
    }

    // 8b. Fabrication Tolerance Audit (nominal, eroded, dilated, -10% mat, +10% mat across all 7 cases)
    {
        std::ofstream tol_csv(study_dir / "study4_tolerance_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(tol_csv.is_open(), "Failed to open study4_tolerance_audit.csv");
        tol_csv << "variant,case,theta_deg,phi_deg,pol,absorption,peak_temp_c\n" << std::setprecision(6);

        Float eps_lo = Scalar(1) + Scalar(0.90) * (eps_snap_cc - Scalar(1));
        Float sig_lo = Scalar(0.90) * sig_snap_cc;
        Float mu_lo  = Scalar(1) + Scalar(0.90) * (mu_snap_cc - Scalar(1));
        Float sm_lo  = Scalar(0.90) * sm_snap_cc;
        Float eps_hi = Scalar(1) + Scalar(1.10) * (eps_snap_cc - Scalar(1));
        Float sig_hi = Scalar(1.10) * sig_snap_cc;
        Float mu_hi  = Scalar(1) + Scalar(1.10) * (mu_snap_cc - Scalar(1));
        Float sm_hi  = Scalar(1.10) * sm_snap_cc;
        dr::eval(eps_lo, sig_lo, mu_lo, sm_lo, eps_hi, sig_hi, mu_hi, sm_hi);

        struct TolVar {
            const char *name;
            const Float *rho;
            const Float *eps, *sig, *mu, *sm;
        };
        const std::array<TolVar, 5> tvars {{
            { "nominal", &rn_f, &eps_snap_cc, &sig_snap_cc, &mu_snap_cc, &sm_snap_cc },
            { "eroded",  &re_f, &eps_snap_cc, &sig_snap_cc, &mu_snap_cc, &sm_snap_cc },
            { "dilated", &rd_f, &eps_snap_cc, &sig_snap_cc, &mu_snap_cc, &sm_snap_cc },
            { "mat_lo",  &rn_f, &eps_lo,      &sig_lo,      &mu_lo,      &sm_lo      },
            { "mat_hi",  &rn_f, &eps_hi,      &sig_hi,      &mu_hi,      &sm_hi      },
        }};
        for (const auto &v : tvars) {
            for (size_t ci = 0; ci < cases.size(); ++ci) {
                auto [ab, tp] = run_eval_3d(cases[ci], *v.rho, *v.eps, *v.sig, *v.mu, *v.sm,
                                            kap_snap_cc, taero_hot_f);
                tol_csv << v.name << "," << cases[ci].name << "," << cases[ci].theta_deg << ","
                        << cases[ci].phi_deg << "," << (cases[ci].is_ppol ? "p" : "s") << ","
                        << ab << "," << tp << "\n";
                if (ci == 0) {
                    if (std::string_view(v.name) == "eroded")  summary.snapped_abs_eroded  = ab;
                    if (std::string_view(v.name) == "dilated") summary.snapped_abs_dilated = ab;
                    if (std::string_view(v.name) == "mat_lo")  summary.snapped_abs_mat_lo  = ab;
                    if (std::string_view(v.name) == "mat_hi")  summary.snapped_abs_mat_hi  = ab;
                }
            }
        }
        tol_csv.close();
    }

    // 8c. Full 3D Hemisphere Polar Isotropy Scan (theta in {0, 15, 30, 45, 55} x phi in {0, 22.5, 45} x {s, p})
    {
        std::ofstream pol_csv(study_dir / "study4_polar_isotropy.csv", std::ios::trunc);
        EXIGENCE_CHECK(pol_csv.is_open(), "Failed to open study4_polar_isotropy.csv");
        pol_csv << "theta_deg,phi_deg,pol,absorption,reflectance_db\n" << std::setprecision(6);

        const std::array<double, 5> thetas { 0.0, 15.0, 30.0, 45.0, 55.0 };
        const std::array<double, 3> phis   { 0.0, 22.5, 45.0 };
        for (double th : thetas) {
            const size_t nst = (th >= 50.0) ? 740 : steps_tr;
            for (double ph : phis) {
                for (bool is_p : { false, true }) {
                    double ab = 0.0;
                    if (th < 1e-4) {
                        ab = snap_abs_nom[0]; // Exact by D4 symmetry at normal incidence!
                    } else if (std::abs(th - 30.0) < 0.1 && std::abs(ph) < 0.1) {
                        ab = is_p ? snap_abs_nom[2] : snap_abs_nom[1];
                    } else if (std::abs(th - 45.0) < 0.1 && std::abs(ph) < 0.1) {
                        ab = is_p ? snap_abs_nom[4] : snap_abs_nom[3];
                    } else if (std::abs(th - 45.0) < 0.1 && std::abs(ph - 45.0) < 0.1) {
                        ab = is_p ? snap_abs_nom[6] : snap_abs_nom[5];
                    } else {
                        auto c_pol = make_and_calibrate_case("pol", th, ph, is_p, true, nst);
                        auto [a_v, tp_v] = run_eval_3d(c_pol, rn_f, eps_snap_cc, sig_snap_cc,
                                                       mu_snap_cc, sm_snap_cc, kap_snap_cc, taero_hot_f);
                        ab = a_v;
                    }
                    const double refl = std::clamp(1.0 - ab, 1e-6, 1.0);
                    pol_csv << th << "," << ph << "," << (is_p ? "p" : "s") << ","
                            << ab << "," << (10.0 * std::log10(refl)) << "\n";
                }
            }
        }
        pol_csv.close();
    }

    // 8d. Curie Thermal Sweep (25 -> 650 C: optimized 3D vs uniform NiZn_Ferrite control)
    {
        std::ofstream th_csv(study_dir / "study4_thermal_sweep.csv", std::ios::trunc);
        EXIGENCE_CHECK(th_csv.is_open(), "Failed to open study4_thermal_sweep.csv");
        th_csv << "design,t_soak_c,case,absorption,peak_temp_c\n" << std::setprecision(6);

        const auto &ferrite = catalog[kNumMats - 1];
        Float f_eps = B::full(static_cast<Scalar>(ferrite.eps_r), n_cells);
        Float f_sig = B::full(static_cast<Scalar>(ferrite.sigma), n_cells);
        Float f_mu  = B::full(static_cast<Scalar>(ferrite.mu_r),  n_cells);
        Float f_sm  = B::full(static_cast<Scalar>(ferrite.sigma_m), n_cells);
        Float f_kap = B::full(static_cast<Scalar>(ferrite.kappa), n_cells);
        Float f_ltc = B::ones(n_cells);
        dr::eval(f_eps, f_sig, f_mu, f_sm, f_kap, f_ltc);
        auto cb_ferr = active_bond.view(&f_ltc, &f_ltc, core);

        const std::array<size_t, 3> sw_ci { 0, 3, 4 }; // 0deg, 45deg p0 s-pol, 45deg p0 p-pol
        std::vector<double> t_sweep_pts { 25.0, 100.0, 180.0, 220.0, 300.0, 420.0, 550.0, 650.0 };
        if (!cfg.use_polymer_cat) {
            t_sweep_pts.push_back(900.0);
            t_sweep_pts.push_back(1150.0);
        }
        for (double ts : t_sweep_pts) {
            Float ta_uni = coat_win_cc * static_cast<Scalar>(ts);
            dr::eval(ta_uni);
            for (size_t ci : sw_ci) {
                auto [ab_o, tp_o] = run_eval_3d(cases[ci], rn_f, eps_snap_cc, sig_snap_cc,
                                                mu_snap_cc, sm_snap_cc, kap_snap_cc, ta_uni);
                th_csv << "optimized_3d," << ts << "," << cases[ci].name << "," << ab_o << "," << tp_o << "\n";
                auto [ab_f, tp_f] = run_eval_3d(cases[ci], rn_f, f_eps, f_sig, f_mu, f_sm, f_kap, ta_uni,
                                                nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, &cb_ferr);
                th_csv << "ferrite_control," << ts << "," << cases[ci].name << "," << ab_f << "," << tp_f << "\n";
            }
        }
        th_csv.close();
    }

    // 8e. High-Power Amplitude Sweep (1x -> 30x)
    {
        std::ofstream amp_csv(study_dir / "study4_amplitude_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(amp_csv.is_open(), "Failed to open study4_amplitude_audit.csv");
        amp_csv << "amp_scale,power_scale,case,absorption,peak_temp_c,max_viol_c\n" << std::setprecision(6);

        std::vector<Scalar> tm_opt(n_layers);
        for (size_t l = 0; l < n_layers; ++l) tm_opt[l] = tmax_cat[layer_winner[l]];
        Float tmax_cc = dr::gather<Float>(B::from_host(tm_opt), full_layer_idx);
        dr::eval(tmax_cc);

        for (double as : { 1.0, 5.0, 15.0, 30.0 }) {
            Float t_f;
            auto [ab, tp] = run_eval_3d(cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                        kap_snap_cc, taero_hot_f, nullptr, &t_f, nullptr, as);
            Float v_m = dr::max(rn_f * dr::maximum(Float(Scalar(0)), t_f - tmax_cc));
            dr::eval(v_m);
            amp_csv << as << "," << (as * as) << "," << cases[0].name << "," << ab << "," << tp << ","
                    << static_cast<double>(v_m[0]) << "\n";
        }
        amp_csv.close();
    }

    // 8f. Weather Contamination & Progressive Front-Face Ablation Audit
    {
        std::ofstream wa_csv(study_dir / "study4_weather_ablation_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(wa_csv.is_open(), "Failed to open study4_weather_ablation_audit.csv");
        wa_csv << "scenario,category,param,case,absorption,peak_temp_c\n" << std::setprecision(6);

        const std::array<size_t, 3> wa_ci { 0, 3, 4 };
        auto run_wa = [&](const char *scen, const char *cat, double param,
                          const Float &rho_m, const Float &coat_m, const Float &ta_m,
                          double d_eps, double d_sig) {
            Float se = surf_film_cc * static_cast<Scalar>(d_eps);
            Float ss = surf_film_cc * static_cast<Scalar>(d_sig);
            const bool has_f = (d_eps > 0.0 || d_sig > 0.0);
            if (has_f) dr::eval(se, ss);
            for (size_t ci : wa_ci) {
                auto [ab, tp] = run_eval_3d(cases[ci], rho_m, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                            kap_snap_cc, ta_m, nullptr, nullptr, nullptr, 1.0, &coat_m,
                                            has_f ? &se : nullptr, has_f ? &ss : nullptr);
                wa_csv << scen << "," << cat << "," << param << "," << cases[ci].name << "," << ab << "," << tp << "\n";
            }
        };
        run_wa("clean",          "ablation", 0.0, rn_f,                coat_win_cc,  taero_hot_f,                0.0, 0.0);
        run_wa("abl_1cell",      "ablation", 1.0, rn_f * abl1_coat_cc, abl1_coat_cc, taero_hot_f * abl1_coat_cc, 0.0, 0.0);
        run_wa("abl_2cell",      "ablation", 2.0, rn_f * abl2_coat_cc, abl2_coat_cc, taero_hot_f * abl2_coat_cc, 0.0, 0.0);
        run_wa("abl_3cell",      "ablation", 3.0, rn_f * abl3_coat_cc, abl3_coat_cc, taero_hot_f * abl3_coat_cc, 0.0, 0.0);
        run_wa("dirty_dust",     "weather",  1.0, rn_f, coat_win_cc, taero_hot_f,  0.9, 0.2);
        run_wa("wet_rain",       "weather",  2.0, rn_f, coat_win_cc, taero_cool_f, 4.2, 3.8);
        run_wa("dirty_mud_soot", "weather",  3.0, rn_f, coat_win_cc, taero_cool_f, 3.0, 6.0);
        run_wa("wet_salt",       "weather",  4.0, rn_f, coat_win_cc, taero_cool_f, 5.6, 9.5);
        wa_csv.close();
    }

    // 8g. ISA Atmosphere (0-42 km) + 3D ADE Drude Plasma Sheath Sweep
    {
        std::ofstream atm_csv(study_dir / "study4_atmosphere_plasma_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(atm_csv.is_open(), "Failed to open study4_atmosphere_plasma_audit.csv");
        atm_csv << "category,label,alt_km,mach,t_atm_c,p_kpa,rho_rel,dp_burst_kpa,t_rec_c,t_back_c,"
                << "h_aero,fp_f0,nu_w0,case,absorption,peak_temp_c,max_viol_c\n" << std::setprecision(6);

        std::vector<Scalar> tm_opt(n_layers);
        for (size_t l = 0; l < n_layers; ++l) tm_opt[l] = tmax_cat[layer_winner[l]];
        Float tmax_cc = dr::gather<Float>(B::from_host(tm_opt), full_layer_idx);
        dr::eval(tmax_cc);

        struct FlightPt { const char *label; double alt_km, mach, t_back_c, fp_f0, nu_w0; };
        const std::array<FlightPt, 5> fpts {{
            { "0km_SeaLevel_M0.8",      0.0, 0.8,  35.0, 0.00, 1.00 },
            { "3km_Troposphere_M1.6",   3.0, 1.6,  75.0, 0.00, 0.85 },
            { "11km_Tropopause_M2.4",  11.0, 2.4, 100.0, 0.05, 0.80 },
            { "25km_Stratosphere_M3.5",25.0, 3.5, 210.0, 0.35, 0.20 },
            { "42km_Stratopause_M4.8", 42.0, 4.8, 320.0, 0.65, 0.04 },
        }};
        const double rho_ref_25 = detail::isa_standard_atmosphere(25.0).rho_rel;

        for (const auto &fp : fpts) {
            auto isa     = detail::isa_standard_atmosphere(fp.alt_km);
            double t_rec = detail::aero_recovery_temp_c(isa.t_atm_c, fp.mach);
            double dp    = std::max(0.0, 101.325 - isa.p_kpa);
            double h_alt = std::clamp(cfg.h_aero_conv * std::sqrt(isa.rho_rel / std::max(1e-9, rho_ref_25)) *
                                          std::pow(fp.mach / 3.5, 1.2), 0.003, 0.060);
            Float u1_a   = solve_aero_u1_3d(kap_c_f, h_alt, t_rec, fp.t_back_c, isa.t_atm_c, active_bond);
            Float ta_a   = build_taero_full(u1_a, t_rec, fp.t_back_c);
            dr::eval(ta_a);
            auto ps = build_plasma_3d(fp.fp_f0, fp.nu_w0);
            Float t_f;
            auto [ab, tp] = run_eval_3d(cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                        kap_snap_cc, ta_a, nullptr, &t_f, nullptr, 1.0, nullptr, nullptr, nullptr,
                                        ps.active ? &ps : nullptr);
            Float vm = dr::max(rn_f * dr::maximum(Float(Scalar(0)), t_f - tmax_cc));
            dr::eval(vm);
            atm_csv << "altitude," << fp.label << "," << fp.alt_km << "," << fp.mach << ","
                    << isa.t_atm_c << "," << isa.p_kpa << "," << isa.rho_rel << "," << dp << ","
                    << t_rec << "," << fp.t_back_c << "," << h_alt << "," << fp.fp_f0 << "," << fp.nu_w0 << ","
                    << cases[0].name << "," << ab << "," << tp << "," << static_cast<double>(vm[0]) << "\n";
        }
        for (const auto &[rname, nu_r] : std::array<std::pair<const char *, double>, 2>{{
                 { "plasma_collisional", 0.25 }, { "plasma_rarefied", 0.04 } }}) {
            for (double fp_r : { 0.0, 0.2, 0.4, 0.6, 0.8, 1.0 }) {
                auto ps = build_plasma_3d(fp_r, nu_r);
                auto [ab, tp] = run_eval_3d(cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                            kap_snap_cc, taero_hot_f, nullptr, nullptr, nullptr, 1.0,
                                            nullptr, nullptr, nullptr, ps.active ? &ps : nullptr);
                atm_csv << rname << "," << rname << "_fp" << fp_r << "," << (nu_r > 0.1 ? 25.0 : 42.0) << ",3.5,-51.5,"
                        << (nu_r > 0.1 ? 2.55 : 0.22) << ",0.0327,98.78," << t_rec_hot << "," << t_back_hot << ","
                        << cfg.h_aero_conv << "," << fp_r << "," << nu_r << "," << cases[0].name << ","
                        << ab << "," << tp << ",0\n";
            }
        }
        atm_csv.close();
    }

    // 8h. PEC Substrate Adhesion & 6-Adhesive Bondline Audit (with PROC_FAIL check!)
    {
        const auto &metals   = substrate_catalog();
        const auto &opt_back = catalog[layer_winner[n_layers - 1]];
        const auto &ref_back = ceramic_hightemp_catalog()[3]; // SiC_CMC baseline
        constexpr double kNu = 0.30, kLag = 3.0;

        std::ofstream pec_csv(study_dir / "study4_pec_adhesion_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(pec_csv.is_open(), "Failed to open study4_pec_adhesion_audit.csv");
        pec_csv << "design,metal,regime,back_ply_mat,ply_cte_ppm,metal_cte_ppm,delta_cte_ppm,"
                << "t_back_c,dt_cycle_k,mismatch_strain_ppm,shear_stress_mpa,tau_allow_mpa,"
                << "safety_factor,metal_tmax_c,thermal_margin_c,density_gcc,status,bond_method\n"
                << std::setprecision(6);

        const std::array<std::pair<const char *, double>, 3> regs {{
            { "subsonic_0km_T35C",   35.0 },
            { "mach35_25km_T210C",  210.0 },
            { "mach48_42km_T320C",  320.0 },
        }};
        for (const auto &[dname, ply] : std::array<std::pair<const char *, const MaterialCatalogEntry *>, 2>{{
                 { "optimized_3d", &opt_back }, { "sic_cmc_baseline", &ref_back } }}) {
            for (const auto &m : metals) {
                for (const auto &[rname, tb] : regs) {
                    const double dt_c  = std::max(15.0, tb - 20.0);
                    const double dcte  = std::abs(ply->cte_ppm - m.cte_ppm);
                    const double eps_p = dcte * dt_c;
                    const double g_eff = (m.e_bond_eff_gpa * 1000.0) / (2.0 * (1.0 + kNu));
                    const double tau   = g_eff * (eps_p * 1e-6) * kLag;
                    const double sf    = m.tau_allow_mpa / std::max(1e-6, tau);
                    const double tmarg = std::min(m.tmax_c, m.t_bond_max_c) - tb;
                    const char *st     = (tmarg < 0.0) ? "THERMAL_FAIL" : (sf < 1.0 ? "BOND_FAIL" : (sf < 1.5 ? "MARGINAL" : "PASS"));
                    pec_csv << dname << "," << m.name << "," << rname << "," << ply->name << ","
                            << ply->cte_ppm << "," << m.cte_ppm << "," << dcte << "," << tb << "," << dt_c << ","
                            << eps_p << "," << tau << "," << m.tau_allow_mpa << "," << sf << ","
                            << m.tmax_c << "," << tmarg << "," << m.density_gcc << "," << st << "," << m.bond_method << "\n";
                }
            }
        }
        pec_csv.close();

        std::ofstream acsv(study_dir / "study4_bondline_audit.csv", std::ios::trunc);
        EXIGENCE_CHECK(acsv.is_open(), "Failed to open study4_bondline_audit.csv");
        acsv << "adhesive_id,label,substrate,is_conductive,thick_lam0,eps_r,kappa,t_process_c,"
             << "abs_0,abs_45s,t_bond_peak_c,t_max_bond_c,thermal_margin_c,"
             << "shear_stress_mpa,tau_allow_mpa,safety_factor,moisture,status\n" << std::setprecision(6);

        const double dt_cyc = std::max(15.0, t_back_hot - 20.0);
        const double d_cte  = std::abs(opt_back.cte_ppm - active_sub.cte_ppm);
        for (const auto &adh : adhesive_catalog()) {
            Bondline3D bs = build_bondline(adh);
            Float u1_b    = solve_aero_u1_3d(kap_c_f, cfg.h_aero_conv, t_rec_hot, t_back_hot, -50.0, bs);
            Float ta_b    = build_taero_full(u1_b, t_rec_hot, t_back_hot);
            dr::eval(ta_b);
            auto cb_b     = bs.view(&lo_tc_snap_cc, &lo_tc_snap_cc, core);
            Float t_b_f;
            auto [a0_b, tp0_b]   = run_eval_3d(cases[0], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                               kap_snap_cc, ta_b, nullptr, &t_b_f, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, &cb_b);
            auto [a45_b, tp45_b] = run_eval_3d(cases[3], rn_f, eps_snap_cc, sig_snap_cc, mu_snap_cc, sm_snap_cc,
                                               kap_snap_cc, ta_b, nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, &cb_b);
            Float tb_pk_f = dr::max(t_b_f * bond_col_full);
            dr::eval(tb_pk_f);
            const double tb_pk  = static_cast<double>(tb_pk_f[0]);
            const double tmarg  = std::min(adh.t_max_c, active_sub.tmax_c) - tb_pk;
            const double g_eff  = (adh.e_gpa * 1000.0) / (2.0 * (1.0 + kNu));
            const double tau    = g_eff * (d_cte * dt_cyc * 1e-6) * kLag;
            const double sf     = adh.tau_allow_mpa / std::max(1e-6, tau);
            const char *st      = "PASS";
            if (adh.t_process_c > active_sub.t_proc_max_c) st = "PROC_FAIL";
            else if (tmarg < 0.0) st = "THERMAL_FAIL";
            else if (sf < 1.0)    st = "BOND_FAIL";
            else if (sf < 1.5)    st = "MARGINAL";
            acsv << adh.id << "," << adh.label << "," << active_sub.name << "," << (adh.is_conductive ? 1 : 0) << ","
                 << adh.thick_lam0 << "," << adh.eps_r << "," << adh.kappa << "," << adh.t_process_c << ","
                 << a0_b << "," << a45_b << "," << tb_pk << "," << adh.t_max_c << "," << tmarg << ","
                 << tau << "," << adh.tau_allow_mpa << "," << sf << "," << adh.moisture << "," << st << "\n";
        }
        acsv.close();
    }

    // 8i. In-Solver 3D 4-Baseline Benchmark Suite & Exact Rozanov Causality Efficiency
    if (cfg.run_benchmarks) {
        constexpr size_t kBins = 65;
        std::array<double, kBins> fn_bins {}, p_pec_bins {};
        double p_pec_max = 1e-30;
        for (size_t fi = 0; fi < kBins; ++fi) {
            fn_bins[fi] = 0.46 + (1.54 - 0.46) * static_cast<double>(fi) / static_cast<double>(kBins - 1);
            const double w = 2.0 * std::numbers::pi * (fn_bins[fi] * f0_3d);
            double re = 0.0, im = 0.0;
            for (size_t s = 0; s < steps_tr; ++s) {
                const double ang = w * (static_cast<double>(s) * dt_d);
                re += cases[0].pec_scat_mean[s] * std::cos(ang);
                im -= cases[0].pec_scat_mean[s] * std::sin(ang);
            }
            p_pec_bins[fi] = std::max(1e-30, re * re + im * im);
            p_pec_max      = std::max(p_pec_max, p_pec_bins[fi]);
        }

        struct SpecStats {
            double s11_min_db = 0.0, s11_mean_db = 0.0, pct_10db = 0.0, fbw_10db = 0.0;
            double d_roz_lam0 = 0.0, roz_eff_pct = 0.0;
            std::array<double, kBins> s11_db {};
        };
        auto compute_spec = [&](const std::vector<double> &wave, double mu_eff) -> SpecStats {
            SpecStats st;
            st.s11_min_db = 10.0;
            double sum_db = 0.0;
            size_t cnt_b = 0, cnt_10 = 0;
            std::array<double, kBins> abs_ln_r {};
            std::array<bool, kBins> act {};
            for (size_t fi = 0; fi < kBins; ++fi) {
                const double w = 2.0 * std::numbers::pi * (fn_bins[fi] * f0_3d);
                double re = 0.0, im = 0.0;
                for (size_t s = 0; s < steps_tr; ++s) {
                    const double ang = w * (static_cast<double>(s) * dt_d);
                    re += wave[s] * std::cos(ang);
                    im -= wave[s] * std::sin(ang);
                }
                const double ratio = std::clamp((re * re + im * im) / p_pec_bins[fi], 1e-6, 10.0);
                const double db    = 10.0 * std::log10(ratio);
                st.s11_db[fi]      = db;
                abs_ln_r[fi]       = std::abs(std::log(std::clamp(std::sqrt(ratio), 1e-3, 1.0)));
                act[fi]            = (p_pec_bins[fi] >= 0.02 * p_pec_max);
                if (fn_bins[fi] >= 0.50 && fn_bins[fi] <= 1.50) {
                    st.s11_min_db = std::min(st.s11_min_db, db);
                    sum_db += db;
                    ++cnt_b;
                    if (db <= -10.0) ++cnt_10;
                }
            }
            st.s11_mean_db = sum_db / static_cast<double>(std::max<size_t>(1, cnt_b));
            st.pct_10db    = 100.0 * static_cast<double>(cnt_10) / static_cast<double>(std::max<size_t>(1, cnt_b));

            double best_fbw = 0.0;
            size_t i = 0;
            while (i < kBins) {
                if (act[i] && st.s11_db[i] <= -10.0) {
                    size_t j = i;
                    while (j + 1 < kBins && act[j + 1] && st.s11_db[j + 1] <= -10.0) ++j;
                    best_fbw = std::max(best_fbw, 200.0 * (fn_bins[j] - fn_bins[i]) / std::max(1e-6, fn_bins[j] + fn_bins[i]));
                    i = j + 1;
                } else { ++i; }
            }
            st.fbw_10db = best_fbw;

            double integ = 0.0;
            for (size_t fi = 0; fi + 1 < kBins; ++fi) {
                if (act[fi] && act[fi + 1]) {
                    const double d_lam = (1.0 / fn_bins[fi]) - (1.0 / fn_bins[fi + 1]);
                    integ += 0.5 * (abs_ln_r[fi] + abs_ln_r[fi + 1]) * d_lam;
                }
            }
            st.d_roz_lam0  = integ / (2.0 * std::numbers::pi * std::numbers::pi * std::max(1.0, mu_eff));
            st.roz_eff_pct = 100.0 * st.d_roz_lam0 / std::max(1e-6, d_lam0);
            return st;
        };

        auto compute_mu_eff = [&](const Float &rho_b, const Float &mu_s_b, const detail::CoreBondParams<B> &cbp) -> double {
            const Scalar q_e = static_cast<Scalar>(mat.ramp_q_eps);
            Float w_e    = rho_b / (Scalar(1) + q_e * (Scalar(1) - rho_b));
            Float mu_loc = Scalar(1) + w_e * (mu_s_b - Scalar(1));
            if (cbp.bond_em_frac != nullptr)
                mu_loc = mu_loc * (Scalar(1) - (*cbp.bond_em_frac)) + (*cbp.bond_em_frac);
            Float m_avg = dr::sum(mu_loc * coat_win_cc) * inv_coat_n;
            dr::eval(m_avg);
            return std::max(1.0, static_cast<double>(m_avg[0]));
        };

        std::ofstream bcsv(study_dir / "study4_benchmark.csv", std::ios::trunc);
        std::ofstream bs11(study_dir / "study4_benchmark_s11.csv", std::ios::trunc);
        EXIGENCE_CHECK(bcsv.is_open() && bs11.is_open(), "Failed to open study4 benchmark CSVs");
        bcsv << "method,detail,d_lam0,d_mm_ref,areal_density_gcc,areal_mass_kgm2,"
             << "abs_0,abs_30s,abs_45s,abs_30p,abs_45p,"
             << "s11_min_db,s11_mean_db,pct_band_10db,fbw_10db_pct,"
             << "mu_s_eff,d_rozanov_lam0,rozanov_eff_pct\n" << std::setprecision(6);
        bs11 << "method,f_norm,s11_db\n" << std::setprecision(6);

        auto record_b = [&](const std::string &mname, const std::string &det,
                            double adens, double mu_eff,
                            const std::array<double, 5> &ab5, const std::vector<double> &w0) {
            auto st = compute_spec(w0, mu_eff);
            bcsv << mname << "," << det << "," << d_lam0 << "," << d_mm_ref << ","
                 << adens << "," << (adens * d_mm_ref) << ","
                 << ab5[0] << "," << ab5[1] << "," << ab5[2] << "," << ab5[3] << "," << ab5[4] << ","
                 << st.s11_min_db << "," << st.s11_mean_db << "," << st.pct_10db << "," << st.fbw_10db << ","
                 << mu_eff << "," << st.d_roz_lam0 << "," << st.roz_eff_pct << "\n";
            for (size_t fi = 0; fi < kBins; ++fi)
                bs11 << mname << "," << fn_bins[fi] << "," << st.s11_db[fi] << "\n";
            if (mname == "optimized_3d") {
                summary.rozanov_eff_pct = st.roz_eff_pct;
                summary.fbw_10db_pct    = st.pct_10db;
            }
        };

        // Baseline 1: Converged 3D periodic multi-material design
        record_b("optimized_3d", cfg.profile_id + "_3d_d4_periodic", summary.final_areal_mass,
                 compute_mu_eff(rn_f, mu_snap_cc, snap_cb_def),
                 { snap_abs_nom[0], snap_abs_nom[1], snap_abs_nom[3], snap_abs_nom[2], snap_abs_nom[4] },
                 opt_wave_0_s);

        // Baseline 2: Flat planar cascade (exact same ply materials & fills, zero 3D lateral patterning)
        {
            auto rn_h = B::to_host(rn_c);
            std::vector<double> lsum(n_layers, 0.0);
            std::vector<size_t> lcnt(n_layers, 0);
            for (size_t i = 0; i < n_coat_cells; ++i) {
                size_t l = coat_layer_h[i];
                lsum[l] += static_cast<double>(rn_h[i]);
                lcnt[l] += 1;
            }
            std::vector<Scalar> fh(n_coat_cells, Scalar(0));
            for (size_t i = 0; i < n_coat_cells; ++i) {
                size_t l = coat_layer_h[i];
                fh[i] = static_cast<Scalar>(lsum[l] / static_cast<double>(std::max<size_t>(1, lcnt[l])));
            }
            Float rho_flat = embed_coat_to_full(B::from_host(fh));
            dr::eval(rho_flat);
            std::array<double, 5> ab {};
            std::vector<double> wf;
            const std::array<size_t, 5> bci { 0, 1, 3, 2, 4 };
            for (size_t bi = 0; bi < 5; ++bi) {
                auto [a, tp] = run_eval_3d(cases[bci[bi]], rho_flat, eps_snap_cc, sig_snap_cc, mu_snap_cc,
                                           sm_snap_cc, kap_snap_cc, taero_hot_f, nullptr, nullptr,
                                           (bi == 0) ? &wf : nullptr);
                ab[bi] = a;
            }
            record_b("flat_planar_cascade", "same_plies_no_3d_pattern", summary.final_areal_mass,
                     compute_mu_eff(rho_flat, mu_snap_cc, snap_cb_def), ab, wf);
        }

        // Baseline 3: Best homogeneous Dallenbach slab across active catalog
        {
            size_t best_k = 0;
            double best_a = -1e9;
            for (size_t k = 0; k < kNumMats; ++k) {
                Float ek = B::full(eps_cat[k], n_cells), sk = B::full(sige_cat[k], n_cells);
                Float mk = B::full(mu_cat[k], n_cells), smk = B::full(sigm_cat[k], n_cells);
                Float kk = B::full(kap_cat[k], n_cells);
                Float ltc = B::full((catalog[k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0), n_cells);
                dr::eval(ek, sk, mk, smk, kk, ltc);
                auto cb_k = active_bond.view(&ltc, &ltc, core);
                auto [a, tp] = run_eval_3d(cases[0], coat_win_cc, ek, sk, mk, smk, kk, taero_hot_f,
                                           nullptr, nullptr, nullptr, 1.0, nullptr, nullptr, nullptr, nullptr, &cb_k);
                if (a > best_a) { best_a = a; best_k = k; }
            }
            Float ek = B::full(eps_cat[best_k], n_cells), sk = B::full(sige_cat[best_k], n_cells);
            Float mk = B::full(mu_cat[best_k], n_cells), smk = B::full(sigm_cat[best_k], n_cells);
            Float kk = B::full(kap_cat[best_k], n_cells);
            Float ltc = B::full((catalog[best_k].t_curie_c < 300.0) ? Scalar(1) : Scalar(0), n_cells);
            dr::eval(ek, sk, mk, smk, kk, ltc);
            auto cb_k = active_bond.view(&ltc, &ltc, core);
            std::array<double, 5> ab {};
            std::vector<double> wd;
            const std::array<size_t, 5> bci { 0, 1, 3, 2, 4 };
            for (size_t bi = 0; bi < 5; ++bi) {
                auto [a, tp] = run_eval_3d(cases[bci[bi]], coat_win_cc, ek, sk, mk, smk, kk, taero_hot_f,
                                           nullptr, nullptr, (bi == 0) ? &wd : nullptr, 1.0,
                                           nullptr, nullptr, nullptr, nullptr, &cb_k);
                ab[bi] = a;
            }
            record_b("dallenbach_uniform", catalog[best_k].name, catalog[best_k].mass_index,
                     compute_mu_eff(coat_win_cc, mk, cb_k), ab, wd);
        }

        // Baseline 4: Classical 3-sheet graded resistive Jaumann absorber over lossless core spacer
        {
            std::vector<Scalar> jrh(n_cells, Scalar(0)), jsh(n_cells, Scalar(0));
            const std::array<size_t, 3> sx_ix { coat_ix_min, coat_ix_min + coat_nx / 3, coat_ix_min + (2 * coat_nx) / 3 };
            const std::array<double, 3> sv_v  { 4.5, 11.0, 24.0 };
            for (size_t iz = 0; iz < nz; ++iz)
                for (size_t iy = 0; iy < ny; ++iy)
                    for (size_t sh = 0; sh < 3; ++sh) {
                        const size_t fi = (iz * ny + iy) * nx + sx_ix[sh];
                        jrh[fi] = Scalar(1);
                        jsh[fi] = static_cast<Scalar>(sv_v[sh]);
                    }
            Float jr = B::from_host(jrh), js = B::from_host(jsh);
            Float je = B::full(static_cast<Scalar>(core.eps_r), n_cells);
            Float jm = B::ones(n_cells), jsm = B::zeros(n_cells);
            Float jk = B::full(static_cast<Scalar>(core.kappa), n_cells);
            dr::eval(jr, js, je, jm, jsm, jk);
            auto cb_j = active_bond.view(nullptr, nullptr, core);
            std::array<double, 5> ab {};
            std::vector<double> wj;
            const std::array<size_t, 5> bci { 0, 1, 3, 2, 4 };
            for (size_t bi = 0; bi < 5; ++bi) {
                auto [a, tp] = run_eval_3d(cases[bci[bi]], jr, je, js, jm, jsm, jk, taero_hot_f,
                                           nullptr, nullptr, (bi == 0) ? &wj : nullptr, 1.0,
                                           nullptr, nullptr, nullptr, nullptr, &cb_j);
                ab[bi] = a;
            }
            record_b("jaumann_3sheet", "3_resistive_sheets_core_spacer", core.mass_index + 0.15, 1.0, ab, wj);
        }
        bcsv.close();
        bs11.close();
    }

    // 8j. Export study4_layers.csv, study4_meta.csv, study4_volume.csv, and study4_slices_full.csv
    auto re_full_h   = detail::to_host_double<B>(re_f);
    auto rn_full_h   = detail::to_host_double<B>(rn_f);
    auto rd_full_h   = detail::to_host_double<B>(rd_f);
    auto erms0_h     = detail::to_host_double<B>(erms_0);
    auto erms45p0_h  = detail::to_host_double<B>(erms_45_p0);
    auto erms45p45_h = detail::to_host_double<B>(erms_45_p45);
    auto tphys_h     = detail::to_host_double<B>(t_phys_final);

    // Per-cell discrete material ID (-2=air, -1=core, 0..5=catalog, 6=PEC)
    std::vector<int> mat_id_full(n_cells, -2);
    for (size_t iz = 0; iz < nz; ++iz) {
        for (size_t iy = 0; iy < ny; ++iy) {
            for (size_t ix = 0; ix < nx; ++ix) {
                const size_t fi = (iz * ny + iy) * nx + ix;
                if (ix >= coat_ix_max) {
                    mat_id_full[fi] = static_cast<int>(kNumMats);
                } else if (ix >= coat_ix_min) {
                    if (rn_full_h[fi] >= 0.5)
                        mat_id_full[fi] = static_cast<int>(layer_winner[full_layer_h[fi]]);
                    else
                        mat_id_full[fi] = -1;
                }
            }
        }
    }

    // study4_layers.csv
    {
        std::ofstream lcsv(study_dir / "study4_layers.csv", std::ios::trunc);
        EXIGENCE_CHECK(lcsv.is_open(), "Failed to open study4_layers.csv");
        lcsv << "layer,x_min_mm,x_max_mm,thick_mm,material,mat_id,eps_r,sigma,mu_r,sigma_m,kappa,"
             << "mass_index,cost_index,t_max_c,t_curie_c,cte_ppm,fill_frac,peak_temp_c,r,g,b\n"
             << std::setprecision(6);

        const double ply_mm = d_mm_ref / static_cast<double>(n_layers);
        for (size_t l = 0; l < n_layers; ++l) {
            double fsum = 0.0, tpk_l = -1e9;
            size_t cnt  = 0;
            for (size_t iz = 0; iz < nz; ++iz) {
                for (size_t iy = 0; iy < ny; ++iy) {
                    for (size_t cix = l * cells_per_layer; cix < (l + 1) * cells_per_layer; ++cix) {
                        const size_t fi = (iz * ny + iy) * nx + (coat_ix_min + cix);
                        fsum += rn_full_h[fi];
                        tpk_l = std::max(tpk_l, tphys_h[fi]);
                        ++cnt;
                    }
                }
            }
            const auto &m = catalog[layer_winner[l]];
            lcsv << l << "," << (static_cast<double>(l) * ply_mm) << ","
                 << (static_cast<double>(l + 1) * ply_mm) << "," << ply_mm << ","
                 << m.name << "," << layer_winner[l] << ","
                 << m.eps_r << "," << m.sigma << "," << m.mu_r << "," << m.sigma_m << "," << m.kappa << ","
                 << m.mass_index << "," << m.cost_index << "," << m.t_max_c << "," << m.t_curie_c << ","
                 << m.cte_ppm << "," << (fsum / static_cast<double>(std::max<size_t>(1, cnt))) << ","
                 << tpk_l << "," << m.rgb[0] << "," << m.rgb[1] << "," << m.rgb[2] << "\n";
        }
        lcsv.close();
    }

    // study4_meta.csv
    {
        std::ofstream mcsv(study_dir / "study4_meta.csv", std::ios::trunc);
        EXIGENCE_CHECK(mcsv.is_open(), "Failed to open study4_meta.csv");
        mcsv << "key,value\n" << std::setprecision(8);
        mcsv << "version_tag," << (cfg.version_tag.empty() ? "v11" : cfg.version_tag) << "\n";
        mcsv << "profile_id," << cfg.profile_id << "\n";
        mcsv << "dimension,3D_D4_Bloch\n";
        mcsv << "nx," << nx << "\n";
        mcsv << "ny," << ny << "\n";
        mcsv << "nz," << nz << "\n";
        mcsv << "coat_ix_min," << coat_ix_min << "\n";
        mcsv << "coat_ix_max," << coat_ix_max << "\n";
        mcsv << "coat_nx," << coat_nx << "\n";
        mcsv << "n_layers," << n_layers << "\n";
        mcsv << "cells_per_layer," << cells_per_layer << "\n";
        mcsv << "dx," << dx << "\n";
        mcsv << "dt," << dt_d << "\n";
        mcsv << "steps," << steps_tr << "\n";
        mcsv << "carrier_f0," << f0_3d << "\n";
        mcsv << "ref_freq_ghz," << cfg.ref_freq_ghz << "\n";
        mcsv << "d_lam0," << d_lam0 << "\n";
        mcsv << "d_mm_ref," << d_mm_ref << "\n";
        mcsv << "pitch_lam0," << pitch_lam0 << "\n";
        mcsv << "pitch_mm_ref," << pitch_mm << "\n";
        mcsv << "substrate," << active_sub.name << "\n";
        mcsv << "adhesive_id," << active_adh.id << "\n";
        mcsv << "adhesive_label," << active_adh.label << "\n";
        mcsv << "core_name," << core.name << "\n";
        mcsv << "core_eps_r," << core.eps_r << "\n";
        mcsv << "core_r," << core.rgb[0] << "\n";
        mcsv << "core_g," << core.rgb[1] << "\n";
        mcsv << "core_b," << core.rgb[2] << "\n";
        mcsv << "use_polymer_cat," << (cfg.use_polymer_cat ? 1 : 0) << "\n";
        mcsv << "dielectric_front_skin," << (cfg.dielectric_front_skin ? 1 : 0) << "\n";
        mcsv << "t_rec_hot," << t_rec_hot << "\n";
        mcsv << "t_back_hot," << t_back_hot << "\n";
        mcsv << "areal_mass_gcc," << summary.final_areal_mass << "\n";
        mcsv << "areal_mass_kgm2," << summary.areal_mass_kgm2 << "\n";
        mcsv << "rozanov_eff_pct," << summary.rozanov_eff_pct << "\n";
        mcsv << "fbw_10db_pct," << summary.fbw_10db_pct << "\n";
        mcsv << "snapped_abs_0," << summary.snapped_abs_0 << "\n";
        mcsv << "snapped_abs_30s," << snap_abs_nom[1] << "\n";
        mcsv << "snapped_abs_30p," << snap_abs_nom[2] << "\n";
        mcsv << "snapped_abs_45s_p0," << snap_abs_nom[3] << "\n";
        mcsv << "snapped_abs_45p_p0," << snap_abs_nom[4] << "\n";
        mcsv << "snapped_abs_45s_p45," << snap_abs_nom[5] << "\n";
        mcsv << "snapped_abs_45p_p45," << snap_abs_nom[6] << "\n";
        mcsv << "peak_temp_c," << summary.final_peak_temp << "\n";
        for (size_t k = 0; k < kNumMats; ++k) {
            mcsv << "cat_" << k << "_name," << catalog[k].name << "\n";
            mcsv << "cat_" << k << "_rgb," << catalog[k].rgb[0] << ";" << catalog[k].rgb[1] << ";" << catalog[k].rgb[2] << "\n";
        }
        mcsv.close();
    }

    // study4_volume.csv (coating subvolume: 16 x 16 x 16 = 4,096 rows)
    {
        std::ofstream vcsv(study_dir / "study4_volume.csv", std::ios::trunc);
        EXIGENCE_CHECK(vcsv.is_open(), "Failed to open study4_volume.csv");
        vcsv << "cix,iy,iz,x_mm,y_mm,z_mm,layer,rho_eroded,rho_nominal,rho_dilated,mat_id,"
             << "e_rms_0,e_rms_45_p0,e_rms_45_p45,temperature\n" << std::setprecision(6);
        const double vox_mm = d_mm_ref / static_cast<double>(coat_nx);
        for (size_t iz = 0; iz < nz; ++iz) {
            for (size_t iy = 0; iy < ny; ++iy) {
                for (size_t cix = 0; cix < coat_nx; ++cix) {
                    const size_t fi = (iz * ny + iy) * nx + (coat_ix_min + cix);
                    const size_t l  = std::min(n_layers - 1, cix / cells_per_layer);
                    vcsv << cix << "," << iy << "," << iz << ","
                         << ((static_cast<double>(cix) + 0.5) * vox_mm) << ","
                         << ((static_cast<double>(iy) + 0.5) * vox_mm) << ","
                         << ((static_cast<double>(iz) + 0.5) * vox_mm) << ","
                         << l << "," << re_full_h[fi] << "," << rn_full_h[fi] << "," << rd_full_h[fi] << ","
                         << mat_id_full[fi] << "," << erms0_h[fi] << "," << erms45p0_h[fi] << ","
                         << erms45p45_h[fi] << "," << tphys_h[fi] << "\n";
                }
            }
        }
        vcsv.close();
    }

    // study4_slices_full.csv (xy_center at iz=ny/2, xy_seam at iz=0, diag45 at iy==iz)
    {
        std::ofstream scsv(study_dir / "study4_slices_full.csv", std::ios::trunc);
        EXIGENCE_CHECK(scsv.is_open(), "Failed to open study4_slices_full.csv");
        scsv << "slice,ix,it,x_mm,t_mm,rho_eroded,rho_nominal,rho_dilated,mat_id,"
             << "e_rms_0,e_rms_45_p0,e_rms_45_p45,temperature\n" << std::setprecision(6);
        const double vox_mm = d_mm_ref / static_cast<double>(coat_nx);

        auto emit_slice = [&](const char *sname, size_t it_max, double t_step_mm,
                              auto get_iy_iz) {
            for (size_t it = 0; it < it_max; ++it) {
                auto [iy, iz] = get_iy_iz(it);
                for (size_t ix = 0; ix < nx; ++ix) {
                    const size_t fi = (iz * ny + iy) * nx + ix;
                    const double xmm = (static_cast<double>(ix) - static_cast<double>(coat_ix_min) + 0.5) * vox_mm;
                    const double tmm = (static_cast<double>(it) + 0.5) * t_step_mm;
                    scsv << sname << "," << ix << "," << it << "," << xmm << "," << tmm << ","
                         << re_full_h[fi] << "," << rn_full_h[fi] << "," << rd_full_h[fi] << ","
                         << mat_id_full[fi] << "," << erms0_h[fi] << "," << erms45p0_h[fi] << ","
                         << erms45p45_h[fi] << "," << tphys_h[fi] << "\n";
                }
            }
        };
        emit_slice("xy_center", ny, vox_mm, [&](size_t it) { return std::pair<size_t, size_t>{ it, nz / 2 }; });
        emit_slice("xy_seam",   ny, vox_mm, [&](size_t it) { return std::pair<size_t, size_t>{ it, 0 }; });
        emit_slice("diag45",    ny, vox_mm * std::sqrt(2.0), [&](size_t it) { return std::pair<size_t, size_t>{ it, it }; });
        scsv.close();
    }

    // 8k. Watertight 3D Multi-Material Meshes (1x1 unit cell + 2x2 smooth upsampled per-ply cutaway/exploded OBJ!)
    {
        const double vox_mm = d_mm_ref / static_cast<double>(coat_nx);

        // Helper: build 2x smooth trilinearly upsampled 2x2 tiled volume for ultra-clean CAD/render meshes!
        // Grid spans x: [coat_nx] + 1 bond cell + 3 PEC metal cells (all 2x upsampled, with 1-cell zero pad in x)
        auto build_tiled_mesh = [&](size_t tiles_yz, size_t up, bool per_ply_groups) -> std::pair<ex::TriangleMesh, size_t> {
            const size_t t_ny = ny * tiles_yz * up;
            const size_t t_nz = nz * tiles_yz * up;
            const size_t bond_vox_u = std::max<size_t>(1, up / 2);
            const size_t pec_vox_u  = 3 * up;
            const size_t coat_nx_u  = coat_nx * up;
            const size_t total_nx_u = coat_nx_u + bond_vox_u + pec_vox_u;
            const double dx_u       = vox_mm / static_cast<double>(up);

            ex::StructuredGrid3D<B> mgrid({
                .nx       = total_nx_u,
                .ny       = t_ny,
                .nz       = t_nz,
                .x_min    = 0.5 * dx_u,
                .x_max    = (static_cast<double>(total_nx_u) - 0.5) * dx_u,
                .y_min    = 0.5 * dx_u,
                .y_max    = (static_cast<double>(t_ny) - 0.5) * dx_u,
                .z_min    = 0.5 * dx_u,
                .z_max    = (static_cast<double>(t_nz) - 0.5) * dx_u,
                .topology = ex::BoundaryTopology::Clamped,
            });

            // Smooth periodic trilinear sample of rn_c on coating voxels (exact continuity across 2x2 seams!)
            auto sample_rn = [&](double fx, double fy, double fz) -> double {
                fx = std::clamp(fx, 0.0, static_cast<double>(coat_nx - 1));
                int ix0 = std::clamp(static_cast<int>(std::floor(fx)), 0, static_cast<int>(coat_nx) - 1);
                int ix1 = std::min(ix0 + 1, static_cast<int>(coat_nx) - 1);
                double wx = fx - static_cast<double>(ix0);

                auto mod_i = [](int a, int n) { int r = a % n; return r < 0 ? r + n : r; };
                int iy0 = mod_i(static_cast<int>(std::floor(fy)), static_cast<int>(ny));
                int iy1 = (iy0 + 1) % static_cast<int>(ny);
                double wy = fy - std::floor(fy);

                int iz0 = mod_i(static_cast<int>(std::floor(fz)), static_cast<int>(nz));
                int iz1 = (iz0 + 1) % static_cast<int>(nz);
                double wz = fz - std::floor(fz);

                auto at = [&](int x, int y, int z) -> double {
                    return rn_full_h[(static_cast<size_t>(z) * ny + static_cast<size_t>(y)) * nx + (coat_ix_min + static_cast<size_t>(x))];
                };
                double c00 = at(ix0, iy0, iz0) * (1.0 - wx) + at(ix1, iy0, iz0) * wx;
                double c10 = at(ix0, iy1, iz0) * (1.0 - wx) + at(ix1, iy1, iz0) * wx;
                double c01 = at(ix0, iy0, iz1) * (1.0 - wx) + at(ix1, iy0, iz1) * wx;
                double c11 = at(ix0, iy1, iz1) * (1.0 - wx) + at(ix1, iy1, iz1) * wx;
                double c0  = c00 * (1.0 - wy) + c10 * wy;
                double c1  = c01 * (1.0 - wy) + c11 * wy;
                return c0 * (1.0 - wz) + c1 * wz;
            };

            const size_t mn = mgrid.node_count();
            ex::TriangleMesh combined;
            size_t open_e = 0;

            auto add_part = [&](const std::vector<Scalar> &field_h, const std::string &gname,
                                std::array<float, 3> col, float metallic = 0.05f, float rough = 0.45f) {
                Float f = B::from_host(field_h);
                dr::eval(f);
                auto m = ex::extract_isosurface_3d<B>(mgrid, f, 0.5, {}, true, gname, col);
                if (!m.empty()) {
                    m.groups[0].metallic  = metallic;
                    m.groups[0].roughness = rough;
                    open_e += m.count_open_edges();
                    combined.append(m);
                }
            };

            // Extract each patterned ply separately (allows exact exploded-ply & cutaway inspection!)
            for (size_t l = 0; l < n_layers; ++l) {
                const size_t x_lo = l * cells_per_layer * up;
                const size_t x_hi = (l + 1) * cells_per_layer * up;
                std::vector<Scalar> ph(mn, Scalar(0));
                bool any_v = false;
                for (size_t iz = 0; iz < t_nz; ++iz) {
                    const double fz = (static_cast<double>(iz) + 0.5) / static_cast<double>(up) - 0.5;
                    for (size_t iy = 0; iy < t_ny; ++iy) {
                        const double fy = (static_cast<double>(iy) + 0.5) / static_cast<double>(up) - 0.5;
                        for (size_t ix = x_lo; ix < x_hi; ++ix) {
                            const double fx = (static_cast<double>(ix) + 0.5) / static_cast<double>(up) - 0.5;
                            const double v  = sample_rn(fx, fy, fz);
                            if (v >= 0.5) any_v = true;
                            ph[(iz * t_ny + iy) * total_nx_u + ix] = static_cast<Scalar>(v);
                        }
                    }
                }
                if (any_v) {
                    const auto &mat_l = catalog[layer_winner[l]];
                    std::string gn = per_ply_groups
                                         ? ("ply" + std::to_string(l) + "_" + mat_l.name)
                                         : (std::string("mat_") + mat_l.name);
                    add_part(ph, gn, mat_l.rgb, 0.08f, 0.42f);
                }
            }

            // Void-free core matrix (inverted solid inside coating volume)
            {
                std::vector<Scalar> ch(mn, Scalar(0));
                for (size_t iz = 0; iz < t_nz; ++iz) {
                    const double fz = (static_cast<double>(iz) + 0.5) / static_cast<double>(up) - 0.5;
                    for (size_t iy = 0; iy < t_ny; ++iy) {
                        const double fy = (static_cast<double>(iy) + 0.5) / static_cast<double>(up) - 0.5;
                        for (size_t ix = 0; ix < coat_nx_u; ++ix) {
                            const double fx = (static_cast<double>(ix) + 0.5) / static_cast<double>(up) - 0.5;
                            ch[(iz * t_ny + iy) * total_nx_u + ix] = static_cast<Scalar>(1.0 - sample_rn(fx, fy, fz));
                        }
                    }
                }
                add_part(ch, std::string("core_") + core.name, core.rgb, 0.02f, 0.70f);
            }

            // Explicit adhesive bondline slab
            {
                std::vector<Scalar> bh(mn, Scalar(0));
                for (size_t iz = 0; iz < t_nz; ++iz)
                    for (size_t iy = 0; iy < t_ny; ++iy)
                        for (size_t ix = coat_nx_u; ix < coat_nx_u + bond_vox_u; ++ix)
                            bh[(iz * t_ny + iy) * total_nx_u + ix] = Scalar(1);
                add_part(bh, std::string("bond_") + active_adh.id, { 0.85f, 0.28f, 0.22f }, 0.10f, 0.50f);
            }

            // Metal PEC backplate slab
            {
                std::vector<Scalar> mh(mn, Scalar(0));
                for (size_t iz = 0; iz < t_nz; ++iz)
                    for (size_t iy = 0; iy < t_ny; ++iy)
                        for (size_t ix = coat_nx_u + bond_vox_u; ix < total_nx_u; ++ix)
                            mh[(iz * t_ny + iy) * total_nx_u + ix] = Scalar(1);
                add_part(mh, "metal_backplate", { 0.62f, 0.68f, 0.75f }, 0.85f, 0.25f);
            }

            return { std::move(combined), open_e };
        };

        auto [mesh_unit, open_u] = build_tiled_mesh(1, 2, true);
        summary.open_mesh_edges  = open_u;
        if (!mesh_unit.empty()) {
            (void) ex::write_ply_binary(mesh_unit, study_dir / "coating3d_unit.ply");
            (void) ex::write_obj(mesh_unit,        study_dir / "coating3d_unit.obj");
            (void) ex::write_stl_binary(mesh_unit, study_dir / "coating3d_unit.stl");
            (void) ex::write_glb(mesh_unit,        study_dir / "coating3d_unit.glb");
        }

        auto [mesh_2x2, open_2] = build_tiled_mesh(2, 2, true);
        if (!mesh_2x2.empty()) {
            (void) ex::write_obj(mesh_2x2, study_dir / "coating3d_2x2.obj");
            (void) ex::write_glb(mesh_2x2, study_dir / "coating3d_2x2.glb");
        }
        std::cout << "[study4-3d] exported 3D meshes: unit=" << mesh_unit.triangle_count()
                  << " tris (open_edges=" << open_u << "), 2x2=" << mesh_2x2.triangle_count()
                  << " tris (open_edges=" << open_2 << ")\n";
    }

    const double wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start_wall).count();
    std::cout << "[study4-3d] total wall time: " << std::fixed << std::setprecision(1) << wall_sec << " s\n";
    return summary;
}

} // namespace metasurface
