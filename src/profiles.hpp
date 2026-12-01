#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <string_view>

namespace metasurface {

struct MaterialCatalogEntry {
    const char *name;
    double eps_r;
    double sigma;
    double mu_r;
    double sigma_m;
    double kappa;
    double mass_index;
    double cost_index; ///< Relative processing-complexity tier (placeholder; not vendor $/m^2)
    double t_max_c;    ///< Continuous material service ceiling (deg C)
    double t_curie_c;  ///< Magnetic Curie temperature (deg C; > 1e4 if non-magnetic)
    double cte_ppm;    ///< Linear thermal expansion coeff (ppm/K, handbook order)
    std::array<float, 3> rgb;
};

struct CoreMatrixSpec {
    const char *name;
    double eps_r;
    double kappa;
    double mass_index;
    double cost_index;
    double t_max_c;
    double cte_ppm;
    std::array<float, 3> rgb;
};

/// Explicit physical adhesive / joining interlayer seated immediately against the PEC backplate.
struct AdhesiveSpec {
    const char *id;
    const char *label;
    double eps_r;           ///< Relative permittivity (1.0 when metallic/conductive)
    double sigma;           ///< Dielectric loss conductivity (0 when metallic/conductive)
    bool is_conductive;     ///< True for metallic braze / co-sintered electrically continuous joints
    double kappa;           ///< Thermal conductivity (dimensionless solver units matching catalog)
    double thick_lam0;      ///< Physical bondline thickness in wavelengths lambda_0 (e.g. 0.015 ~ 0.45 mm @ 10 GHz)
    double e_gpa;           ///< Effective adhesive / interlayer modulus (GPa)
    double tau_allow_mpa;   ///< Allowable lap-shear / pull-off bond strength (MPa)
    double t_min_c;         ///< Minimum continuous service temp (deg C)
    double t_max_c;         ///< Maximum continuous service temp (deg C)
    double t_process_c;     ///< Required cure / brazing / sintering process temperature (deg C)
    const char *moisture;   ///< Moisture / chemical environment suitability
};

struct PecSubstrateSpec {
    const char *name;
    double cte_ppm;
    double e_sub_gpa;
    double tmax_c;
    double t_proc_max_c;    ///< Max fabrication / bonding process temperature before melting or over-aging (deg C)
    double density_gcc;
    double e_bond_eff_gpa;
    double tau_allow_mpa;
    double t_bond_max_c;
    const char *bond_method;
};

constexpr size_t kCatalogSize    = 6;
constexpr size_t kNumAdhesives   = 6;
constexpr size_t kNumSubstrates  = 4;

inline const std::array<AdhesiveSpec, kNumAdhesives> &adhesive_catalog() {
    static const std::array<AdhesiveSpec, kNumAdhesives> kList {{
        { "rtv_silicone",    "RTV Silicone",      3.10, 0.05, false, 2.5e-4, 0.015,  0.008,  4.5, -65.0,  200.0,   25.0, "Water/salt resistant" },
        { "polysulfide",     "Polysulfide",       3.80, 0.08, false, 2.8e-4, 0.015,  0.018,  6.5, -55.0,  135.0,   25.0, "Fuel/salt resistant" },
        { "toughened_epoxy", "Toughened Epoxy",   3.60, 0.10, false, 4.0e-4, 0.012,  2.600, 26.0, -55.0,  150.0,  120.0, "Moisture sealed" },
        { "bmi_structural",  "BMI Structural",    3.40, 0.12, false, 4.5e-4, 0.012,  3.500, 24.0, -55.0,  245.0,  190.0, "Moisture sealed" },
        { "active_ti_braze", "Active Ti Braze",   1.00, 0.00, true,  5.0e-3, 0.004, 25.000, 45.0, -65.0,  500.0,  780.0, "Hermetic metallic" },
        { "cosinter_csic",   "Co-Sintered C/SiC", 1.00, 0.00, true,  5.5e-3, 0.004, 30.000, 50.0, -65.0, 1100.0, 1350.0, "Hermetic ceramic" },
    }};
    return kList;
}

inline const AdhesiveSpec &find_adhesive(std::string_view id) {
    const auto &list = adhesive_catalog();
    for (const auto &a : list) {
        if (id == a.id)
            return a;
    }
    return list[0];
}

inline const std::array<PecSubstrateSpec, kNumSubstrates> &substrate_catalog() {
    static const std::array<PecSubstrateSpec, kNumSubstrates> kList {{
        { "Al_7075_T6",      23.6,  71.7,  150.0,  175.0, 2.81,  2.5, 22.0,  180.0, "Compliant elastomeric / epoxy adhesive" },
        { "Ti_6Al_4V",        8.6, 114.0,  425.0,  900.0, 4.43, 25.0, 45.0,  500.0, "Active Ti-ceramic braze / compliant foil" },
        { "Inconel_718",     13.0, 200.0,  650.0,  980.0, 8.19, 28.0, 55.0,  700.0, "Ni-superalloy active braze + strain pad" },
        { "Metallized_CSiC",  3.0, 180.0, 1200.0, 1600.0, 2.10, 30.0, 50.0, 1100.0, "Co-sintered C/SiC + metallic conductive mesh" },
    }};
    return kList;
}

inline const PecSubstrateSpec &find_substrate(std::string_view name) {
    const auto &list = substrate_catalog();
    for (const auto &s : list) {
        if (name == s.name)
            return s;
    }
    return list[1];
}

/// Subsonic / Transonic 6-material catalog (polymer, resistive elastomer & magnetic absorbers).
inline const std::array<MaterialCatalogEntry, kCatalogSize> &polymer_magnetic_catalog() {
    static const std::array<MaterialCatalogEntry, kCatalogSize> kCat {{
        { "PTFE_Radome",      2.05,  0.05, 1.0,  0.0, 6.0e-4, 1.35, 1.3,  250.0, 1.0e5, 90.0, { 0.38f, 0.80f, 0.90f } },
        { "Quartz_Polyimide", 2.30,  0.30, 1.0,  0.0, 9.0e-4, 1.10, 1.2,  300.0, 1.0e5,  6.5, { 0.68f, 0.83f, 0.95f } },
        { "Carbon_Elastomer", 4.50, 11.00, 1.0,  0.0, 8.0e-4, 1.35, 1.1,  185.0, 1.0e5, 85.0, { 0.30f, 0.36f, 0.44f } },
        { "SiC_f_SiO2",       3.60,  7.50, 1.0,  0.0, 2.8e-3, 1.85, 2.4, 1150.0, 1.0e5,  2.8, { 0.85f, 0.68f, 0.25f } },
        { "CIP_Silicone",     8.50,  1.20, 2.4, 14.0, 1.5e-3, 3.20, 2.2,  180.0, 770.0, 65.0, { 0.62f, 0.26f, 0.56f } },
        { "NiZn_Ferrite",     7.50,  2.50, 3.2, 20.0, 1.2e-3, 4.20, 3.5,  210.0, 200.0,  8.5, { 0.36f, 0.16f, 0.48f } },
    }};
    return kCat;
}

/// High-temperature all-ceramic / hybrid 6-material catalog (Supersonic & Hypersonic envelopes).
inline const std::array<MaterialCatalogEntry, kCatalogSize> &ceramic_hightemp_catalog() {
    static const std::array<MaterialCatalogEntry, kCatalogSize> kCat {{
        { "Porous_Si3N4",     1.95,  0.25, 1.0,  0.0, 1.6e-3, 1.25, 2.0, 1200.0, 1.0e5,  3.2, { 0.45f, 0.80f, 0.88f } },
        { "Quartz_Polyimide", 2.30,  0.30, 1.0,  0.0, 9.0e-4, 1.10, 1.2,  300.0, 1.0e5,  6.5, { 0.72f, 0.85f, 0.96f } },
        { "SiC_f_SiO2",       3.60,  7.50, 1.0,  0.0, 2.8e-3, 1.85, 2.4, 1150.0, 1.0e5,  2.8, { 0.85f, 0.68f, 0.25f } },
        { "SiC_CMC",          5.80, 16.00, 1.0,  0.0, 5.0e-3, 2.50, 3.0, 1350.0, 1.0e5,  4.2, { 0.85f, 0.42f, 0.14f } },
        { "Al2O3_SiC",        7.20, 14.00, 1.0,  0.0, 4.2e-3, 3.40, 2.8, 1300.0, 1.0e5,  7.4, { 0.64f, 0.20f, 0.24f } },
        { "NiZn_Ferrite",     7.50,  2.50, 3.2, 20.0, 1.2e-3, 4.20, 4.0,  210.0, 200.0,  8.5, { 0.36f, 0.16f, 0.48f } },
    }};
    return kCat;
}

inline CoreMatrixSpec syntactic_foam_core() {
    return { "Syntactic_Foam_Core", 1.30, 4.0e-4, 0.25, 0.45, 180.0, 45.0, { 0.95f, 0.94f, 0.84f } };
}

inline CoreMatrixSpec porous_sio2_core() {
    return { "Porous_SiO2_Core", 1.45, 6.0e-4, 0.45, 0.70, 950.0, 0.55, { 0.96f, 0.92f, 0.78f } };
}

inline CoreMatrixSpec porous_al2o3_core() {
    return { "Porous_Al2O3_Core", 1.65, 9.0e-4, 0.65, 1.10, 1550.0, 7.2, { 0.92f, 0.89f, 0.82f } };
}

/// Named flight-regime preset bundle. Any field may still be overridden by explicit CLI flags.
struct MissionProfile {
    std::string id          = "general";
    std::string track_label = "general";
    bool use_polymer_cat    = false;
    CoreMatrixSpec core     = porous_sio2_core();
    std::string substrate   = "Ti_6Al_4V";
    std::string adhesive    = "active_ti_braze";
    double carrier_f0       = 6.5;
    size_t nx               = 96;
    size_t ny               = 160;
    size_t tile_repeats     = 16;
    size_t num_layers       = 5;
    double coat_min_x       = 0.34;
    double coat_max_x       = 0.64;
    double r_min_cells      = 1.6;
    double skin_cells       = 1.0;
    size_t steps            = 480;
    size_t segment_steps    = 16;
    double t_rec_hot        = 432.0;
    double t_back_hot       = 210.0;
    double h_aero_conv      = 0.025;
    double rad_emissivity   = 0.0;   ///< Surface thermal emissivity for radiative cooling (>0 for hypersonic)
    double mass_limit       = 1.68;
    double cost_weight      = 0.015;
    double target_pec_cte   = 8.6;
    double cte_weight       = 0.045;
    bool broadband_pulse    = true;
    bool weather_ablation   = true;
    bool plasma_robust      = true;
    bool run_benchmarks     = true;
    double ref_freq_ghz     = 10.0;  ///< Reference RF center frequency (GHz) for physical mm and kg/m^2 reporting
};

inline MissionProfile make_mission_profile(std::string_view name) {
    MissionProfile p;
    if (name == "subsonic") {
        p.id               = "subsonic";
        p.track_label      = "Track .1 (Subsonic / Maritime, M<=0.85, 0-12 km)";
        p.use_polymer_cat  = true;
        p.core             = syntactic_foam_core();
        p.substrate        = "Al_7075_T6";
        p.adhesive         = "rtv_silicone";
        p.carrier_f0       = 4.0;
        p.nx               = 112;
        p.ny               = 176;
        p.tile_repeats     = 11;   // ny_tile = 16 -> Py = 0.571 lambda_0 (subwavelength)
        p.num_layers       = 4;
        p.coat_min_x       = 0.45;
        p.coat_max_x       = 0.56; // d = 0.11 L = 0.44 lambda_0 (~13.2 mm @ 10 GHz, 4.4x thinner than v9)
        p.r_min_cells      = 1.5;
        p.skin_cells       = 1.0;
        p.steps            = 620;
        p.segment_steps    = 20;
        p.t_rec_hot        = 55.0;
        p.t_back_hot       = 35.0;
        p.h_aero_conv      = 0.024;
        p.rad_emissivity   = 0.0;
        p.mass_limit       = 2.60; // Allows thin magnetic elastomer layers while keeping kg/m^2 very low
        p.cost_weight      = 0.015;
        p.target_pec_cte   = 23.6;
        p.cte_weight       = 0.0;  // RTV silicone decouples CTE mismatch elastically
        p.broadband_pulse  = true;
        p.weather_ablation = true;
        p.plasma_robust    = false;
        p.run_benchmarks   = true;
        p.ref_freq_ghz     = 10.0;
    } else if (name == "transonic") {
        p.id               = "transonic";
        p.track_label      = "Track .2 (Transonic / Low-Supersonic, M0.85-1.8, 0-18 km)";
        p.use_polymer_cat  = true;
        p.core             = syntactic_foam_core();
        p.substrate        = "Ti_6Al_4V";
        p.adhesive         = "bmi_structural";
        p.carrier_f0       = 4.5;
        p.nx               = 112;
        p.ny               = 176;
        p.tile_repeats     = 11;
        p.num_layers       = 4;
        p.coat_min_x       = 0.42;
        p.coat_max_x       = 0.58; // d = 0.16 L = 0.72 lambda_0 (~21.6 mm @ 10 GHz)
        p.r_min_cells      = 1.6;
        p.skin_cells       = 1.0;
        p.steps            = 580;
        p.segment_steps    = 20;
        p.t_rec_hot        = 150.0;
        p.t_back_hot       = 95.0;
        p.h_aero_conv      = 0.038;
        p.rad_emissivity   = 0.0;
        p.mass_limit       = 2.10;
        p.cost_weight      = 0.015;
        p.target_pec_cte   = 8.6;
        p.cte_weight       = 0.015;
        p.broadband_pulse  = true;
        p.weather_ablation = true;
        p.plasma_robust    = false;
        p.run_benchmarks   = true;
        p.ref_freq_ghz     = 10.0;
    } else if (name == "supersonic") {
        p.id               = "supersonic";
        p.track_label      = "Track .3 (High-Supersonic, M2.0-3.8, 15-30 km)";
        p.use_polymer_cat  = false;
        p.core             = porous_sio2_core();
        p.substrate        = "Ti_6Al_4V";
        p.adhesive         = "active_ti_braze";
        p.carrier_f0       = 6.5;
        p.nx               = 96;
        p.ny               = 160;
        p.tile_repeats     = 16;
        p.num_layers       = 5;
        p.coat_min_x       = 0.34;
        p.coat_max_x       = 0.64; // d = 0.30 L = 1.95 lambda_0
        p.r_min_cells      = 1.6;
        p.skin_cells       = 1.0;
        p.steps            = 480;
        p.segment_steps    = 16;
        p.t_rec_hot        = 432.0;
        p.t_back_hot       = 210.0;
        p.h_aero_conv      = 0.025;
        p.rad_emissivity   = 0.80;
        p.mass_limit       = 1.68;
        p.cost_weight      = 0.015;
        p.target_pec_cte   = 8.6;
        p.cte_weight       = 0.045;
        p.broadband_pulse  = true;
        p.weather_ablation = true;
        p.plasma_robust    = true;
        p.run_benchmarks   = true;
        p.ref_freq_ghz     = 10.0;
    } else if (name == "hypersonic") {
        p.id               = "hypersonic";
        p.track_label      = "Track .4 (Hypersonic / Stratopause, M4.5+, 30-50 km)";
        p.use_polymer_cat  = false;
        p.core             = porous_al2o3_core();
        p.substrate        = "Metallized_CSiC";
        p.adhesive         = "cosinter_csic";
        p.carrier_f0       = 6.5;
        p.nx               = 96;
        p.ny               = 160;
        p.tile_repeats     = 16;
        p.num_layers       = 5;
        p.coat_min_x       = 0.34;
        p.coat_max_x       = 0.64;
        p.r_min_cells      = 1.6;
        p.skin_cells       = 1.0;
        p.steps            = 480;
        p.segment_steps    = 16;
        p.t_rec_hot        = 1150.0;
        p.t_back_hot       = 360.0;
        p.h_aero_conv      = 0.010;
        p.rad_emissivity   = 0.85;
        p.mass_limit       = 1.78;
        p.cost_weight      = 0.015;
        p.target_pec_cte   = 3.0;
        p.cte_weight       = 0.045;
        p.broadband_pulse  = true;
        p.weather_ablation = true;
        p.plasma_robust    = true;
        p.run_benchmarks   = true;
        p.ref_freq_ghz     = 10.0;
    }
    return p;
}

} // namespace metasurface
