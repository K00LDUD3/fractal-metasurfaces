#include "metasurface.hpp"
#include "metasurface3d.hpp"

#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>

namespace {

void print_usage(const char *argv0) {
    std::cout
        << "Usage: " << argv0 << " [options]\n"
        << "  --study <all|1|2|3|4>  Study selector (default: all; 4 = 3D periodic/Bloch D4)\n"
        << "  --backend <cuda|llvm>  Execution backend (default: cuda)\n"
        << "  --profile <name>       Study 3/4 flight-regime preset: subsonic|transonic|supersonic|hypersonic\n"
        << "  --version-tag <str>    Optional version label recorded in metadata CSV (e.g. v11.1.1)\n"
        << "  --adhesive <id>        Bondline interlayer: rtv_silicone|polysulfide|toughened_epoxy|bmi_structural|active_ti_braze|cosinter_csic\n"
        << "  --substrate <name>     Backing substrate: Al_7075_T6|Ti_6Al_4V|Inconel_718|Metallized_CSiC\n"
        << "  --f0 <double>          Dimensionless carrier frequency f0*L/c (default: 6.5, or profile preset)\n"
        << "  --rad-eps <double>     Front-skin radiative cooling emissivity (default: 0, or profile preset)\n"
        << "  --dielectric-front-skin Study 4: restrict front skin (Layer 0) to low-index dielectric fairings\n"
        << "  --no-benchmarks        Skip in-solver 4-baseline benchmark & Rozanov audit\n"
        << "  --nx <int>             Grid cells along x (and y unless --ny is set; default: 96)\n"
        << "  --ny <int>             Grid cells along y (square cells => Ly = ny/nx; default: nx)\n"
        << "  --tiles <int>          Periodic y-tile repeats for Studies 1 & 3 (default: 3)\n"
        << "  --layers <int>         Material-locked depth layers for Study 3 (default: 4)\n"
        << "  --r-min <double>       Helmholtz minimum feature radius in grid cells (default: 2.5)\n"
        << "  --skin-cells <double>  Flush outer skin nominal thickness in cells for Study 3 (default: 2.0)\n"
        << "  --no-flush-skin        Disable flush aerodynamic outer fairing skin in Study 3\n"
        << "  --no-mirror-sym        Disable +/-theta y-mirror symmetry inside Study 3 periodic tiles\n"
        << "  --mass-limit <double>  Areal-mass ceiling for Study 3 (default: 1.55)\n"
        << "  --t-rec <double>       Hot high-speed aero recovery temperature in deg C (default: 310)\n"
        << "  --t-back <double>      Hot soaked metal PEC spar temperature in deg C (default: 160)\n"
        << "  --h-aero <double>      Front convective aero heat-transfer coeff (default: 0.025)\n"
        << "  --coat-min <double>    Study 3 coating front x/L (default: 0.36)\n"
        << "  --coat-max <double>    Study 3 PEC backplate x/L (default: 0.60)\n"
        << "  --broadband            Study 3 dual-carrier multi-octave pulse (0.50-1.55 f0 flat spectrum)\n"
        << "  --weather-ablation     Study 3 train against 2-cell front ablation + rainwater film\n"
        << "  --plasma-robust        Study 3 train against stratospheric collisional Drude plasma sheath\n"
        << "  --target-pec-cte <num> Study 3 target PEC backplate CTE in ppm/K (default: 8.6 = Ti-6Al-4V)\n"
        << "  --cte-weight <double>  Study 3 inter-ply & PEC-bondline CTE compatibility weight (default: 0)\n"
        << "  --cost-weight <double> Study 3 relative complexity weight (default: 0.025; 0 to ignore)\n"
        << "  --vol-max <double>     Window solid fill ceiling for Studies 1 & 3 (default: 0.50)\n"
        << "  --epochs <int>         Optimization epochs per study (default: 60)\n"
        << "  --steps <int>          Coupled EM-thermal steps per rollout (default: 420)\n"
        << "  --seg <int>            Checkpointed segment length (default: 14)\n"
        << "  --out <path>           Output directory (default: outputs)\n"
        << "  --vram-mb <double>     VRAM budget cap in MiB (default: 3072)\n"
        << "  --ram-mb <double>      Host RAM budget cap in MiB (default: 6144)\n"
        << "  --disk-mb <double>     Disk recording budget cap in MiB (default: 2048)\n"
        << "  --help                 Show this message\n";
}

template <exigence::FieldBackend B>
void dispatch_studies(const std::string &study, const metasurface::RunConfig &cfg) {
    if (study == "all" || study == "1") {
        auto s1 = metasurface::run_study1_pyramid_absorber<B>(cfg);
        std::cout << "[study1] done: loss " << s1.init_loss << " -> " << s1.final_loss
                  << ", A(TM0/30/45,TE0)=" << s1.abs_tm0 << "/" << s1.abs_tm30
                  << "/" << s1.abs_tm45 << "/" << s1.abs_te0
                  << ", vol=" << s1.final_vol_frac
                  << ", Tpk=" << s1.final_peak_temp
                  << ", H=" << s1.final_hurst
                  << ", D_B=" << s1.final_fractal_dim
                  << ", open_edges=" << s1.open_mesh_edges << "\n";
    }
    if (study == "all" || study == "2") {
        auto s2 = metasurface::run_study2_ifs_active_codesign<B>(cfg);
        std::cout << "[study2] done: loss " << s2.init_loss << " -> " << s2.final_loss
                  << ", focus=" << s2.final_focus_ratio
                  << ", Tpk=" << s2.final_peak_temp
                  << ", D_B=" << s2.final_fractal_dim
                  << ", attr_entries=" << s2.attr_entries << "\n";
    }
    if (study == "all" || study == "3") {
        auto s3 = metasurface::run_study3_layered_multimaterial<B>(cfg);
        std::cout << "[study3] done: loss " << s3.init_loss << " -> " << s3.final_loss
                  << ", A(TM0/30/45,TE0/45,cool)=" << s3.abs_tm0 << "/" << s3.abs_tm30
                  << "/" << s3.abs_tm45 << "/" << s3.abs_te0 << "/" << s3.abs_te45
                  << "/" << s3.abs_tm0_cool
                  << ", snapped(nom/ero/dil/-10%/+10%)=" << s3.snapped_abs_tm0
                  << "/" << s3.snapped_abs_eroded << "/" << s3.snapped_abs_dilated
                  << "/" << s3.snapped_abs_mat_lo << "/" << s3.snapped_abs_mat_hi
                  << ", vol=" << s3.final_vol_frac
                  << ", gray=" << s3.final_grayness
                  << ", disc=" << s3.final_discreteness
                  << ", mass=" << s3.final_areal_mass
                  << ", cost=" << s3.final_areal_cost
                  << ", d=" << s3.d_lam0 << "lam0(" << s3.d_mm_ref << "mm," << s3.areal_mass_kgm2 << "kg/m2)"
                  << ", Rozanov=" << s3.rozanov_eff_pct << "%"
                  << ", band10dB=" << s3.fbw_10db_pct << "%"
                  << ", Tpk=" << s3.final_peak_temp << "C"
                  << ", viol=" << s3.final_thermal_viol << "C"
                  << ", open_edges=" << s3.open_mesh_edges
                  << ", layers=[";
        for (size_t l = 0; l < s3.selected_layers.size(); ++l)
            std::cout << s3.selected_layers[l] << (l + 1 < s3.selected_layers.size() ? " | " : "");
        std::cout << "]\n";
    }
    if (study == "4") {
        auto s4 = metasurface::run_study4_3d_periodic_absorber<B>(cfg);
        std::cout << std::fixed << std::setprecision(4)
                  << "[study4] done: loss " << s4.init_loss << " -> " << s4.final_loss
                  << ", A(0|30s/p|45p0s/p|45p45s/p)=" << s4.abs_0 << "|" << s4.abs_30_s << "/" << s4.abs_30_p
                  << "|" << s4.abs_45_p0_s << "/" << s4.abs_45_p0_p
                  << "|" << s4.abs_45_p45_s << "/" << s4.abs_45_p45_p
                  << ", snapped(nom/ero/dil/-10%/+10%)=" << s4.snapped_abs_0
                  << "/" << s4.snapped_abs_eroded << "/" << s4.snapped_abs_dilated
                  << "/" << s4.snapped_abs_mat_lo << "/" << s4.snapped_abs_mat_hi
                  << ", vol=" << s4.final_vol_frac
                  << ", gray=" << s4.final_grayness
                  << ", disc=" << s4.final_discreteness
                  << ", d=" << s4.d_lam0 << "lam0(" << s4.d_mm_ref << "mm," << s4.areal_mass_kgm2 << "kg/m2)"
                  << ", pitch=" << s4.pitch_lam0 << "lam0(" << s4.pitch_mm_ref << "mm)"
                  << ", Rozanov=" << s4.rozanov_eff_pct << "%"
                  << ", band10dB=" << s4.fbw_10db_pct << "%"
                  << ", Tpk=" << s4.final_peak_temp << "C"
                  << ", open_edges=" << s4.open_mesh_edges
                  << ", layers=[";
        for (size_t l = 0; l < s4.selected_layers.size(); ++l)
            std::cout << s4.selected_layers[l] << (l + 1 < s4.selected_layers.size() ? " | " : "");
        std::cout << "]\n";
    }
}

} // namespace

int main(int argc, char **argv) {
    metasurface::RunConfig cfg {};
    std::string study   = "all";
    std::string backend = "cuda";
    double vram_mb      = 3072.0;
    double ram_mb       = 6144.0;
    double disk_mb      = 2048.0;

    auto require_value = [&](int &i, std::string_view flag) -> std::string {
        if (i + 1 >= argc) {
            std::cerr << "Missing value for " << flag << "\n";
            std::exit(1);
        }
        return std::string(argv[++i]);
    };

    bool ny_explicit    = false;
    for (int i = 1; i < argc; ++i) {
        std::string_view arg(argv[i]);
        if (arg == "--help" || arg == "-h") {
            print_usage(argv[0]);
            return 0;
        } else if (arg == "--study") {
            study = require_value(i, arg);
        } else if (arg == "--backend") {
            backend = require_value(i, arg);
        } else if (arg == "--profile") {
            auto prof            = metasurface::make_mission_profile(require_value(i, arg));
            cfg.profile_id       = prof.id;
            cfg.use_polymer_cat  = prof.use_polymer_cat;
            cfg.core             = prof.core;
            cfg.substrate        = prof.substrate;
            cfg.adhesive         = prof.adhesive;
            cfg.carrier_f0       = prof.carrier_f0;
            cfg.nx               = prof.nx;
            cfg.ny               = prof.ny;
            ny_explicit          = true;
            cfg.tile_repeats     = prof.tile_repeats;
            cfg.num_layers       = prof.num_layers;
            cfg.coat_min_x       = prof.coat_min_x;
            cfg.coat_max_x       = prof.coat_max_x;
            cfg.r_min_cells      = prof.r_min_cells;
            cfg.skin_cells       = prof.skin_cells;
            cfg.steps            = prof.steps;
            cfg.segment_steps    = prof.segment_steps;
            cfg.t_rec_hot        = prof.t_rec_hot;
            cfg.t_back_hot       = prof.t_back_hot;
            cfg.h_aero_conv      = prof.h_aero_conv;
            cfg.rad_emissivity   = prof.rad_emissivity;
            cfg.mass_limit       = prof.mass_limit;
            cfg.cost_weight      = prof.cost_weight;
            cfg.target_pec_cte   = prof.target_pec_cte;
            cfg.cte_weight       = prof.cte_weight;
            cfg.broadband_pulse  = prof.broadband_pulse;
            cfg.weather_ablation = prof.weather_ablation;
            cfg.plasma_robust    = prof.plasma_robust;
            cfg.run_benchmarks   = prof.run_benchmarks;
            cfg.ref_freq_ghz     = prof.ref_freq_ghz;
        } else if (arg == "--version-tag") {
            cfg.version_tag = require_value(i, arg);
        } else if (arg == "--adhesive") {
            cfg.adhesive = require_value(i, arg);
        } else if (arg == "--substrate") {
            cfg.substrate = require_value(i, arg);
        } else if (arg == "--f0") {
            cfg.carrier_f0 = std::stod(require_value(i, arg));
        } else if (arg == "--rad-eps") {
            cfg.rad_emissivity = std::stod(require_value(i, arg));
        } else if (arg == "--no-benchmarks") {
            cfg.run_benchmarks = false;
        } else if (arg == "--dielectric-front-skin") {
            cfg.dielectric_front_skin = true;
        } else if (arg == "--nx") {
            size_t n = static_cast<size_t>(std::stoull(require_value(i, arg)));
            cfg.nx   = n;
            if (!ny_explicit)
                cfg.ny = n;
        } else if (arg == "--ny") {
            cfg.ny      = static_cast<size_t>(std::stoull(require_value(i, arg)));
            ny_explicit = true;
        } else if (arg == "--tiles") {
            cfg.tile_repeats = static_cast<size_t>(std::stoull(require_value(i, arg)));
        } else if (arg == "--layers") {
            cfg.num_layers = static_cast<size_t>(std::stoull(require_value(i, arg)));
        } else if (arg == "--r-min") {
            cfg.r_min_cells = std::stod(require_value(i, arg));
        } else if (arg == "--skin-cells") {
            cfg.skin_cells = std::stod(require_value(i, arg));
        } else if (arg == "--no-flush-skin") {
            cfg.flush_outer_skin = false;
        } else if (arg == "--no-mirror-sym") {
            cfg.mirror_sym_y = false;
        } else if (arg == "--mass-limit") {
            cfg.mass_limit = std::stod(require_value(i, arg));
        } else if (arg == "--t-rec") {
            cfg.t_rec_hot = std::stod(require_value(i, arg));
        } else if (arg == "--t-back") {
            cfg.t_back_hot = std::stod(require_value(i, arg));
        } else if (arg == "--h-aero") {
            cfg.h_aero_conv = std::stod(require_value(i, arg));
        } else if (arg == "--coat-min") {
            cfg.coat_min_x = std::stod(require_value(i, arg));
        } else if (arg == "--coat-max") {
            cfg.coat_max_x = std::stod(require_value(i, arg));
        } else if (arg == "--broadband") {
            cfg.broadband_pulse = true;
        } else if (arg == "--weather-ablation") {
            cfg.weather_ablation = true;
        } else if (arg == "--plasma-robust") {
            cfg.plasma_robust = true;
        } else if (arg == "--target-pec-cte") {
            cfg.target_pec_cte = std::stod(require_value(i, arg));
        } else if (arg == "--cte-weight") {
            cfg.cte_weight = std::stod(require_value(i, arg));
        } else if (arg == "--cost-weight") {
            cfg.cost_weight = std::stod(require_value(i, arg));
        } else if (arg == "--vol-max") {
            cfg.vol_max_window = std::stod(require_value(i, arg));
        } else if (arg == "--epochs") {
            cfg.epochs = static_cast<size_t>(std::stoull(require_value(i, arg)));
        } else if (arg == "--steps") {
            cfg.steps = static_cast<size_t>(std::stoull(require_value(i, arg)));
        } else if (arg == "--seg") {
            cfg.segment_steps = static_cast<size_t>(std::stoull(require_value(i, arg)));
        } else if (arg == "--out") {
            cfg.out_dir = require_value(i, arg);
        } else if (arg == "--vram-mb") {
            vram_mb = std::stod(require_value(i, arg));
        } else if (arg == "--ram-mb") {
            ram_mb = std::stod(require_value(i, arg));
        } else if (arg == "--disk-mb") {
            disk_mb = std::stod(require_value(i, arg));
        } else {
            std::cerr << "Unknown argument: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    if (study != "all" && study != "1" && study != "2" && study != "3" && study != "4") {
        std::cerr << "Invalid --study value: " << study << " (expected all, 1, 2, 3, or 4)\n";
        return 1;
    }
    if (backend != "cuda" && backend != "llvm") {
        std::cerr << "Invalid --backend value: " << backend << " (expected cuda or llvm)\n";
        return 1;
    }

    constexpr size_t kMiB = 1024ULL * 1024ULL;
    const bool want_cuda  = (backend == "cuda");

    exigence::Runtime rt({
        .enable_cuda   = want_cuda,
        .enable_llvm   = !want_cuda,
        .ieee_fp64     = true,
        .log_level     = LogLevel::Warn,
        .memory_budget = {
            .vram_limit_bytes            = static_cast<size_t>(vram_mb * static_cast<double>(kMiB)),
            .ram_limit_bytes             = static_cast<size_t>(ram_mb * static_cast<double>(kMiB)),
            .warn_fraction               = 0.75,
            .auto_flush_cache            = true,
            .enforce_hard_limits         = true,
            .enable_warnings             = true,
            .warning_sink                = nullptr,
            .disk_limit_bytes            = static_cast<size_t>(disk_mb * static_cast<double>(kMiB)),
            .disk_min_free_reserve_bytes = 2ULL * 1024ULL * kMiB,
            .io_queue_ram_limit_bytes    = 256ULL * kMiB,
            .disk_warn_fraction          = 0.75,
        },
    });

    if (want_cuda) {
        if (!rt.has_cuda()) {
            std::cerr << "CUDA backend requested but unavailable.\n";
            return 1;
        }
        dispatch_studies<exigence::Cuda64>(study, cfg);
    } else {
        if (!rt.has_llvm()) {
            std::cerr << "LLVM backend requested but unavailable.\n";
            return 1;
        }
        dispatch_studies<exigence::Llvm64>(study, cfg);
    }

    auto snap = rt.memory().snapshot(want_cuda ? JitBackend::CUDA : JitBackend::LLVM, cfg.out_dir);
    std::cout << "[memory] " << snap.format_summary() << "\n";
    return 0;
}
