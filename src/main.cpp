#include "metasurface.hpp"

#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>

namespace {

void print_usage(const char *argv0) {
    std::cout
        << "Usage: " << argv0 << " [options]\n"
        << "  --study <all|1|2>      Study selector (default: all)\n"
        << "  --backend <cuda|llvm>  Execution backend (default: cuda)\n"
        << "  --nx <int>             Grid cells along x and y (default: 96)\n"
        << "  --tiles <int>          Periodic y-tile repeats for Study 1 (default: 3)\n"
        << "  --vol-max <double>     Window solid fill ceiling for Study 1 (default: 0.50)\n"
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

    for (int i = 1; i < argc; ++i) {
        std::string_view arg(argv[i]);
        if (arg == "--help" || arg == "-h") {
            print_usage(argv[0]);
            return 0;
        } else if (arg == "--study") {
            study = require_value(i, arg);
        } else if (arg == "--backend") {
            backend = require_value(i, arg);
        } else if (arg == "--nx") {
            size_t n = static_cast<size_t>(std::stoull(require_value(i, arg)));
            cfg.nx   = n;
            cfg.ny   = n;
        } else if (arg == "--tiles") {
            cfg.tile_repeats = static_cast<size_t>(std::stoull(require_value(i, arg)));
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

    if (study != "all" && study != "1" && study != "2") {
        std::cerr << "Invalid --study value: " << study << " (expected all, 1, or 2)\n";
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
