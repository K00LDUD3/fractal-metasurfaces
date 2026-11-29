# Log

Chronological record of changes, runs, failures, fixes, and observations for `fractal-metasurfaces`.

---

## 2026-11-29 — Entry 1: Initial implementation and first local run (`f8d11df`)

### Codebase state
- Created standalone/submodule project layout: `CMakeLists.txt`, `src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`, `README.md`, `.gitignore`.
- Study 1 (`run_study1_pyramid_absorber`): 2D staggered TM-Maxwell (`Ez`, `Hx`, `Hy`) + matched graded PML coupled to cell-centered thermal conduction (`T`) with harmonic diffusivity averaging, Ohmic Joule heating, and semi-implicit surface cooling. Geometry parameterized by 5-octave `MultiScalePyramid2D` (learnable Hurst exponent `H`), Helmholtz length-scale filter (`r_min = 2.5` cells, O(1)-tape IFT adjoint), and eroded/nominal/dilated `RobustTriplet` projection.
- Study 2 (`run_study2_ifs_active_codesign`): `SelfSimilarIFS2D` (4 affine transforms, depth 3) co-optimized with a 4-emitter `SourceArray2D` and 16-knot `TemporalWaveform`, followed by a 1-step `CompiledOperator` + `DiagSession` attribution pass.
- Initial defaults: `nx = ny = 96`, `epochs = 60`, `steps = 160`, `segment_steps = 10`, `beta: 1.5 -> 18.0` over all 60 epochs, `eps_solid = 4.5`, `sigma_solid = 18.0`, `joule_gain = 0.08`, `t_limit = 0.25`, carrier `f0 = 12.0`.

### What worked
- Built with zero errors and zero warnings (`-Wall -Wextra -Wpedantic`, C++20) on first compile.
- Both studies ran end-to-end on CUDA (`Cuda64`) with low resource usage:
  - `VRAM: exigence=0.0 MiB, jit_peak=23.6 MiB, free=3958.0/5795.3 MiB`
  - `RAM: rss=201.5 MiB, exigence=93.2 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=20.00 MiB`
- All VTK XML (`.vti`/`.pvd`), binary snapshots (`.exg`), CAD contours (`.svg`/`.dxf`), and 3D meshes (`.ply`/`.obj`/`.stl`/`.glb`) exported cleanly with `open_edges = 0` and `attr_entries = 12`.

### What did not work
1. Study 1 loss dropped from epoch 0 to 20 (`994.34 -> 592.05`), then increased from epoch 20 to 59 (`592.05 -> 639.92`), with unphysical energy fractions (`T = 0.0027`, `R = 640.0250`, `A = -1.0000` clamped):
   - Root cause A (transit time too short): at `nx = 96` (`dx = 1/96`), `dt = 0.003315`, so `steps = 160` only simulated `t_total = 0.530`. With source at `x = 0.20` (`pulse_t0 = 0.074`) and `tx_monitor` at `x in [0.72, 0.80]`, the pulse peak arrived at `t ~ 0.594 > 0.530`. Only the leading Gaussian tail touched `tx_monitor` during the free-space reference run, shrinking `ref_tx_energy` by ~1000x and inflating `R` to `~600-930`.
   - Root cause B (incident pulse leakage into `rx_monitor`): `rx_gate_t = 0.191` opened before the trailing edge of the incident pulse cleared `x = 0.29` (`t ~ 0.25`), leaving unremovable incident energy inside `R`.
   - Root cause C (unpolishing `beta` ramp + gradient clipping): `beta` increased exponentially from `1.5` to `18.0` on every epoch through epoch 59. Tightening `beta` sharpened gray anti-reflective edges into hard binary dielectric/conductor jumps, raising Fresnel reflection faster than Adam (clipped at `max_grad_norm = 5.0` against an inflated ~600-scale loss) could compensate.
   - Root cause D (carrier dispersion): `f0 = 12.0` gave `lambda_0 ~ 8 dx` in free space and `~3.8 dx` inside `eps_solid = 4.5`.
2. Study 2 collapsed to zero drive (`loss: 1.0671 -> 1.0002`, `focus: 0.3868 -> 0.0000`, `Tpk: 0.0008 -> 0.0000`):
   - Same `t_total = 0.530` transit-time shortfall prevented emitted waves (`x = 0.22`) from meaningfully reaching `target_zone` (`x in [0.74, 0.84]`). With near-zero focusing gradient, `wf_energy` (`w_ener = 0.05`) and `power_parsimony` (`w_pars = 2e-4`) drove all 4 emitters to zero.
3. Thermal constraint in Study 1 (`t_limit = 0.25`) never engaged because `joule_gain = 0.08` kept `Tpk <= 0.0069`.
4. Running `scripts/plot_results.py` outside the `ml` conda environment failed on missing `seaborn` (resolved by running with `conda activate ml`).

---

## 2026-11-29 — Entry 2: Transit-time, background-subtraction, and schedule fixes

### Changes made (`src/metasurface.hpp`, `src/main.cpp`)
- Increased default `steps` from `160` to `360` (`segment_steps = 12`, `record_stride = 8`), giving `t_total = 1.193` at `nx = 96` so full incident transit, internal slab bounces, reflection, and transmission all complete inside the rollout window.
- Fixed pulse parameters in physical units (`pulse_t0 = 0.14`, `pulse_w = 0.045`, `f0 = 6.5`, `pulse_amp = 60.0`) and adjusted material contrasts (`eps_solid = 3.5`, `sigma_solid = 14.0`) for ~14.8 cells per free-space wavelength and ~7.9 cells per in-slab wavelength.
- Replaced time-gated `rx_monitor` in Study 1 with exact background-field subtraction: stored detached free-space `Ez_ref` on `rx_monitor` indices (`masks.rx_idx`, < 1 MiB) during the reference run and computed `Ez_refl = Ez - Ez_ref`, normalizing `T` by `ref_tx_energy` and `R` by `ref_rx_energy` so free space gives `T = 1, R = 0, A = 0` identically.
- Held `beta` constant at `beta_max = 12.0` over the final 25% of epochs (ramping `1.5 -> 12.0` over the first 75%) and added cosine learning-rate decay (`lr -> 0.2 * lr`) to both studies.
- Increased `joule_gain` from `0.08` to `0.85` and lowered `t_limit` from `0.25` to `0.12` so thermal limits actively couple into geometry shaping.
- Rebalanced Study 2 focusing vs hardware regularization weights (`beta_foc = 30.0`, `w_shadow = 12.0`, `w_ener = 4e-3`, `w_pars = 2e-5`, `w_slew = 1e-5`, `w_sep = 12.0`, `w_bin = 0.03`).

### Local run results (`--study all`, CUDA/f64, `96x96`, 60 epochs, 360 steps)
- Runtime: ~1 min 48 s total for both studies including VTK recording and geometry export.
- Memory and I/O telemetry:
  - `VRAM: exigence=58.2 MiB, jit_peak=33.1 MiB, free=3707.5/5795.3 MiB`
  - `RAM: rss=209.3 MiB, exigence=101.7 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=23.82 MiB`
- Study 1 (`MultiScalePyramid2D` broadband absorber):
  - Monotonic loss reduction: `0.5995 -> 0.1856` (no late-epoch rebound; eroded/nominal/dilated final losses `0.1378 / 0.1327 / 0.1421`).
  - Energy balance: absorption `A: 0.4326 -> 0.8673`, transmittance `T: 0.5510 -> 0.0867`, reflectance `R: 0.0164 -> 0.0460`.
  - Thermal limit active: `Tpk` rose to `0.1233` at ep 40 and was held down to `0.1216` at ep 59 against `t_limit = 0.12` while absorption continued improving.
  - Multiscale/fractal evolution (unpenalized): Hurst exponent `H: 0.7500 -> 0.2383`, box-counting boundary dimension `D_B: 0.8822 -> 1.1977`, grayness dropped to `0.0404`.
  - Watertight plate export: `open_edges = 0`.
- Study 2 (`SelfSimilarIFS2D` + 4 active emitters + waveforms):
  - Monotonic loss reduction: `1.0259 -> 0.5801`.
  - Steering selectivity `target / (target + shadow)`: `0.0828 -> 0.9882`.
  - Coupled thermal relief: `Tpk` peaked at `~0.57` around ep 17 while emitters ramped up, then dropped to `0.2786` by ep 59 while steering selectivity still climbed from `0.963` to `0.988`.
  - Emergent IFS boundary dimension: `D_B: 1.1416 -> 1.2213`.
  - Co-designed emitter layout shifted higher-amplitude emitters (`36.55`, `40.48`) toward the upper channel entrance (`x ~ 0.28, y = 0.68, 0.77`) while forming an open upper waveguide and a fractured lower absorber blocking the shadow zone.
- Generated all 5 PNG plots in `graphs/` using `conda activate ml`.

### Open observations / items for next iteration
1. Study 1 volume fraction ended at `0.935` inside the design window despite `vol_max_window = 0.55`:
   - `volume_budget_penalty` takes `mean(rn_w)` over the full `[0,1]^2` grid (`design_area_frac ~ 0.18`), scaling the squared excess down by `0.18^2 ~ 0.032` (~31x weaker than intended). As a result, Study 1 filled most of the slab and carved shallow front-face matching cavities rather than a porous ~50% fill-fraction fractal structure. Rescaling `w_vol` by `1 / design_area_frac^2` (or computing window-local mean) will enforce true porous topology in the next pass.
2. In Study 2's 1-step `DiagSession` attribution (`05_study2_attribution.png`), `ohmic_pml_loss` reported `0.0` across `Ez, Hx, Hy`:
   - Expected for a single explicit step because the diagnostic loss is evaluated on `target_zone` and `shadow_zone` (free space, where `sigma_v = 0` and `pml = 0`). Evaluating attribution over a short multi-step window (or including slab field energy in `L_dg`) will capture non-local damping sensitivity as well.
3. Study 2 peak temperature (`0.2786`) is still above `t_limit = 0.12` at epoch 59 (though still trending downward); slightly stronger `w_thermal` or more epochs would tighten thermal compliance further.

---

## 2026-11-29 — Entry 3: Tileable periodic coating, PEC metal backplate, multi-angle TM+TE, S11 spectra, and labeled plots

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Study 1 redesigned as a tileable periodic coating bonded to a flat metal (PEC + thermal sink) backplate at `x >= 0.60` (`coating window x in [0.36, 0.60]`, thickness `d = 0.24 L ~ 1.56 lambda_0`):
  - Single periodic unit cell (`nx x ny_tile`, default `96 x 32`, `MultiScalePyramid2D` with `periodic = true` + periodic Helmholtz filter) seamlessly tiled 3x along `y` (`tile_gather_idx`), with Dr.Jit automatically scatter-adding gradients from all 3 tiles back into the unit cell.
  - Added dual-polarization 2D TE-Maxwell (`Hz` on `CC`, `Ex` on `FY`, `Ey` on `FX` via `StaggeredGrid2D` dual curl operators) alongside TM-Maxwell.
  - Added oblique plane-wave beam launcher (`make_oblique_beam` / `eval_oblique_source` with phased time delay `(y - y_src) * sin(theta)`).
  - Calibrated reflection loss against a bare-PEC mirror reference rollout per angle/polarization (exact 0 dB mirror baseline, cancelling 2D spreading and oblique aperture factors).
  - Optimized simultaneously across 6 branches per epoch: nominal `TM 0 deg`, `TM 30 deg`, `TM 45 deg`, `TE 0 deg` (70% smooth-max weight) plus fabrication-tolerance `eroded` / `nominal` / `dilated` at `TM 0 deg` (30% smooth-max weight).
  - Fixed the Entry 2 volume-budget scaling bug by computing window-local solid fill fraction on the unit cell (`vol_max_window = 0.50`, `w_vol = 12.0`).
  - Exported 11 transverse reflection-monitor probe time series (`study1_s11_probes.csv`) for multi-probe FFT `S11(f)` spectra in dB, and exported a two-material 3D mesh (`fractal_coating` + metallic `metal_backplate` group).
  - Increased default `steps` to `420` (`segment_steps = 14`, `t_total = 1.392`) to cover the longer diagonal round-trip path at `45 deg`.
- Study 2:
  - Raised `w_thermal` from `10.0` to `28.0` for tighter hotspot suppression.
  - Included `0.15 * u_dw` (slab EM energy) in the 1-step `DiagSession` diagnostic scalar so `ohmic_pml_loss` attribution is directly observable alongside Maxwell and thermal operators.
- Plotting (`scripts/plot_results.py`):
  - Labeled all spatial axes in free-space wavelengths (`x / lambda_0`, `y / lambda_0`, `lambda_0 = 0.154 L`) and added colorbar unit labels.
  - Added dashed/hatched region overlays (incident source, `rx_monitor`, periodic tile seams, PEC backplate, target/shadow zones).
  - Added `03_study1_s11_spectrum.png` plotting spectral reflection loss `S11` (dB vs bare PEC) and broadband absorption across `TM 0/30/45 deg` and `TE 0 deg`.

### Local run results (`--study all`, CUDA/f64, `96x96`, 3 tiles, 60 epochs, 420 steps)
- Build: zero errors, zero warnings. Total runtime: ~2 min 20 s.
- Resource telemetry:
  - `VRAM: exigence=76.6 MiB, jit_peak=40.8 MiB, free=4020.8/5795.3 MiB`
  - `RAM: rss=215.8 MiB, exigence=107.5 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=21.56 MiB`
- Study 1 (tileable PEC-backed multi-angle TM+TE coating):
  - Monotonic loss reduction: `0.5366 -> 0.0972` (5.5x drop).
  - Window fill fraction strictly enforced: `0.4951` (cap `0.50`, down from `0.935` in Entry 2).
  - Broadband absorption across angles and polarizations at ~50% fill:
    - `TM 0 deg`: `58.2% -> 95.2%` (`95.4%` on probe array; `S11 < -10 dB` across the entire `0.47-1.60 f0` band, dipping to `-17.5 dB`).
    - `TM 30 deg`: `51.5% -> 94.7%` (`94.6%` on probes; `S11 < -10 dB` across nearly the full band, dipping to `-17.0 dB`).
    - `TM 45 deg`: `38.0% -> 91.5%` (`91.3%` on probes; `S11 < -10 dB` over `0.68-1.28 f0`).
    - `TE 0 deg`: `58.5% -> 94.3%` (`94.5%` on probes; `S11 < -10 dB` across the full band, dipping to `-17.3 dB`).
  - Emergent geometry: seamless periodic wedge/cavity array bonded flush to the PEC backplate (no back-face notches), `H: 0.7500 -> 0.3583`, `D_B: 0.7891 -> 1.1088`, `open_edges = 0`.
  - Thermal: `TM 0 deg` peak `dT` settled at `~0.123` (near `t_limit = 0.12`); worst-case across oblique `45 deg` / `TE` peaked at `0.1585`.
- Study 2:
  - Monotonic loss reduction: `1.0259 -> 0.5788`, steering selectivity `0.0828 -> 0.9867`.
  - Peak temperature reduced further from `0.2786` (Entry 2) to `0.2175` with `w_thermal = 28.0`.
  - `study2_attribution.csv` (`06_study2_attribution.png`) now shows non-zero sensitivity on all active operators including `ohmic_pml_loss(Ez) = 8.55e-06`.

### Open observations / items for next iteration
1. Study 1 final `grayness` ended at `~0.16` (up from `0.04` in Entry 2): a thin ~1-2 cell gray matching skin remains on the leading tips of the periodic wedges under `beta_max = 12.0` and `w_bin = 0.04`. Raising `beta_max` to `20-24` and ramping `w_bin` during the final polishing epochs will snap the front tips strictly binary `{0, 1}` (and give a clean binary-only benchmark for comparison).
2. Oblique `TE` angles (`TE 30 deg`, `TE 45 deg`) were not included in the optimization loop yet (only `TE 0 deg`), and the geometry is still single-material + air (`eps_solid = 3.5`, `sigma_solid = 14.0`).
3. Optional no-overhang / height-field constraint (`d(rho)/dx >= 0` toward the PEC backplate) would make the periodic wedges directly CNC-millable or moldable without internal undercuts.
