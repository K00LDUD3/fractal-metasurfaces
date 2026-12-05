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

---

## 2026-11-29 — Entry 4: Versioned graphs and Study 3 (layer-locked multi-material + fractal co-design)

### Graph versioning layout
- Preserved all previous figures in versioned directories instead of overwriting:
  - `graphs/v1_freestanding_slab/` — Entry 2 (freestanding slab + IFS active emitters, restored from `e38de85`)
  - `graphs/v2_tileable_pec_multiangle/` — Entry 3 (3-tile PEC-backed multi-angle single-material coating + Study 2)
  - `graphs/v3_layered_multimaterial/` — Entry 4 (Study 3 layer-locked multi-material + fractal co-design)

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Added Study 3 (`--study 3`, `run_study3_layered_multimaterial`):
  - Divides the periodic PEC-backed coating (`x in [0.36, 0.60]`, 3 seamless `y` tiles) into 4 fixed-thickness depth plies (`0.06 L ~ 0.39 lambda_0` each, `>= 5` cells thick > `2 r_min`), each locked to one discrete material from a 4-material catalog:
    - `PTFE_Foam` (`eps_r=2.1, sigma=0.5, kappa=6e-4, mass=1.1, cost=1.0`)
    - `Carbon_Epoxy` (`eps_r=3.8, sigma=8.5, kappa=1.4e-3, mass=1.5, cost=1.4`)
    - `SiC_Ceramic` (`eps_r=6.2, sigma=18.0, kappa=3.2e-3, mass=2.6, cost=3.2`)
    - `Graphite_Ferrite` (`eps_r=8.5, sigma=36.0, kappa=4.0e-3, mass=4.2, cost=4.5`)
  - Material logits start at `0` (unbiased 25% uniform mix per layer) and anneal via `softmax_material_weights` (`tau: 2.0 -> 0.12`) + `simplex_discreteness_penalty` alongside periodic `MultiScalePyramid2D` geometry (`beta: 1.5 -> 22.0`, ramped `w_bin`, `r_min = 2.5` cells, `RobustTriplet` eroded/nominal/dilated), `TM 0/30/45 deg` + `TE 0 deg`, thermal cap (`t_limit = 0.12`), fill cap (`0.50`), and areal mass/cost penalties (`w_mass = 0.025`, `w_cost = 0.020`).
  - Added spatially varying solid-property Yee + thermal steppers (`step_coupled_tm_thermal_fields`, `step_coupled_te_thermal_fields`) differentiating w.r.t. both pixel geometry and per-layer material properties through `checkpointed_trajectory_and_backward`.
  - Added post-optimization strictly-snapped discrete evaluation (`study3_layers.csv`, `study3_s11_probes.csv`, `study3_tolerance_audit.csv`) testing nominal, `eroded`, `dilated`, and `+/-10%` material batch property drift (`eps_r - 1` and `sigma` scaled by `0.90` / `1.10`) across all 4 angle/pol cases.
  - Exported multi-material PBR 3D meshes (`multimaterial_coating.{ply,obj,stl,glb}`) with one separate named material group per catalog material used plus `metal_backplate`.

### Local run results (`--study 3`, CUDA/f64, `96x96`, 3 tiles, 4 layers, 60 epochs, 420 steps)
- Build: zero errors, zero warnings. Runtime: ~2 min 15 s.
- Resource telemetry:
  - `VRAM: exigence=151.8 MiB, jit_peak=41.1 MiB, free=3856.2/5795.3 MiB`
  - `RAM: rss=230.9 MiB, exigence=123.3 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=13.04 MiB`
- Discovered layer-locked stack (from unbiased uniform init, converged to exact one-hot `disc = 0.0000`):
  - Layer 0 (`0.36-0.42`, front tips): `Carbon_Epoxy` (`p = 1.0`, fill `5.7%`)
  - Layer 1 (`0.42-0.48`): `Graphite_Ferrite` (`p = 1.0`, fill `29.9%`)
  - Layer 2 (`0.48-0.54`): `Graphite_Ferrite` (`p = 1.0`, fill `62.5%`)
  - Layer 3 (`0.54-0.60`, PEC-bonded): `Graphite_Ferrite` (`p = 1.0`, fill `58.0%`)
- Overall metrics:
  - Loss: `0.8435 -> 0.1829` (brief binarization bump `0.1678 -> 0.1946` during `ep 20-40` as `beta` ramped to `22` and `w_bin` increased, then settled cleanly `0.1946 -> 0.1829` during polishing).
  - Total window fill: `0.4048` (under `0.50` cap), `grayness = 0.1072` (down from `0.16` in Entry 3), `disc = 0.0000`, `areal_mass = 1.6510`, `areal_cost = 1.7651`, `open_edges = 0`.
  - Geometry: self-supporting tapered periodic cones flush against the PEC backplate with zero internal voids.
- Strictly-snapped discrete-material tolerance audit (`study3_tolerance_audit.csv`):
  - `TM 0 deg`: nominal `94.4%` (`S11 < -10 dB` full band), eroded `87.7%`, dilated `94.1%`, `mat -10%` `94.4%`, `mat +10%` `94.3%`.
  - `TM 30 deg`: nominal `96.0%` (`S11` down to `-18.6 dB`), eroded `84.6%`, dilated `90.8%`, `mat -10%` `96.1%`, `mat +10%` `95.7%`.
  - `TM 45 deg`: nominal `92.3%` (`S11` down to `-16.4 dB`), eroded `73.6%`, dilated `80.0%`, `mat -10%` `92.7%`, `mat +10%` `91.6%`.
  - `TE 0 deg`: nominal `94.3%` (`S11 < -10 dB` full band), eroded `87.1%`, dilated `95.1%`, `mat -10%` `94.4%`, `mat +10%` `94.2%`.
  - Batch material drift (`+/-10%`) changed absorption by `< 0.7%` across all 4 cases.

### Open observations / items for next iteration
1. `eroded` absorption dropped more strongly at `TM 45 deg` (`92.3% -> 73.6%`) than at `TM 0 deg` (`94.4% -> 87.7%`) because `eroded`/`dilated` were only included in the optimization loss at `TM 0 deg` and the thin `Carbon_Epoxy` front cone tips (`5.7%` fill in Layer 0) pinched off under over-etching. Adding `eroded` at `TM 45 deg` into the optimization loss will tighten oblique fabrication robustness.
2. Layers 1–3 all converged to `Graphite_Ferrite` because `w_mass = 0.025` and `w_cost = 0.020` allowed the optimizer to keep mass down via 40.5% fill while exploiting high `sigma` and high `kappa`. Enforcing a hard areal-mass ceiling (e.g. `areal_mass <= 1.0`) or stronger cost weighting will explore lighter 3- or 4-material cascades (`PTFE -> Carbon_Epoxy -> SiC`).
3. Worst-case `peak_temp` reached `0.224` on `TM 30 deg` (`0.158` on `TM 0 deg`, `0.129` on `TE 0 deg`) due to shallower Joule absorption depth in high-`sigma` `Graphite_Ferrite`; raising `w_thermal` will enforce `Tpk <= 0.12` across oblique angles as well.


---

## 2026-11-29 — Entry 5: v4 flush-skin aerodynamic multi-material stack & staged annealing

### Motivation (diagnosing v3)
- In Entry 4 (`v3`), Study 3 converged to `[Carbon_Epoxy (5.7% tip) | Graphite_Ferrite x 3]` for four structural reasons:
  1. Material logits (`lr_scale = 2.2`) locked to one-hot by `ep 20` while geometry was still `~42%` gray, before the optimizer saw crisp shapes.
  2. Open-air cones handled front impedance matching geometrically, so `PTFE_Foam` was never needed.
  3. `Graphite_Ferrite` held both the highest `sigma` (`36`) and highest `kappa` (`4e-3`), giving `SiC_Ceramic` no thermal niche.
  4. `eroded` was only trained at `TM 0 deg`, letting thin cone tips drop to `73.6%` at `TM 45 deg`.

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Added aerodynamic flush outer fairing skin (`--no-flush-skin` to disable; enabled by default in Study 3): forces the first 3 cells (`0.031 L ~ 0.20 lambda_0`, `eroded = 2` cells, `dilated = 4` cells) solid while leaving Layer 0's catalog material completely free to optimize.
- Replaced simultaneous annealing with staged continuation (`70` epochs):
  - Geometry sharpness `beta` ramps `1.5 -> 20.0` over `ep 0..42` (`w_bin: 0.03 -> 0.12`), then holds crisp.
  - Material temperature `tau` stays warm at `2.0` through `ep 21` (with `lr_scale = 0.8` and `w_disc = 0`), then cools `2.0 -> 0.12` over `ep 21..56` (`w_disc: 0 -> 0.18`), followed by 14 polishing epochs (`ep 56..69`).
- Rebalanced the 4-material catalog to reflect realistic RF/thermal/mass tradeoffs:
  - `PTFE_Foam`: `eps_r=2.0, sigma=0.4, kappa=8e-4, mass=0.9, cost=1.0`
  - `Carbon_Epoxy`: `eps_r=3.6, sigma=7.5, kappa=1.8e-3, mass=1.5, cost=1.3`
  - `SiC_Ceramic`: `eps_r=6.0, sigma=16.0, kappa=4.0e-3, mass=2.6, cost=2.8` (highest thermal conductivity)
  - `Ferrite_Rubber`: `eps_r=9.0, sigma=34.0, kappa=1.2e-3, mass=4.4, cost=4.2` (heavy, costly, thermally insulating)
- Added hard quadratic areal-mass cap (`--mass-limit 1.25`, `w_mass_cap = 1.80`, `w_mass_lin = 0.030`, `w_cost = 0.025`), raised `w_thermal = 22.0`, raised flush-skin volume cap to `0.58`, and added `eroded` at `TM 45 deg` as a 7th checkpointed adjoint branch (`0.65` nominal multi-angle/pol + `0.35` 4-way tolerance robust max).
- Added per-epoch layer probability history (`study3_layer_history.csv`) and `04_study3_layer_evolution.png` in `scripts/plot_results.py`, saving figures to versioned `graphs/v4_aero_multimaterial/` (all `v1`/`v2`/`v3` directories untouched).

### Local run results (`--study 3 --epochs 70`, CUDA/f64, `96x96`, 3 tiles, 4 layers, 420 steps)
- Build: zero errors, zero warnings. Runtime: ~2 min 40 s.
- Resource telemetry:
  - `VRAM: exigence=2.2 MiB, jit_peak=41.8 MiB, free=3883.6/5795.3 MiB`
  - `RAM: rss=237.8 MiB, exigence=129.4 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=16.44 MiB`
- Emergent 3-material layer-locked stack (discovered from unbiased 25/25/25/25 init, `disc = 0.0002`, zero snapping penalty):
  - Layer 0 (`0.36-0.42`, flush aerodynamic skin): `PTFE_Foam` (`p = 1.0000`, fill `99.6%`) — smooth low-index radome fairing.
  - Layer 1 (`0.42-0.48`): `Carbon_Epoxy` (`p = 0.9998`, fill `58.8%`) — intermediate resistive matcher.
  - Layer 2 (`0.48-0.54`): `SiC_Ceramic` (`p = 1.0000`, fill `43.4%`) — deep absorber and high-`kappa` heat-spreading core.
  - Layer 3 (`0.54-0.60`, PEC-bonded): `Carbon_Epoxy` (`p = 0.9998`, fill `40.0%`) — lightweight rear absorber/spacer.
  - `Ferrite_Rubber` was rejected across all 4 layers due to mass, cost, and low thermal conductivity.
- Convergence and manufacturing metrics:
  - Loss dropped monotonically from `1.6722 -> 0.4350` with zero binarization rebound (`grayness`: `0.8578 -> 0.1196` by `ep 30`, final `0.0342` — 3.1x crisper than `v3`'s `0.1072`).
  - Staged material commitment worked as intended (`disc = 0.7322` at `ep 20` -> `0.6619` at `ep 30` -> `0.4092` at `ep 40` -> `0.0287` at `ep 50` -> `0.0002` at `ep 69`).
  - `areal_mass = 0.8348` (`-49%` vs `v3`'s `1.6510`, well below `1.25` cap); `areal_cost = 0.8280` (`-53%` vs `v3`'s `1.7651`); `vol_frac = 0.5875`; `peak_temp = 0.1949` (down from `0.224` in `v3`); `open_edges = 0`.
  - Geometry: smooth continuous `PTFE_Foam` outer skin enclosing slanted internal chevron/sawtooth ribs (`Carbon_Epoxy -> SiC_Ceramic -> Carbon_Epoxy`) bonded to the PEC backplate, with air cavities sealed beneath the fairing.
- Strictly-snapped discrete-material tolerance audit (`study3_tolerance_audit.csv`, `study3_s11_probes.csv`):
  - `TM 0 deg`: nominal `89.9%` (`S11 = -9.98 dB` at `f0`, min `-12.63 dB`), eroded `85.8%`, dilated `92.4%`, `mat -10%` `88.9%`, `mat +10%` `90.7%`.
  - `TM 30 deg`: nominal `82.1%` (`S11 = -7.88 dB` at `f0`, min `-10.41 dB`), eroded `80.6%`, dilated `81.4%`, `mat -10%` `83.5%`, `mat +10%` `80.5%`.
  - `TM 45 deg`: nominal `46.6%` (`S11 = -3.29 dB` at `f0`, min `-6.14 dB`, max `+2.76 dB` at `1.33 f0`), eroded `45.2%` (`-1.4%` drop vs `-18.7%` drop in `v3`), dilated `42.9%`, `mat -10%` `50.6%`, `mat +10%` `42.4%`.
  - `TE 0 deg`: nominal `88.0%` (`S11 = -10.71 dB` at `f0`, min `-13.13 dB`), eroded `82.1%`, dilated `90.2%`, `mat -10%` `85.5%`, `mat +10%` `89.2%`.

### Open observations / items for next iteration (v5)
1. **Super-wavelength grating lobes at `TM 45 deg` (`S11 = +2.76 dB` at `1.33 f0`, `A_tm45 = 46.6%`)**: With `3` tiles across `L = 1`, the periodic unit-cell pitch is `P_y = L/3 = 2.17 lambda_0`. At `45 deg` incidence and `1.33 f0` (`P_y / lambda = 2.88`), the slanted internal ribs excite propagating Floquet diffraction orders (`m = -2` scatters nearly normal at `~0.7 deg` straight into the receiver probe array, exceeding the bare PEC specular reference on those probes, while `m = -4` retro-reflects near `-43 deg`). Combined with Fresnel s-pol reflection off the flat `eps_r = 2.0` outer PTFE skin, this caps `TM 45 deg` absorption. Moving to a subwavelength or near-subwavelength unit-cell pitch (e.g. `6-8` tiles, `P_y <= 0.8-1.1 lambda_0`, or `128x128` with `12` tiles so `P_y < 0.58 lambda_0`) will shut off higher propagating grating orders at oblique incidence.
2. **Peak temperature**: `peak_temp` improved from `0.224` (`v3`) to `0.195` (`TM 30 deg` nominal; `0.179` on `TM 0 deg`, `0.133` on `TE 0 deg`), still above `t_limit = 0.12`. Adding a dedicated thermal conduction tie or allowing higher-`kappa` `SiC_Ceramic` in Layer 3 (directly bonded to the PEC heat sink) will pull `Tpk` closer to `0.12`.
3. **Flush skin thickness**: `3` solid cells (`0.20 lambda_0`) forced Layer 0 to `99.6%` fill; making the flush fairing `2` cells (`~0.13 lambda_0` at `96x96`, or `0.10 lambda_0` at `128x128`) leaves room for sub-skin tapering inside Layer 0 and lowers oblique Fresnel reflection.


---

## 2026-11-29 — Entry 6: v5 wide-aperture subwavelength symmetric multi-material coating

### Diagnostics on v4 (two root-cause fixes)
1. **Oblique bare-PEC reference beam walk-off:** Ray-tracing the `45 deg` bare-PEC reference bounce (`x = 0.20 -> 0.60 -> 0.26`) showed its reflected center landed at `y = 1.08 L` (outside the `1.0 L` domain and absorbed by the top PML). Probe energy checks on `v4`'s `study3_s11_probes.csv` confirmed `TM 45 deg` bare-PEC calibration energy was clipped by `~81%` (`13.2` vs `69.1` at `TM 0 deg`) and `TM 30 deg` by `~57%` (`29.6` vs `69.1`), inflating apparent `TM 45 deg` reflection from a front-face skin by ~5x and causing the artificial `A_tm45 = -0.615` at epoch 0 and `S11 > 0 dB` spike.
2. **Air/PML dilution of the thermal penalty:** `dr::mean(exc * exc)` averaged hotspot exceedance across all domain cells (including air, PML, and PEC where `T = 0`), diluting the thermal penalty by `~100x` relative to EM reflection loss and leaving `peak_temp` near `0.20` despite `t_limit = 0.12`.

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- **Wide-aperture square-cell domain (`--ny` CLI flag):** Added rectangular `L_x = 1.0, L_y = ny/nx` support preserving exact square Yee cells (`dx == dy`). Ran `v5` at `120 x 192` (`L_x = 1.0, L_y = 1.6`, `dx = dy = 1/120`, `18.5` cells per `lambda_0`), widening `rx_monitor` to `y in [0.14, 1.46]` and `19` S11 probes to `y in [0.18, 1.42]`, and centering the full `[y_src, y_pec_rx]` lateral span around `y_mid = 0.80` in `make_oblique_beam` so both front-face and bare-PEC reflections clear both PMLs by `>= 0.19 L` at `45 deg`.
- **Subwavelength mirror-symmetric periodic unit cell (`--r-min`, `--skin-cells`, `--no-mirror-sym`):** Increased tiling to `16` tiles (`ny_tile = 12`, unit-cell pitch `P_y = 0.100 L = 0.650 lambda_0`), enforced exact `y`-mirror symmetry (`raw_sym = 0.5 * (raw + flip_y(raw))`) inside each tile for guaranteed `+/-theta` equivalence without blazed-grating tilt, set `r_min = 1.8` cells (`0.098 lambda_0`), and thinned the flush outer aerodynamic fairing skin to `2` cells nominal (`0.108 lambda_0`; `1` eroded, `3` dilated).
- **Dual-pol wide-angle training & audit:** Added `TE 45 deg` (`cases[4]`) as an 8th checkpointed adjoint branch (`TM 0/30/45 deg`, `TE 0/45 deg`, plus `eroded TM 0`, `dilated TM 0`, `eroded TM 45`) and across all 5 tolerance variants (`25` snapped full-wave evaluations).
- **Non-diluted `p=4` smooth-peak thermal penalty:** Replaced `dr::mean(exc^2)` with `10.0 * (sqrt(sum(exc^4) + eps^2) - eps) + 35.0 * sum(exc^2) / N_coat` — `C^2`-smooth, zero at `T <= 0.12`, and immune to air/PML dilution.
- **Plots (`graphs/v5_subwavelength_sym/`):** Updated `scripts/plot_results.py` for rectangular wide-aperture overlays, a 3-unit-cell high-magnification geometry zoom in panel 0 of `02_study3_layers_fields.png`, and automatic `TE 45 deg` plotting (leaving `v1`/`v2`/`v3`/`v4` directories untouched).

### Local run results (`--study 3 --nx 120 --ny 192 --tiles 16 --r-min 1.8 --skin-cells 2 --steps 560 --seg 20 --epochs 70`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~4 min 30 s.
- Bare-PEC calibration verification (`E_pec(tm0/30/45, te0/45)`): `0.0084 / 0.0074 / 0.0060 / 0.0085 / 0.0061` (walk-off eliminated; `ep=0` started physically positive on all 5 cases: `A = 0.606 / 0.459 / 0.077 / 0.596 / 0.617`).
- Resource telemetry (`23,040` cells x `560` steps x `8` branches x `70` epochs):
  - `VRAM: exigence=0.0 MiB, jit_peak=106.3 MiB, free=4172.4/5795.3 MiB`
  - `RAM: rss=236.3 MiB, exigence=128.7 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=48.52 MiB`
- Emergent 3-material graded aerodynamic stack (discovered from unbiased 25/25/25/25 init, `disc = 0.0002`, zero snapping drop):
  - Layer 0 (`0.36-0.42`, front skin): `PTFE_Foam` (`p = 1.0000`, fill `92.8%`) — smooth low-index radome fairing (`eps_r = 2.0, sigma = 0.4`).
  - Layer 1 (`0.42-0.48`, interior): `Carbon_Epoxy` (`p = 0.9996`, fill `40.4%`) — symmetric cellular honeycomb matching cavities.
  - Layer 2 (`0.48-0.54`, interior): `Carbon_Epoxy` (`p = 1.0000`, fill `50.7%`) — distributed intermediate absorber (`eps_r = 3.6, sigma = 7.5`).
  - Layer 3 (`0.54-0.60`, PEC-bonded): `Ferrite_Rubber` (`p = 1.0000`, fill `45.6%`) — castellated high-loss backstop pillars (`eps_r = 9.0, sigma = 34.0`) bonded directly against the `T = 0` PEC heat sink.
  - `04_study3_layer_evolution.png` captured mid-run multi-physics switching: `Ferrite_Rubber` led Layers 1 and 2 through `ep 35` (`p ~ 0.48 / 0.40`), then flipped cleanly to `Carbon_Epoxy` (`ep 40-52`) once the mass cap and smooth-peak thermal penalty engaged, leaving `Ferrite_Rubber` strictly in Layer 3 on the metal sink.
- Convergence & manufacturing metrics:
  - Loss dropped monotonically `0.8416 -> 0.3167` with zero binarization rebound (`grayness`: `0.9142 -> 0.0353`, `disc`: `0.7500 -> 0.0002`).
  - `vol_frac = 0.5706`, `areal_mass = 1.0440` (under `1.25` cap), `areal_cost = 1.0011`, `open_edges = 0`.
  - Worst-case `peak_temp` dropped to `0.1366` (`TM 30 deg`), with `TM 0 deg = 0.1209`, `TM 45 deg = 0.1195`, `TE 0 deg = 0.1266`, `TE 45 deg = 0.1083` — pinning thermal rise right onto the `0.12` limit across all 5 cases.
- Strictly-snapped discrete-material spectral `S11` & 25-case tolerance audit (`study3_s11_probes.csv`, `study3_tolerance_audit.csv`):
  - `S11 < 0 dB` everywhere across the entire `0.5-1.6 f0` band for all 5 angles/polarizations (grating-lobe positive spike completely eliminated).
  - `TM 0 deg`: nominal `91.7%` (`S11` min `-20.57 dB`, `-9.67 dB` at `f0`, max `-8.99 dB`), eroded `89.1%`, dilated `93.1%`, `mat -10%` `90.2%`, `mat +10%` `91.9%`.
  - `TM 30 deg`: nominal `88.4%` (`S11` min `-15.06 dB`, `-9.38 dB` at `f0`, max `-7.73 dB`), eroded `86.9%`, dilated `88.7%`, `mat -10%` `88.5%`, `mat +10%` `87.9%`.
  - `TM 45 deg`: nominal `71.8%` (`S11` min `-7.52 dB`, `-5.17 dB` at `f0`, max `-3.51 dB`), eroded `70.2%` (`-1.5%` drop), dilated `69.1%`, `mat -10%` `73.6%`, `mat +10%` `69.9%`.
  - `TE 0 deg`: nominal `84.2%` (`S11` min `-20.03 dB` at `1.11 f0`, narrow cavity peak `-4.05 dB` at `0.98 f0`), eroded `78.5%`, dilated `87.0%`, `mat -10%` `82.7%`, `mat +10%` `85.1%`.
  - `TE 45 deg`: nominal `78.8%` (`S11` min `-10.73 dB`, `-8.76 dB` at `f0`), eroded `76.2%`, dilated `85.1%`, `mat -10%` `78.3%`, `mat +10%` `78.9%`.

### Open observations / items for next iteration (v6)
1. **Structural birefringence on `TE 0 deg` near `f0` (`-4.05 dB` dip in absorption):** The straight horizontal `Carbon_Epoxy` honeycomb walls in Layers 1–2 give strong `TM` (`E_z` parallel to walls) matching (`91.7%`) but create a narrow impedance mismatch around `0.98 f0` for `TE 0 deg` (`E_y` perpendicular to walls, `84.2%`). Adding a `TE 30 deg` branch or tuning the smooth-max `robust_alpha` / increasing coating thickness slightly (`0.24 L -> 0.30 L`, `5` plies) can flatten the `TE 0 deg` cavity ripple and push `TM 45 deg` past `85%`.
2. **Real-world physical frequency/material mapping or 3D unit-cell step:** With `23k` cells using only `106 MiB` VRAM (`< 2%` of the 6 GiB GPU) and `236 MiB` RAM, the next practical leap can either calibrate the catalog directly to physical X-band (`8-12 GHz`) complex permittivity/permeability datasheets (`mm`, `W/mK`, `kg/m^2`, `$/m^2`) or prototype a periodic 3D single-unit-cell (`Bloch/Floquet`) metasurface tile where `TM` and `TE` unify into true 3D polarization-independent (`C4`-symmetric) geometry.


---

## 2026-11-30 — Entry 7: v6 void-free aero-thermal + magnetic Curie-coupled metasurface

### Motivation (high-speed control surfaces & sealed air-pocket failure modes)
1. **Ferrite Curie collapse & polymer limits:** In `v5`, `Ferrite_Rubber` (`T_C ~ 200 C`, elastomer limit `~210 C`) sat in the hottest band next to the PEC, while `v5` assumed temperature-independent material properties (`mu_r = 1`), zero external aerodynamic skin heating, and a single shared thermal cap. On a supersonic control surface in hot weather, aerodynamic stagnation heating pushes the outer plies past both polymer glass-transition limits and ferrite Curie points.
2. **Eliminating sealed air pockets:** Hermetically trapped internal air cavities suffer thermal gas expansion + altitude depressurization burst pressure (`~180-200 kPa` at `300 C` + high altitude), moisture ingestion/steam blistering, and poor aerodynamic shear transfer. Real aerospace radar-absorbing structures replace trapped air voids with a solid co-sintered low-index syntactic ceramic foam core.

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- **Void-free monolithic composite (`Porous_SiO2_Core`):** Replaced empty internal air pockets (`rho = 0` inside `x in [0.36, 0.60]`) with a solid syntactic ceramic core matrix (`eps_r = 1.45, sigma = 0, mu_r = 1, kappa = 6e-4, mass = 0.45, cost = 0.70, T_max = 950 C`) included honestly in areal mass/cost and exported as its own PBR mesh group `core_Porous_SiO2`.
- **Two-way magnetic Curie Yee steppers (`step_coupled_tm/te_magnetic_thermal`):** Added true magnetic permeability `mu_r(T)` and magnetic loss `sigma_m(T)` + magnetic heating `sigma_m |H|^2` (scaled to physical `deg C`) with smooth Curie roll-off `m_ferro(T) = 1 / (1 + exp((T - 200 C) / 18 C))` driven live by `T_phys = T_aero + dT_EM` (using `t_aero_cc + dr::detach(T)` inside `curie_m` to avoid cyclic AD blowup across segments while preserving exact `dL/dT_aero` and live forward two-way coupling).
- **Differentiable 2D steady-state aerodynamic thermal soak (`tile_stag` + `solve_linear_adjoint` IFT):** Solves `-div(kappa * grad u) + (h_aero/dx) 1_front u + pin_bc u = (h_aero/dx) 1_front` on the periodic staggered unit cell (`aero_inner_fx = coat_win_tile`, zero air leakage for any `nx`), scaling linearly to both hot Mach 2.5 control-surface conditions (`--t-rec 310 --t-back 160 --h-aero 0.025`) and cool subsonic cruise (`45 C / 25 C`).
- **Aerospace catalog + per-material expected service-temp ceiling:**
  - `Quartz_Polyimide`: `eps_r=2.3, sig_e=0.3, kap=9e-4, mass=1.1, cost=1.2, T_max=300 C`
  - `Carbon_BMI`: `eps_r=3.8, sig_e=8.0, kap=1.8e-3, mass=1.5, cost=1.4, T_max=230 C`
  - `SiC_CMC`: `eps_r=5.8, sig_e=15.0, kap=5.0e-3, mass=2.5, cost=2.8, T_max=1200 C`
  - `NiZn_Ferrite`: `eps_r=7.5, sig_e=2.5, mu_r=3.2, sig_m=20.0, kap=1.2e-3, mass=4.2, cost=4.0, T_max=210 C, T_curie=200 C`
  - Enforced scale-invariant coating-normalized `p=4` RMS + `p=2` mean expected violation `rho * sum_k w_k max(0, T_phys - T_max_k) / 50 C` across 9 dual-regime adjoint branches (5 hot angles/pols + 1 cool `TM 0 deg` + 3 hot tolerance branches).
- **Flight-envelope Curie sweep (`study3_thermal_sweep.csv` -> `05_study3_curie_thermal_sweep.png`):** Sweeps `T_rec = 25 -> 370 C` comparing `v6_optimized` against a `ferrite_control` stack (`[Quartz | Carbon | NiZn_Ferrite | NiZn_Ferrite]`) on the same geometry; saved figures to `graphs/v6_hot_aerothermal_curie/` (`v1`–`v5` untouched).

### Bugs caught & fixed during v6 development
1. Initial un-normalized `sqrt(sum(e^4))` over `~2,500` aerodynamically heated cells scaled ~50x above EM loss (`loss = 37.3`), forcing fill to `96%` during warm-`tau` epochs; normalizing by `inv_full_coat_cells` fixed balance immediately (`loss 1.89 -> 0.36`, `vol = 0.553`).
2. `aero_inner_fx` coordinate check (`fx_x > kCoatMinX + 0.25*dx`) leaked heat into air at `nx = 96` (`35/96 = 0.3646 > 0.3626`); setting `aero_inner_fx = coat_win_tile` with exact `min_x` front-cell detection made conduction strictly resolution-independent.
3. Un-detached `T` inside `curie_m(t_aero + T)` with `--seg 30` caused cyclic EM<->thermal AD graph blowup (~35 s/epoch); `t_aero_cc + dr::detach(T)` + `--seg 15` restored ~4 s/epoch (~5 min total).

### Local run results (`--study 3 --nx 96 --ny 160 --tiles 16 --r-min 1.6 --skin-cells 2 --steps 450 --seg 15 --epochs 60 --t-rec 310 --t-back 160 --mass-limit 1.55`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~5 min 10 s.
- Resource telemetry (`15,360` cells x `450` steps x `9` branches x `60` epochs):
  - `VRAM: exigence=0.0 MiB, jit_peak=57.3 MiB, free=4890.1/5795.3 MiB`
  - `RAM: rss=276.2 MiB, exigence=168.7 MiB, host_ckpt=0.0 MiB`
  - `IO: queue=0.0 MiB, written=32.29 MiB`
- Emergent void-free supersonic stealth stack (unbiased init, `disc = 0.0003`, zero snapping penalty, `open_edges = 0`):
  - Layer 0 (`0.36-0.42`, front skin): `Quartz_Polyimide` (`p = 0.9995`, fill `90.0%`, peak `287.1 C < 300 C`).
  - Layer 1 (`0.42-0.48`, thermal/impedance spacer): `100%` solid `Porous_SiO2_Core` (`fill = 0.04%` active material, peak `250.5 C < 950 C`) — self-discovered solid low-index thermal barrier and quarter-wave spacer with zero air pockets.
  - Layer 2 (`0.48-0.54`, corrugated core): `SiC_CMC` (`p = 1.0000`, fill `40.2%`, peak `202.6 C < 1200 C`) — mirror-symmetric sinusoidal ceramic ribs embedded in `Porous_SiO2_Core`.
  - Layer 3 (`0.54-0.60`, PEC-bonded): `SiC_CMC` (`p = 1.0000`, fill `96.6%`, peak `187.5 C < 1200 C`) — high-`kappa` ceramic base draining heat directly into the `160 C` spar.
  - Both `NiZn_Ferrite` (`T_C = 200 C`) and `Carbon_BMI` (`T_max = 230 C`) were completely rejected (`p < 5e-5`).
- Metrics & strictly-snapped 25-case hot Mach 2.5 audit (`study3_tolerance_audit.csv`, `study3_s11_probes.csv`):
  - Monotonic loss `1.8893 -> 0.3589`, `grayness = 0.0254` (crispest yet), `vol_frac = 0.5526`, `areal_mass = 1.309` (under `1.55` cap including solid core), `areal_cost = 1.547`, `viol = 0.0 C` across the entire `25-310 C` flight envelope!
  - `TM 0 deg`: **`89.8%`** hot & **`89.8%`** cool (`0.00%` thermal drift; `S11 = -20.56 dB` at `f0`, min `-21.67 dB`; eroded `89.0%`, dilated `89.9%`, `mat +/-10%` `88.4-90.1%`).
  - `TM 30 deg`: **`81.5%`** (`S11 = -14.00 dB` at `f0`, min `-14.43 dB`; eroded `83.0%`, dilated `82.4%`).
  - `TM 45 deg`: **`59.3%`** (`S11 = -5.77 dB` at `f0`, min `-6.71 dB`; eroded `66.1%`, dilated `60.8%`).
  - `TE 0 deg`: **`79.8%`** (`S11 = -8.92 dB` at `f0` — +4.8 dB better than `v5`'s `-4.1 dB` dip at `f0`; min `-16.80 dB`; eroded `74.7%`, dilated `82.4%`).
  - `TE 45 deg`: **`88.0%`** (up +9.2 pts vs `v5`; `S11 = -11.75 dB` at `f0`, min `-13.33 dB`; eroded `85.5%`, dilated `89.6%`).
- Flight-envelope Curie sweep (`25 -> 370 C`, `study3_thermal_sweep.csv`):
  - `v6_optimized`: exact flat `89.8%` (`TM 0`) / `59.3%` (`TM 45`) and `0.0 C` violation across `25-310 C`, only exceeding `Quartz_Polyimide`'s `300 C` skin limit at extreme `370 C` (`+42.4 C`).
  - `ferrite_control`: remaining magnetic order plunged from `99.9%` (`25 C`) -> `82.0%` (`200 C`) -> `46.0%` (`250 C`) -> `13.6%` (`310 C`) -> `2.6%` (`370 C`), with binder/service-temp violations of `+22.7 C` at `310 C` and `+53.8 C` at `370 C` (note: on this thick `0.78 lambda_0` corrugated geometry, `NiZn_Ferrite`'s residual `sigma_e = 2.5` + cooled `160 C` spar masked the raw `TM 0` absorption drop even as `86%` of magnetic order collapsed and the elastomer overheated; a thin pure-magnetic ferrite tile with `sigma_e ~ 0.1` or an uncooled `> 220 C` spar loses RF absorption directly alongside binder failure).

### Open observations / items for next iteration (v7)
1. **Mach 3+ (`> 350 C`) all-ceramic outer skin:** Replacing `Quartz_Polyimide` (`300 C`) with a sintered ceramic radome skin (e.g. `Porous_Si3N4`, `T_max = 1400 C`) removes even the `370 C` outer-skin ceiling.
2. **`TM 45 deg` tradeoff with void-free core:** Solid `Porous_SiO2_Core` (`eps_r = 1.45`) + `Quartz_Polyimide` (`eps_r = 2.3`) adds front s-pol Fresnel reflection at `45 deg` (`59.3%` vs `71.8%` in air-cavity `v5`); grading Layer 0 with a lower-index outer ceramic aerogel/quartz-cloth (`eps_r ~ 1.6-1.8`) or moving to a 5-ply / 3D Bloch unit cell can recover oblique `TM 45 deg` absorption without reintroducing sealed air pockets.


---

## 2026-11-30 — Entry 8: v7 multi-octave 5-ply all-ceramic broadband stack & high-amplitude HPM audit

### Motivation (fixing v6's 300 C polymer cap & extending to >3:1 frequency band)
- In `v6`, `Quartz_Polyimide` (`T_max = 300 C`) reached its service ceiling above `T_rec = 310 C` (`+42.4 C` violation at `370 C`), and single-carrier excitation (`kPulseWidth = 0.045`) allowed reflection to rise below `0.70 f0`.
- `v7` expands the coating to a 5-ply (`0.30 L ~ 1.95 lambda_0`) void-free ceramic/hybrid cascade optimized under a flat **dual-carrier multi-octave broadband pulse (`0.48-1.55 f0`, >3.2:1 frequency span — e.g., simultaneous C/X/Ku band)** at **Mach 3.2 (`T_rec = 420 C, T_back = 210 C`)**, plus a `0.25x-9x` high-power radar amplitude stress audit.

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Added configurable coating depth (`--coat-min`, `--coat-max`, used `0.34..0.64` = `0.30 L`, `5` fixed-thickness plies of `0.06 L` each), `--broadband` dual-carrier excitation (`f_lo = 4.55, f_hi = 8.45`), and `--cost-weight` (kept light at `0.015` as a dimensionless processing-complexity placeholder — zero invented dollar prices).
- Upgraded the void-free catalog (`Porous_SiO2_Core` solid matrix `eps_r = 1.45, T_max = 950 C, CTE = 0.55 ppm/K`) to **5 materials** with textbook-grounded thermal/CTE properties:
  - `Porous_Si3N4`: `eps_r=1.95, sig=0.25, kap=1.6e-3, mass=1.25, T_max=1200 C, CTE=3.2 ppm/K`
  - `Quartz_Polyimide`: `eps_r=2.30, sig=0.30, kap=9.0e-4, mass=1.10, T_max=300 C, CTE=6.5 ppm/K`
  - `SiC_f_SiO2`: `eps_r=3.60, sig=7.50, kap=2.8e-3, mass=1.85, T_max=1150 C, CTE=2.8 ppm/K`
  - `SiC_CMC`: `eps_r=5.80, sig=16.0, kap=5.0e-3, mass=2.50, T_max=1350 C, CTE=4.2 ppm/K`
  - `NiZn_Ferrite`: `eps_r=7.50, sig=2.50, mu=3.2, sigm=20.0, kap=1.2e-3, mass=4.20, T_max=210 C, T_C=200 C, CTE=8.5 ppm/K`
- Extended thermal sweep (`study3_thermal_sweep.csv`) to `25-450 C` and added **high-amplitude radar stress audit** (`study3_amplitude_audit.csv` -> `06_study3_amplitude_audit.png`) testing `amp = 0.5x, 1.0x, 2.0x, 3.0x` (`0.25x-9x` incident power density) on both `v7` hot (`420 C`) and `ferrite_control` near `T_C` (`180 C`); saved versioned plots to `graphs/v7_broadband_allceramic/` (`v1`–`v6` untouched).

### Local run results (`--study 3 --nx 96 --ny 160 --tiles 16 --layers 5 --coat-min 0.34 --coat-max 0.64 --r-min 1.6 --skin-cells 2 --broadband --steps 480 --seg 16 --epochs 60 --t-rec 420 --t-back 210 --mass-limit 1.60 --cost-weight 0.015`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~6 min 10 s.
- Resource telemetry: `VRAM: exigence=141.9 MiB, jit_peak=59.2 MiB`, `RAM: rss=286.2 MiB`, `IO: written=36.79 MiB`.
- Emergent 5-ply all-ceramic void-free broadband cascade (unbiased 20% uniform init, `disc = 0.0023`, `grayness = 0.0236` — crispest binary design yet, `open_edges = 0`):
  - Layer 0 (`0.34-0.40`, front fairing): `Porous_Si3N4` (`p = 0.9979`, fill `40.0%` = `2`-cell solid fairing over solid `Porous_SiO2_Core`, peak `391.8 C < 1200 C`).
  - Layer 1 (`0.40-0.46`, matching spacer): `100%` solid `Porous_SiO2_Core` (fill `0.00%` active, peak `341.6 C < 950 C`).
  - Layer 2 (`0.46-0.52`, transition cones): `SiC_f_SiO2` (`p = 0.9988`, fill `34.6%`, peak `277.6 C < 1150 C`) — rounded symmetric intermediate ceramic cones embedded in `SiO2` core.
  - Layer 3 (`0.52-0.58`, absorber): `SiC_CMC` (`p = 1.0000`, fill `91.2%`, peak `255.3 C < 1350 C`).
  - Layer 4 (`0.58-0.64`, PEC-bonded): `SiC_CMC` (`p = 1.0000`, fill `100.0%`, peak `243.9 C < 1350 C`) — full-contact high-`kappa` ceramic base draining heat into the `210 C` metal spar.
  - Both `Quartz_Polyimide` (`300 C`) and `NiZn_Ferrite` (`200/210 C`) were completely eliminated (`p < 1e-8`).
- Broadband convergence & 25-case Mach 3.2 audit (`study3_tolerance_audit.csv`, `study3_s11_probes.csv`, `0.50-1.50 f0` 3:1 band):
  - Loss dropped monotonically `3.7515 -> 0.3678`, `vol_frac = 0.5196`, `areal_mass = 1.378` (well under `1.60` cap including solid core), `viol = 0.0 C` all the way from `25 C` to `450 C`!
  - `TM 0 deg`: `89.0%` hot & `89.0%` cool (`0.00%` thermal drift; `S11` min `-18.56 dB`, `64.3%` of the 3:1 band `<= -10 dB`, staying `-6.6` to `-18.6 dB` from `0.48 f0` to `1.60 f0`).
  - `TM 30 deg`: `83.7%` nominal (`87.1%` eroded; `S11` min `-11.04 dB`, `-6.0` to `-11.0 dB` across full 3:1 band).
  - `TM 45 deg`: `52.8%` nominal, jumping to **`66.0%` on `eroded` (`1`-cell `Si3N4` skin = `0.068 lambda_0`)**!
  - `TE 0 deg`: `86.7%` (up `+6.9 pts` vs `v6`; `S11` min **`-23.65 dB`**, `54.8%` of 3:1 band `<= -10 dB`).
  - `TE 45 deg`: `86.3%` (`S11` min `-12.14 dB`, `50.0%` of 3:1 band `<= -10 dB`).
- High-amplitude HPM radar stress audit (`0.25x -> 9.0x` power, `study3_amplitude_audit.csv`):
  - `v7` all-ceramic at Mach 3.2 (`420 C`): exact linear absorption (`88.98%` / `52.82%` to 6 digits), quadratic Joule heating (`7.3 -> 29.1 -> 116.3 -> 261.7 C`, peak `485.9 C`), **`0.0 C` thermal violation even at `9x` radar power**!
  - `ferrite_control` near `T_C` (`180 C`): nonlinear self-demagnetization above `4x` power — radar heating (`+128.7 -> +165.4 C`) punched `NiZn_Ferrite` straight through `200 C` (`252.9 -> 282.1 C`, **`+72.1 C` thermal failure**), degrading `abs_tm0` (`89.7% -> 85.7%`), `abs_tm45` (`33.3% -> 27.1%`), and raising peak internal `|E|` by `+15%` (`4.24` vs `3.68`).

### Key takeaway feeding directly into v8
- `eroded` (`1`-cell `Porous_Si3N4` front skin, `0.068 lambda_0`) outperformed `nominal` (`2` cells, `0.135 lambda_0`) across almost every angle (`TM 0: 90.2%`, `TM 30: 87.1%`, `TM 45: 66.0%` [+13.2 pts!], `TE 45: 87.4%`) because the thicker `2`-cell `eps_r = 1.95` slab over `eps_r = 1.45` core created an extra front step-reflection at `TM 45 deg`. Using a `1`-cell ceramic outer skin (`--skin-cells 1`) AND explicitly training against directional **front-surface air-friction ablation** and **dynamic weather contamination (rainwater, seawater, dust, wet mud/soot)** is the exact target for `v8`.


---

## 2026-11-30 — Entry 9: v8 air-friction ablation & dynamic weather/fouling erosion robustness

### Motivation (applying v7's thin-skin finding + operational aerospace stress)
- `v7` revealed that a thinner `1`-cell (`0.068 lambda_0`) `Porous_Si3N4` rain/erosion skin over solid `Porous_SiO2_Core` jumped oblique `TM 45 deg` broadband absorption by `+13.2 pts` (`52.8% -> 66.0%`) by reducing front Fresnel step reflection.
- Real aerospace coatings also experience two distinct operational surface attacks: (1) directional **air-friction / particle ablation** stripping `1-3` cells (`0.068-0.203 lambda_0`) off the leading face over mission life, and (2) **dynamic weather and contamination films** (dry silica dust, wet mud/soot, continuous freshwater rain, conductive maritime seawater).
- `v8` trains directly against front-face ablation and surface rain contamination alongside Mach 3.2 broadband multi-angle stealth, then runs a full **40-case directional ablation + dynamic weather audit**.

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Extended `step_coupled_tm_magnetic_thermal`, `step_coupled_te_magnetic_thermal`, `eval_case_and_grad`, and `run_eval_detached` with optional front-surface film perturbations (`surf_eps_add`, `surf_sig_add`) and directional ablation masks (`coat_override`).
- Fixed `skin_ero_tile` to support `--skin-cells 1` cleanly (`max(0.0, skin_cells - 1.0)`), letting erosion actually test skin-loss without forcing a `0`-cell floor violation.
- Added `--weather-ablation` CLI flag:
  - Adds two live training branches alongside the 9 existing hot/cool/tolerance/angle branches: Branch 10 (2-cell front-ablated hot `TM 0 deg`, weight `0.10`) and Branch 11 (`0.15 mm` freshwater rain film cool `TM 0 deg`, weight `0.10`).
  - Exports a 40-case `study3_weather_ablation_audit.csv` spanning `clean` and `1, 2, 3`-cell front ablation (`0 -> 0.203 lambda_0` worn off) plus `dirty_dust`, `wet_rain`, `dirty_mud_soot`, and `wet_salt` across all 5 `(pol, angle)` probes.
- Added `07_study3_weather_ablation.png` to `scripts/plot_results.py` and rendered all 7 versioned `v8` plots to `graphs/v8_ablation_weather_erosion/` (`v1`–`v7` untouched).

### Local run results (`--study 3 --nx 96 --ny 160 --tiles 16 --layers 5 --coat-min 0.34 --coat-max 0.64 --r-min 1.6 --skin-cells 1 --broadband --weather-ablation --steps 480 --seg 16 --epochs 55 --t-rec 420 --t-back 210 --h-aero 0.025 --mass-limit 1.60 --cost-weight 0.015`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~6 min 40 s.
- Resource telemetry: `VRAM: exigence=26.7 MiB, jit_peak=61.6 MiB`, `RAM: rss=287.3 MiB`, `IO: written=36.65 MiB`.
- Converged 5-ply void-free all-ceramic stack (`loss 3.0689 -> 0.2931`, `disc = 0.0051`, `grayness = 0.0252`, `vol_frac = 0.5251`, `areal_mass = 1.419 <= 1.60`, `areal_cost = 1.814` [dimensionless placeholder], `Tpk = 391.9 C`, `viol = 0.0 C`, `open_edges = 0`):
  - Layer 0 (`0.34-0.40`): `Porous_Si3N4` (`p = 0.9919`, fill `20.0%` = `1`-cell front radome fairing over `Porous_SiO2_Core`, peak `391.8 C < 1200 C`).
  - Layer 1 (`0.40-0.46`): `100%` solid `Porous_SiO2_Core` (fill `0.00%` active, peak `334.3 C < 950 C`).
  - Layer 2 (`0.46-0.52`): `SiC_f_SiO2` (`p = 0.9988`, fill `45.2%` rounded symmetric cones — widened from `34.6%` in `v7` to carry absorption even if the front wears back, peak `273.1 C < 1150 C`).
  - Layer 3 (`0.52-0.58`): `SiC_CMC` (`p = 1.0000`, fill `99.8%`, peak `254.4 C < 1350 C`).
  - Layer 4 (`0.58-0.64`): `SiC_CMC` (`p = 1.0000`, fill `100.0%`, peak `243.7 C < 1350 C`).
- Broadband clean snapped performance across `0.50-1.50 f0` (`>3:1` band) vs `v7`:
  - `TM 0 deg`: **`90.0%`** hot & **`90.0%`** cool (`+1.0 pt`; `S11` min **`-22.95 dB`**, **`73.8%`** of 3:1 band `<= -10 dB`, max `-7.27 dB`; eroded `90.2%`, dilated `89.7%`, `+-10%` `88.2-92.5%`).
  - `TM 30 deg`: **`87.8%`** (`+4.1 pts`; `S11` min `-12.75 dB`, **`69.0%`** of 3:1 band `<= -10 dB`, `-9.94 dB` at `f0`; eroded `89.8%`, dilated `84.1%`).
  - `TM 45 deg`: **`65.6%`** (`+12.8 pts` vs `v7`; eroded `75.3%`, dilated `52.8%`).
  - `TE 0 deg`: **`88.0%`** (`+1.3 pts`; `S11` min **`-25.94 dB`**, **`66.7%`** of 3:1 band `<= -10 dB`; eroded `87.3%`, dilated `87.9%`).
  - `TE 45 deg`: **`86.8%`** (`+0.5 pts`; `S11` min `-13.16 dB`, `47.6%` of 3:1 band `<= -10 dB`; eroded `87.4%`, dilated `87.2%`).
- Thermal (`25-450 C`) and HPM (`0.25x-9x` power) audits: exact `0.0 C` violation across every thermal and HPM case (`Tpk = 485.5 C` at `9x` radar power, `abs_tm0 = 90.01%` invariant to 6 digits; `ferrite_control` failed by `+128.1 C` at `450 C` and `+72.4 C` at `9x` power).
- **Directional air-friction ablation (`study3_weather_ablation_audit.csv`, `0 -> 3` cells = `0 -> 0.203 lambda_0` stripped from front):**
  - `clean (0 cells)`: `TM0 90.0% / TM30 87.8% / TM45 65.6% / TE0 88.0% / TE45 86.8%` (`Tpk = 391.8 C`).
  - `abl_1cell (-0.068 lambda_0)`: `90.3% / 90.9% / 77.3% / 88.4% / 88.8%` (`Tpk = 383.1 C`).
  - `abl_2cell (-0.135 lambda_0)`: `90.2% / 91.3% / 79.0% / 88.2% / 89.7%` (`Tpk = 370.8 C`).
  - `abl_3cell (-0.203 lambda_0)`: `90.4% / 91.7% / 80.4% / 88.2% / 90.5%` (`Tpk = 358.5 C`).
  - **Self-grading ablation survival:** wearing off up to `0.203 lambda_0` (~6 mm at 10 GHz) of the front radome/spacer causes zero stealth collapse — oblique `TM 45 deg` actually *improves* by `+14.8 pts` (`65.6% -> 80.4%`) as the higher-index `Porous_Si3N4` (`eps_r = 1.95`) rain shield wears back to the lower-index `Porous_SiO2_Core` (`eps_r = 1.45`) while the protected `SiC_f_SiO2` / `SiC_CMC` absorber core underneath stays untouched.
- **Dynamic weather & fouling audit (honest Fresnel physics on continuous surface films):**
  - `dirty_dust` (`0.5 mm` dry silica): `TM0 89.3% / TM30 83.4% / TM45 49.6% / TE0 87.1% / TE45 83.9%` (minimal normal-incidence impact).
  - `dirty_mud_soot` (`0.4 mm` wet mud+soot): `TM0 81.3% / TM30 62.6% / TM45 -0.8% / TE0 79.6% / TE45 82.3%`.
  - `wet_rain` (`0.15 mm` continuous freshwater sheet): `TM0 75.3% / TM30 50.8% / TM45 -21.7% / TE0 74.2% / TE45 79.6%`.
  - `wet_salt` (`0.20 mm` conductive maritime seawater): `TM0 69.6% / TM30 41.4% / TM45 -34.9% / TE0 69.7% / TE45 76.0%`.
  - **Honest physics diagnosis:** No subsurface absorber can stop a continuous external sheet of high-permittivity conductive saltwater (`eps_r ~ 70, sigma ~ 4-5 S/m`) from acting as a front Fresnel mirror before the wave ever enters the coating (`R > 1` slightly at `TM 45 deg` because front-face specular reflection at `x = 0.33` undergoes less 2D `1/r` spreading than the bare-PEC reference at `x = 0.64`). Notably, p-polarized `TE 45 deg` still transmits via Brewster coupling and absorbs `76.0-82.3%` even under wet seawater/mud. Operationally, wet-film stealth protection requires a superhydrophobic/oleophobic ceramic topcoat (beading liquid into subwavelength droplets sheared off by airflow so no continuous conductive sheet forms).

### Key items for final capstone iteration (v9)
1. **Atmospheric altitude layers (`0-42 km` US Standard Atmosphere) & high-altitude collisional plasma sheath:** Model altitude-dependent ambient temperature, pressure, air density, convective aero-heating (`M = 0.8 -> 4.5`), and an exact ADE-FDTD Drude collisional plasma boundary layer (`omega_p, nu_c`) ahead of the coating to capture stratospheric ionization absorption vs overdense reflection blackout.
2. **Right-end PEC backplate adhesion & CTE compatibility:** Quantify thermo-elastic mismatch strain, shear-lag bond stress, and thermal service margins of the ceramic back layer (`SiC_CMC`, `CTE = 4.2 ppm/K`) bonded to four real aerospace PEC backplate candidates (`Al 7075-T6`, `Ti-6Al-4V`, `Inconel 718`, `Metallized C/SiC`) and co-optimize inter-ply + backplate CTE compatibility in `v9`.


---

## 2026-11-30 — Entry 10: v9 atmospheric altitude layers (0-42 km), ADE-FDTD Drude plasma sheath & right-end PEC metal adhesion co-design

### Motivation (completing the practical aerospace envelope)
- `v7`–`v8` solved broadband `>3:1` ceramic stealth, high-power radar linearity (`9x` power), thermal/Curie survival (`0 C` violation to `450 C`), and directional front-face ablation survival (`65.6% -> 80.4%` at `TM 45 deg`).
- Three real-world aerospace physics questions remained:
  1. **Atmospheric altitude layers & pressure (`0-42 km`, US Standard Atmosphere 1976):** how ambient pressure drop (`101.3 -> 0.21 kPa`), air density thinning (`1.000 -> 0.00235`), vacuum burst differential (`0 -> 101.1 kPa`), and Mach `0.8 -> 4.8` convective aero-heating affect coating performance and survival.
  2. **High-altitude shock/boundary-layer ionization:** how a dispersive collisional Drude plasma sheath ahead of the coating shifts radar reflection from collisional damping (`25 km`) to Snell critical-angle oblique reflection and overdense blackout (`42 km`).
  3. **Right-end PEC backplate adhesion & CTE compatibility:** `v8`'s `SiC_CMC` back ply (`CTE = 4.2 ppm/K`) has a `4.4 ppm/K` mismatch to `Ti-6Al-4V` (`8.6 ppm/K`) and an `8.8 ppm/K` mismatch to `Inconel 718` (`13.0 ppm/K`). `v9` adds a verified high-temp CTE-transition ceramic (`Al2O3_SiC`, `CTE = 7.4 ppm/K`) and differentiable PEC-bondline + inter-ply CTE compatibility regularization, then audits all 4 aerospace PEC substrates (`Al 7075-T6`, `Ti-6Al-4V`, `Inconel 718`, `Metallized C/SiC`).

### Changes made (`src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`)
- Added **exact leapfrog-trapezoidal ADE-FDTD Drude collisional plasma current** (`Jpz` on `V` for TM; `Jpx` on `FY`, `Jpy` on `FX` for TE) via `make_tm_plasma_schema` / `make_te_plasma_schema`, driven on a smooth `4`-cell (`~0.27 lambda_0`) shock/boundary-layer sheath profile strictly upstream of `coat_min_x` (peaks `1.5` cells off the wall, drops at cooled wall due to surface recombination, tapers cleanly to freestream vacuum).
- Added exact **US Standard Atmosphere 1976** helper (`isa_standard_atmosphere(alt_km)`, `0-47 km` across Troposphere, Lower/Upper Stratosphere, Stratopause), turbulent recovery temperature `aero_recovery_temp_c(t_atm, mach)`, and altitude-density-scaled aero-thermal Robin solver `solve_aero_u1_h(kap_tile, h_alt)`.
- Expanded the void-free ceramic/hybrid catalog to **6 materials** by adding **`Al2O3_SiC`** (`eps_r = 7.2, sig = 14.0, kappa = 4.2e-3, mass = 3.40, cost_index = 2.8 [placeholder], T_max = 1300 C, CTE = 7.4 ppm/K`).
- Added CLI flags `--plasma-robust` (Branch 12: stratospheric `25 km, M=3.5` plasma `fp/f0=0.35, nu/w0=0.20` at `TM 0 deg`), `--target-pec-cte` (`8.6 ppm/K` for `Ti-6Al-4V`), and `--cte-weight` (differentiable PEC-bondline + adjacent inter-ply CTE grading loss).
- Exported two new physics audits (`study3_atmosphere_plasma_audit.csv`, `study3_pec_adhesion_audit.csv`) and added 3-panel `08_study3_atmosphere_plasma_pec.png` to `scripts/plot_results.py`, saving all 8 versioned figures to `graphs/v9_altitude_plasma_pec_bond/` (`v1`–`v8` untouched).

### Local run results (`--study 3 --nx 96 --ny 160 --tiles 16 --layers 5 --coat-min 0.34 --coat-max 0.64 --r-min 1.6 --skin-cells 1 --broadband --weather-ablation --plasma-robust --target-pec-cte 8.6 --cte-weight 0.045 --steps 480 --seg 16 --epochs 55 --t-rec 432 --t-back 210 --h-aero 0.025 --mass-limit 1.68 --cost-weight 0.015`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~7 min 15 s.
- Resource telemetry: `VRAM: exigence=122.2 MiB, jit_peak=71.3 MiB`, `RAM: rss=320.5 MiB`, `IO: written=40.08 MiB`.
- **Emergent 5-ply graded-index & graded-CTE all-ceramic stack** (`loss 2.5744 -> 0.2938`, `disc = 0.0063`, `grayness = 0.0313`, `vol_frac = 0.5039`, `areal_mass = 1.5459 <= 1.68` [even below v6's 1.55!], `areal_cost = 1.739` [dimensionless placeholder, lower than v8's 1.814], `Tpk = 403.1 C`, `viol = 0.0 C`, `open_edges = 0`):
  - Layer 0 (`0.34-0.40`, rain/erosion fairing): **`Porous_Si3N4`** (`p = 0.9950`, fill `20.0%` = `1`-cell skin, `eps_r = 1.95`, `CTE = 3.2 ppm/K`, peak `403.0 C < 1200 C`).
  - Layer 1 (`0.40-0.46`, matching spacer): `100%` solid **`Porous_SiO2_Core`** (fill `0.00%` active, `eps_r = 1.45`, peak `343.8 C < 950 C` — zero trapped air pockets, immune to `101.1 kPa` high-altitude vacuum burst!).
  - Layer 2 (`0.46-0.52`, transition cones): **`SiC_f_SiO2`** (`p = 0.9996`, fill `38.3%` rounded symmetric cones, `eps_r = 3.60`, `CTE = 2.8 ppm/K`, peak `278.8 C < 1150 C`).
  - Layer 3 (`0.52-0.58`, primary absorber): **`SiC_CMC`** (`p = 0.9997`, fill `96.8%`, `eps_r = 5.80`, `CTE = 4.2 ppm/K`, peak `257.7 C < 1350 C`).
  - Layer 4 (`0.58-0.64`, right-end PEC bondline): **`Al2O3_SiC`** (`p = 1.0000`, fill `100.0%`, `eps_r = 7.20`, `CTE = 7.4 ppm/K`, peak `246.6 C < 1300 C`) — autonomously discovered BOTH a smoother monotonic impedance ramp (`1.95 -> 1.45 -> 3.60 -> 5.80 -> 7.20 -> PEC`) AND a ceramic-to-titanium CTE bridge (`4.2 -> 7.4 -> 8.6 ppm/K`)!
- **Best clean broadband `0.50-1.50 f0` (`>3:1` band) performance of the entire `v1`-`v9` series:**
  - `TM 0 deg`: **`91.7%`** hot & cool (`+1.7 pts` vs `v8`; `S11` min **`-23.48 dB`**, **`81.0%`** of full 3:1 band `<= -10 dB`, max `-7.25 dB`; eroded `90.7%`, dilated `91.2%`, `+-10%` `87.7-93.9%`).
  - `TM 30 deg`: **`88.5%`** (`+0.7 pts` vs `v8`; `S11` min `-12.70 dB`, **`76.2%`** of 3:1 band `<= -10 dB`; eroded `90.2%`).
  - `TM 45 deg`: **`66.4%`** (`+0.8 pts` vs `v8`, `+13.6 pts` vs `v7`; eroded `75.9%`, ablated 3-cell **`81.2%`**!).
  - `TE 0 deg`: **`87.4%`** (`S11` min **`-22.93 dB`**, `-12.78 dB` at `f0`, **`69.0%`** of 3:1 band `<= -10 dB`).
  - `TE 45 deg`: **`87.6%`** (`+0.8 pts` vs `v8`; `S11` min `-13.11 dB`, **`59.5%`** of 3:1 band `<= -10 dB`, `+11.9 pts` vs `v8`!).
- **Directional ablation, weather, thermal & HPM audits (all retained/improved vs v8):**
  - Front ablation (`0 -> 3` cells = `0 -> 0.203 lambda_0`): `TM 0` `91.7% -> 91.2%`, `TM 30` `88.5% -> 92.2%`, `TM 45` **`66.4% -> 81.2%`**, `TE 45` `87.6% -> 91.2%`.
  - HPM `9x` radar power at Mach 3.5 (`432 C`): exact `91.67%` invariance, `Tpk = 498.4 C`, **`0.0 C` violation** (`ferrite_control` failed by `+74.3 C` at `9x` power and `+128 C` at `450 C`).
- **US Standard Atmosphere (`0-42 km`) & Drude Plasma Sheath audit (`study3_atmosphere_plasma_audit.csv`):**
  - `0 km` Sea-Level (`M 0.8`, `101.3 kPa`, `T_rec 48 C`): `TM0 91.7% / TM45 66.4% / TE0 87.4%`, `Tpk = 66.2 C`, `viol = 0 C`.
  - `3 km` Troposphere (`M 1.6`, `70.1 kPa`, `T_rec 118 C`, `dP = 31.2 kPa`): `91.7% / 66.4% / 87.4%`, `Tpk = 115.0 C`, `viol = 0 C`.
  - `11 km` Tropopause (`M 2.4`, `22.6 kPa`, `T_rec 166 C`, `dP = 78.7 kPa`, `fp/f0 = 0.05`): `91.7% / 66.3% / 87.5%`, `Tpk = 161.1 C`, `viol = 0 C`.
  - `25 km` Stratosphere (`M 3.5`, `2.51 kPa`, `T_rec 432 C`, `dP = 98.8 kPa`, `fp/f0 = 0.35, nu/w0 = 0.20`): `TM0 91.0% / TM45 59.1% / TE0 88.3%` (collisional plasma slightly *boosted* `TE 0` by `+0.9 pts`!), `Tpk = 402.9 C`, `viol = 0 C`.
  - `42 km` Stratopause (`M 4.8`, `0.21 kPa`, `rho_rel = 0.00235`, `dP = 101.1 kPa`, `T_rec = 1036 C`, `h_aero = 0.0099`, `fp/f0 = 0.65, nu/w0 = 0.04`): thin rarefied air reduces convective flux so `Tpk = 837.5 C` (**still `0.0 C` violation** below `Porous_Si3N4`'s `1200 C` and `SiO2_Core`'s `950 C`!), while low-collision rarefied plasma cuts `TM 0` to `79.2%`, `TE 0` to `80.7%`, and bends oblique `TM 45` down to `22.2%` as `fp/f0 = 0.65` approaches the Snell `45 deg` total-internal-reflection threshold (`fp/f0 = sin(45 deg) = 0.707`).
  - **Plasma sweep (`fp/f0 = 0.0 -> 1.0`):** at `fp/f0 = 0.20` collisional (`25 km`), `TM 0` rises slightly (`91.67% -> 91.71%`) and `TE 0` rises (`87.4% -> 88.5%` at `fp/f0 = 0.40`) due to Drude collisional electron-neutral absorption; above `fp/f0 = 0.60`, rarefied (`nu/w0 = 0.04`) reflects much harder than collisional (`nu/w0 = 0.25`) — at `fp/f0 = 1.0`, `TM 0` drops to `67.6%` (collisional) vs `52.9%` (rarefied) while `TM 45` hits strong plasma-sheath specular reflection (`-24.6%` collisional / `-50.4%` rarefied — radar reflects off the ionized air sheath before reaching any coating!).
  - **High-altitude pressure rupture elimination:** solid void-free `Porous_SiO2_Core` experiences zero closed-cell internal gas expansion under `dP = 101.1 kPa` (~1 atm vacuum differential at `42 km`), eliminating the thermal-bubble / altitude-burst failure mode of `v5`'s hollow air pockets.
- **Right-end PEC backplate adhesion audit (`study3_pec_adhesion_audit.csv`, 1D Volkersen shear-lag model, `eta_lag = 3.0`, `nu = 0.30`):**
  - **`Ti-6Al-4V` (`8.6 ppm/K`, `T_max = 425 C`, `4.43 g/cm^3`, active Ti-ceramic braze `45 MPa`):**
    - `v8` `SiC_CMC` (`4.2 ppm/K`): `dCTE = 4.4 ppm/K` -> `24.1 MPa` (`SF = 1.87x`) at Mach 3.5 (`210 C`), `38.1 MPa` (`SF = 1.18x`, `MARGINAL`) at Mach 4.8 (`320 C`).
    - **`v9` `Al2O3_SiC` (`7.4 ppm/K`): `dCTE = 1.2 ppm/K` -> `6.58 MPa` (`SF = 6.84x`, `PASS` — 3.67x lower shear stress!) at Mach 3.5, and `10.4 MPa` (`SF = 4.33x`, `PASS`) even at Mach 4.8 (`320 C`)!**
  - **`Inconel 718` (`13.0 ppm/K`, `T_max = 650 C`, `8.19 g/cm^3`, Ni active braze `55 MPa`):**
    - `v8` `SiC_CMC`: `54.0 MPa` (`SF = 1.02x`, `MARGINAL`) at Mach 3.5, **`85.3 MPa` (`BOND_FAIL`)** at Mach 4.8!
    - **`v9` `Al2O3_SiC`: `34.4 MPa` (`SF = 1.60x`, `PASS`)** at Mach 3.5, `54.3 MPa` (`SF = 1.01x`, `MARGINAL`) at Mach 4.8 (needs graded TBC strain pad above `320 C` backplate soak).
  - **`Metallized C/SiC` (`3.0 ppm/K`, `T_max = 1200 C`, `2.10 g/cm^3`, co-sintered mesh `50 MPa`):**
    - Both pass at Mach 3.5 (`v9`: `28.9 MPa`, `SF = 1.73x`), while **`v8` `SiC_CMC` (`4.2 ppm/K`) is the ideal native match (`dCTE = 1.2 ppm/K`, `7.9 MPa`, `SF = 6.34x` at Mach 3.5 and `4.01x` at Mach 4.8)** for ultra-high-Mach all-composite airframes (`--target-pec-cte 3.0`)!
  - **`Al 7075-T6` (`23.6 ppm/K`, `T_max = 150 C`, `2.81 g/cm^3`, compliant silicone adhesive `22 MPa`):**
    - **`PASS` at subsonic/transonic (`0 km, T_back = 35 C`: `0.70 MPa`, `SF = 31.4x`)**, but **`THERMAL_FAIL` at Mach 3.5 (`210 C`, `-60 C` margin) and Mach 4.8 (`320 C`, `-170 C` margin)** — aluminum over-ages and silicone adhesives soften above `150-180 C`.

### Practical deployment blueprint (`v9` capstone takeaways)
- **Airframe-matched PEC bonding rule:**
  - Subsonic / transonic (`M <= 1.5`, `T_back <= 130 C`): bond `v9` to **`Al 7075-T6`** via compliant silicone RAM adhesive (`SF > 30x`).
  - Supersonic Mach `1.6-3.8` (`T_back <= 350 C`, primary envelope): bond `v9` (`Al2O3_SiC` base) to **`Ti-6Al-4V`** via active Ti-ceramic braze (`SF = 6.8x` at Mach 3.5, `4.3x` at Mach 4.8, zero thermal/Curie failure).
  - Extreme hypersonic (`M > 4.2`, `T_back > 425 C`): pair `SiC_CMC` base (`--target-pec-cte 3.0`) with **`Metallized C/SiC`** (`2.1 g/cm^3`, `1200 C`, `SF > 4x`) rather than heavy `Inconel 718` (`8.19 g/cm^3`).
- **Remaining physical boundaries (honest limits for future 3D / vendor-data phases):**
  1. Continuous conductive seawater/rain films still require a superhydrophobic/oleophobic ceramic topcoat (beading droplets before airflow shear prevents continuous Fresnel sheet reflection).
  2. Overdense plasma blackout (`fp/f0 > 0.71` oblique, `>= 1.0` normal) is an external ionized-air reflection wall — stealth above Mach 5 requires aerodynamic shock-weakening / electrophilic plasma quenchants alongside the RAM tile.
  3. Real vendor `$/m^2` pricing (currently tracked only as dimensionless `cost_index`) and full 3D Bloch-periodic dual-azimuth optimization remain open for when vendor economic quotes and 3D CAD integration are supplied.


---

## 2026-11-30 — Entry 11: v10.1.1 [Parent: v9 | Track .1: subsonic] — thin magnetic-elastomer coating, adhesive bondline & 4-tier benchmark suite

### Motivation (transitioning from generalized v1-v9 trunk to v{MAJOR}.{TRACK}.{ITER} specialization + rigorous benchmarking)
- `v1`–`v9` established the generalized multi-physics trunk, culminating in a `1.95 lambda_0` (`58.5 mm` @ 10 GHz, `90.4 kg/m^2`) all-ceramic coating surviving `0–42 km` and Mach `0.8–4.8`.
- However, benchmarking against the **Rozanov (2000) causality thickness–bandwidth limit** highlighted that one universal high-temperature ceramic stack is ~`4x` thicker and heavier than needed for subsonic atmospheric applications (`M <= 0.85`, `0–12 km`, `T <= 80 C`), where magnetic elastomers remain safely below their thermal/Curie ceilings and aluminum substrates (`Al 7075-T6`) can be joined with compliant elastomeric adhesives.
- `v10` introduces the shared specialization & benchmarking foundation (`src/profiles.hpp`, explicit finite-thickness adhesive/joining interlayer physics, radiative cooling support, dynamic dual-Curie roll-off for `NiZn_Ferrite` `200 C` vs `CIP_Silicone` `770 C`, and an automatic 4-baseline + Rozanov benchmark suite), and executes **Track `.1` Iteration 1 (`v10.1.1`)** targeting a thin `0.44 lambda_0` (`13.2 mm` @ 10 GHz) subsonic broadband coating on `Al 7075-T6` bonded via `0.45 mm` `RTV Silicone`.

### Changes made (`src/profiles.hpp`, `src/metasurface.hpp`, `src/main.cpp`, `scripts/plot_results.py`, `MATRIX.md`)
- Added `src/profiles.hpp` defining:
  - 4 named flight-regime presets (`--profile subsonic|transonic|supersonic|hypersonic`), selectable with full CLI override support and `--version-tag`.
  - Two regime-specific 6-material catalogs: `polymer_magnetic_catalog()` (`PTFE_Radome`, `Quartz_Polyimide`, `Carbon_Elastomer`, `SiC_f_SiO2`, `CIP_Silicone` [carbonyl iron powder silicone, `T_C = 770 C, T_max = 180 C`], `NiZn_Ferrite` [`T_C = 200 C`]) over `Syntactic_Foam_Core` (`eps_r = 1.30, rho = 0.25 g/cm^3`), alongside `ceramic_hightemp_catalog()` over `Porous_SiO2_Core` / `Porous_Al2O3_Core`.
  - 6-system adhesive/joining catalog (`rtv_silicone`, `polysulfide`, `toughened_epoxy`, `bmi_structural`, `active_ti_braze`, `cosinter_csic`) with finite physical thickness, permittivity, thermal conductivity, modulus, shear strength, and temperature ceilings.
- Extended `step_coupled_tm/te_magnetic_thermal` and `make_kap_tile` with:
  - Sub-cell homogenized finite-thickness bondline interlayer at the right PEC boundary (parallel effective permittivity/loss for dielectric glues; harmonic series thermal resistance for all adhesives; zero dielectric gap for electrically conductive metallic brazes).
  - Exact dual-Curie magnetic roll-off (`200 C` for `NiZn_Ferrite`, `770 C` for `CIP_Silicone`).
  - Frequency-scalable `eval_oblique_source(..., carrier_f0)` enabling high spatial resolution (`28 cells/lambda_0` at `f0 = 4.0, nx = 112`) inside thin `0.44 lambda_0` coatings without excessive timestep cost.
  - Stefan-Boltzmann linearized radiative cooling (`--rad-eps`) inside `solve_aero_u1_h` for high-temperature tracks.
- Added **Section 11 In-Solver 4-Baseline Benchmark & Rozanov Suite** (`study3_benchmark.csv`, `study3_benchmark_s11.csv`), **Section 12 6-Adhesive Bondline Audit** (`study3_bondline_audit.csv`), and run metadata export (`study3_meta.csv`).
- Updated `scripts/plot_results.py` to be metadata-driven (`f0`, `nx`, catalog names, core name, `mass_limit`) and added two new figures: `09_study3_benchmark_suite.png` (same-grid `S11` overlay, Rozanov + open commercial datasheet Pareto chart, and apples-to-apples scorecard) and `10_study3_bondline_adhesives.png` (6-adhesive RF, thermal & mechanical qualification). Saved all 10 plots to `graphs/v10_subsonic/v10.1.1_al7075_silicone_maritime/` (`v1`–`v9` untouched) and created `MATRIX.md`.

### Local run results (`--study 3 --profile subsonic --version-tag v10.1.1 --epochs 50 --out sandbox/initiatives/fractal-metasurfaces/outputs/v10_subsonic/v10.1.1_al7075_silicone_maritime`, CUDA/f64)
- Build: zero errors, zero warnings. Runtime: ~10 min.
- Resource telemetry: `VRAM: jit_peak=134.7 MiB`, `RAM: rss=305.4 MiB`, `IO: written=40.37 MiB`.
- **Converged thin 4-ply subsonic stack** (`d = 0.440 lambda_0 = 13.2 mm @ 10 GHz` — `4.4x` thinner than `v9`; `areal_density = 1.744 g/cm^3 -> 23.0 kg/m^2 @ 10 GHz` — `3.9x` lighter than `v9`; `loss 0.7764 -> 0.2452`, `gray = 0.0245`, `disc = 0.0020`, `vol = 0.4799`, `Tpk = 122.8 C`, `viol = 0.0 C`, `open_edges = 0`):
  - Layer 0 (`0.450-0.478`): `NiZn_Ferrite` (`p = 1.0000`, fill `33.4%` = `1`-cell skin + cone tips over `Syntactic_Foam_Core`, peak `117.7 C`).
  - Layers 1–3 (`0.478-0.560`): `CIP_Silicone` (`p = 0.998–0.999`, fill `40.7% -> 57.7% -> 62.6%` symmetric rounded magnetic-elastomer cones embedded in `Syntactic_Foam_Core`, peak `122.8 C < 180 C`, bonded to `Al 7075-T6` through `0.45 mm` `RTV Silicone`).
- **Broadband `0.50-1.50 f0` (`>3:1` band) snapped performance:**
  - `TM 0 deg`: **`92.6%`** (`S11` min `-22.10 dB`, mean `-13.10 dB`, **`91.5%` of 3:1 band `<= -10 dB`**, contiguous `FBW = 78.2%`; eroded **`95.1%`**, dilated `90.5%`, `+-10%` `91.3-93.2%`).
  - `TM 30 deg`: **`86.6%`** (eroded **`93.8%`**).
  - `TM 45 deg`: **`77.5%`** (`+11.1 pts` higher than `v9` at `1/4` the thickness; eroded **`91.8%`**!).
  - `TE 0 deg`: **`93.3%`** (`+5.9 pts` vs `v9`; `S11` min `-25.6 dB`).
  - `TE 45 deg`: **`85.4%`** (eroded **`93.9%`**).
- **In-solver 4-baseline & Rozanov benchmark (`study3_benchmark.csv`, identical `0.440 lambda_0` = `13.2 mm` @ 10 GHz):**
  - `v10.1.1 optimized` (`23.0 kg/m^2`, `mu_s_eff = 1.69`): `TM 0 = 92.6%`, `TM 45 = 77.5%`, `TE 45 = 85.4%`, `91.5% <= -10 dB`, **`Rozanov = 16.75%`**.
  - `flat_planar_cascade` (`23.0 kg/m^2`, identical layer materials & fill without 2D cones): `TM 0 = 56.2%`, `TM 45 = 44.6%`, `0.0% <= -10 dB`, `Rozanov = 5.25%` -> **2D periodic cone structuring delivers `+36.4 pts` on `TM 0`, `+32.9 pts` on `TM 45`, and `3.2x` higher Rozanov efficiency at identical mass.**
  - `dallenbach_uniform` (solid `NiZn_Ferrite`, `55.4 kg/m^2`, `mu_s_eff = 3.13`): `TM 0 = 92.2%`, `TM 45 = 80.0%`, `93.2% <= -10 dB`, `Rozanov = 8.11%` -> **`v10.1.1` matches/exceeds solid ferrite while cutting weight by `58.5%` and more than doubling Rozanov efficiency (`2.06x`).**
  - `jaumann_3sheet` (`5.3 kg/m^2`, 3 resistive sheets): `TM 0 = 53.0%`, `TM 45 = 55.1%`, `0.0% <= -10 dB`, `Rozanov = 7.14%` (too thin for a classical non-magnetic 3-sheet Jaumann at `0.44 lambda_0`).
  - On the open commercial Pareto chart (`09_study3_benchmark_suite.png`), `v10.1.1` (`0.44 lambda_0, 91.5%`) sits right beside published `Eccosorb AN-73` (`0.425 lambda_0, 10 mm`) and above `C-RAM AR-0.375` (`9.5 mm`) and `C-RAM AR-0.50` (`12.7 mm`).
- **6-Adhesive Bondline Audit on `Al 7075-T6` (`study3_bondline_audit.csv`, `T_back = 35 C`):**
  - `RTV Silicone` (`0.45 mm`, `eps_r = 3.1`, `kappa = 2.5e-4`): `TM 0 = 92.61%` vs `92.83%` for an ideal conductive bond (`-0.22 pts` RF penalty), peak bondline `71.0 C` (`+7.0 C` vs conductive, `79 C` margin below `Al 7075`'s `150 C` ceiling), shear stress `0.0057 MPa` (`SF > 785x`, water/salt resistant, `PASS`).
  - `Polysulfide` (`0.45 mm`, fuel/salt resistant): `TM 0 = 92.61%`, `70.3 C`, `0.013 MPa` (`SF > 500x`, `PASS`).
  - `Toughened Epoxy` (`0.36 mm`, `150 C`): `TM 0 = 92.66%`, `67.7 C`, `1.86 MPa` (`SF = 14.0x`, `PASS`).
  - Note: high-temperature joining processes (`Active Ti Braze`, `Co-Sintered C/SiC`) pass *service-temperature* stress checks at `35 C` but are physically excluded on `Al 7075-T6` because their brazing/sintering process temperatures (`> 700 C`) exceed aluminum's melting point (`~477-635 C`); explicit process-temperature compatibility flags should be added in `v10.1.2`.
- **Weather, ablation & out-of-envelope thermal confirmation:**
  - Wet/fouling survival improved substantially over `v9` at `TM 45 deg` (`+39.4%` rain, `+49.6%` mud+soot, `+30.5%` seawater vs `< 0%` in `v9`) while `TE 0` holds `75.4%` (rain) and `69.8%` (seawater).
  - Out-of-envelope heating (`05_study3_curie_thermal_sweep.png`) confirms why specialization is essential: `v10.1.1` has `0.0 C` violation up to `T_rec = 100 C`, then degrades above `180-200 C` as the silicone matrix overheats and the front `NiZn_Ferrite` skin demagnetizes (while the pure-ferrite control plunges from `88.3%` down to `43.9%`).

### Key findings feeding directly into v10.1.2 (Subsonic Iteration 2)
1. **Low-index hydrophobic outer fairing (`PTFE_Radome` over `CIP_Silicone`):** In `v10.1.1`, `eroded` (removing the `1`-cell dense `NiZn_Ferrite` front skin) jumped absorption across EVERY angle to **`95.1% / 93.8% / 91.8% / 93.1% / 93.9%`** (`+14.3 pts` on `TM 45 deg`!). Constraining Layer 0 to a dielectric weather fairing (`PTFE_Radome` / `Quartz_Polyimide`) or adding a hydrophobic low-index front fairing will unlock `>90%` oblique absorption, eliminate the `200 C` Curie drop on Layer 0, and drop areal mass below `18 kg/m^2`.
2. **Thinner envelope target (`0.28-0.34 lambda_0`, `8-10 mm` @ 10 GHz) + process-temperature check on adhesives:** Pushing thickness down toward `0.30 lambda_0` (`9 mm`) will raise Rozanov efficiency further (`> 25%`) while adding explicit substrate-vs-adhesive process-temperature checks prevents high-temp brazes from showing as valid on aluminum.


---

## 1st DEC 2026 — Entry 12 — v11.1.1: Full 3D Periodic/Bloch D4-Isotropic Engine & Subsonic Track (.1) with Dielectric Outer Fairing and 3D Visual Inspection Pack

### Engineering Motivation
Following the `v10.1.1` 2D subsonic baseline, two major structural upgrades were needed to move from 2D ridges (which are intrinsically anisotropic between ridges and cross-ridges) to a genuinely isotropic, physically buildable 3D coating:
1. **True 3D Periodic / Bloch-Floquet Vector Maxwell + 3D Thermal Engine (`--study 4`, `src/metasurface3d.hpp`):** Replacing multi-tile 2D ribbon cross-sections with a single subwavelength 3D periodic/Bloch unit cell (`56 x 16 x 16 = 14,336` cubic Yee voxels, `16 x 16 x 16` coating subvolume = `4` plies x `4` voxels/ply, `36.4` voxels/`lambda_0`, exact 1D `x`-only Roden-Gedney CFS-PML, real 3D vector FDTD + 3D thermal + 3D ADE Drude plasma for `0 deg` `3:1` broadband waves, and exact complex 3D Bloch-Floquet FDTD with phase wraps `exp(+/- i Phi_y, +/- i Phi_z)` for oblique polar/azimuthal `s-pol` and `p-pol` waves). Enforcing exact 8-fold square dihedral (`D4`) symmetry on every depth slice guarantees exact `0 deg` `s/p` parity and near-zero azimuthal ripple across `0-360 deg`.
2. **Dielectric Outer Fairing (`--dielectric-front-skin`) & Process-Temperature Adhesive Qualification (`PROC_FAIL`):** Addressing both findings from `v10.1.1`: (a) restricting Layer 0's exposed aerodynamic fairing skin to low-index weatherproof dielectrics (`PTFE_Radome` / `Quartz_Polyimide`) removes the front-face magnetic impedance step while keeping Layers 1-3 free across the entire polymer-magnetic catalog; (b) adding explicit substrate `t_proc_max_c` vs adhesive `t_process_c` checks flags high-temperature cures/brazes (`BMI 190 C`, `Active Ti Braze 780 C`, `Co-Sintered C/SiC 1350 C`) as `PROC_FAIL` on `Al 7075-T6` (`175 C` max fabrication limit).
3. **Standalone 4-Figure 3D Visual Inspection Pack (`scripts/plot_results_3d.py`):** Built a vectorized NumPy + PIL per-pixel z-buffered Phong triangle rasterizer (`2x` SSAA) rendering watertight multi-material Marching-Cubes CAD meshes directly into PNGs — layer-by-layer top-down material/depth blueprints (`02a`), architectural quarter-cutaway + exploded 6-tier ply stack (`02b`), orthogonal + `45 deg` diagonal cross-sections + dome elevation map + 3D vector EM/thermal fields (`02c`), and `360 deg` full-hemisphere polar isotropy maps (`02d`).

### Command & Configuration
```bash
./build/sandbox/initiatives/fractal-metasurfaces/fractal_metasurfaces \
  --study 4 --profile subsonic --version-tag v11.1.1 --dielectric-front-skin \
  --epochs 42 --out sandbox/initiatives/fractal-metasurfaces/outputs/v11_subsonic/v11.1.1_3d_al7075_silicone
```
- **Grid & Dimensions:** `56 x 16 x 16` (`14,336` voxels, `f0 = 2.64`, `steps = 560` = `7.39 T0`), coating thickness `d = 0.440 lambda_0 = 13.19 mm @ 10 GHz` (identical thickness to `v10.1.1`), isotropic square unit-cell pitch `Py = Pz = 0.440 lambda_0 = 13.19 mm` (zero grating lobes across `0.48-1.55 f0` at normal incidence and across `0-55 deg` at `f0`).
- **Training Envelope:** `Al 7075-T6` backing + `RTV Silicone` bondline (`0.45 mm`), `Syntactic_Foam_Core` void-free matrix, `T_rec = 55 C`, `T_back = 35 C`, joint 11-branch 3D optimization (`0 deg` broadband, `30 deg s/p`, `45 deg phi=0 s/p`, `45 deg phi=45 s/p`, eroded, dilated, 2-cell front ablation, rainwater film).
- **Compute Footprint:** `16-18 s/epoch` on CUDA FP64 (`775.8 s` total wall time including 30-angle hemisphere scan, 4-baseline benchmark, 6-adhesive audit, and watertight 3D mesh export), `jit_peak = 272.6 MiB` VRAM, `open_edges = 0` on both `1x1` (`146,804` tris) and `2x2` (`513,816` tris) meshes.

### Issues Found & Fixed During Execution
1. **Dr.Jit PTX cache miss on per-step pulse/Bloch scalars:** Initial smoke run baked step-varying pulse scalars (`sv`, `sr`, `si`) and Bloch phases (`cos/sin Phi`) as literal constants, triggering per-step PTX recompilation. Wrapping all per-step and per-case scalars in `B::opaque_scalar(...)` collapsed compilation to a single cached kernel per branch type (`16.0 s/epoch`).
2. **Detached amplitude-sweep free-space subtraction scaling (`amp_scale != 1`):** Visual inspection of `06_study4_amplitude_audit.png` revealed `run_eval_3d` subtracted unscaled `c.free_*` instead of `amp_op * c.free_*` when evaluating `5x/15x/30x` incident E-field amplitudes. Fixed in `src/metasurface3d.hpp` and verified via exact 3D FDTD replay (`--epochs 0`): `97.17% -> 97.17% -> 97.17% -> 96.51%` across `1x -> 30x E` (`900x` incident power, `T_pk = 52.4 -> 118.9 C`, `0 C` violation).

### Results (`v11.1.1` Discrete Snapped 3D Coating)
- **Discovered 3D Multi-Material Architecture (front -> back, `42.65%` solid fill, `18.53 kg/m^2 @ 10 GHz`):**
  - `Ply 0 (0.0-3.3 mm)`: `Quartz_Polyimide` (`25.0%` fill = `0.82 mm` flush protective dielectric outer skin over `2.47 mm` `Syntactic_Foam_Core` impedance standoff, `T_pk = 52.4 C`)
  - `Ply 1 (3.3-6.6 mm)`: `NiZn_Ferrite` (`11.2%` fill = sharp `D4`-symmetric rounded magnetic dome caps, `T_pk = 46.7 C`)
  - `Ply 2 (6.6-9.9 mm)`: `CIP_Silicone` (`55.3%` fill = flared high-Curie `770 C` dome mid-body bridging between neighbors, `T_pk = 41.5 C`)
  - `Ply 3 (9.9-13.2 mm)`: `CIP_Silicone` (`79.1%` fill = interconnected diamond-void baseplate seated on `0.45 mm` `RTV Silicone` over `Al 7075-T6`, `T_pk = 37.8 C`)
- **3D Broadband, Oblique, Dual-Pol & Full-Hemisphere Isotropy:**
  - `0 deg` 3:1 broadband: **`97.17%`** (`s-pol = 0.971672`, `p-pol = 0.971672`, exact `|diff| = 0.000000e+00`, **`100.0%` of `0.5-1.5 f0` `<= -10 dB`**, `S11_min = -35.55 dB`, `S11_mean = -18.38 dB`, `FBW = 108%`).
  - `15 deg`: `s-pol = 98.25-98.29%`, `p-pol = 98.55-98.59%`.
  - `30 deg`: `s-pol = 97.61-97.72%`, `p-pol = 99.16-99.22%`.
  - `45 deg`: `s-pol = 96.77-96.84%`, `p-pol = 98.65-98.69%` (azimuthal ripple `< 0.07%` across `0-360 deg`, `+19.3` pts above 2D `v10.1.1`!).
  - `55 deg` (unseen during training): `s-pol = 92.43-92.49%` (`-11.2 dB`), `p-pol = 97.07-97.52%` (`-15.3 to -16.0 dB`), max azimuthal ripple across the entire `0-55 deg` hemisphere `= 0.45%`.
- **In-Solver 3D Same-Thickness (`0.44 lambda_0 = 13.19 mm`) Benchmark & Rozanov Causality Efficiency:**
  - `v11.1.1 optimized_3d` (`18.53 kg/m^2`): `0 deg = 97.2%`, `45 s/p = 96.8%/98.7%`, `100% <= -10 dB`, **`Rozanov = 22.97%`** (`+37%` higher than 2D `v10.1.1` at `19.4%` lower mass!).
  - `flat_planar_cascade` (`18.53 kg/m^2`, identical plies without 3D domes): `0 deg = 73.7%`, `45 s/p = 64.2%/75.4%`, `0% <= -10 dB`, `Rozanov = 8.74%` (`2.63x` worse).
  - `dallenbach_uniform` (`55.40 kg/m^2`, solid `NiZn_Ferrite`, `3.0x` heavier): `0 deg = 96.2%`, `45 s/p = 80.1%/97.7%`, `100% <= -10 dB`, `Rozanov = 9.19%` (`2.50x` lower efficiency).
  - `jaumann_3sheet` (`5.28 kg/m^2`): `0 deg = 58.6%`, `45 s/p = 73.2%/55.6%`, `0% <= -10 dB`, `Rozanov = 8.05%`.
- **Fabrication, Weather, Ablation, Curie & Adhesive Robustness:**
  - Tolerance audit (`0 deg`): `nominal 97.17%`, `eroded 96.78%`, `dilated 96.30%`, `mat -10% 96.38%`, `mat +10% 97.54%` (all 35 angle/variant combinations `>= 94.6%`).
  - Front ablation (`0 -> 3` cells = `-2.5 mm`): `0 deg = 97.2% -> 97.5%`, `45 s = 96.8% -> 90.5%`, `45 p = 98.7% -> 99.0%`.
  - Weather contamination (`0 deg / 45 s / 45 p`): dry dust `95.5 / 96.5 / 97.8%`, fresh rain `85.0 / 79.5 / 91.5%`, mud+soot `89.5 / 87.7 / 94.3%`, seawater film `80.3 / 69.6 / 88.0%`.
  - Dual-Curie sweep: because Plies 2-3 use high-Curie `CIP_Silicone` (`770 C`) and Ply 1 uses only `11%` fill `NiZn_Ferrite`, magnetic absorption stays `>= 95%` even when soaked past `200 C` (where uniform ferrite collapses to `22%`).
  - 6-Adhesive process & shear audit on `Al 7075-T6`: `RTV Silicone` (`SF = 785x`), `Polysulfide` (`SF = 504x`), and `Toughened Epoxy` (`SF = 14.0x`) `PASS`; `BMI Structural` (`190 C`), `Active Ti Braze` (`780 C`), and `Co-Sintered C/SiC` (`1350 C`) are cleanly flagged `PROC_FAIL`.
- **Graphs saved:** `graphs/v11_subsonic/v11.1.1_3d_al7075_silicone/` (13 PNGs: `01`, `02a`, `02b`, `02c`, `02d`, `03`–`10`).

### Next Planned Steps
1. Complete the remaining 2D `v10` flight-regime baselines (`v10.2.1` Transonic, `v10.3.1` Supersonic, `v10.4.1` Hypersonic) with the updated process-temperature adhesive qualification.
2. Run the corresponding 3D `v11` counterparts (`v11.2.1` Transonic, `v11.3.1` Supersonic, `v11.4.1` Hypersonic) with full 3D visual packs and cross-regime Pareto comparisons.


---

## 1st DEC 2026 — Entry 13 — v11.3.1: 3D Supersonic All-Ceramic Coating (Track .3, Ti-6Al-4V + Active Ti Braze, Zero Air Pockets) & v11.1.1 Plot Restore

### Engineering Motivation & Issues Fixed
1. **Restoring `v11.1.1` `01` / `04` plots:** Running `--epochs 0` to replay `study4_amplitude_audit.csv` in Entry 12 had opened `study4_convergence.csv` and `study4_layer_history.csv` with `std::ios::trunc` before the early return, leaving `01_study4_convergence.png` and `04_study4_layer_evolution.png` blank. Moved the `--epochs 0` early-return path ahead of CSV truncation in `src/metasurface3d.hpp`, added empty-CSV guards in `scripts/plot_results_3d.py`, and re-ran deterministic `v11.1.1` (`97.17%` broadband, `18.53 kg/m^2`, `22.97%` Rozanov — bit-for-bit identical) to restore full `01`/`04` plots alongside firmer solid-core cutaway rendering (`alpha = 0.38`) showing zero air pockets.
2. **Attached thermal-ceiling gradient for material softmax (`src/metasurface3d.hpp`):** An initial supersonic test (`0.72 lambda_0`) revealed that `eval_thermal_viol_loss` had only been invoked against detached `w_l_det`, starving `mat_logits` of `T > T_max` gradients (allowing `300 C` `Quartz_Polyimide` on Layer 0 at `340 C`). Wiring `eval_thermal_viol_loss(dr::detach(rho), T_aero, w_a)` directly into Step 4's attached regularization loss (with `rho` detached so thermal ceiling penalties select compliant ceramics without collapsing solid geometry) immediately locked Layer 0 onto `1200 C` `Porous_Si3N4` with `0.0 C` thermal violation.
3. **Adaptive 5-voxel-per-ply 3D resolution & radiative-cooling adjoint (`src/metasurface3d.hpp`):** For thicker non-magnetic all-ceramic envelopes (`d > 0.78 lambda_0`), Study 4 automatically switches to `5` voxels/ply (`25` coating cells across `5` plies, `29.4` voxels/`lambda_0`, subwavelength pitch `0.544 lambda_0`) and propagates the converged Stefan-Boltzmann radiative cooling coefficient `h_rad` directly into the steady-state 3D thermal IFT adjoint.

### Command & Configuration (`v11.3.1` Supersonic Track .3)
```bash
./build/sandbox/initiatives/fractal-metasurfaces/fractal_metasurfaces \
  --study 4 --profile supersonic --version-tag v11.3.1 --dielectric-front-skin \
  --coat-min 0.40 --coat-max 0.57 --f0 5.0 --epochs 42 \
  --out sandbox/initiatives/fractal-metasurfaces/outputs/v11_supersonic/v11.3.1_3d_ti64_tibraze
```
- **Grid & Dimensions:** `65 x 16 x 16` (`16,640` voxels, `coat = 25 x 16 x 16 = 5 plies x 5 vox`, `f0 = 3.264`, `steps = 560 = 9.14 T0`), `d = 0.850 lambda_0 = 25.48 mm @ 10 GHz` (`2.30x` thinner than `v9` 2D's `58.5 mm`), isotropic pitch `Py = Pz = 0.544 lambda_0 = 16.31 mm` (zero grating lobes across `0.5-1.5 f0` and `0-45 deg`).
- **Envelope & Void-Free Construction:** `Ti-6Al-4V` backing + `0.12 mm` conductive hermetic `Active Ti Braze`, `100%` solid void-free sintered `Porous_SiO2_Core` (`T_max = 950 C`, zero air pockets), `T_rec = 432 C`, `T_back = 210 C`, radiative cooling `eps = 0.80`, joint 12-branch 3D optimization (broadband `0 deg`, `30/45 deg` `s/p` across `phi = 0, 45 deg`, eroded/dilated, 2-cell ablation, rain film, and stratospheric collisional Drude plasma sheath `fp/f0 = 0.35`).

### Results (`v11.3.1` Discrete Snapped 3D Supersonic Coating)
- **Discovered All-Ceramic Stack (`59.8%` fill, `43.32 kg/m^2 @ 10 GHz`, `52.1%` lighter than `v9`):**
  - `Ply 0 (0.0-5.1 mm)`: `Porous_Si3N4` (`20.0%` fill = `1.02 mm` flush `1200 C` ceramic skin over `4.08 mm` solid `Porous_SiO2_Core` standoff, `T_pk = 346.4 C`)
  - `Plies 1-4 (5.1-25.5 mm)`: Monolithic sintered `SiC_CMC` (`1350 C`, graded `25% -> 63% -> 91% -> 100%` fill = rounded 3D ceramic dome-towers rising cleanly from a solid `SiC_CMC` baseplate, `T_pk = 290.9 -> 217.9 C`)
- **3D Broadband, Oblique & Full-Hemisphere Isotropy:**
  - `0 deg` 3:1 broadband: **`90.60%`** (`|s - p| = 0.000000e+00`, `S11_min = -29.81 dB`, `S11_mean = -13.14 dB`, `67.8% <= -10 dB`).
  - `15 deg`: `s = 93.0-93.2%`, `p = 93.7-93.8%`.
  - `30 deg`: `s = 91.9-92.4%`, `p = 93.4-94.2%`.
  - `45 deg`: `s = 88.4-88.7%`, `p = 90.8-93.3%` (`+22.3` to `+26.9` pts above `v9` 2D's `66.4%` at 45 deg!).
  - `55 deg` (unseen): `s = 87.3-89.4%`, `p = 85.0-91.0%`.
- **In-Solver 3D Same-Thickness (`0.85 lambda_0 = 25.48 mm`) Benchmark & Rozanov Efficiency (`mu_s = 1.0`):**
  - `v11.3.1 optimized_3d` (`43.3 kg/m^2`): `0 deg = 90.6%`, `45 s/p = 88.7%/90.8%`, `67.8% <= -10 dB`, **`Rozanov = 11.35%`** (`2.2x` higher than `v9`).
  - `flat_planar_cascade` (`43.3 kg/m^2`, no 3D domes): `0 deg = 80.1%`, `45 s/p = 76.9%/83.9%`, `0% <= -10 dB`, `Rozanov = 7.34%`.
  - `dallenbach_uniform` (`63.7 kg/m^2`, solid `SiC_CMC`, `1.47x` heavier): `0 deg = 81.5%`, `45 s/p = 59.0%/90.9%`, `20.3% <= -10 dB`, `Rozanov = 7.80%`.
  - `jaumann_3sheet` (`15.3 kg/m^2`): `0 deg = 51.9%`, `45 s/p = 60.1%/59.3%`, `0% <= -10 dB`, `Rozanov = 3.78%`.
- **Thermal, Curie, High-Power, Ablation, Plasma & Joining Audits:**
  - `0.0 C` thermal violation (`T_pk = 346.4 C` under radiative cooling, flat `90.6% / 88.7% / 90.8%` from `25 -> 1150 C` with zero magnetic Curie cliff!).
  - High-power `1x -> 30x E` (`900x` power): flat `90.6%`, `T_pk = 346.4 -> 349.6 C` (`+3.2 C`).
  - Front ablation (`0 -> 3` cells = `-3.1 mm`): `0 deg = 90.6% -> 91.3%`, `45 p = 90.8% -> 91.7%`, `45 s = 88.7% -> 86.1%`.
  - Stratospheric Drude plasma (`fp/f0 = 0.0 -> 0.8`): `90.6% -> 86.6%` (collisional 25 km), `82.1%` (rarefied 42 km).
  - Joining audit on `Ti-6Al-4V` (`210 C` backplate): `Active Ti Braze` (`Tmax = 500 C`, `SF = 1.9x`) and `BMI Structural` (`Tmax = 245 C`, `SF = 7.1x`) `PASS`; `RTV Silicone`, `Polysulfide`, `Toughened Epoxy` `THERMAL_FAIL`; `Co-Sintered C/SiC` (`1350 C` process) `PROC_FAIL`.
- **Graphs saved:** `graphs/v11_supersonic/v11.3.1_3d_ti64_tibraze/` (13 PNGs) and refreshed `graphs/v11_subsonic/v11.1.1_3d_al7075_silicone/` (`01`/`04` restored).

---

## 1st DEC 2026 — Entry 14 — v11.4.1: 3D Hypersonic All-Ceramic Coating (Track .4, Metallized C/SiC + Co-Sintered C/SiC, Zero Air Pockets, 1150 C Envelope)

### Engineering Motivation & Optimization Fix
On the first hypersonic attempt (`T_rec = 1150 C`), early uniform material mixing (`tau = 2.0`) caused large `NiZn_Ferrite`/`Quartz_Polyimide` ceiling penalties (`loss = 6.96`) whose gradient w.r.t. density `rho` initially crushed solid fill down to `25%` before low-temperature materials purged (`70.6%` absorption). Detaching `rho` inside both `term_loss` and Step 4's `th_mat_pen` ensured thermal ceiling penalties act purely on material selection and temperature (never deleting the ceramic domes), immediately unlocking full convergence.

### Command & Configuration (`v11.4.1` Hypersonic Track .4)
```bash
./build/sandbox/initiatives/fractal-metasurfaces/fractal_metasurfaces \
  --study 4 --profile hypersonic --version-tag v11.4.1 --dielectric-front-skin \
  --coat-min 0.40 --coat-max 0.59 --f0 5.0 --epochs 42 \
  --out sandbox/initiatives/fractal-metasurfaces/outputs/v11_hypersonic/v11.4.1_3d_csic_cosinter
```
- **Grid & Dimensions:** `65 x 16 x 16` (`16,640` voxels, `coat = 25 x 16 x 16 = 5 plies x 5 vox`, `f0 = 3.648`, `steps = 560 = 10.21 T0`), `d = 0.950 lambda_0 = 28.48 mm @ 10 GHz` (`2.05x` thinner than `v9`), isotropic pitch `Py = Pz = 0.608 lambda_0 = 18.23 mm`.
- **Envelope & Void-Free Construction:** `Metallized C/SiC` backing (`CTE = 3.0 ppm/K`, `T_max = 1200 C`) + `0.12 mm` `Co-Sintered C/SiC` hermetic ceramic joint (`T_max = 1100 C`), `100%` solid void-free sintered refractory `Porous_Al2O3_Core` (`T_max = 1550 C`, zero air pockets), `T_rec = 1150 C`, `T_back = 360 C`, radiative cooling `eps = 0.85`, joint 12-branch 3D optimization (broadband, oblique dual-pol/dual-azimuth, tolerances, 2-cell ablation, rain, plasma sheath).

### Results (`v11.4.1` Discrete Snapped 3D Hypersonic Coating)
- **Discovered Refractory Ceramic Stack (`60.5%` fill, `disc = 0.9996`, `gray = 0.054`, `48.97 kg/m^2 @ 10 GHz`, `45.8%` lighter than `v9`):**
  - `Ply 0 (0.0-5.7 mm)`: `Porous_Si3N4` (`20.0%` fill = `1.14 mm` flush `1200 C` ceramic skin over `4.56 mm` solid `Porous_Al2O3_Core` standoff, `T_pk = 501.6 C` under radiative cooling, `0.0 C` violation!)
  - `Plies 1-4 (5.7-28.5 mm)`: Monolithic co-sintered `SiC_CMC` (`1350 C`, graded `31% -> 62% -> 89% -> 100%` fill = 3D refractory ceramic dome-towers rising from a solid `SiC_CMC` baseplate, `T_pk = 447.6 -> 371.2 C`, `open_edges = 0`).
- **3D Broadband, Oblique & Full-Hemisphere Isotropy:**
  - `0 deg` 3:1 broadband: **`92.39%`** (`|s - p| = 0.000000e+00`, triple deep notches `-29 / -27 / -36.35 dB`, `S11_mean = -14.54 dB`, **`78.0% <= -10 dB`**).
  - `15 deg`: `s = 94.3-94.8%`, `p = 95.4-95.5%`.
  - `30 deg`: `s = 92.4-92.9%`, `p = 93.9-95.6%`.
  - `45 deg`: `s = 88.6-90.8%`, `p = 92.1-93.1%` (`+22.2` to `+26.7` pts above `v9` 2D's `66.4%` at 45 deg!).
  - `55 deg` (unseen): `s = 78.6-82.5%`, `p = 88.4-94.3%`.
- **In-Solver 3D Same-Thickness (`0.95 lambda_0 = 28.48 mm`) Benchmark & Rozanov Efficiency (`mu_s = 1.0`):**
  - `v11.4.1 optimized_3d` (`49.0 kg/m^2`): `0 deg = 92.4%`, `45 s/p = 88.6%/92.1%`, `78.0% <= -10 dB`, **`Rozanov = 11.49%`** (`2.25x` higher than `v9`).
  - `flat_planar_cascade` (`49.0 kg/m^2`, no 3D domes): `0 deg = 79.9%`, `45 s/p = 76.0%/82.3%`, `3.4% <= -10 dB`, `Rozanov = 6.64%` (`1.73x` worse).
  - `dallenbach_uniform` (`71.2 kg/m^2`, solid `SiC_CMC`, `1.45x` heavier): `0 deg = 82.0%`, `45 s/p = 60.2%/91.1%`, `25.4% <= -10 dB`, `Rozanov = 7.39%` (`+28.4` pts worse at 45 deg s-pol).
  - `jaumann_3sheet` (`22.8 kg/m^2`): `0 deg = 47.2%`, `45 s/p = 54.7%/52.6%`, `0% <= -10 dB`, `Rozanov = 3.19%` (`3.60x` worse).
- **Thermal, High-Power, Ablation, Plasma & Joining Audits:**
  - `0.0 C` thermal violation (`T_pk = 501.6 C` vs `1200-1550 C` ceramic ceilings; flat `92.4% / 88.6% / 92.1%` across `25 -> 1150 C`, zero magnetic Curie cliff).
  - Tolerances (`0 deg`): `nominal 92.4%`, `eroded 90.9%`, `dilated 92.6%`, `mat -10% 91.2%`, `mat +10% 93.3%`.
  - High-power `1x -> 30x E` (`900x` power): flat `92.4%`, `T_pk = 501.6 -> 507.9 C` (`+6.3 C`).
  - Front ablation (`0 -> 3` cells = `-3.4 mm`): `0 deg = 92.4% -> 92.8%`, `45 p = 92.1% -> 92.7%`, `45 s = 88.6% -> 85.8%`.
  - Substrate & joining qualification (Mach 4.8, 42 km, `320-360 C` backplate): `Al 7075-T6` `THERMAL_FAIL`, `Inconel 718` `BOND_FAIL` (`SF = 0.6x`), `Ti-6Al-4V` `MARGINAL` (`SF = 1.2x`), and **`Metallized C/SiC` `PASS` (`SF = 4.0x`)**; among all 6 adhesives, all 4 polymers `THERMAL_FAIL` while `Active Ti Braze` (`SF = 3.8x`, `Tmax = 500 C`) and **`Co-Sintered C/SiC` (`SF = 3.5x`, `Tmax = 1100 C`, `+739 C` margin)** `PASS`.
- **Graphs saved:** `graphs/v11_hypersonic/v11.4.1_3d_csic_cosinter/` (13 PNGs: `01`, `02a`, `02b`, `02c`, `02d`, `03`–`10`).
