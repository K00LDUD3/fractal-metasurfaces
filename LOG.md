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
