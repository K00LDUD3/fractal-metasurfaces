# Cross-Version & Flight-Regime Comparison Matrix

Compact summary of converged discrete-material coatings across the generalized baseline trunk (`v1`-`v9`) and specialized `v{MAJOR}.{TRACK}.{ITER}` flight-regime tracks. Physical thickness (`mm`) and areal mass (`kg/m^2`) are evaluated at a `10 GHz` reference frequency (`lambda_0 = 29.98 mm`) and scale inversely with target frequency.

| Version | Track / Scope | Thickness (`lambda_0` / `mm @ 10 GHz`) | Areal Mass (`kg/m^2 @ 10 GHz`) | Stack (front -> PEC) | Core Matrix | Backing / Joining | `TM 0` / `TM 45` / `TE 0` / `TE 45` | `<= -10 dB` Band (`0.5-1.5 f0`) | Rozanov Eff. (`%`) | Operating Temp Ceiling |
|---|---|---|---|---|---|---|---|---:|---:|---|
| `v7` | Trunk (broadband ceramic) | `1.95` / `58.5 mm` | `80.6` | `Si3N4 \| Core \| SiCf_SiO2 \| SiC \| SiC` | `Porous_SiO2` | PEC (ideal) | `89.0 / 52.8 / 86.7 / 86.3%` | `64.3%` | `~4.4%` (est.) | `450 C+` (`0 C` viol) |
| `v8` | Trunk (ablation & weather) | `1.95` / `58.5 mm` | `83.0` | `Si3N4(1c) \| Core \| SiCf_SiO2 \| SiC \| SiC` | `Porous_SiO2` | PEC (ideal) | `90.0 / 65.6 / 88.0 / 86.8%` | `73.8%` | `~4.8%` (est.) | `450 C+` (`0 C` viol) |
| `v9` | Trunk (altitude, plasma, CTE) | `1.95` / `58.5 mm` | `90.4` | `Si3N4(1c) \| Core \| SiCf_SiO2 \| SiC \| Al2O3_SiC` | `Porous_SiO2` | `Ti-6Al-4V` / active Ti braze (`SF=6.8x`) | `91.7 / 66.4 / 87.4 / 87.6%` | `81.0%` | `~5.1%` (est.) | `838 C` @ 42 km (`0 C` viol) |
| `v10.1.1` | Track `.1` Subsonic 2D (`M<=0.85`) | `0.44` / `13.2 mm` | `23.0` | `NiZn_Ferrite(1c) \| CIP_Silicone x3` | `Syntactic_Foam` | `Al 7075-T6` / `RTV Silicone` (`0.45 mm`, `SF>785x`) | `92.6 / 77.5 / 93.3 / 85.4%` | `91.5%` | `16.7%` (`3.2x` vs flat) | `<= 150 C` (`0 C` viol @ 100 C) |
| `v11.1.1` | Track `.1` Subsonic 3D `D4` (`M<=0.85`) | **`0.44` / `13.2 mm`** (`13.2 mm` pitch) | **`18.5`** | `Quartz_Polyimide(1c) \| NiZn_Ferrite \| CIP_Silicone x2` | `Syntactic_Foam` (void-free) | `Al 7075-T6` / `RTV Silicone` (`0.45 mm`, `SF=785x`) | **`97.2 / 96.8(s) / 97.2 / 98.7(p)%`** (`<0.07%` azim. ripple) | **`100.0%`** (`-35.5 dB` min) | **`23.0%`** (`2.63x` vs flat) | `<= 150 C` (`Tpk=52.4 C`, `0 C` viol) |
| **`v11.3.1`** | **Track `.3` Supersonic 3D `D4` (`M2.0-3.8`)** | **`0.85` / `25.5 mm`** (`16.3 mm` pitch) | **`43.3`** | **`Porous_Si3N4(1c) \| SiC_CMC x4`** (all-ceramic) | **`Porous_SiO2`** (void-free) | **`Ti-6Al-4V` / `Active Ti Braze`** (`0.12 mm`, `SF=1.9x`) | **`90.6 / 88.7(s) / 90.6 / 90.8(p)%`** (`93.2%` @ `phi=45`) | **`67.8%`** (`-29.8 dB` min) | **`11.4%`** (`1.55x` vs flat) | **`1150 C+`** (`Tpk=346.4 C`, `0 C` viol, no Curie cliff) |
| **`v11.4.1`** | **Track `.4` Hypersonic 3D `D4` (`M4.5+`)** | **`0.95` / `28.5 mm`** (`18.2 mm` pitch) | **`49.0`** | **`Porous_Si3N4(1c) \| SiC_CMC x4`** (all-ceramic) | **`Porous_Al2O3`** (void-free) | **`Metallized C/SiC` / `Co-Sintered C/SiC`** (`0.12 mm`, `SF=3.5x`) | **`92.4 / 88.6(s) / 92.4 / 92.1(p)%`** (`93.1%` @ `phi=45`) | **`78.0%`** (`-36.3 dB` min) | **`11.5%`** (`1.73x` vs flat) | **`1200 C+`** (`Tpk=501.6 C` rad-cooled, `0 C` viol) |

## Notes

- `cost_index` remains a dimensionless relative processing-complexity tie-breaker placeholder (no vendor pricing assumed).
- All `v11` 3D coatings are 100% solid void-free dual-phase composites (zero air pockets): `Syntactic_Foam_Core` (subsonic), sintered `Porous_SiO2_Core` (supersonic), and refractory sintered `Porous_Al2O3_Core` (hypersonic).
- `v11.4.1` in-solver 3D same-thickness (`0.95 lambda_0 = 28.48 mm @ 10 GHz`) benchmark comparison (`mu_s = 1.0`):
  - `v11.4.1 optimized_3d` (`49.0 kg/m^2`): `0 deg = 92.4%`, `45 deg s/p = 88.6% / 92.1%`, `78.0% <= -10 dB`, `Rozanov = 11.49%`.
  - `flat_planar_cascade` (`49.0 kg/m^2`, no 3D patterning): `0 deg = 79.9%`, `45 deg s/p = 76.0% / 82.3%`, `3.4% <= -10 dB`, `Rozanov = 6.64%`.
  - `dallenbach_uniform` (`71.2 kg/m^2`, solid `SiC_CMC`, `1.45x` heavier): `0 deg = 82.0%`, `45 deg s/p = 60.2% / 91.1%`, `25.4% <= -10 dB`, `Rozanov = 7.39%`.
  - `jaumann_3sheet` (`22.8 kg/m^2`): `0 deg = 47.2%`, `45 deg s/p = 54.7% / 52.6%`, `0.0% <= -10 dB`, `Rozanov = 3.19%`.
- `v11.3.1` in-solver 3D same-thickness (`0.85 lambda_0 = 25.48 mm @ 10 GHz`) benchmark comparison (`mu_s = 1.0`):
  - `v11.3.1 optimized_3d` (`43.3 kg/m^2`): `0 deg = 90.6%`, `45 deg s/p = 88.7% / 90.8%`, `67.8% <= -10 dB`, `Rozanov = 11.35%`.
  - `flat_planar_cascade` (`43.3 kg/m^2`, no 3D patterning): `0 deg = 80.1%`, `45 deg s/p = 76.9% / 83.9%`, `0.0% <= -10 dB`, `Rozanov = 7.34%`.
  - `dallenbach_uniform` (`63.7 kg/m^2`, solid `SiC_CMC`, `1.47x` heavier): `0 deg = 81.5%`, `45 deg s/p = 59.0% / 90.9%`, `20.3% <= -10 dB`, `Rozanov = 7.80%`.
  - `jaumann_3sheet` (`15.3 kg/m^2`): `0 deg = 51.9%`, `45 deg s/p = 60.1% / 59.3%`, `0.0% <= -10 dB`, `Rozanov = 3.78%`.
- `v11.1.1` in-solver 3D same-thickness (`0.44 lambda_0 = 13.19 mm @ 10 GHz`) benchmark comparison:
  - `v11.1.1 optimized_3d` (`18.5 kg/m^2`): `0 deg = 97.2%` (exact `0.0e+00` `s/p` parity), `45 deg s/p = 96.8% / 98.7%` (`55 deg = 92.4% / 97.1%`), `100.0% <= -10 dB`, `Rozanov = 22.97%`.
  - `flat_planar_cascade` (`18.5 kg/m^2`, identical plies without 3D domes): `0 deg = 73.7%`, `45 deg s/p = 64.2% / 75.4%`, `0.0% <= -10 dB`, `Rozanov = 8.74%`.
  - `dallenbach_uniform` (`55.4 kg/m^2`, solid `NiZn_Ferrite`, `3.0x` heavier): `0 deg = 96.2%`, `45 deg s/p = 80.1% / 97.7%`, `100.0% <= -10 dB`, `Rozanov = 9.19%`.
  - `jaumann_3sheet` (`5.3 kg/m^2`, 3 resistive sheets): `0 deg = 58.6%`, `45 deg s/p = 73.2% / 55.6%`, `0.0% <= -10 dB`, `Rozanov = 8.05%`.
- `v10.1.1` in-solver 2D same-thickness (`0.44 lambda_0`) benchmark comparison:
  - `v10.1.1 optimized` (`23.0 kg/m^2`): `TM 0 = 92.6%`, `TM 45 = 77.5%`, `91.5% <= -10 dB`, `Rozanov = 16.75%`.
  - `flat_planar_cascade` (`23.0 kg/m^2`, same materials without 2D patterning): `TM 0 = 56.2%`, `TM 45 = 44.6%`, `0.0% <= -10 dB`, `Rozanov = 5.25%`.
  - `dallenbach_uniform` (`55.4 kg/m^2`, solid `NiZn_Ferrite`): `TM 0 = 92.2%`, `TM 45 = 80.0%`, `93.2% <= -10 dB`, `Rozanov = 8.11%` (`2.41x` heavier).
  - `jaumann_3sheet` (`5.3 kg/m^2`, 3 resistive sheets): `TM 0 = 53.0%`, `TM 45 = 55.1%`, `0.0% <= -10 dB`, `Rozanov = 7.14%`.
