# Cross-Version & Flight-Regime Comparison Matrix

Compact summary of converged discrete-material coatings across the generalized baseline trunk (`v1`-`v9`) and specialized `v{MAJOR}.{TRACK}.{ITER}` flight-regime tracks. Physical thickness (`mm`) and areal mass (`kg/m^2`) are evaluated at a `10 GHz` reference frequency (`lambda_0 = 29.98 mm`) and scale inversely with target frequency.

| Version | Track / Scope | Thickness (`lambda_0` / `mm @ 10 GHz`) | Areal Mass (`kg/m^2 @ 10 GHz`) | Stack (front -> PEC) | Core Matrix | Backing / Joining | `TM 0` / `TM 45` / `TE 0` / `TE 45` | `<= -10 dB` Band (`0.5-1.5 f0`) | Rozanov Eff. (`%`) | Operating Temp Ceiling |
|---|---|---|---|---|---|---|---|---:|---:|---|
| `v7` | Trunk (broadband ceramic) | `1.95` / `58.5 mm` | `80.6` | `Si3N4 \| Core \| SiCf_SiO2 \| SiC \| SiC` | `Porous_SiO2` | PEC (ideal) | `89.0 / 52.8 / 86.7 / 86.3%` | `64.3%` | `~4.4%` (est.) | `450 C+` (`0 C` viol) |
| `v8` | Trunk (ablation & weather) | `1.95` / `58.5 mm` | `83.0` | `Si3N4(1c) \| Core \| SiCf_SiO2 \| SiC \| SiC` | `Porous_SiO2` | PEC (ideal) | `90.0 / 65.6 / 88.0 / 86.8%` | `73.8%` | `~4.8%` (est.) | `450 C+` (`0 C` viol) |
| `v9` | Trunk (altitude, plasma, CTE) | `1.95` / `58.5 mm` | `90.4` | `Si3N4(1c) \| Core \| SiCf_SiO2 \| SiC \| Al2O3_SiC` | `Porous_SiO2` | `Ti-6Al-4V` / active Ti braze (`SF=6.8x`) | `91.7 / 66.4 / 87.4 / 87.6%` | `81.0%` | `~5.1%` (est.) | `838 C` @ 42 km (`0 C` viol) |
| `v10.1.1` | Track `.1` Subsonic 2D (`M<=0.85`) | `0.44` / `13.2 mm` | `23.0` | `NiZn_Ferrite(1c) \| CIP_Silicone x3` | `Syntactic_Foam` | `Al 7075-T6` / `RTV Silicone` (`0.45 mm`, `SF>785x`) | `92.6 / 77.5 / 93.3 / 85.4%` | `91.5%` | `16.7%` (`3.2x` vs flat) | `<= 150 C` (`0 C` viol @ 100 C) |
| **`v11.1.1`** | **Track `.1` Subsonic 3D `D4` (`M<=0.85`)** | **`0.44` / `13.2 mm`** (`13.2 mm` pitch) | **`18.5`** | **`Quartz_Polyimide(1c) \| NiZn_Ferrite \| CIP_Silicone x2`** | **`Syntactic_Foam`** | **`Al 7075-T6` / `RTV Silicone` (`0.45 mm`, `SF=785x`)** | **`97.2 / 96.8(s) / 97.2 / 98.7(p)%`** (`<0.07%` azim. ripple) | **`100.0%`** (`-35.5 dB` min) | **`23.0%`** (`2.63x` vs flat) | **`<= 150 C`** (`Tpk=52.4 C`, `0 C` viol @ `30x E`) |

## Notes

- `cost_index` remains a dimensionless relative processing-complexity tie-breaker placeholder (no vendor pricing assumed).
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
