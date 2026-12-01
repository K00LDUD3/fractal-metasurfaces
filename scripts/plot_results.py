#!/usr/bin/env python3
"""Generate PNG figures from fractal-metasurfaces CSV outputs."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import ListedColormap, BoundaryNorm
import seaborn as sns

CARRIER_F0 = 6.5  # dimensionless carrier frequency f0 * L / c
LAMBDA0 = 1.0 / CARRIER_F0  # free-space wavelength lambda0 / L (~0.15385)


def reshape_grid(df: pd.DataFrame, col: str):
    xs = np.sort(df["x"].unique())
    ys = np.sort(df["y"].unique())
    nx, ny = len(xs), len(ys)
    z = df[col].to_numpy().reshape(ny, nx)
    return xs, ys, z


def draw_study1_overlays(ax, scale: float, show_pec_fill: bool = True, y_max: float = 1.0,
                         show_seams: bool = True, pec_x: float = 0.60) -> None:
    """Draw source sheet, rx monitor, periodic tile seams, and metal PEC backplate."""
    if show_pec_fill:
        ax.add_patch(
            patches.Rectangle(
                (pec_x * scale, 0.0), (1.0 - pec_x) * scale, y_max * scale,
                facecolor="#9ca3af", alpha=0.28, edgecolor="none", hatch="///"
            )
        )
    ax.axvline(pec_x * scale, color="#e5e7eb" if not show_pec_fill else "#374151",
               linewidth=1.3, linestyle="-", label="PEC backplate")
    ax.axvline(0.20 * scale, color="#38bdf8", linewidth=1.0, linestyle="--", alpha=0.85)
    rx_h = max(0.72, y_max - 0.28)
    ax.add_patch(
        patches.Rectangle(
            (0.24 * scale, 0.14 * scale), 0.04 * scale, rx_h * scale,
            facecolor="none", edgecolor="#facc15", linewidth=0.9, linestyle=":"
        )
    )
    if show_seams and y_max <= 1.1:
        for seam in (1.0 / 3.0, 2.0 / 3.0):
            ax.axhline(seam * scale, color="#94a3b8", linewidth=0.7, linestyle=":", alpha=0.75)


def plot_study1_convergence(data_dir: Path, out_dir: Path) -> None:
    fp = data_dir / "study1" / "study1_convergence.csv"
    if not fp.exists():
        return
    df = pd.read_csv(fp)

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(df["epoch"], df["total_loss"], label="total")
    ax.plot(df["epoch"], df["L_eroded"], linestyle="--", alpha=0.8, label="eroded (TM 0 deg)")
    ax.plot(df["epoch"], df["L_nominal"], linestyle="-.", alpha=0.85, label="nominal (TM 0 deg)")
    ax.plot(df["epoch"], df["L_dilated"], linestyle=":", alpha=0.8, label="dilated (TM 0 deg)")
    ax.set_xlabel("epoch")
    ax.set_ylabel("loss (dimensionless)")
    ax.set_title("Study 1: objective & fabrication triplet")
    ax.legend(frameon=False, fontsize=9)

    ax = axes[0, 1]
    ax.plot(df["epoch"], df["A_tm0"], label="TM 0 deg")
    ax.plot(df["epoch"], df["A_tm30"], linestyle="--", label="TM 30 deg")
    ax.plot(df["epoch"], df["A_tm45"], linestyle="-.", label="TM 45 deg")
    ax.plot(df["epoch"], df["A_te0"], linestyle=":", linewidth=2.0, label="TE 0 deg")
    ax.set_xlabel("epoch")
    ax.set_ylabel("absorption A = 1 - R (PEC-backed)")
    ax.set_ylim(0.0, 1.03)
    ax.set_title("Study 1: multi-angle & dual-pol absorption")
    ax.legend(frameon=False, fontsize=9)

    ax = axes[1, 0]
    l1, = ax.plot(df["epoch"], df["fractal_dim"], label="box dimension D_B")
    ax2 = ax.twinx()
    l2, = ax2.plot(df["epoch"], df["hurst"], color="tab:orange", linestyle="--", label="Hurst H")
    ax.set_xlabel("epoch")
    ax.set_ylabel("D_B (dimensionless)")
    ax2.set_ylabel("Hurst H")
    ax.set_title("Study 1: periodic unit-cell multiscale metrics")
    ax.legend([l1, l2], ["box dimension D_B", "Hurst H"], frameon=False, fontsize=9)

    ax = axes[1, 1]
    ax.plot(df["epoch"], df["vol_frac"], label="window fill fraction")
    ax.axhline(0.50, color="tab:blue", linestyle=":", alpha=0.55, label="fill cap (0.50)")
    ax.plot(df["epoch"], df["grayness"], linestyle="--", label="grayness")
    ax.plot(df["epoch"], df["peak_temp"], linestyle="-.", label="peak dT (cap 0.12)")
    ax.set_xlabel("epoch")
    ax.set_ylabel("dimensionless value")
    ax.set_title("Study 1: fill budget, binarization & thermal cap")
    ax.legend(frameon=False, fontsize=9)

    fig.savefig(out_dir / "01_study1_convergence.png", dpi=180)
    plt.close(fig)


def plot_study1_fields(data_dir: Path, out_dir: Path) -> None:
    fp = data_dir / "study1" / "study1_fields.csv"
    if not fp.exists():
        return
    df = pd.read_csv(fp)
    xs, ys, rho_n = reshape_grid(df, "rho_nominal")
    _, _, rho_e = reshape_grid(df, "rho_eroded")
    _, _, rho_d = reshape_grid(df, "rho_dilated")
    _, _, ez0 = reshape_grid(df, "ez_rms_tm0")
    _, _, ez45 = reshape_grid(df, "ez_rms_tm45")
    _, _, temp = reshape_grid(df, "temperature")

    scale = CARRIER_F0  # x / lambda0 = x * (L / lambda0) = x * 6.5
    xs_w = xs * scale
    ys_w = ys * scale
    extent = [xs_w[0], xs_w[-1], ys_w[0], ys_w[-1]]

    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.3), constrained_layout=True)

    im0 = axes[0].imshow(rho_n, origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=1)
    if rho_e.min() < 0.5 < rho_e.max():
        axes[0].contour(xs_w, ys_w, rho_e, levels=[0.5], colors="tab:blue", linewidths=0.8)
    if rho_d.min() < 0.5 < rho_d.max():
        axes[0].contour(xs_w, ys_w, rho_d, levels=[0.5], colors="tab:red", linewidths=0.8, linestyles="--")
    draw_study1_overlays(axes[0], scale, show_pec_fill=True)
    axes[0].set_title("3-tile coating + PEC backplate")
    axes[0].set_xlabel(r"$x / \lambda_0$")
    axes[0].set_ylabel(r"$y / \lambda_0$")
    fig.colorbar(im0, ax=axes[0], fraction=0.046, label="density")

    im1 = axes[1].imshow(ez0, origin="lower", extent=extent, cmap="magma")
    if rho_n.min() < 0.5 < rho_n.max():
        axes[1].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="white", linewidths=0.65, alpha=0.85)
    draw_study1_overlays(axes[1], scale, show_pec_fill=False)
    axes[1].set_title("RMS |Ez| (TM 0 deg)")
    axes[1].set_xlabel(r"$x / \lambda_0$")
    axes[1].set_ylabel(r"$y / \lambda_0$")
    fig.colorbar(im1, ax=axes[1], fraction=0.046, label="|Ez| rms (norm.)")

    im2 = axes[2].imshow(ez45, origin="lower", extent=extent, cmap="magma")
    if rho_n.min() < 0.5 < rho_n.max():
        axes[2].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="white", linewidths=0.65, alpha=0.85)
    draw_study1_overlays(axes[2], scale, show_pec_fill=False)
    axes[2].set_title("RMS |Ez| (TM 45 deg)")
    axes[2].set_xlabel(r"$x / \lambda_0$")
    axes[2].set_ylabel(r"$y / \lambda_0$")
    fig.colorbar(im2, ax=axes[2], fraction=0.046, label="|Ez| rms (norm.)")

    im3 = axes[3].imshow(temp, origin="lower", extent=extent, cmap="inferno")
    if rho_n.min() < 0.5 < rho_n.max():
        axes[3].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="cyan", linewidths=0.65, alpha=0.85)
    draw_study1_overlays(axes[3], scale, show_pec_fill=False)
    axes[3].set_title("Temperature rise dT (TM 0 deg)")
    axes[3].set_xlabel(r"$x / \lambda_0$")
    axes[3].set_ylabel(r"$y / \lambda_0$")
    fig.colorbar(im3, ax=axes[3], fraction=0.046, label="dT (norm.)")

    fig.suptitle(
        r"Study 1 spatial fields in wavelengths ($\lambda_0 = 0.154 L$; cyan dashed = source, yellow dotted = rx monitor, gray = PEC metal)",
        fontsize=10.5,
    )
    fig.savefig(out_dir / "02_study1_fields_contours.png", dpi=180)
    plt.close(fig)


def plot_study1_s11_spectrum(data_dir: Path, out_dir: Path) -> None:
    fp = data_dir / "study1" / "study1_s11_probes.csv"
    if not fp.exists():
        return
    df = pd.read_csv(fp)
    scat_cols = [c for c in df.columns if c.startswith("scat_")]
    pec_cols = [c for c in df.columns if c.startswith("pec_")]
    if not scat_cols or len(scat_cols) != len(pec_cols):
        return

    labels = {
        "tm_0": "TM 0 deg",
        "tm_30": "TM 30 deg",
        "tm_45": "TM 45 deg",
        "te_0": "TE 0 deg",
    }

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4), constrained_layout=True)

    summary_names = []
    summary_abs = []
    for cname in ["tm_0", "tm_30", "tm_45", "te_0"]:
        sub = df[df["case"] == cname].sort_values("step")
        if sub.empty:
            continue
        t = sub["t"].to_numpy()
        dt = float(np.median(np.diff(t)))
        n = len(t)
        n_fft = max(1024, 4 * n)
        freqs = np.fft.rfftfreq(n_fft, d=dt)

        scat = sub[scat_cols].to_numpy()
        pec = sub[pec_cols].to_numpy()

        p_scat = np.sum(np.abs(np.fft.rfft(scat, n=n_fft, axis=0)) ** 2, axis=1)
        p_pec = np.sum(np.abs(np.fft.rfft(pec, n=n_fft, axis=0)) ** 2, axis=1)

        # Restrict to active pulse passband where PEC reference power > 2% of spectral peak
        peak_ref = float(np.max(p_pec))
        band = (freqs >= 3.0) & (freqs <= 10.5) & (p_pec >= 0.02 * peak_ref)
        if np.any(band):
            ratio = np.clip(p_scat[band] / np.maximum(p_pec[band], 1e-30), 1e-6, 10.0)
            s11_db = 10.0 * np.log10(ratio)
            axes[0].plot(freqs[band] / CARRIER_F0, s11_db, linewidth=1.8, label=labels.get(cname, cname))

        r_broad = float(np.sum(scat ** 2) / max(1e-30, float(np.sum(pec ** 2))))
        summary_names.append(labels.get(cname, cname))
        summary_abs.append(max(0.0, 1.0 - r_broad) * 100.0)

    axes[0].axhline(-10.0, color="#64748b", linestyle="--", linewidth=1.0, label="-10 dB (90% abs)")
    axes[0].axhline(-20.0, color="#94a3b8", linestyle=":", linewidth=1.0, label="-20 dB (99% abs)")
    axes[0].set_xlabel(r"normalized frequency $f / f_0$  ($f_0 = 6.5\,c/L$)")
    axes[0].set_ylabel(r"reflection loss $S_{11}$ (dB vs bare PEC)")
    axes[0].set_ylim(-32.0, 2.0)
    axes[0].set_title("Study 1: spectral reflection loss S11")
    axes[0].legend(frameon=False, fontsize=8.5)

    bars = axes[1].bar(summary_names, summary_abs, color=["#2563eb", "#0891b2", "#0d9488", "#d97706"])
    for b, val in zip(bars, summary_abs):
        axes[1].text(b.get_x() + b.get_width() * 0.5, val + 1.5, f"{val:.1f}%", ha="center", va="bottom", fontsize=9)
    axes[1].set_ylim(0.0, 105.0)
    axes[1].set_ylabel("broadband absorption (%)")
    axes[1].set_title("Study 1: broadband absorption by angle & polarization")

    fig.savefig(out_dir / "03_study1_s11_spectrum.png", dpi=180)
    plt.close(fig)


def plot_study2(data_dir: Path, out_dir: Path) -> None:
    s2 = data_dir / "study2"
    conv_fp = s2 / "study2_convergence.csv"
    fld_fp = s2 / "study2_fields.csv"
    em_fp = s2 / "study2_emitters.csv"
    attr_fp = s2 / "study2_attribution.csv"

    if conv_fp.exists():
        df = pd.read_csv(conv_fp)
        fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9), constrained_layout=True)

        axes[0].plot(df["epoch"], df["total_loss"], label="total")
        axes[0].plot(df["epoch"], df["phys_loss"], linestyle="--", label="physics")
        axes[0].set_title("Study 2: loss")
        axes[0].set_xlabel("epoch")
        axes[0].set_ylabel("loss (dimensionless)")
        axes[0].legend(frameon=False)

        axes[1].plot(df["epoch"], df["focus_ratio"], label="target / (target + shadow)")
        axes[1].set_title("Study 2: steering selectivity")
        axes[1].set_xlabel("epoch")
        axes[1].set_ylabel("selectivity ratio")
        axes[1].set_ylim(0.0, 1.03)
        axes[1].legend(frameon=False)

        axes[2].plot(df["epoch"], df["fractal_dim"], label="box dimension D_B")
        axes[2].plot(df["epoch"], df["peak_temp"], linestyle="--", label="peak dT (cap 0.12)")
        axes[2].set_title("Study 2: IFS dimension & thermal")
        axes[2].set_xlabel("epoch")
        axes[2].set_ylabel("dimensionless value")
        axes[2].legend(frameon=False)

        fig.savefig(out_dir / "04_study2_convergence.png", dpi=180)
        plt.close(fig)

    if fld_fp.exists():
        df = pd.read_csv(fld_fp)
        xs, ys, rho = reshape_grid(df, "rho_ifs")
        _, _, ez_rms = reshape_grid(df, "ez_rms")
        _, _, temp = reshape_grid(df, "temperature")
        scale = CARRIER_F0
        xs_w = xs * scale
        ys_w = ys * scale
        extent = [xs_w[0], xs_w[-1], ys_w[0], ys_w[-1]]
        emitters = pd.read_csv(em_fp) if em_fp.exists() else None

        fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3), constrained_layout=True)

        def draw_zones(ax):
            ax.add_patch(
                patches.Rectangle((0.74 * scale, 0.58 * scale), 0.10 * scale, 0.20 * scale,
                                  facecolor="none", edgecolor="#22c55e", linewidth=1.1, linestyle="--")
            )
            ax.add_patch(
                patches.Rectangle((0.74 * scale, 0.22 * scale), 0.10 * scale, 0.20 * scale,
                                  facecolor="none", edgecolor="#ef4444", linewidth=1.1, linestyle="--")
            )

        im0 = axes[0].imshow(rho, origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=1)
        if emitters is not None:
            sc = axes[0].scatter(
                emitters["x"] * scale, emitters["y"] * scale, c=emitters["amplitude"],
                s=65, cmap="coolwarm", edgecolor="black", linewidth=0.8
            )
            fig.colorbar(sc, ax=axes[0], fraction=0.046, label="emitter amp (norm.)")
        draw_zones(axes[0])
        axes[0].set_title("IFS density & active emitters")
        axes[0].set_xlabel(r"$x / \lambda_0$")
        axes[0].set_ylabel(r"$y / \lambda_0$")

        im1 = axes[1].imshow(ez_rms, origin="lower", extent=extent, cmap="magma")
        if rho.min() < 0.5 < rho.max():
            axes[1].contour(xs_w, ys_w, rho, levels=[0.5], colors="white", linewidths=0.7, alpha=0.8)
        draw_zones(axes[1])
        axes[1].set_title("RMS |Ez| (green = target, red = shadow)")
        axes[1].set_xlabel(r"$x / \lambda_0$")
        axes[1].set_ylabel(r"$y / \lambda_0$")
        fig.colorbar(im1, ax=axes[1], fraction=0.046, label="|Ez| rms (norm.)")

        im2 = axes[2].imshow(temp, origin="lower", extent=extent, cmap="inferno")
        if rho.min() < 0.5 < rho.max():
            axes[2].contour(xs_w, ys_w, rho, levels=[0.5], colors="cyan", linewidths=0.7, alpha=0.8)
        draw_zones(axes[2])
        axes[2].set_title("Temperature rise dT")
        axes[2].set_xlabel(r"$x / \lambda_0$")
        axes[2].set_ylabel(r"$y / \lambda_0$")
        fig.colorbar(im2, ax=axes[2], fraction=0.046, label="dT (norm.)")

        fig.savefig(out_dir / "05_study2_fields_emitters.png", dpi=180)
        plt.close(fig)

    if attr_fp.exists():
        adf = pd.read_csv(attr_fp)
        piv = adf.pivot_table(index="loco_name", columns="target_name", values="l2_norm", fill_value=0.0)
        fig, ax = plt.subplots(figsize=(7.6, 4.6), constrained_layout=True)
        sns.heatmap(piv, annot=True, fmt=".2e", cmap="viridis", ax=ax, cbar_kws={"label": "gradient L2 norm"})
        ax.set_title("Study 2: per-operator sensitivity L2 norms")
        ax.set_xlabel("state field")
        ax.set_ylabel("operator")
        fig.savefig(out_dir / "06_study2_attribution.png", dpi=180)
        plt.close(fig)


def plot_study3(data_dir: Path, out_dir: Path) -> None:
    s3 = data_dir / "study3"
    conv_fp = s3 / "study3_convergence.csv"
    lay_fp = s3 / "study3_layers.csv"
    fld_fp = s3 / "study3_fields.csv"
    s11_fp = s3 / "study3_s11_probes.csv"
    tol_fp = s3 / "study3_tolerance_audit.csv"
    hist_fp = s3 / "study3_layer_history.csv"
    sweep_fp = s3 / "study3_thermal_sweep.csv"
    amp_fp = s3 / "study3_amplitude_audit.csv"
    wa_fp = s3 / "study3_weather_ablation_audit.csv"
    atm_fp = s3 / "study3_atmosphere_plasma_audit.csv"
    pec_fp = s3 / "study3_pec_adhesion_audit.csv"
    meta_fp = s3 / "study3_meta.csv"
    bench_fp = s3 / "study3_benchmark.csv"
    bs11_fp = s3 / "study3_benchmark_s11.csv"
    bond_fp = s3 / "study3_bondline_audit.csv"

    meta = {}
    if meta_fp.exists():
        mdf = pd.read_csv(meta_fp)
        meta = dict(zip(mdf["key"].astype(str), mdf["value"].astype(str)))
    f0_run = float(meta.get("carrier_f0", CARRIER_F0))
    nx_run = int(float(meta.get("nx", 96)))
    ver_tag = meta.get("version_tag", "Study 3")
    prof_id = meta.get("profile_id", "general")

    if conv_fp.exists():
        df = pd.read_csv(conv_fp)
        is_degc = "thermal_viol" in df.columns
        fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), constrained_layout=True)

        ax = axes[0, 0]
        ax.plot(df["epoch"], df["total_loss"], label="total")
        ax.plot(df["epoch"], df["L_eroded"], linestyle="--", alpha=0.8, label="eroded (TM 0 deg)")
        ax.plot(df["epoch"], df["L_nominal"], linestyle="-.", alpha=0.85, label="nominal (TM 0 deg)")
        ax.plot(df["epoch"], df["L_dilated"], linestyle=":", alpha=0.8, label="dilated (TM 0 deg)")
        ax.set_xlabel("epoch")
        ax.set_ylabel("loss (dimensionless)")
        ax.set_title("Study 3: objective & fabrication triplet")
        ax.legend(frameon=False, fontsize=9)

        ax = axes[0, 1]
        ax.plot(df["epoch"], df["A_tm0"], label="TM 0 deg (hot)" if is_degc else "TM 0 deg")
        ax.plot(df["epoch"], df["A_tm30"], linestyle="--", label="TM 30 deg")
        ax.plot(df["epoch"], df["A_tm45"], linestyle="-.", label="TM 45 deg")
        ax.plot(df["epoch"], df["A_te0"], linestyle=":", linewidth=2.0, label="TE 0 deg")
        if "A_te45" in df.columns:
            ax.plot(df["epoch"], df["A_te45"], linestyle=(0, (3, 1, 1, 1)), linewidth=1.6, label="TE 45 deg")
        if "A_tm0_cool" in df.columns:
            ax.plot(df["epoch"], df["A_tm0_cool"], linestyle="--", alpha=0.75, linewidth=1.4, label="TM 0 deg (cool)")
        ax.set_xlabel("epoch")
        ax.set_ylabel("absorption A = 1 - R (PEC-backed)")
        ax.set_ylim(0.0, 1.03)
        ax.set_title("Study 3: multi-angle & dual-pol absorption")
        ax.legend(frameon=False, fontsize=8.0, ncol=2 if "A_te45" in df.columns else 1, loc="lower right")

        ax = axes[1, 0]
        ax.plot(df["epoch"], df["grayness"], label="geometry grayness")
        ax.plot(df["epoch"], df["discreteness"], linestyle="--", label="material simplex impurity")
        ax.plot(df["epoch"], df["vol_frac"], linestyle="-.", label="active-material fill fraction")
        ax.set_xlabel("epoch")
        ax.set_ylabel("dimensionless value")
        ax.set_title("Study 3: binarization, material convergence & fill")
        ax.legend(frameon=False, fontsize=8.5)

        ax = axes[1, 1]
        if "mass_limit" in meta:
            m_cap = float(meta["mass_limit"])
        elif lay_fp.exists() and "p_al2o3sic" in pd.read_csv(lay_fp, nrows=1).columns:
            m_cap = 1.68
        else:
            m_cap = 1.55 if is_degc else 1.25
        ax.plot(df["epoch"], df["areal_mass"], label=f"areal mass (cap {m_cap:.2f})")
        ax.axhline(m_cap, color="tab:blue", linestyle=":", alpha=0.5)
        ax.plot(df["epoch"], df["areal_cost"], linestyle="--", label="areal cost index")
        ax2 = ax.twinx()
        if is_degc:
            l3, = ax2.plot(df["epoch"], df["peak_temp"], color="tab:red", linestyle="-.", label="peak T (deg C)")
            l4, = ax2.plot(df["epoch"], df["thermal_viol"], color="#9333ea", linestyle=":", linewidth=1.8, label="max T_max viol (deg C)")
            ax2.set_ylabel("temperature / violation (deg C)")
            h1, lab1 = ax.get_legend_handles_labels()
            ax.legend(h1 + [l3, l4], lab1 + ["peak T (deg C)", "max T_max viol (deg C)"],
                      frameon=False, fontsize=8.0, loc="center left")
        else:
            l3, = ax2.plot(df["epoch"], df["peak_temp"], color="tab:red", linestyle="-.", label="peak dT (cap 0.12)")
            ax2.set_ylabel("peak dT (norm.)")
            h1, lab1 = ax.get_legend_handles_labels()
            ax.legend(h1 + [l3], lab1 + ["peak dT (cap 0.12)"], frameon=False, fontsize=8.5, loc="center left")
        ax.set_xlabel("epoch")
        ax.set_ylabel("mass / cost index")
        ax.set_title("Study 3: mass, cost & aero-thermal response" if is_degc else "Study 3: mass, cost & thermal response")

        fig.savefig(out_dir / "01_study3_convergence.png", dpi=180)
        plt.close(fig)

    if fld_fp.exists():
        df = pd.read_csv(fld_fp)
        xs, ys, mat_id = reshape_grid(df, "mat_id")
        _, _, rho_n = reshape_grid(df, "rho_nominal")
        _, _, rho_e = reshape_grid(df, "rho_eroded")
        _, _, rho_d = reshape_grid(df, "rho_dilated")
        _, _, ez0 = reshape_grid(df, "ez_rms_tm0")
        _, _, ez45 = reshape_grid(df, "ez_rms_tm45")
        _, _, temp = reshape_grid(df, "temperature")

        scale = f0_run
        xs_w = xs * scale
        ys_w = ys * scale
        y_max = float(ys[-1] + 0.5 * (ys[1] - ys[0]))
        extent = [xs_w[0], xs_w[-1], ys_w[0], ys_w[-1]]
        wide_ap = y_max > 1.2
        has_core = float(mat_id.min()) < -1.5
        has_6mat = float(mat_id.max()) > 5.5
        has_5mat = (not has_6mat) and (float(mat_id.max()) > 4.5)
        is_degc = float(temp.max()) > 10.0
        coat_min = 0.36
        coat_max = 0.60
        if lay_fp.exists():
            ldf = pd.read_csv(lay_fp)
            coat_min = float(ldf["x_min"].min())
            coat_max = float(ldf["x_max"].max())

        if has_6mat:
            core_short = meta.get("core_name", "SiO2 Core").replace("_Core", "").replace("_", " ")
            if "mat_0" in meta:
                mat_names = [meta.get(f"mat_{k}", f"M{k}").replace("_", "-") for k in range(6)]
                if "PTFE" in mat_names[0]:
                    mat_colors = ["#f8fafc", "#fef3c7", "#38bdf8", "#93c5fd", "#475569", "#eab308", "#a855f7", "#581c87", "#cbd5e1"]
                else:
                    mat_colors = ["#f8fafc", "#fef3c7", "#38bdf8", "#93c5fd", "#eab308", "#ea580c", "#b91c1c", "#581c87", "#cbd5e1"]
                cbar_labels = ["Air", core_short] + mat_names + ["PEC"]
            else:
                mat_colors = ["#f8fafc", "#fef3c7", "#38bdf8", "#93c5fd", "#eab308", "#ea580c", "#b91c1c", "#581c87", "#cbd5e1"]
                cbar_labels = ["Air", "SiO2 Core", "Si3N4", "Quartz-PI", "SiCf-SiO2", "SiC-CMC", "Al2O3-SiC", "NiZn-Fer", "PEC"]
            mat_cmap = ListedColormap(mat_colors)
            mat_norm = BoundaryNorm([-2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5], mat_cmap.N)
            cbar_ticks = [-2, -1, 0, 1, 2, 3, 4, 5, 6]
        elif has_5mat:
            # -2=Air, -1=SiO2 Core, 0=Porous_Si3N4, 1=Quartz-PI, 2=SiCf-SiO2, 3=SiC-CMC, 4=NiZn-Fer, 5=PEC
            mat_cmap = ListedColormap(["#f8fafc", "#fef3c7", "#38bdf8", "#93c5fd", "#eab308", "#ea580c", "#581c87", "#cbd5e1"])
            mat_norm = BoundaryNorm([-2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5], mat_cmap.N)
            cbar_ticks = [-2, -1, 0, 1, 2, 3, 4, 5]
            cbar_labels = ["Air", "SiO2 Core", "Si3N4", "Quartz-PI", "SiCf-SiO2", "SiC-CMC", "NiZn-Fer", "PEC"]
        elif has_core:
            mat_cmap = ListedColormap(["#f8fafc", "#fef3c7", "#93c5fd", "#475569", "#ea580c", "#581c87", "#cbd5e1"])
            mat_norm = BoundaryNorm([-2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5], mat_cmap.N)
            cbar_ticks = [-2, -1, 0, 1, 2, 3, 4]
            cbar_labels = ["Air", "SiO2 Core", "Quartz-PI", "C-BMI", "SiC-CMC", "NiZn-Fer", "PEC"]
        else:
            mat_cmap = ListedColormap(["#f8fafc", "#93c5fd", "#475569", "#ea580c", "#581c87", "#cbd5e1"])
            mat_norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5], mat_cmap.N)
            cbar_ticks = [-1, 0, 1, 2, 3, 4]
            cbar_labels = ["Air", "PTFE", "C-Epoxy", "SiC", "Ferrite", "PEC"]

        fig, axes = plt.subplots(1, 4, figsize=(17.6, 4.8 if wide_ap else 4.4), constrained_layout=True)

        im0 = axes[0].imshow(mat_id, origin="lower", extent=extent, cmap=mat_cmap, norm=mat_norm, interpolation="nearest")
        if rho_e.min() < 0.5 < rho_e.max():
            axes[0].contour(xs_w, ys_w, rho_e, levels=[0.5], colors="#0284c7", linewidths=0.85)
        if rho_d.min() < 0.5 < rho_d.max():
            axes[0].contour(xs_w, ys_w, rho_d, levels=[0.5], colors="#dc2626", linewidths=0.85, linestyles="--")
        draw_study1_overlays(axes[0], scale, show_pec_fill=False, y_max=y_max, show_seams=not wide_ap, pec_x=coat_max)
        if lay_fp.exists():
            ldf = pd.read_csv(lay_fp)
            for _, row in ldf.iterrows():
                axes[0].axvline(float(row["x_min"]) * scale, color="#0f172a", linewidth=0.75, linestyle="--", alpha=0.6)
        if wide_ap:
            y_mid = 0.5 * y_max
            axes[0].set_xlim((coat_min - 0.04) * scale, (coat_max + 0.05) * scale)
            axes[0].set_ylim((y_mid - 0.16) * scale, (y_mid + 0.16) * scale)
            axes[0].set_title("Void-free unit-cell zoom" if has_core else "Unit-cell zoom: materials + contours")
        else:
            axes[0].set_title("Layer-locked materials + contours")
        axes[0].set_xlabel(r"$x / \lambda_0$")
        axes[0].set_ylabel(r"$y / \lambda_0$")
        cbar0 = fig.colorbar(im0, ax=axes[0], fraction=0.046, ticks=cbar_ticks)
        cbar0.ax.set_yticklabels(cbar_labels, fontsize=7.6)

        im1 = axes[1].imshow(ez0, origin="lower", extent=extent, cmap="magma")
        if rho_n.min() < 0.5 < rho_n.max():
            axes[1].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="white", linewidths=0.55, alpha=0.8)
        draw_study1_overlays(axes[1], scale, show_pec_fill=False, y_max=y_max, show_seams=not wide_ap, pec_x=coat_max)
        axes[1].set_title("RMS |Ez| (TM 0 deg, hot)" if is_degc else "RMS |Ez| (TM 0 deg, snapped)")
        axes[1].set_xlabel(r"$x / \lambda_0$")
        axes[1].set_ylabel(r"$y / \lambda_0$")
        fig.colorbar(im1, ax=axes[1], fraction=0.046, label="|Ez| rms (norm.)")

        im2 = axes[2].imshow(ez45, origin="lower", extent=extent, cmap="magma")
        if rho_n.min() < 0.5 < rho_n.max():
            axes[2].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="white", linewidths=0.55, alpha=0.8)
        draw_study1_overlays(axes[2], scale, show_pec_fill=False, y_max=y_max, show_seams=not wide_ap, pec_x=coat_max)
        axes[2].set_title("RMS |Ez| (TM 45 deg, hot)" if is_degc else "RMS |Ez| (TM 45 deg, snapped)")
        axes[2].set_xlabel(r"$x / \lambda_0$")
        axes[2].set_ylabel(r"$y / \lambda_0$")
        fig.colorbar(im2, ax=axes[2], fraction=0.046, label="|Ez| rms (norm.)")

        im3 = axes[3].imshow(temp, origin="lower", extent=extent, cmap="inferno")
        if rho_n.min() < 0.5 < rho_n.max():
            axes[3].contour(xs_w, ys_w, rho_n, levels=[0.5], colors="cyan", linewidths=0.55, alpha=0.8)
        draw_study1_overlays(axes[3], scale, show_pec_fill=False, y_max=y_max, show_seams=not wide_ap, pec_x=coat_max)
        axes[3].set_title("Physical temp T (deg C, hot)" if is_degc else "Temperature rise dT (TM 0 deg)")
        axes[3].set_xlabel(r"$x / \lambda_0$")
        axes[3].set_ylabel(r"$y / \lambda_0$")
        fig.colorbar(im3, ax=axes[3], fraction=0.046, label="T (deg C)" if is_degc else "dT (norm.)")

        fig.suptitle(
            rf"Study 3 layer-locked multi-material periodic coating ($\lambda_0 = {1.0/f0_run:.3f} L$; dashed vertical = ply boundaries)",
            fontsize=10.5,
        )
        fig.savefig(out_dir / "02_study3_layers_fields.png", dpi=180)
        plt.close(fig)

    if s11_fp.exists() or tol_fp.exists():
        fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.6), constrained_layout=True)

        if s11_fp.exists():
            df = pd.read_csv(s11_fp)
            scat_cols = [c for c in df.columns if c.startswith("scat_")]
            pec_cols = [c for c in df.columns if c.startswith("pec_")]
            labels = {
                "tm_0": "TM 0 deg",
                "tm_30": "TM 30 deg",
                "tm_45": "TM 45 deg",
                "te_0": "TE 0 deg",
                "te_45": "TE 45 deg",
            }
            for cname in ["tm_0", "tm_30", "tm_45", "te_0", "te_45"]:
                sub = df[df["case"] == cname].sort_values("step")
                if sub.empty:
                    continue
                t = sub["t"].to_numpy()
                dt = float(np.median(np.diff(t)))
                n_fft = max(1024, 4 * len(t))
                freqs = np.fft.rfftfreq(n_fft, d=dt)
                p_scat = np.sum(np.abs(np.fft.rfft(sub[scat_cols].to_numpy(), n=n_fft, axis=0)) ** 2, axis=1)
                p_pec = np.sum(np.abs(np.fft.rfft(sub[pec_cols].to_numpy(), n=n_fft, axis=0)) ** 2, axis=1)
                band = (freqs >= 0.45 * f0_run) & (freqs <= 1.62 * f0_run) & (p_pec >= 0.02 * float(np.max(p_pec)))
                if np.any(band):
                    s11_db = 10.0 * np.log10(np.clip(p_scat[band] / np.maximum(p_pec[band], 1e-30), 1e-6, 10.0))
                    axes[0].plot(freqs[band] / f0_run, s11_db, linewidth=1.8, label=labels[cname])
            axes[0].axhline(-10.0, color="#64748b", linestyle="--", linewidth=1.0, label="-10 dB (90% abs)")
            axes[0].axhline(-20.0, color="#94a3b8", linestyle=":", linewidth=1.0, label="-20 dB (99% abs)")
            axes[0].set_xlabel(rf"normalized frequency $f / f_0$  ($f_0 = {f0_run:.1f}\,c/L$)")
            axes[0].set_ylabel(r"reflection loss $S_{11}$ (dB vs bare PEC)")
            axes[0].set_ylim(-32.0, 2.0)
            axes[0].set_title("Study 3: discrete-material spectral S11")
            axes[0].legend(frameon=False, fontsize=8.0, ncol=2)

        if tol_fp.exists():
            tdf = pd.read_csv(tol_fp)
            tdf["abs_pct"] = tdf["absorption"] * 100.0
            label_map = {
                "tm_0": "TM 0 deg",
                "tm_30": "TM 30 deg",
                "tm_45": "TM 45 deg",
                "te_0": "TE 0 deg",
                "te_45": "TE 45 deg",
            }
            present = [c for c in ["tm_0", "tm_30", "tm_45", "te_0", "te_45"] if c in set(tdf["case"])]
            var_order = ["nominal", "eroded", "dilated", "mat_-10%", "mat_+10%"]
            piv = tdf.pivot(index="case", columns="variant", values="abs_pct").reindex(index=present, columns=var_order)
            piv.index = [label_map[c] for c in present]
            piv.plot(kind="bar", ax=axes[1], width=0.78)
            axes[1].set_ylim(0.0, 118.0)
            axes[1].set_ylabel("broadband absorption (%)")
            axes[1].set_xlabel("")
            axes[1].set_title("Study 3: manufacturing & material-drift audit")
            axes[1].tick_params(axis="x", rotation=0)
            axes[1].legend(frameon=False, fontsize=8.5, ncol=3, loc="upper center")

        fig.savefig(out_dir / "03_study3_s11_tolerance.png", dpi=180)
        plt.close(fig)

    if hist_fp.exists():
        hdf = pd.read_csv(hist_fp)
        layers = sorted(hdf["layer"].unique())
        fig, axes = plt.subplots(1, len(layers), figsize=(3.2 * len(layers), 3.6), constrained_layout=True, sharey=True)
        if len(layers) == 1:
            axes = [axes]
        p_cols = [c for c in hdf.columns if c.startswith("p_")]
        if "p_PTFE_Radome" in hdf.columns or "p_Porous_Si3N4" in hdf.columns:
            pal = ["#0ea5e9", "#60a5fa", "#475569", "#eab308", "#a855f7", "#581c87"] if "p_PTFE_Radome" in hdf.columns else \
                  ["#0ea5e9", "#60a5fa", "#eab308", "#ea580c", "#b91c1c", "#6b21a8"]
            cols = [(c, c[2:], pal[idx % len(pal)]) for idx, c in enumerate(p_cols)]
        elif "p_al2o3sic" in hdf.columns:
            cols = [
                ("p_si3n4", "Porous_Si3N4 (3.2ppm)", "#0ea5e9"),
                ("p_quartz", "Quartz_PI (300C)", "#60a5fa"),
                ("p_sicf", "SiCf_SiO2 (2.8ppm)", "#eab308"),
                ("p_sic", "SiC_CMC (4.2ppm)", "#ea580c"),
                ("p_al2o3sic", "Al2O3_SiC (7.4ppm)", "#b91c1c"),
                ("p_ferrite", "NiZn_Ferrite (Tc=200C)", "#6b21a8"),
            ]
        elif "p_si3n4" in hdf.columns:
            cols = [
                ("p_si3n4", "Porous_Si3N4 (1200C)", "#0ea5e9"),
                ("p_quartz", "Quartz_PI (300C)", "#60a5fa"),
                ("p_sicf", "SiCf_SiO2 (1150C)", "#eab308"),
                ("p_sic", "SiC_CMC (1350C)", "#ea580c"),
                ("p_ferrite", "NiZn_Ferrite (Tc=200C)", "#6b21a8"),
            ]
        elif "p_quartz" in hdf.columns:
            cols = [
                ("p_quartz", "Quartz_Polyimide (300C)", "#3b82f6"),
                ("p_carbon", "Carbon_BMI (230C)", "#475569"),
                ("p_sic", "SiC_CMC (1200C)", "#ea580c"),
                ("p_ferrite", "NiZn_Ferrite (Tc=200C)", "#6b21a8"),
            ]
        else:
            cols = [
                ("p_ptfe", "PTFE_Foam", "#3b82f6"),
                ("p_carbon", "Carbon_Epoxy", "#475569"),
                ("p_sic", "SiC_Ceramic", "#ea580c"),
                ("p_ferrite", "Ferrite_Rubber", "#6b21a8"),
            ]
        for ax, l in zip(axes, layers):
            sub = hdf[hdf["layer"] == l].sort_values("epoch")
            for col, lab, color in cols:
                if col in sub.columns:
                    ax.plot(sub["epoch"], sub[col], label=lab, color=color, linewidth=1.7)
            role = "front skin" if l == 0 else ("PEC-backed" if l == layers[-1] else "interior")
            ax.set_title(f"Layer {int(l)} ({role})")
            ax.set_xlabel("epoch")
            ax.set_ylim(-0.02, 1.05)
        axes[0].set_ylabel("material probability")
        axes[-1].legend(frameon=False, fontsize=7.4, loc="center right")
        fig.suptitle("Study 3: per-layer material selection trajectory (staged annealing)", fontsize=10.5)
        fig.savefig(out_dir / "04_study3_layer_evolution.png", dpi=180)
        plt.close(fig)

    if sweep_fp.exists():
        sdf = pd.read_csv(sweep_fp)
        opt_key = "optimized" if "optimized" in set(sdf["design"]) else "v6_optimized"
        opt = sdf[sdf["design"] == opt_key].sort_values("t_rec_c")
        ctrl = sdf[sdf["design"] == "ferrite_control"].sort_values("t_rec_c")

        fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.6), constrained_layout=True)

        ax = axes[0]
        ax.plot(opt["t_rec_c"], opt["abs_tm0"] * 100.0, marker="o", linewidth=2.0, color="#2563eb", label="optimized (TM 0 deg)")
        ax.plot(opt["t_rec_c"], opt["abs_tm45"] * 100.0, marker="s", linestyle="--", linewidth=1.8, color="#0ea5e9", label="optimized (TM 45 deg)")
        ax.plot(ctrl["t_rec_c"], ctrl["abs_tm0"] * 100.0, marker="^", linewidth=2.0, color="#7e22ce", label="ferrite control (TM 0 deg)")
        ax.plot(ctrl["t_rec_c"], ctrl["abs_tm45"] * 100.0, marker="v", linestyle="--", linewidth=1.8, color="#c026d3", label="ferrite control (TM 45 deg)")
        ax.axvline(200.0, color="#dc2626", linestyle=":", linewidth=1.3, label="NiZn Curie point (200 C)")
        ax.set_xlabel(r"aerodynamic skin recovery temp $T_{\mathrm{rec}}$ ($\degree$C)")
        ax.set_ylabel("broadband absorption (%)")
        ax.set_ylim(0.0, 105.0)
        ax.set_title("Curie-cliff flight-envelope audit: absorption vs flight speed/temp")
        ax.legend(frameon=False, fontsize=8.0, loc="lower left")

        ax = axes[1]
        ax.plot(opt["t_rec_c"], opt["max_viol_c"], marker="o", linewidth=2.0, color="#2563eb", label="optimized T_max violation (deg C)")
        ax.plot(ctrl["t_rec_c"], ctrl["max_viol_c"], marker="^", linewidth=2.0, color="#dc2626", label="ferrite control T_max violation (deg C)")
        ax2 = ax.twinx()
        l3, = ax2.plot(ctrl["t_rec_c"], ctrl["ferro_order_min"] * 100.0, marker="d", linestyle="--", color="#7e22ce",
                       label="ferrite magnetic order (%)")
        ax2.set_ylabel("remaining ferrite magnetic order (%)")
        ax2.set_ylim(-5.0, 108.0)
        ax.set_xlabel(r"aerodynamic skin recovery temp $T_{\mathrm{rec}}$ ($\degree$C)")
        ax.set_ylabel("max service-temp exceedance (deg C)")
        ax.set_title("Thermal service margin & ferrite demagnetization")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l3], lab1 + ["ferrite magnetic order (%)"], frameon=False, fontsize=8.0, loc="center left")

        fig.savefig(out_dir / "05_study3_curie_thermal_sweep.png", dpi=180)
        plt.close(fig)

    if amp_fp.exists():
        adf = pd.read_csv(amp_fp)
        opt = adf[adf["design"] == "optimized_hot"].sort_values("amp_scale")
        fer = adf[adf["design"] == "ferrite_near_curie"].sort_values("amp_scale")

        fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.5), constrained_layout=True)

        ax = axes[0]
        ax.plot(opt["power_scale"], opt["abs_tm0"] * 100.0, marker="o", linewidth=2.0, color="#2563eb", label="optimized (TM 0 deg, hot)")
        ax.plot(opt["power_scale"], opt["abs_tm45"] * 100.0, marker="s", linestyle="--", linewidth=1.8, color="#0ea5e9", label="optimized (TM 45 deg, hot)")
        ax.plot(fer["power_scale"], fer["abs_tm0"] * 100.0, marker="^", linewidth=2.0, color="#7e22ce", label="ferrite near Tc (TM 0 deg)")
        ax.set_xlabel(r"incident RF power multiplier $(E/E_0)^2$")
        ax.set_ylabel("broadband absorption (%)")
        ax.set_ylim(0.0, 105.0)
        ax.set_title("High-power RF amplitude sweep: linearity & stability")
        ax.legend(frameon=False, fontsize=8.2, loc="lower right")

        ax = axes[1]
        ax.plot(opt["power_scale"], opt["peak_dt_em_c"], marker="o", linewidth=2.0, color="#ea580c", label="optimized EM heating dT_EM (deg C)")
        ax.plot(fer["power_scale"], fer["peak_dt_em_c"], marker="^", linestyle="--", linewidth=2.0, color="#7e22ce", label="ferrite EM heating dT_EM (deg C)")
        ax2 = ax.twinx()
        l3, = ax2.plot(opt["power_scale"], opt["peak_e_field"], marker="d", linestyle=":", color="#0f766e", label="optimized peak |E| (norm.)")
        ax.set_xlabel(r"incident RF power multiplier $(E/E_0)^2$")
        ax.set_ylabel("transient RF self-heating dT_EM (deg C)")
        ax2.set_ylabel("peak internal |E| (norm.)")
        ax.set_title("Quadratic Joule heating & dielectric field stress")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l3], lab1 + ["optimized peak |E| (norm.)"], frameon=False, fontsize=8.0, loc="upper left")

        fig.savefig(out_dir / "06_study3_amplitude_audit.png", dpi=180)
        plt.close(fig)

    if wa_fp.exists():
        wdf = pd.read_csv(wa_fp)
        wdf["abs_pct"] = wdf["absorption"] * 100.0

        fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.7), constrained_layout=True)

        # Left: progressive directional air-friction front-surface ablation (0 -> 3 cells)
        ax = axes[0]
        abl = wdf[wdf["category"] == "ablation"].copy()
        abl["depth_lam"] = abl["param"] * (1.0 / float(nx_run)) * f0_run
        case_labels = {
            "tm_0": ("TM 0 deg", "o", "-"),
            "tm_30": ("TM 30 deg", "s", "--"),
            "tm_45": ("TM 45 deg", "^", "-."),
            "te_0": ("TE 0 deg", "d", ":"),
            "te_45": ("TE 45 deg", "v", (0, (3, 1, 1, 1))),
        }
        for cname, (lab, mk, ls) in case_labels.items():
            sub = abl[abl["case"] == cname].sort_values("param")
            if not sub.empty:
                ax.plot(sub["depth_lam"], sub["abs_pct"], marker=mk, linestyle=ls, linewidth=1.9, label=lab)
        ax.set_xlabel(r"front-surface air-friction ablation recession ($\Delta x / \lambda_0$)")
        ax.set_ylabel("broadband absorption (%)")
        ax.set_ylim(0.0, 105.0)
        ax.set_title("Directional air-friction ablation survival (0 to 3 cells worn)")
        ax.legend(frameon=False, fontsize=8.2, ncol=2, loc="lower left")

        # Right: dynamic weather & contamination bar chart (clean / dust / rain / mud+soot / seawater)
        ax = axes[1]
        w_states = ["clean", "dirty_dust", "wet_rain", "dirty_mud_soot", "wet_salt"]
        w_labels = ["Clean", "Dry Dust", "Rain (0.15mm)", "Mud+Soot", "Seawater"]
        sub_w = wdf[wdf["scenario"].isin(w_states)]
        c_order = ["tm_0", "tm_30", "tm_45", "te_0", "te_45"]
        piv = sub_w.pivot(index="case", columns="scenario", values="abs_pct").reindex(index=c_order, columns=w_states)
        piv.index = ["TM 0 deg", "TM 30 deg", "TM 45 deg", "TE 0 deg", "TE 45 deg"]
        piv.columns = w_labels
        piv.plot(kind="bar", ax=ax, width=0.80)
        ax.set_ylim(0.0, 118.0)
        ax.set_ylabel("broadband absorption (%)")
        ax.set_xlabel("")
        ax.set_title("Dynamic weather & surface fouling audit")
        ax.tick_params(axis="x", rotation=0)
        ax.legend(frameon=False, fontsize=8.0, ncol=3, loc="upper center")

        fig.savefig(out_dir / "07_study3_weather_ablation.png", dpi=180)
        plt.close(fig)

    if atm_fp.exists() and pec_fp.exists():
        adf = pd.read_csv(atm_fp)
        pdf = pd.read_csv(pec_fp)

        fig, axes = plt.subplots(1, 3, figsize=(18.0, 5.1), constrained_layout=True)

        # Panel 1: US Standard Atmosphere flight profile (0 -> 42 km, M 0.8 -> 4.8)
        ax = axes[0]
        alt_df = adf[adf["category"] == "altitude"].copy()
        alt_df["abs_pct"] = alt_df["absorption"] * 100.0
        for cname, lab, mk, ls, col in [
            ("tm_0", "TM 0 deg", "o", "-", "#2563eb"),
            ("tm_45", "TM 45 deg", "^", "--", "#0891b2"),
            ("te_0", "TE 0 deg", "s", ":", "#d97706"),
        ]:
            sub = alt_df[alt_df["case"] == cname].sort_values("alt_km")
            if not sub.empty:
                ax.plot(sub["alt_km"], sub["abs_pct"], marker=mk, linestyle=ls, linewidth=2.0, color=col, label=lab)
        tm0_alt = alt_df[alt_df["case"] == "tm_0"].sort_values("alt_km")
        ax2 = ax.twinx()
        l_tp, = ax2.plot(tm0_alt["alt_km"], tm0_alt["peak_temp_c"], marker="d", linestyle="-.",
                         linewidth=1.7, color="#dc2626", label="peak T (deg C)")
        ax.set_xlabel("altitude h (km, ISA 1976: M0.8 -> M4.8)")
        ax.set_ylabel("broadband absorption (%)")
        ax.set_xlim(-3.0, 45.5)
        ax.set_ylim(-5.0, 114.0)
        ax2.set_ylabel("peak coating temperature (deg C)", color="#dc2626")
        ax2.set_ylim(0.0, max(950.0, float(tm0_alt["peak_temp_c"].max()) * 1.18))
        offsets = {0.0: (-4, 8), 3.0: (14, -22), 11.0: (2, 8), 25.0: (0, 8), 42.0: (-4, 10)}
        for _, r in tm0_alt.iterrows():
            dx_pt, dy_pt = offsets.get(round(float(r["alt_km"]), 1), (0, 8))
            ax.annotate(f"M{r['mach']:.1f}\n{r['p_kpa']:.1f}kPa",
                        xy=(r["alt_km"], max(0.0, r["abs_pct"])),
                        xytext=(dx_pt, dy_pt), textcoords="offset points",
                        ha="center", fontsize=6.8, color="#334155")
        ax.set_title("ISA atmospheric flight layers (0-42 km)")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l_tp], lab1 + ["peak T (deg C)"], frameon=False, fontsize=7.6, loc="center left")

        # Panel 2: High-altitude ADE-FDTD Drude plasma ionization sweep (fp/f0 = 0 -> 1.0)
        ax = axes[1]
        for cat, cname, lab, mk, ls, col in [
            ("plasma_collisional", "tm_0",  "Collisional 25km (TM 0)",  "o", "-",  "#2563eb"),
            ("plasma_collisional", "tm_45", "Collisional 25km (TM 45)", "s", "--", "#38bdf8"),
            ("plasma_rarefied",    "tm_0",  "Rarefied 42km (TM 0)",     "^", "-",  "#9333ea"),
            ("plasma_rarefied",    "tm_45", "Rarefied 42km (TM 45)",    "v", "--", "#c026d3"),
        ]:
            sub = adf[(adf["category"] == cat) & (adf["case"] == cname)].sort_values("fp_f0")
            if not sub.empty:
                ax.plot(sub["fp_f0"], sub["absorption"] * 100.0, marker=mk, linestyle=ls,
                        linewidth=1.9, color=col, label=lab)
        ax.axhline(0.0, color="#64748b", linewidth=0.8, linestyle=":")
        ax.axvline(0.707, color="#9333ea", linewidth=0.9, linestyle=":", alpha=0.75)
        ax.text(0.725, 34.0, "Snell 45 deg\nTIR cliff", fontsize=7.3, color="#7e22ce")
        ax.set_xlabel(r"sheath plasma frequency ratio $f_p / f_0$")
        ax.set_ylabel("apparent absorption 1 - R (%)")
        ax.set_ylim(-55.0, 108.0)
        ax.set_title("Drude ADE-FDTD plasma ionization sweep")
        ax.legend(frameon=False, fontsize=7.6, loc="lower left")

        # Panel 3: Right-end PEC metal adhesion & Volkersen shear-lag stress in matching regime
        ax = axes[2]
        reg_key = "subsonic_0km_T35C" if prof_id == "subsonic" else "mach35_25km_T210C"
        reg_title = "Subsonic 0 km, 35 C" if prof_id == "subsonic" else "Mach 3.5, 210 C"
        m_reg = pdf[pdf["regime"] == reg_key].copy()
        metals_ord = ["Al_7075_T6", "Ti_6Al_4V", "Inconel_718", "Metallized_CSiC"]
        m_labels = ["Al 7075-T6\n(23.6ppm, 150C)", "Ti-6Al-4V\n(8.6ppm, 425C)",
                    "Inconel 718\n(13.0ppm, 650C)", "Met. C/SiC\n(3.0ppm, 1200C)"]
        v9_sub = m_reg[m_reg["design"] == "optimized_v9"].set_index("metal").reindex(metals_ord)
        v8_sub = m_reg[m_reg["design"] == "sic_cmc_baseline"].set_index("metal").reindex(metals_ord)
        x = np.arange(len(metals_ord))
        w = 0.34
        v9_mat = str(v9_sub["back_ply_mat"].iloc[0])
        ymax_p3 = max(74.0, float(np.max(np.minimum(120.0, v9_sub["shear_stress_mpa"].to_numpy()))) * 1.25)
        ax.bar(x - w / 2, v8_sub["shear_stress_mpa"].to_numpy(), width=w, color="#f97316", alpha=0.85,
               label="SiC_CMC ceramic base (4.2ppm)")
        ax.bar(x + w / 2, v9_sub["shear_stress_mpa"].to_numpy(), width=w, color="#b91c1c", alpha=0.92,
               label=f"{ver_tag} base ({v9_mat}, {v9_sub['ply_cte_ppm'].iloc[0]:.1f}ppm)")
        for i, m in enumerate(metals_ord):
            allow = float(v9_sub.loc[m, "tau_allow_mpa"])
            st = str(v9_sub.loc[m, "status"])
            sf = float(v9_sub.loc[m, "safety_factor"])
            v9_tau = float(v9_sub.loc[m, "shear_stress_mpa"])
            v8_tau = float(v8_sub.loc[m, "shear_stress_mpa"])
            ax.plot([i - 0.40, i + 0.40], [allow, allow], color="#0f172a", linewidth=2.0, linestyle="--")
            badge_y = min(ymax_p3 - 11.0, max(allow, min(ymax_p3, v8_tau), min(ymax_p3, v9_tau)) + 2.0)
            badge_col = "#dc2626" if "FAIL" in st else ("#d97706" if st == "MARGINAL" else "#15803d")
            badge_txt = "THERMAL FAIL\n(>150 C)" if st == "THERMAL_FAIL" else f"{st}\n(SF={sf:.1f}x)"
            ax.text(i, badge_y, badge_txt, ha="center", va="bottom", fontsize=7.1,
                    fontweight="bold", color=badge_col)
        ax.plot([], [], color="#0f172a", linewidth=2.0, linestyle="--", label="bond shear limit (MPa)")
        ax.set_xticks(x)
        ax.set_xticklabels(m_labels, fontsize=7.6)
        ax.set_ylabel("Volkersen edge shear stress (MPa)")
        ax.set_ylim(0.0, ymax_p3)
        ax.set_title(f"Right-end PEC substrate compatibility ({reg_title})")
        ax.legend(frameon=False, fontsize=7.4, loc="upper left")

        fig.savefig(out_dir / "08_study3_atmosphere_plasma_pec.png", dpi=180)
        plt.close(fig)

    if bench_fp.exists() and bs11_fp.exists():
        bdf = pd.read_csv(bench_fp)
        bs11 = pd.read_csv(bs11_fp)

        fig, axes = plt.subplots(1, 3, figsize=(18.4, 5.2), constrained_layout=True)

        # Panel 1: Same-grid, same-thickness S11(f) comparison across all 4 in-solver methods
        ax = axes[0]
        m_styles = [
            ("optimized",           f"{ver_tag} optimized",  "-",  2.3, "#2563eb"),
            ("flat_planar_cascade", "Flat planar cascade",   "--", 1.8, "#0d9488"),
            ("dallenbach_uniform",  "Dallenbach uniform",    "-.", 1.7, "#ea580c"),
            ("jaumann_3sheet",      "Jaumann 3-sheet",       ":",  2.0, "#7e22ce"),
        ]
        for mkey, mlab, ls, lw, col in m_styles:
            sub = bs11[bs11["method"] == mkey].sort_values("f_norm")
            if not sub.empty:
                ax.plot(sub["f_norm"], sub["s11_db"], linestyle=ls, linewidth=lw, color=col, label=mlab)
        ax.axhline(-10.0, color="#64748b", linestyle="--", linewidth=1.0, label="-10 dB (90% abs)")
        ax.axhline(-20.0, color="#94a3b8", linestyle=":", linewidth=1.0, label="-20 dB (99% abs)")
        ax.set_xlabel(rf"normalized frequency $f / f_0$  ($f_0 = {f0_run:.1f}\,c/L$)")
        ax.set_ylabel(r"normal-incidence reflection loss $S_{11}$ (dB vs PEC)")
        ax.set_ylim(-32.0, 2.0)
        ax.set_title("Same-grid, same-thickness spectral S11 benchmark")
        ax.legend(frameon=False, fontsize=7.6, loc="lower left", ncol=2)

        # Panel 2: Thickness (d/lambda0) vs -10 dB fractional bandwidth Pareto chart + Rozanov ceiling + open datasheets
        ax = axes[1]
        fbw_grid = np.linspace(15.0, 148.0, 200)
        f_frac = fbw_grid / 100.0
        d_roz_mu1 = (10.0 / 171.45) * (f_frac / np.maximum(0.05, 1.0 - 0.25 * f_frac * f_frac))
        d_roz_mu2 = d_roz_mu1 / 2.0
        d_roz_mu5 = d_roz_mu1 / 5.0
        ax.plot(d_roz_mu1, fbw_grid, color="#0f172a", linestyle="-", linewidth=1.8, label=r"Rozanov ceiling ($\mu_s=1$, -10 dB)")
        ax.plot(d_roz_mu2, fbw_grid, color="#6b21a8", linestyle="--", linewidth=1.5, label=r"Rozanov ceiling ($\mu_s=2$, -10 dB)")
        ax.plot(d_roz_mu5, fbw_grid, color="#a855f7", linestyle=":", linewidth=1.3, label=r"Rozanov ceiling ($\mu_s=5$, hi-$\mu$)")
        ax.fill_betweenx(fbw_grid, 0.0, d_roz_mu5, color="#f1f5f9", alpha=0.8)

        # Classical analytical references (exact closed-form Maxwell equations)
        ax.scatter([0.25, 0.75], [74.9, 125.0], marker="D", s=46, color="#64748b", zorder=4, label="Analytical (Salisbury / Jaumann)")
        ax.annotate("Salisbury\n(0.25 lam0)", xy=(0.25, 74.9), xytext=(6, -15), textcoords="offset points", fontsize=6.7, color="#475569")
        ax.annotate("3-sheet Jaumann\n(0.75 lam0)", xy=(0.75, 125.0), xytext=(8, -6), textcoords="offset points", fontsize=6.7, color="#475569")

        # Verified open commercial microwave absorber datasheets (Laird Eccosorb & Cuming C-RAM)
        comm_pts = [
            (0.085, 120.0, "Eccosorb FGM-125\n(3.2mm hi-mu)", (7, 4)),
            (0.425, 100.0, "Eccosorb AN-73\n(10mm foam)", (8, 3)),
            (0.680, 135.0, "Eccosorb AN-74\n(19mm foam)", (8, 4)),
            (0.440,  57.0, "C-RAM AR-0.375\n(9.5mm)", (8, -10)),
            (0.550,  77.0, "C-RAM AR-0.50\n(12.7mm)", (8, -10)),
        ]
        ax.scatter([p[0] for p in comm_pts], [p[1] for p in comm_pts],
                   marker="^", s=52, color="#16a34a", edgecolor="#14532d", linewidth=0.7, zorder=5,
                   label="Open commercial datasheets")
        for dx_v, fb_v, txt, ofs in comm_pts:
            ax.annotate(txt, xy=(dx_v, fb_v), xytext=ofs, textcoords="offset points", fontsize=6.4, color="#166534")

        # Previous v9 ceramic baseline + current run optimized & in-solver baselines
        ax.scatter([1.95], [81.0], marker="s", s=60, color="#f97316", edgecolor="black", linewidth=0.8, zorder=6,
                   label="v9 ceramic trunk (1.95 lam0)")
        opt_row = bdf[bdf["method"] == "optimized"].iloc[0]
        ax.scatter([float(opt_row["d_lam0"])], [float(opt_row["pct_band_10db"])],
                   marker="*", s=165, color="#2563eb", edgecolor="black", linewidth=0.8, zorder=7,
                   label=f"{ver_tag} ({float(opt_row['d_lam0']):.2f} lam0, {float(opt_row['rozanov_eff_pct']):.1f}% Roz.)")
        ax.set_xlabel(r"coating electrical thickness $d / \lambda_0$")
        ax.set_ylabel("bandwidth coverage <= -10 dB (%)")
        ax.set_xlim(0.0, 2.25)
        ax.set_ylim(0.0, 155.0)
        ax.set_title("Thickness-bandwidth Pareto vs Rozanov limit & datasheets")
        ax.legend(frameon=False, fontsize=6.7, loc="lower right")

        # Panel 3: Multi-metric in-solver benchmark bar scorecard
        ax = axes[2]
        m_ord = ["optimized", "flat_planar_cascade", "dallenbach_uniform", "jaumann_3sheet"]
        m_disp = [f"{ver_tag}\noptimized", "Flat planar\ncascade", "Dallenbach\nuniform", "Jaumann\n3-sheet"]
        sub_b = bdf.set_index("method").reindex(m_ord)
        metrics = pd.DataFrame({
            "TM 0 deg (%)": sub_b["abs_tm0"].to_numpy() * 100.0,
            "TM 45 deg (%)": sub_b["abs_tm45"].to_numpy() * 100.0,
            "TE 45 deg (%)": sub_b["abs_te45"].to_numpy() * 100.0,
            "Rozanov eff. (%)": sub_b["rozanov_eff_pct"].to_numpy(),
        }, index=m_disp)
        metrics.plot(kind="bar", ax=ax, width=0.80, color=["#2563eb", "#0891b2", "#d97706", "#7e22ce"])
        for container in ax.containers:
            ax.bar_label(container, fmt="%.0f", padding=1.5, fontsize=6.8)
        ax.set_ylim(0.0, 118.0)
        ax.set_ylabel("score (%)")
        ax.set_xlabel("")
        ax.set_title("In-solver apples-to-apples scorecard (same thickness)")
        ax.tick_params(axis="x", rotation=0, labelsize=8.0)
        ax.legend(frameon=False, fontsize=7.6, ncol=2, loc="upper center")

        fig.savefig(out_dir / "09_study3_benchmark_suite.png", dpi=180)
        plt.close(fig)

    if bond_fp.exists():
        adf = pd.read_csv(bond_fp)
        fig, axes = plt.subplots(1, 2, figsize=(14.2, 4.9), constrained_layout=True)

        # Left: RF absorption impact & peak bondline temperature across all 6 adhesives/joining systems
        ax = axes[0]
        x = np.arange(len(adf))
        w = 0.35
        ax.bar(x - w / 2, adf["abs_tm0"] * 100.0, width=w, color="#2563eb", label="TM 0 deg abs (%)")
        ax.bar(x + w / 2, adf["abs_tm45"] * 100.0, width=w, color="#0891b2", label="TM 45 deg abs (%)")
        ax2 = ax.twinx()
        l_tb, = ax2.plot(x, adf["t_bond_peak_c"], marker="o", linestyle="-.", linewidth=1.8, color="#dc2626",
                         label="bondline peak T (deg C)")
        ax.set_xticks(x)
        ax.set_xticklabels(adf["label"], rotation=18, ha="right", fontsize=8.0)
        ax.set_ylim(0.0, 116.0)
        ax.set_ylabel("broadband absorption (%)")
        ax2.set_ylabel("bondline peak temperature (deg C)", color="#dc2626")
        ax2.set_ylim(0.0, max(120.0, float(adf["t_bond_peak_c"].max()) * 1.35))
        sub_name = str(adf["substrate"].iloc[0]) if not adf.empty else "PEC"
        ax.set_title(f"Adhesive / joining interlayer RF & thermal impact ({sub_name})")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l_tb], lab1 + ["bondline peak T (deg C)"], frameon=False, fontsize=7.8, loc="upper center", ncol=3)

        # Right: Volkersen bond shear stress vs allowable strength + PASS/FAIL status
        ax = axes[1]
        tau = adf["shear_stress_mpa"].to_numpy()
        allow = adf["tau_allow_mpa"].to_numpy()
        cols = ["#16a34a" if st == "PASS" else ("#d97706" if st == "MARGINAL" else "#dc2626") for st in adf["status"]]
        ax.bar(x, tau, width=0.52, color=cols, alpha=0.88, label="predicted edge shear stress (MPa)")
        for i in range(len(adf)):
            ax.plot([i - 0.34, i + 0.34], [allow[i], allow[i]], color="#0f172a", linewidth=2.0, linestyle="--")
            st = str(adf["status"].iloc[i])
            sf = float(adf["safety_factor"].iloc[i])
            tlim = float(adf["t_max_bond_c"].iloc[i])
            by = max(tau[i], allow[i]) + 1.5
            btxt = f"{st}\nSF={sf:.1f}x\nTmax={tlim:.0f}C" if sf < 99.0 else f"{st}\nSF>99x\nTmax={tlim:.0f}C"
            bcol = "#15803d" if st == "PASS" else ("#b45309" if st == "MARGINAL" else "#b91c1c")
            ax.text(i, by, btxt, ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=bcol)
        ax.plot([], [], color="#0f172a", linewidth=2.0, linestyle="--", label="allowable bond shear limit (MPa)")
        ax.set_xticks(x)
        ax.set_xticklabels(adf["label"], rotation=18, ha="right", fontsize=8.0)
        ax.set_ylabel("Volkersen edge shear stress (MPa)")
        ax.set_ylim(0.0, max(62.0, float(np.max(np.maximum(tau, allow))) * 1.32))
        ax.set_title(f"Adhesive mechanical & thermal qualification ({prof_id} on {sub_name})")
        ax.legend(frameon=False, fontsize=7.8, loc="upper left")

        fig.savefig(out_dir / "10_study3_bondline_adhesives.png", dpi=180)
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot fractal-metasurfaces CSV results.")
    parser.add_argument("--data", type=Path, default=Path("outputs"))
    parser.add_argument("--out", type=Path, default=Path("graphs"))
    args = parser.parse_args()

    sns.set_theme(style="whitegrid", context="notebook")
    args.out.mkdir(parents=True, exist_ok=True)

    plot_study1_convergence(args.data, args.out)
    plot_study1_fields(args.data, args.out)
    plot_study1_s11_spectrum(args.data, args.out)
    plot_study2(args.data, args.out)
    plot_study3(args.data, args.out)
    if (args.data / "study4").exists():
        from plot_results_3d import plot_study4_suite
        plot_study4_suite(args.data, args.out)


if __name__ == "__main__":
    main()
