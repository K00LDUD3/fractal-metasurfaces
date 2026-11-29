#!/usr/bin/env python3
"""Generate PNG figures from fractal-metasurfaces CSV outputs."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def reshape_grid(df: pd.DataFrame, col: str):
    xs = np.sort(df["x"].unique())
    ys = np.sort(df["y"].unique())
    nx, ny = len(xs), len(ys)
    z = df[col].to_numpy().reshape(ny, nx)
    return xs, ys, z


def plot_study1_convergence(data_dir: Path, out_dir: Path) -> None:
    fp = data_dir / "study1" / "study1_convergence.csv"
    if not fp.exists():
        return
    df = pd.read_csv(fp)

    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(df["epoch"], df["total_loss"], label="total")
    ax.plot(df["epoch"], df["L_eroded"], linestyle="--", alpha=0.75, label="eroded")
    ax.plot(df["epoch"], df["L_nominal"], linestyle="-.", alpha=0.85, label="nominal")
    ax.plot(df["epoch"], df["L_dilated"], linestyle=":", alpha=0.75, label="dilated")
    ax.set_xlabel("epoch")
    ax.set_ylabel("loss")
    ax.set_title("Study 1: objective & robust triplet")
    ax.legend(frameon=False)

    ax = axes[0, 1]
    ax.plot(df["epoch"], df["absorption"], label="absorption A")
    ax.plot(df["epoch"], df["transmittance"], label="transmittance T")
    ax.plot(df["epoch"], df["reflectance"], label="reflectance R")
    ax.set_xlabel("epoch")
    ax.set_ylabel("energy fraction")
    ax.set_title("Study 1: broadband energy balance")
    ax.legend(frameon=False)

    ax = axes[1, 0]
    l1, = ax.plot(df["epoch"], df["fractal_dim"], label="box dimension D_B")
    ax2 = ax.twinx()
    l2, = ax2.plot(df["epoch"], df["hurst"], color="tab:orange", linestyle="--", label="Hurst H")
    ax.set_xlabel("epoch")
    ax.set_ylabel("D_B")
    ax2.set_ylabel("H")
    ax.set_title("Study 1: multiscale fractal metrics")
    ax.legend([l1, l2], ["box dimension D_B", "Hurst H"], frameon=False)

    ax = axes[1, 1]
    ax.plot(df["epoch"], df["peak_temp"], label="peak dT")
    ax.plot(df["epoch"], df["grayness"], linestyle="--", label="grayness")
    ax.plot(df["epoch"], df["vol_frac"], linestyle=":", label="volume fraction")
    ax.set_xlabel("epoch")
    ax.set_ylabel("value")
    ax.set_title("Study 1: thermal & manufacturability")
    ax.legend(frameon=False)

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
    _, _, ez_rms = reshape_grid(df, "ez_rms")
    _, _, temp = reshape_grid(df, "temperature")
    extent = [xs[0], xs[-1], ys[0], ys[-1]]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)

    im0 = axes[0].imshow(rho_n, origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=1)
    if rho_e.min() < 0.5 < rho_e.max():
        axes[0].contour(xs, ys, rho_e, levels=[0.5], colors="tab:blue", linewidths=0.9)
    if rho_d.min() < 0.5 < rho_d.max():
        axes[0].contour(xs, ys, rho_d, levels=[0.5], colors="tab:red", linewidths=0.9, linestyles="--")
    axes[0].set_title("Density + eroded/dilated contours")
    axes[0].set_xlabel("x")
    axes[0].set_ylabel("y")
    fig.colorbar(im0, ax=axes[0], fraction=0.046)

    im1 = axes[1].imshow(ez_rms, origin="lower", extent=extent, cmap="magma")
    if rho_n.min() < 0.5 < rho_n.max():
        axes[1].contour(xs, ys, rho_n, levels=[0.5], colors="white", linewidths=0.7, alpha=0.8)
    axes[1].set_title("RMS |Ez|")
    axes[1].set_xlabel("x")
    axes[1].set_ylabel("y")
    fig.colorbar(im1, ax=axes[1], fraction=0.046)

    im2 = axes[2].imshow(temp, origin="lower", extent=extent, cmap="inferno")
    if rho_n.min() < 0.5 < rho_n.max():
        axes[2].contour(xs, ys, rho_n, levels=[0.5], colors="cyan", linewidths=0.7, alpha=0.8)
    axes[2].set_title("Temperature rise dT")
    axes[2].set_xlabel("x")
    axes[2].set_ylabel("y")
    fig.colorbar(im2, ax=axes[2], fraction=0.046)

    fig.savefig(out_dir / "02_study1_fields_contours.png", dpi=180)
    plt.close(fig)


def plot_study2(data_dir: Path, out_dir: Path) -> None:
    s2 = data_dir / "study2"
    conv_fp = s2 / "study2_convergence.csv"
    fld_fp = s2 / "study2_fields.csv"
    em_fp = s2 / "study2_emitters.csv"
    attr_fp = s2 / "study2_attribution.csv"

    if conv_fp.exists():
        df = pd.read_csv(conv_fp)
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)

        axes[0].plot(df["epoch"], df["total_loss"], label="total")
        axes[0].plot(df["epoch"], df["phys_loss"], linestyle="--", label="physics")
        axes[0].set_title("Study 2: loss")
        axes[0].set_xlabel("epoch")
        axes[0].legend(frameon=False)

        axes[1].plot(df["epoch"], df["focus_ratio"], label="target / (target + shadow)")
        axes[1].set_title("Study 2: steering selectivity")
        axes[1].set_xlabel("epoch")
        axes[1].set_ylim(0.0, 1.02)
        axes[1].legend(frameon=False)

        axes[2].plot(df["epoch"], df["fractal_dim"], label="D_B")
        axes[2].plot(df["epoch"], df["peak_temp"], linestyle="--", label="peak dT")
        axes[2].set_title("Study 2: IFS dimension & thermal")
        axes[2].set_xlabel("epoch")
        axes[2].legend(frameon=False)

        fig.savefig(out_dir / "03_study2_convergence.png", dpi=180)
        plt.close(fig)

    if fld_fp.exists():
        df = pd.read_csv(fld_fp)
        xs, ys, rho = reshape_grid(df, "rho_ifs")
        _, _, ez_rms = reshape_grid(df, "ez_rms")
        _, _, temp = reshape_grid(df, "temperature")
        extent = [xs[0], xs[-1], ys[0], ys[-1]]
        emitters = pd.read_csv(em_fp) if em_fp.exists() else None

        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)

        im0 = axes[0].imshow(rho, origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=1)
        if emitters is not None:
            sc = axes[0].scatter(
                emitters["x"], emitters["y"], c=emitters["amplitude"],
                s=65, cmap="coolwarm", edgecolor="black", linewidth=0.8
            )
            fig.colorbar(sc, ax=axes[0], fraction=0.046, label="emitter amp")
        axes[0].set_title("IFS density & emitters")
        axes[0].set_xlabel("x")
        axes[0].set_ylabel("y")

        im1 = axes[1].imshow(ez_rms, origin="lower", extent=extent, cmap="magma")
        if rho.min() < 0.5 < rho.max():
            axes[1].contour(xs, ys, rho, levels=[0.5], colors="white", linewidths=0.7, alpha=0.8)
        axes[1].set_title("RMS |Ez| (upper target / lower shadow)")
        axes[1].set_xlabel("x")
        axes[1].set_ylabel("y")
        fig.colorbar(im1, ax=axes[1], fraction=0.046)

        im2 = axes[2].imshow(temp, origin="lower", extent=extent, cmap="inferno")
        if rho.min() < 0.5 < rho.max():
            axes[2].contour(xs, ys, rho, levels=[0.5], colors="cyan", linewidths=0.7, alpha=0.8)
        axes[2].set_title("Temperature rise dT")
        axes[2].set_xlabel("x")
        axes[2].set_ylabel("y")
        fig.colorbar(im2, ax=axes[2], fraction=0.046)

        fig.savefig(out_dir / "04_study2_fields_emitters.png", dpi=180)
        plt.close(fig)

    if attr_fp.exists():
        adf = pd.read_csv(attr_fp)
        piv = adf.pivot_table(index="loco_name", columns="target_name", values="l2_norm", fill_value=0.0)
        fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
        sns.heatmap(piv, annot=True, fmt=".2e", cmap="viridis", ax=ax)
        ax.set_title("Study 2: per-operator sensitivity L2 norms")
        ax.set_xlabel("state field")
        ax.set_ylabel("operator")
        fig.savefig(out_dir / "05_study2_attribution.png", dpi=180)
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
    plot_study2(args.data, args.out)


if __name__ == "__main__":
    main()
