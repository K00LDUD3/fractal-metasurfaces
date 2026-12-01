#!/usr/bin/env python3
"""Generate publication-grade 3D visual inspection pack and engineering plots for Study 4 (v11+)."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
from scipy.interpolate import RegularGridInterpolator
from PIL import Image
import seaborn as sns


# ===========================================================================
# Helpers: Metadata & OBJ/MTL Loader + Vectorized NumPy Per-Pixel Z-Buffer
# ===========================================================================

def load_meta(study_dir: Path) -> dict:
    fp = study_dir / "study4_meta.csv"
    if not fp.exists():
        return {}
    df = pd.read_csv(fp)
    return dict(zip(df["key"], df["value"]))


def parse_catalog_colors(meta: dict) -> tuple[list[str], list[tuple[float, float, float]]]:
    names, cols = [], []
    for k in range(6):
        nm = str(meta.get(f"cat_{k}_name", f"Mat_{k}"))
        rgb_s = str(meta.get(f"cat_{k}_rgb", "0.5;0.5;0.5"))
        rgb = tuple(float(x) for x in rgb_s.split(";"))
        names.append(nm)
        cols.append(rgb)
    return names, cols


def load_obj_groups(obj_path: Path) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, dict]]:
    """Parse Exigence Wavefront OBJ + MTL into vertices and per-group triangle index arrays."""
    mtl_path = obj_path.with_suffix(".mtl")
    materials: dict[str, dict] = {}
    if mtl_path.exists():
        cur_m = None
        for line in mtl_path.read_text().splitlines():
            parts = line.strip().split()
            if not parts:
                continue
            if parts[0] == "newmtl":
                cur_m = parts[1]
                materials[cur_m] = {"kd": np.array([0.7, 0.7, 0.7], dtype=np.float32),
                                    "ks": 0.15, "ns": 40.0}
            elif cur_m and parts[0] == "Kd":
                materials[cur_m]["kd"] = np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=np.float32)
            elif cur_m and parts[0] == "Ks":
                materials[cur_m]["ks"] = float(parts[1])
            elif cur_m and parts[0] == "Ns":
                materials[cur_m]["ns"] = float(parts[1])

    verts = []
    groups: dict[str, list] = {}
    cur_g = "default"
    for line in obj_path.read_text().splitlines():
        if not line or line[0] == "#":
            continue
        if line.startswith("v "):
            p = line.split()
            verts.append((float(p[1]), float(p[2]), float(p[3])))
        elif line.startswith("o ") or line.startswith("g "):
            cur_g = line.split()[1]
            groups.setdefault(cur_g, [])
        elif line.startswith("f "):
            p = line.split()[1:4]
            tri = [int(tok.split("/")[0]) - 1 for tok in p]
            groups.setdefault(cur_g, []).append(tri)

    V = np.asarray(verts, dtype=np.float32)
    G = {k: np.asarray(v, dtype=np.int32) for k, v in groups.items() if len(v) > 0}
    return V, G, materials


def _rasterize_triangles(
    pts_scr: np.ndarray,
    z_ndc: np.ndarray,
    tri_rgb: np.ndarray,
    W: int,
    H: int,
    cbuf: np.ndarray,
    zbuf: np.ndarray,
    alpha: float = 1.0,
) -> None:
    """Exact per-pixel z-buffered vectorized NumPy triangle rasterizer (zero z-fighting)."""
    n_tri = pts_scr.shape[0]
    if n_tri == 0:
        return

    x0 = pts_scr[:, 0, 0]
    y0 = pts_scr[:, 0, 1]
    x1 = pts_scr[:, 1, 0]
    y1 = pts_scr[:, 1, 1]
    x2 = pts_scr[:, 2, 0]
    y2 = pts_scr[:, 2, 1]

    # Signed 2x screen area
    area = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
    valid = np.abs(area) > 1e-4
    if not np.any(valid):
        return

    x0, y0 = x0[valid], y0[valid]
    x1, y1 = x1[valid], y1[valid]
    x2, y2 = x2[valid], y2[valid]
    zv = z_ndc[valid]
    cv = tri_rgb[valid]
    inv_area = 1.0 / area[valid]

    min_x = np.maximum(0, np.floor(np.minimum(np.minimum(x0, x1), x2)).astype(np.int32))
    max_x = np.minimum(W - 1, np.ceil(np.maximum(np.maximum(x0, x1), x2)).astype(np.int32))
    min_y = np.maximum(0, np.floor(np.minimum(np.minimum(y0, y1), y2)).astype(np.int32))
    max_y = np.minimum(H - 1, np.ceil(np.maximum(np.maximum(y0, y1), y2)).astype(np.int32))

    bw = max_x - min_x + 1
    bh = max_y - min_y + 1
    in_bounds = (bw > 0) & (bh > 0)
    if not np.any(in_bounds):
        return

    x0, y0, x1, y1, x2, y2 = x0[in_bounds], y0[in_bounds], x1[in_bounds], y1[in_bounds], x2[in_bounds], y2[in_bounds]
    zv, cv, inv_area = zv[in_bounds], cv[in_bounds], inv_area[in_bounds]
    min_x, min_y, bw, bh = min_x[in_bounds], min_y[in_bounds], bw[in_bounds], bh[in_bounds]

    # For translucent layer, track closest-to-camera overlay pixel separate from opaque zbuf
    if alpha < 0.999:
        tzbuf = np.full((H, W), np.inf, dtype=np.float32)
        tcbuf = np.zeros((H, W, 3), dtype=np.float32)
        tmask = np.zeros((H, W), dtype=bool)
    else:
        tzbuf = zbuf
        tcbuf = cbuf
        tmask = None

    # Sort triangles by bounding box pixel area so chunks stay tightly packed and memory-bounded
    px_cnt = bw.astype(np.int64) * bh.astype(np.int64)
    order_sz = np.argsort(px_cnt)
    max_batch_frags = 1_600_000

    idx_start = 0
    total_t = len(order_sz)
    while idx_start < total_t:
        # Accumulate batch until total candidate fragments hits budget
        acc = 0
        idx_end = idx_start
        while idx_end < total_t:
            c_add = int(px_cnt[order_sz[idx_end]])
            if idx_end > idx_start and acc + c_add > max_batch_frags:
                break
            acc += c_add
            idx_end += 1

        sel = order_sz[idx_start:idx_end]
        idx_start = idx_end

        b_bw = bw[sel]
        b_bh = bh[sel]
        b_cnt = b_bw * b_bh
        total_f = int(b_cnt.sum())
        if total_f == 0:
            continue

        tri_rep = np.repeat(np.arange(len(sel), dtype=np.int32), b_cnt)
        starts = np.cumsum(b_cnt) - b_cnt
        local_idx = np.arange(total_f, dtype=np.int32) - np.repeat(starts, b_cnt)

        w_rep = b_bw[tri_rep]
        ly = local_idx // w_rep
        lx = local_idx - ly * w_rep

        px = min_x[sel][tri_rep] + lx
        py = min_y[sel][tri_rep] + ly
        px_f = px.astype(np.float32) + 0.5
        py_f = py.astype(np.float32) + 0.5

        bx0, by0 = x0[sel][tri_rep], y0[sel][tri_rep]
        bx1, by1 = x1[sel][tri_rep], y1[sel][tri_rep]
        bx2, by2 = x2[sel][tri_rep], y2[sel][tri_rep]
        bia = inv_area[sel][tri_rep]

        w0 = ((bx1 - px_f) * (by2 - py_f) - (by1 - py_f) * (bx2 - px_f)) * bia
        w1 = ((bx2 - px_f) * (by0 - py_f) - (by2 - py_f) * (bx0 - px_f)) * bia
        w2 = 1.0 - w0 - w1

        inside = (w0 >= -1e-4) & (w1 >= -1e-4) & (w2 >= -1e-4)
        if not np.any(inside):
            continue

        px_h = px[inside]
        py_h = py[inside]
        tr_h = tri_rep[inside]
        w0_h, w1_h, w2_h = w0[inside], w1[inside], w2[inside]

        bzv = zv[sel]
        pz_h = w0_h * bzv[tr_h, 0] + w1_h * bzv[tr_h, 1] + w2_h * bzv[tr_h, 2]

        # Depth test against opaque zbuf (and translucent tzbuf if translucent)
        vis = pz_h < zbuf[py_h, px_h]
        if alpha < 0.999:
            vis &= pz_h < tzbuf[py_h, px_h]
        if not np.any(vis):
            continue

        px_h = px_h[vis]
        py_h = py_h[vis]
        pz_h = pz_h[vis]
        col_h = cv[sel][tr_h[vis]]

        # Back-to-front sort guarantees exact closest-pixel write with zero race condition!
        z_ord = np.argsort(-pz_h)
        px_s = px_h[z_ord]
        py_s = py_h[z_ord]
        pz_s = pz_h[z_ord]
        col_s = col_h[z_ord]

        tzbuf[py_s, px_s] = pz_s
        tcbuf[py_s, px_s] = col_s
        if tmask is not None:
            tmask[py_s, px_s] = True

    if alpha < 0.999 and tmask is not None and np.any(tmask):
        cbuf[tmask] = (1.0 - alpha) * cbuf[tmask] + alpha * tcbuf[tmask]


def render_3d_scene(
    mesh_items: list[dict],
    azim_deg: float,
    elev_deg: float,
    out_w: int = 920,
    out_h: int = 860,
    ssaa: int = 2,
    bg_top: tuple[float, float, float] = (0.97, 0.98, 0.995),
    bg_bot: tuple[float, float, float] = (0.89, 0.92, 0.96),
    padding: float = 0.08,
    guide_lines: list[tuple[np.ndarray, np.ndarray]] | None = None,
) -> tuple[np.ndarray, callable]:
    """
    Render multi-material 3D triangles with studio 3-point Phong lighting, exact per-pixel
    z-buffer, optional translucent overlays, and SSAA anti-aliasing.
    Returns (H, W, 3) uint8 RGB image and world->pixel projection function.
    """
    W, H = out_w * ssaa, out_h * ssaa

    az = np.deg2rad(azim_deg)
    el = np.deg2rad(elev_deg)
    # Camera looks from direction `view_dir` toward origin
    view_dir = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], dtype=np.float32)
    world_up = np.array([0.0, 0.0, 1.0], dtype=np.float32)
    cam_right = np.cross(world_up, view_dir)
    cam_right /= np.linalg.norm(cam_right)
    cam_up = np.cross(view_dir, cam_right)
    cam_up /= np.linalg.norm(cam_up)

    # Fit orthographic framing tightly around all visible geometry
    all_pts = []
    for item in mesh_items:
        if len(item["verts"]) > 0:
            all_pts.append(item["verts"])
    P_all = np.vstack(all_pts)
    ctr = 0.5 * (P_all.min(axis=0) + P_all.max(axis=0))
    Pc = P_all - ctr
    u_all = Pc @ cam_right
    v_all = Pc @ cam_up
    span_u = max(1e-3, float(u_all.max() - u_all.min()))
    span_v = max(1e-3, float(v_all.max() - v_all.min()))
    u_mid = 0.5 * float(u_all.min() + u_all.max())
    v_mid = 0.5 * float(v_all.min() + v_all.max())
    scale = min((W * (1.0 - 2.0 * padding)) / span_u, (H * (1.0 - 2.0 * padding)) / span_v)

    def project(pts_world: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        d = pts_world - ctr
        sx = (d @ cam_right - u_mid) * scale + 0.5 * W
        sy = 0.5 * H - (d @ cam_up - v_mid) * scale
        depth = -(d @ view_dir)  # smaller = closer to camera!
        return np.stack([sx, sy], axis=-1), depth

    # Subtle vertical studio gradient background
    grad = np.linspace(0.0, 1.0, H, dtype=np.float32)[:, None, None]
    cbuf = (1.0 - grad) * np.array(bg_top, dtype=np.float32) + grad * np.array(bg_bot, dtype=np.float32)
    cbuf = np.broadcast_to(cbuf, (H, W, 3)).copy()
    zbuf = np.full((H, W), np.inf, dtype=np.float32)

    # 3-point studio lights in world space (key from front-left-top, fill from right, rim from back)
    L_key = cam_right * (-0.42) + cam_up * 0.62 + view_dir * 0.66
    L_key /= np.linalg.norm(L_key)
    L_fill = cam_right * 0.68 + cam_up * 0.25 + view_dir * 0.68
    L_fill /= np.linalg.norm(L_fill)
    L_rim = -cam_right * 0.35 + cam_up * 0.78 - view_dir * 0.52
    L_rim /= np.linalg.norm(L_rim)
    H_key = L_key + view_dir
    H_key /= np.linalg.norm(H_key)

    # Render opaque items first, translucent items second
    for pass_translucent in (False, True):
        for item in mesh_items:
            alpha = float(item.get("alpha", 1.0))
            if (alpha < 0.999) != pass_translucent:
                continue
            V = item["verts"]
            F = item["faces"]
            if len(F) == 0:
                continue

            v0 = V[F[:, 0]]
            v1 = V[F[:, 1]]
            v2 = V[F[:, 2]]
            nrm = np.cross(v1 - v0, v2 - v0)
            nlen = np.linalg.norm(nrm, axis=1, keepdims=True)
            keep = nlen[:, 0] > 1e-10
            if not np.any(keep):
                continue
            F = F[keep]
            v0, v1, v2 = v0[keep], v1[keep], v2[keep]
            nrm = nrm[keep] / nlen[keep]

            # Orient normals toward viewer for cut surfaces (two-sided lighting for cutaway crispness!)
            ndotv = nrm @ view_dir
            if item.get("cull_back", False):
                front = ndotv > -0.02
                if not np.any(front):
                    continue
                F = F[front]
                v0, v1, v2 = v0[front], v1[front], v2[front]
                nrm = nrm[front]
                ndotv = ndotv[front]
            else:
                flip = ndotv < 0.0
                nrm[flip] = -nrm[flip]
                ndotv[flip] = -ndotv[flip]

            # Studio Blinn-Phong + height-modulated ambient shading
            kd = np.asarray(item["color"], dtype=np.float32)
            ks = float(item.get("ks", 0.16))
            shin = float(item.get("ns", 42.0))

            diff_key = np.clip(nrm @ L_key, 0.0, 1.0)
            diff_fill = np.clip(nrm @ L_fill, 0.0, 1.0)
            diff_rim = np.clip(nrm @ L_rim, 0.0, 1.0)
            spec = np.power(np.clip(nrm @ H_key, 0.0, 1.0), shin)

            # Subtle dark accent on horizontal vs vertical facets for crisp geometric legibility
            hemi_amb = 0.27 + 0.10 * np.clip(nrm[:, 2], -1.0, 1.0)
            shade = (
                hemi_amb[:, None] * kd[None, :]
                + (0.64 * diff_key[:, None]) * (kd[None, :] * np.array([1.03, 1.01, 0.97], dtype=np.float32))
                + (0.24 * diff_fill[:, None]) * (kd[None, :] * np.array([0.92, 0.97, 1.06], dtype=np.float32))
                + (0.14 * diff_rim[:, None]) * np.array([0.85, 0.90, 1.0], dtype=np.float32)
                + (ks * spec[:, None]) * np.array([1.0, 1.0, 1.0], dtype=np.float32)
            )
            # Highlight machined cutaway cross-section planes subtly
            if item.get("cut_mask") is not None:
                cm = item["cut_mask"][keep]
                if item.get("cull_back", False):
                    cm = cm[front]
                shade[cm] *= 0.88
            shade = np.clip(shade, 0.0, 1.0)

            scr_v, dep_v = project(V)
            pts_scr = scr_v[F]   # (M, 3, 2)
            z_tri = dep_v[F]     # (M, 3)

            _rasterize_triangles(pts_scr, z_tri, shade, W, H, cbuf, zbuf, alpha=alpha)

    img_hi = Image.fromarray((np.clip(cbuf, 0.0, 1.0) * 255.0).astype(np.uint8), mode="RGB")
    if ssaa > 1:
        img_out = np.asarray(img_hi.resize((out_w, out_h), Image.Resampling.LANCZOS))
    else:
        img_out = np.asarray(img_hi)

    def project_out(pts_world: np.ndarray) -> np.ndarray:
        pts_w = np.atleast_2d(np.asarray(pts_world, dtype=np.float32))
        s, _ = project(pts_w)
        return s / float(ssaa)

    return img_out, project_out


# ===========================================================================
# 3D VISUAL INSPECTION PACK: Figures 02a, 02b, 02c, 02d
# ===========================================================================

def plot_02a_layer_topdown_blueprint(study_dir: Path, out_dir: Path, meta: dict) -> None:
    vol_fp = study_dir / "study4_volume.csv"
    lay_fp = study_dir / "study4_layers.csv"
    if not vol_fp.exists() or not lay_fp.exists():
        return

    vdf = pd.read_csv(vol_fp)
    ldf = pd.read_csv(lay_fp).sort_values("layer")
    n_layers = len(ldf)
    coat_nx = int(meta.get("coat_nx", 16))
    ny = int(meta.get("ny", 16))
    nz = int(meta.get("nz", 16))
    cpl = int(meta.get("cells_per_layer", 4))
    d_mm = float(meta.get("d_mm_ref", 13.2))
    pitch_mm = float(meta.get("pitch_mm_ref", 13.2))
    ver_tag = str(meta.get("version_tag", "v11"))
    core_name = str(meta.get("core_name", "Syntactic_Foam_Core"))
    core_rgb = np.array([
        float(meta.get("core_r", 0.95)),
        float(meta.get("core_g", 0.94)),
        float(meta.get("core_b", 0.84)),
    ])
    vox_mm = d_mm / float(coat_nx)
    ply_mm = d_mm / float(n_layers)

    # Reshape (nz, ny, coat_nx) matching C++ loop order iz -> iy -> cix
    rn = vdf["rho_nominal"].to_numpy().reshape(nz, ny, coat_nx)
    re = vdf["rho_eroded"].to_numpy().reshape(nz, ny, coat_nx)
    rd = vdf["rho_dilated"].to_numpy().reshape(nz, ny, coat_nx)

    # Tile 2x2 in (z, y) for seamless periodic inspection
    rn_2x2 = np.tile(rn, (2, 2, 1))
    re_2x2 = np.tile(re, (2, 2, 1))
    rd_2x2 = np.tile(rd, (2, 2, 1))
    ys = (np.arange(2 * ny) + 0.5) * vox_mm
    zs = (np.arange(2 * nz) + 0.5) * vox_mm
    extent = [0.0, 2.0 * pitch_mm, 0.0, 2.0 * pitch_mm]

    fig, axes = plt.subplots(2, n_layers, figsize=(4.3 * n_layers, 8.6), constrained_layout=True)

    for l in range(n_layers):
        row = ldf.iloc[l]
        m_name = str(row["material"])
        m_rgb = np.array([float(row["r"]), float(row["g"]), float(row["b"])])
        x0_mm = float(row["x_min_mm"])
        x1_mm = float(row["x_max_mm"])
        fill_pct = float(row["fill_frac"]) * 100.0
        tpk = float(row["peak_temp_c"])

        c0 = l * cpl
        c1 = (l + 1) * cpl
        mid_c = c0 + cpl // 2

        # Row 0: Crisp mid-plane discrete material blueprint + nominal/eroded/dilated contours
        ax = axes[0, l]
        mid_rn = rn_2x2[:, :, mid_c]
        mid_re = re_2x2[:, :, mid_c]
        mid_rd = rd_2x2[:, :, mid_c]
        # For Ply 0 with solid outer flush fairing skin, display cix=0 (the actual blue radome skin!)
        if l == 0 and float(rn_2x2[:, :, c0].mean()) > 0.98:
            mid_rn = rn_2x2[:, :, c0]
            mid_re = re_2x2[:, :, c0]
            mid_rd = rd_2x2[:, :, c0]
            slice_note = f"outer face @ {0.5*vox_mm:.2f} mm\n(solid {vox_mm:.2f}mm skin + {(cpl-1)*vox_mm:.2f}mm core)"
        else:
            slice_note = f"mid-plane @ {0.5*(x0_mm + x1_mm):.1f} mm"

        rgb_img = core_rgb[None, None, :] * (1.0 - mid_rn[:, :, None]) + m_rgb[None, None, :] * mid_rn[:, :, None]
        ax.imshow(np.clip(rgb_img, 0.0, 1.0), origin="lower", extent=extent, interpolation="bilinear")
        if mid_rn.min() < 0.5 < mid_rn.max():
            ax.contour(ys, zs, mid_rn, levels=[0.5], colors="#0f172a", linewidths=1.35)
        if mid_re.min() < 0.5 < mid_re.max():
            ax.contour(ys, zs, mid_re, levels=[0.5], colors="#06b6d4", linewidths=1.0, linestyles="-")
        if mid_rd.min() < 0.5 < mid_rd.max():
            ax.contour(ys, zs, mid_rd, levels=[0.5], colors="#ef4444", linewidths=0.95, linestyles="--")

        # Unit-cell tile seams
        ax.axvline(pitch_mm, color="#475569", linestyle=":", linewidth=1.1, alpha=0.85)
        ax.axhline(pitch_mm, color="#475569", linestyle=":", linewidth=1.1, alpha=0.85)
        ax.add_patch(patches.Rectangle((0.0, 0.0), pitch_mm, pitch_mm, fill=False,
                                       edgecolor="#1e293b", linewidth=1.1, linestyle="-.", alpha=0.7))

        ax.set_title(f"Ply {l} ({x0_mm:.1f}-{x1_mm:.1f} mm)\n{m_name}  |  fill {fill_pct:.0f}%",
                     fontsize=9.5, fontweight="bold", color="#0f172a")
        ax.text(0.03, 0.97, slice_note, transform=ax.transAxes, va="top", ha="left",
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.22", facecolor="white", alpha=0.82, edgecolor="#cbd5e1"))
        ax.set_xlabel("y (mm)")
        if l == 0:
            ax.set_ylabel("z (mm)  [2x2 tiled footprint]")

        # Row 1: Local within-ply solid material thickness h(y, z) in mm (0 -> ply_mm)
        ax2 = axes[1, l]
        thick_mm = rn_2x2[:, :, c0:c1].sum(axis=2) * vox_mm
        cmap_ply = LinearSegmentedColormap.from_list(
            f"ply_{l}", [tuple(core_rgb), tuple(0.5 * (core_rgb + m_rgb)), tuple(m_rgb)], N=256
        )
        im = ax2.imshow(thick_mm, origin="lower", extent=extent, cmap=cmap_ply,
                        vmin=0.0, vmax=ply_mm, interpolation="bilinear")
        lvls = np.linspace(0.5 * vox_mm, ply_mm - 0.5 * vox_mm, max(2, cpl - 1))
        if thick_mm.min() < lvls.max() and thick_mm.max() > lvls.min():
            cs = ax2.contour(ys, zs, thick_mm, levels=lvls, colors="#1e293b", linewidths=0.75, alpha=0.75)
            ax2.clabel(cs, fmt="%.1f", fontsize=6.5, inline=True)
        ax2.axvline(pitch_mm, color="#475569", linestyle=":", linewidth=1.0, alpha=0.75)
        ax2.axhline(pitch_mm, color="#475569", linestyle=":", linewidth=1.0, alpha=0.75)
        cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.03)
        cb.set_label("solid depth (mm)", fontsize=7.5)
        cb.ax.tick_params(labelsize=7.2)

        spec_txt = (f"eps={row['eps_r']:.1f}, mu={row['mu_r']:.1f}\n"
                    f"sig={row['sigma']:.1f}, sm={row['sigma_m']:.0f}\n"
                    f"Tpk={tpk:.1f} C")
        ax2.text(0.03, 0.97, spec_txt, transform=ax2.transAxes, va="top", ha="left",
                 fontsize=7.1, bbox=dict(boxstyle="round,pad=0.22", facecolor="white", alpha=0.84, edgecolor="#cbd5e1"))
        ax2.set_title(f"Ply {l} thickness map (0-{ply_mm:.2f} mm)", fontsize=8.8)
        ax2.set_xlabel("y (mm)")
        if l == 0:
            ax2.set_ylabel("z (mm)  [machined depth]")

    # Shared legend at bottom
    handles = [
        patches.Patch(facecolor=tuple(core_rgb), edgecolor="#64748b", label=f"{core_name} (void-free core)"),
    ]
    seen = set()
    for _, row in ldf.iterrows():
        mn = str(row["material"])
        if mn not in seen:
            seen.add(mn)
            handles.append(patches.Patch(facecolor=(float(row["r"]), float(row["g"]), float(row["b"])),
                                         edgecolor="#1e293b", label=mn))
    handles.extend([
        plt.Line2D([0], [0], color="#0f172a", lw=1.4, label="nominal contour"),
        plt.Line2D([0], [0], color="#06b6d4", lw=1.1, label="eroded (+d_eta)"),
        plt.Line2D([0], [0], color="#ef4444", lw=1.0, ls="--", label="dilated (-d_eta)"),
        plt.Line2D([0], [0], color="#1e293b", lw=1.1, ls="-.", label=f"1x1 unit cell ({pitch_mm:.1f} mm)"),
    ])
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 5),
               frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.3,
               bbox_to_anchor=(0.5, -0.045))
    fig.suptitle(
        f"{ver_tag} 3D Layer-by-Layer Top-Down Material & Depth Blueprint  "
        f"(d = {d_mm:.2f} mm = {float(meta.get('d_lam0', 0.44)):.2f} lam0 @ {float(meta.get('ref_freq_ghz', 10.0)):.0f} GHz, "
        f"D4 isotropic pitch = {pitch_mm:.2f} mm)",
        fontsize=11.5, fontweight="bold"
    )
    fig.savefig(out_dir / "02a_3d_layer_topdown_blueprint.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_02b_3d_cutaway_and_exploded(study_dir: Path, out_dir: Path, meta: dict) -> None:
    obj_fp = study_dir / "coating3d_2x2.obj"
    lay_fp = study_dir / "study4_layers.csv"
    if not obj_fp.exists() or not lay_fp.exists():
        return

    V_raw, G_raw, mtls = load_obj_groups(obj_fp)
    ldf = pd.read_csv(lay_fp).sort_values("layer")
    n_layers = len(ldf)
    d_mm = float(meta.get("d_mm_ref", 13.2))
    pitch_mm = float(meta.get("pitch_mm_ref", 13.2))
    ver_tag = str(meta.get("version_tag", "v11"))
    sub_name = str(meta.get("substrate", "Al_7075_T6"))
    adh_label = str(meta.get("adhesive_label", "RTV Silicone"))
    core_name = str(meta.get("core_name", "Syntactic_Foam_Core"))

    # Transform solver coords (x=depth from air down to PEC, y, z) -> visual coords (X=y, Y=z, Z=height up from PEC bottom)
    x_max_mesh = float(V_raw[:, 0].max())
    V_vis = np.stack([V_raw[:, 1], V_raw[:, 2], x_max_mesh - V_raw[:, 0]], axis=-1).astype(np.float32)

    def get_mtl(gname: str) -> tuple[np.ndarray, float, float]:
        m = mtls.get(gname, {"kd": np.array([0.7, 0.7, 0.7], dtype=np.float32), "ks": 0.16, "ns": 40.0})
        return m["kd"], max(0.14, m["ks"]), m["ns"]

    # -----------------------------------------------------------------------
    # LEFT PANEL: Assembled 2x2 Isometric View with Architectural Quarter-Cutaway
    #             Exposes nested multi-material 3D domes inside translucent foam core!
    # -----------------------------------------------------------------------
    cut_y = 1.18 * pitch_mm
    cut_z = 1.18 * pitch_mm
    cut_items = []
    for gname, faces in G_raw.items():
        kd, ks, ns = get_mtl(gname)
        cent = V_vis[faces].mean(axis=1)  # (M, 3) -> (X=y, Y=z, Z=up)

        if gname.startswith("core_"):
            # Remove front-facing quarter of solid core matrix; render rest as frosted solid translucent matrix (zero air pockets)
            keep = ~((cent[:, 0] < cut_y) & (cent[:, 1] < cut_z))
            cut_items.append({
                "name": gname, "verts": V_vis, "faces": faces[keep],
                "color": kd, "ks": 0.14, "ns": 28.0, "alpha": 0.38, "cull_back": False,
            })
        elif gname.startswith("ply0_"):
            # Quarter-cutaway on the outer aerodynamic fairing so you peer straight into the buried 3D domes!
            keep = ~((cent[:, 0] < cut_y) & (cent[:, 1] < cut_z))
            cut_items.append({
                "name": gname, "verts": V_vis, "faces": faces[keep],
                "color": kd, "ks": 0.22, "ns": 55.0, "alpha": 1.0, "cull_back": False,
            })
        elif gname.startswith("ply1_"):
            # Smaller inner corner step cutaway on Ply 1 to also expose Ply 2 & Ply 3 underneath!
            keep = ~((cent[:, 0] < 0.70 * pitch_mm) & (cent[:, 1] < 0.70 * pitch_mm))
            cut_items.append({
                "name": gname, "verts": V_vis, "faces": faces[keep],
                "color": kd, "ks": 0.20, "ns": 48.0, "alpha": 1.0, "cull_back": False,
            })
        elif gname == "metal_backplate":
            cut_items.append({
                "name": gname, "verts": V_vis, "faces": faces,
                "color": kd, "ks": 0.48, "ns": 80.0, "alpha": 1.0, "cull_back": False,
            })
        else:
            cut_items.append({
                "name": gname, "verts": V_vis, "faces": faces,
                "color": kd, "ks": 0.20, "ns": 45.0, "alpha": 1.0, "cull_back": False,
            })

    # Camera sits in front-left (+X/-Y/+Z -> actually looking toward front-corner (0,0)!)
    # View from (-X, -Y, +Z) => azim = 222 deg, elev = 30 deg looks RIGHT into the (y < cut_y, z < cut_z) cutaway corner!
    img_cut, proj_cut = render_3d_scene(
        cut_items, azim_deg=222.0, elev_deg=29.0, out_w=960, out_h=880, ssaa=2, padding=0.10
    )

    # -----------------------------------------------------------------------
    # RIGHT PANEL: Exploded Ply-by-Ply Isometric Stack (Vertical Z-Explode)
    # -----------------------------------------------------------------------
    tier_order = ["metal_backplate"]
    bond_keys = [k for k in G_raw.keys() if k.startswith("bond_")]
    tier_order.extend(bond_keys)
    for l in range(n_layers - 1, -1, -1):
        pk = [k for k in G_raw.keys() if k.startswith(f"ply{l}_")]
        tier_order.extend(pk)

    z_gap = 7.4 if n_layers <= 4 else 8.8  # mm vertical separation scaled cleanly for 4-ply or 5-ply stacks
    exp_items = []
    tier_centers: list[tuple[str, np.ndarray, tuple[float, float, float]]] = []
    for ti, gname in enumerate(tier_order):
        faces = G_raw[gname]
        kd, ks, ns = get_mtl(gname)
        z_shift = float(ti) * z_gap
        V_sh = V_vis.copy()
        V_sh[:, 2] += z_shift
        exp_items.append({
            "name": gname, "verts": V_sh, "faces": faces,
            "color": kd, "ks": 0.45 if gname == "metal_backplate" else 0.22,
            "ns": 75.0 if gname == "metal_backplate" else 48.0,
            "alpha": 1.0, "cull_back": False,
        })
        used_v = V_sh[np.unique(faces)]
        z_mid = float(0.5 * (used_v[:, 2].min() + used_v[:, 2].max()))
        tier_centers.append((gname, np.array([2.0 * pitch_mm, 0.0, z_mid], dtype=np.float32), tuple(kd.tolist())))

    img_exp, proj_exp = render_3d_scene(
        exp_items, azim_deg=226.0, elev_deg=24.0, out_w=1040, out_h=880, ssaa=2, padding=0.14
    )

    # Compose side-by-side high-res figure with clean explicit spacing (no suptitle overlap!)
    fig, axes = plt.subplots(1, 2, figsize=(18.4, 9.1),
                             gridspec_kw={"width_ratios": [1.0, 1.12]})
    fig.subplots_adjust(left=0.015, right=0.985, top=0.86, bottom=0.085, wspace=0.03)

    # Left: Assembled cutaway
    ax = axes[0]
    ax.imshow(img_cut)
    ax.axis("off")
    ax.set_title(
        f"Assembled 2x2 Array — Tiered Quarter-Cutaway\n"
        f"(void-free solid {core_name} filler — zero air pockets — cut back to expose 3D domes)",
        fontsize=10.1, fontweight="bold", pad=10
    )

    # Draw incoming RF wave arrow on top of cutaway
    p_top = proj_cut(np.array([pitch_mm, pitch_mm, x_max_mesh + 1.0]))[0]
    p_air = proj_cut(np.array([pitch_mm, pitch_mm, x_max_mesh + 7.5]))[0]
    ax.annotate("", xy=(p_top[0], p_top[1]), xytext=(p_air[0], p_air[1]),
                arrowprops=dict(arrowstyle="-|>,head_length=0.8,head_width=0.45", lw=2.3, color="#0284c7"))
    ax.text(p_air[0] + 10, p_air[1] + 2, "Incident RF wave\n(all azimuths 0-360 deg)",
            fontsize=8.3, fontweight="bold", color="#0369a1", va="top")

    # Footprint dimension bar cleanly offset below aluminum baseplate
    p_c0 = proj_cut(np.array([0.0, 0.0, 0.0]))[0]
    p_c1 = proj_cut(np.array([2.0 * pitch_mm, 0.0, 0.0]))[0]
    ax.plot([p_c0[0], p_c1[0]], [p_c0[1] + 38, p_c1[1] + 38], color="#0f172a", lw=1.7)
    ax.plot([p_c0[0], p_c0[0]], [p_c0[1] + 29, p_c0[1] + 46], color="#0f172a", lw=1.4)
    ax.plot([p_c1[0], p_c1[0]], [p_c1[1] + 29, p_c1[1] + 46], color="#0f172a", lw=1.4)
    ax.text(0.5 * (p_c0[0] + p_c1[0]) + 18, 0.5 * (p_c0[1] + p_c1[1]) + 64,
            f"2x2 array = {2.0*pitch_mm:.1f} x {2.0*pitch_mm:.1f} mm  (d = {d_mm:.2f} mm)",
            ha="center", va="top", fontsize=8.4, fontweight="bold", color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.82, edgecolor="none"))

    # Right: Exploded ply-by-ply stack with vertical corner guide rails & tier labels
    ax = axes[1]
    ax.imshow(img_exp)
    ax.axis("off")
    ax.set_title(
        f"Exploded Ply-by-Ply 3D Stack  (Solid {core_name} filler hidden to show embedded domes)\n"
        f"({n_layers} patterned plies + {adh_label} bondline + {sub_name} backing plate)",
        fontsize=10.1, fontweight="bold", pad=10
    )

    # Corner vertical alignment rails connecting bottom plate to top fairing
    z_bot_e = 0.0
    z_top_e = x_max_mesh + float(len(tier_order) - 1) * z_gap
    for cx_r, cy_r in [(0.0, 0.0), (2.0 * pitch_mm, 0.0), (0.0, 2.0 * pitch_mm), (2.0 * pitch_mm, 2.0 * pitch_mm)]:
        pb = proj_exp(np.array([cx_r, cy_r, z_bot_e]))[0]
        pt = proj_exp(np.array([cx_r, cy_r, z_top_e]))[0]
        ax.plot([pb[0], pt[0]], [pb[1], pt[1]], color="#64748b", lw=0.8, ls=":", alpha=0.55)

    # Compute physical bondline thickness in mm from active adhesive in study4_bondline_audit.csv
    bond_mm_str = "~0.45mm"
    bond_fp = study_dir / "study4_bondline_audit.csv"
    if bond_fp.exists():
        bdf_m = pd.read_csv(bond_fp)
        aid = str(meta.get("adhesive_id", ""))
        row_b = bdf_m[bdf_m["adhesive_id"] == aid]
        if not row_b.empty:
            lam0_mm_ref = 299.792458 / max(0.1, float(meta.get("ref_freq_ghz", 10.0)))
            b_mm = float(row_b["thick_lam0"].iloc[0]) * lam0_mm_ref
            bond_mm_str = f"~{b_mm:.2f}mm"

    # Clean tier callout badges along right side
    ply_mm = d_mm / float(n_layers)
    for gname, anchor_w, col in tier_centers:
        pa = proj_exp(anchor_w)[0]
        if gname == "metal_backplate":
            lbl = f"PEC Backplate: {sub_name}"
        elif gname.startswith("bond_"):
            lbl = f"Bondline ({bond_mm_str}): {adh_label}"
        elif gname.startswith("ply"):
            li = int(gname[3])
            row = ldf.iloc[li]
            lbl = f"Ply {li} ({ply_mm:.1f}mm): {row['material']} ({row['fill_frac']*100:.0f}%)"
        else:
            lbl = gname
        tx = min(1020.0, max(pa[0] + 38.0, 745.0))
        ax.annotate(
            lbl,
            xy=(pa[0], pa[1]), xytext=(tx, pa[1]),
            ha="left", va="center", fontsize=8.0, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", lw=1.0, color="#475569"),
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.90, edgecolor=col, linewidth=1.8),
        )

    # Shared material legend bar across bottom
    handles = [
        patches.Patch(facecolor=(float(meta.get("core_r", 0.95)), float(meta.get("core_g", 0.94)),
                                 float(meta.get("core_b", 0.84))), edgecolor="#64748b",
                      label=f"{core_name} (translucent matrix)"),
    ]
    seen = set()
    for _, row in ldf.iterrows():
        mn = str(row["material"])
        if mn not in seen:
            seen.add(mn)
            handles.append(patches.Patch(facecolor=(float(row["r"]), float(row["g"]), float(row["b"])),
                                         edgecolor="#1e293b", label=mn))
    handles.append(patches.Patch(facecolor=(0.85, 0.28, 0.22), edgecolor="#1e293b", label=f"Bondline: {adh_label}"))
    handles.append(patches.Patch(facecolor=(0.62, 0.68, 0.75), edgecolor="#1e293b", label=f"Substrate: {sub_name}"))
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 6),
               frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.4,
               bbox_to_anchor=(0.5, 0.015))

    fig.suptitle(
        f"{ver_tag} Full 3D Multi-Material Architecture Render  "
        f"(Watertight Marching-Cubes CAD Mesh, Zero External Viewer Needed)",
        fontsize=12.4, fontweight="bold", y=0.975
    )
    fig.savefig(out_dir / "02b_3d_cutaway_and_exploded.png", dpi=180)
    plt.close(fig)


def plot_02c_3d_slices_and_fields(study_dir: Path, out_dir: Path, meta: dict) -> None:
    sl_fp = study_dir / "study4_slices_full.csv"
    vol_fp = study_dir / "study4_volume.csv"
    if not sl_fp.exists() or not vol_fp.exists():
        return

    sdf = pd.read_csv(sl_fp)
    vdf = pd.read_csv(vol_fp)
    cat_names, cat_cols = parse_catalog_colors(meta)
    ver_tag = str(meta.get("version_tag", "v11"))
    d_mm = float(meta.get("d_mm_ref", 13.2))
    pitch_mm = float(meta.get("pitch_mm_ref", 13.2))
    coat_nx = int(meta.get("coat_nx", 16))
    ny = int(meta.get("ny", 16))
    nz = int(meta.get("nz", 16))
    cpl = int(meta.get("cells_per_layer", 4))
    vox_mm = d_mm / float(coat_nx)
    core_name = str(meta.get("core_name", "Syntactic_Foam_Core"))
    core_rgb = (float(meta.get("core_r", 0.95)), float(meta.get("core_g", 0.94)), float(meta.get("core_b", 0.84)))

    # Discrete material colormap: -2=air, -1=core, 0..5=catalog, 6=PEC
    cmap_colors = [(0.97, 0.98, 1.00), core_rgb] + cat_cols + [(0.52, 0.56, 0.62)]
    mat_cmap = ListedColormap(cmap_colors)
    mat_norm = BoundaryNorm(np.arange(-2.5, 7.5, 1.0), len(cmap_colors))

    def get_slice_2d(sname: str, col: str, tile2: bool = True):
        sub = sdf[sdf["slice"] == sname].sort_values(["it", "ix"])
        nx_s = sub["ix"].nunique()
        nt_s = sub["it"].nunique()
        xs = sub["x_mm"].to_numpy()[:nx_s]
        ts = sub["t_mm"].to_numpy()[::nx_s]
        arr = sub[col].to_numpy().reshape(nt_s, nx_s)
        if tile2:
            arr = np.tile(arr, (2, 1))
            dt = ts[1] - ts[0] if len(ts) > 1 else vox_mm
            ts = np.concatenate([ts, ts + nt_s * dt])
        return xs, ts, arr

    fig, axes = plt.subplots(2, 4, figsize=(18.8, 8.8), constrained_layout=True)

    # Row 0, Panels 0-2: 3 orthogonal/diagonal cross-sections (zoomed cleanly around coating + air buffer + PEC)
    for pi, (sname, stitle, ylab) in enumerate([
        ("xy_center", "x-y Center Slice (z = P/2, dome peaks)", "y (mm) [2x tiled]"),
        ("xy_seam",   "x-y Seam Slice (z = 0, tile valleys)",   "y (mm) [2x tiled]"),
        ("diag45",    "45 deg Diagonal Slice (y = z)",          "diagonal s (mm) [2x tiled]"),
    ]):
        ax = axes[0, pi]
        xs, ts, mid = get_slice_2d(sname, "mat_id", tile2=True)
        _, _, rn = get_slice_2d(sname, "rho_nominal", tile2=True)
        _, _, re = get_slice_2d(sname, "rho_eroded", tile2=True)
        _, _, rd = get_slice_2d(sname, "rho_dilated", tile2=True)
        ext = [xs[0] - 0.5 * vox_mm, xs[-1] + 0.5 * vox_mm, 0.0, ts[-1] + 0.5 * (ts[1] - ts[0])]
        ax.imshow(mid, origin="lower", extent=ext, cmap=mat_cmap, norm=mat_norm, interpolation="nearest", aspect="auto")
        if re.min() < 0.5 < re.max():
            ax.contour(xs, ts, re, levels=[0.5], colors="#06b6d4", linewidths=0.8)
        if rd.min() < 0.5 < rd.max():
            ax.contour(xs, ts, rd, levels=[0.5], colors="#ef4444", linewidths=0.8, linestyles="--")
        ax.axvline(0.0, color="#0284c7", lw=1.2, ls="--")
        ax.axvline(d_mm, color="#111827", lw=1.6, ls="-")
        ax.axhline(0.5 * ext[3], color="#475569", lw=0.85, ls=":", alpha=0.8)
        ax.set_xlim(-6.0, d_mm + 4.5)
        ax.set_xlabel("depth x from air face (mm)")
        ax.set_ylabel(ylab)
        ax.set_title(stitle, fontsize=9.3, fontweight="bold")

    # Row 0, Panel 3: Top-Down Buried Absorber Elevation / Dome Topography Map (x_top of internal Plies 1..3)
    ax = axes[0, 3]
    rn_vol = vdf["rho_nominal"].to_numpy().reshape(nz, ny, coat_nx)
    rn_2x2 = np.tile(rn_vol, (2, 2, 1))
    # First depth x (mm) inside Plies 1..3 (cix >= cpl) where absorber solid appears -> shows 3D hill/dome heights!
    buried_depth = np.full((2 * nz, 2 * ny), d_mm, dtype=np.float64)
    for iz_i in range(2 * nz):
        for iy_i in range(2 * ny):
            hits = np.where(rn_2x2[iz_i, iy_i, cpl:] >= 0.5)[0]
            if len(hits) > 0:
                buried_depth[iz_i, iy_i] = (cpl + hits[0]) * vox_mm
    # Convert depth from front -> elevation height UPWARD from PEC backplate (d_mm - depth)!
    dome_height = d_mm - buried_depth
    ys = (np.arange(2 * ny) + 0.5) * vox_mm
    zs = (np.arange(2 * nz) + 0.5) * vox_mm
    im_h = ax.imshow(dome_height, origin="lower", extent=[0, 2 * pitch_mm, 0, 2 * pitch_mm],
                     cmap="terrain", vmin=0.0, vmax=d_mm - cpl * vox_mm, interpolation="bilinear")
    if dome_height.max() - dome_height.min() > 0.5:
        cs = ax.contour(ys, zs, dome_height, levels=5, colors="#0f172a", linewidths=0.75, alpha=0.75)
        ax.clabel(cs, fmt="%.1f", fontsize=6.6, inline=True)
    ax.axvline(pitch_mm, color="#1e293b", lw=0.9, ls=":")
    ax.axhline(pitch_mm, color="#1e293b", lw=0.9, ls=":")
    cb = fig.colorbar(im_h, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("internal dome height above PEC (mm)", fontsize=7.6)
    ax.set_xlabel("y (mm) [2x2 array]")
    ax.set_ylabel("z (mm)")
    n_lay_m = int(meta.get("n_layers", 4))
    ax.set_title(f"3D Internal Absorber Dome Elevation Map\n(height of Plies 1-{n_lay_m - 1} rising from PEC)",
                 fontsize=9.0, fontweight="bold")

    # Row 1: Full 3D Vector |E|_rms (0 deg, 45 deg phi=0, 45 deg phi=45) and 3D Physical Temperature on xy_center
    xs, ts, rn_c = get_slice_2d("xy_center", "rho_nominal", tile2=True)
    ext_f = [xs[0] - 0.5 * vox_mm, xs[-1] + 0.5 * vox_mm, 0.0, ts[-1] + 0.5 * (ts[1] - ts[0])]
    for pi, (col, cmap, ttl, cblab, zoom_coat) in enumerate([
        ("e_rms_0",      "magma",   "|E|_rms (0 deg broadband)",       "|E|_rms (norm.)", False),
        ("e_rms_45_p0",  "magma",   "|E|_rms (45 deg, phi=0 deg s)",   "|E|_rms (norm.)", False),
        ("e_rms_45_p45", "magma",   "|E|_rms (45 deg, phi=45 deg s)",  "|E|_rms (norm.)", False),
        ("temperature",  "inferno", "3D Physical Temp T(x,y) (deg C)", "Temperature (deg C)", True),
    ]):
        ax = axes[1, pi]
        _, _, fld = get_slice_2d("xy_center", col, tile2=True)
        if zoom_coat:
            vmin = max(20.0, float(meta.get("t_back_hot", 35.0)) - 2.0)
            vmax = max(vmin + 5.0, float(fld.max()) + 1.0)
            im = ax.imshow(fld, origin="lower", extent=ext_f, cmap=cmap, vmin=vmin, vmax=vmax,
                           interpolation="bilinear", aspect="auto")
            ax.set_xlim(-1.5, d_mm + 2.5)
        else:
            im = ax.imshow(fld, origin="lower", extent=ext_f, cmap=cmap, interpolation="bilinear", aspect="auto")
            ax.set_xlim(-11.0, d_mm + 4.0)
        if rn_c.min() < 0.5 < rn_c.max():
            ax.contour(xs, ts, rn_c, levels=[0.5], colors="cyan" if zoom_coat else "white", linewidths=0.75, alpha=0.85)
        ax.axvline(0.0, color="#38bdf8", lw=1.0, ls="--", alpha=0.85)
        ax.axvline(d_mm, color="#e5e7eb", lw=1.3, ls="-")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(cblab, fontsize=7.6)
        ax.set_xlabel("depth x from air face (mm)")
        ax.set_ylabel("y (mm) [2x tiled]" if pi == 0 else "")
        ax.set_title(ttl, fontsize=9.3, fontweight="bold")

    # Compact bottom legend for Row 0 material IDs
    handles = [
        patches.Patch(facecolor=(0.97, 0.98, 1.00), edgecolor="#94a3b8", label="Air"),
        patches.Patch(facecolor=core_rgb, edgecolor="#64748b", label=core_name),
    ]
    used_ids = set(np.unique(sdf["mat_id"].to_numpy()).astype(int))
    for k in range(len(cat_names)):
        if k in used_ids:
            handles.append(patches.Patch(facecolor=cat_cols[k], edgecolor="#1e293b", label=cat_names[k]))
    handles.append(patches.Patch(facecolor=(0.52, 0.56, 0.62), edgecolor="#1e293b", label=f"PEC ({meta.get('substrate', 'Metal')})"))
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 7),
               frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.2,
               bbox_to_anchor=(0.5, -0.045))
    fig.suptitle(
        f"{ver_tag} 3D Orthogonal Cross-Sections, Buried Dome Elevation & Full-Vector EM/Thermal Fields",
        fontsize=11.5, fontweight="bold"
    )
    fig.savefig(out_dir / "02c_3d_slices_and_fields.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_02d_3d_angular_isotropy_polar(study_dir: Path, out_dir: Path, meta: dict) -> None:
    fp = study_dir / "study4_polar_isotropy.csv"
    if not fp.exists():
        return
    df = pd.read_csv(fp)
    ver_tag = str(meta.get("version_tag", "v11"))

    thetas = np.sort(df["theta_deg"].unique())
    phis_oct = np.sort(df["phi_deg"].unique())  # [0, 22.5, 45]

    def build_full_360(pol: str):
        sub = df[df["pol"] == pol]
        grid_oct = np.zeros((len(thetas), len(phis_oct)))
        for i, th in enumerate(thetas):
            for j, ph in enumerate(phis_oct):
                v = sub[(np.isclose(sub["theta_deg"], th)) & (np.isclose(sub["phi_deg"], ph))]["absorption"]
                grid_oct[i, j] = float(v.iloc[0]) if len(v) > 0 else np.nan

        # Exact D4 unfolding from fundamental wedge [0, 45] -> [0, 360]
        # Every angle phi in [0, 360] folds to phi_w = min(phi % 90, 90 - (phi % 90)) in [0, 45]
        interp_oct = RegularGridInterpolator((thetas, phis_oct), grid_oct * 100.0, method="linear")
        th_fine = np.linspace(0.0, float(thetas.max()), 90)
        ph_fine = np.linspace(0.0, 360.0, 241)
        TH, PH = np.meshgrid(th_fine, ph_fine, indexing="ij")
        ph_mod = np.mod(PH, 90.0)
        ph_fold = np.minimum(ph_mod, 90.0 - ph_mod)
        pts = np.stack([TH.ravel(), ph_fold.ravel()], axis=-1)
        Z = interp_oct(pts).reshape(TH.shape)
        return np.deg2rad(PH), TH, Z, grid_oct * 100.0

    fig = plt.figure(figsize=(17.6, 5.6), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.05, 1.25])

    vmin_p = max(55.0, float(df["absorption"].min()) * 100.0 - 4.0)
    for pi, (pol, ttl) in enumerate([
        ("s", "s-pol (TE) Full-Hemisphere Absorption (%)"),
        ("p", "p-pol (TM) Full-Hemisphere Absorption (%)"),
    ]):
        ax = fig.add_subplot(gs[0, pi], projection="polar")
        PH_rad, TH, Z, _ = build_full_360(pol)
        cf = ax.pcolormesh(PH_rad, TH, Z, cmap="viridis", vmin=vmin_p, vmax=100.0, shading="auto")
        lvls = [l for l in [80.0, 85.0, 90.0, 95.0] if Z.min() < l < Z.max()]
        if lvls:
            cs = ax.contour(PH_rad, TH, Z, levels=lvls, colors="white", linewidths=0.95, alpha=0.9)
            ax.clabel(cs, fmt="%.0f%%", fontsize=7.5, inline=True)
        ax.set_rmax(float(thetas.max()))
        ax.set_rticks([15, 30, 45, 55])
        ax.set_yticklabels([])
        ax.grid(color="#0f172a", alpha=0.28, linestyle=":", linewidth=0.8)
        for r_v in [15, 30, 45, 55]:
            ax.text(np.deg2rad(67.5), r_v, f"{r_v}°", ha="center", va="center",
                    fontsize=7.3, fontweight="bold", color="#0f172a",
                    bbox=dict(boxstyle="round,pad=0.14", facecolor="white", alpha=0.78, edgecolor="none"))
        ax.set_title(ttl, fontsize=10.0, fontweight="bold", pad=12)
        cb = fig.colorbar(cf, ax=ax, fraction=0.048, pad=0.08, shrink=0.86)
        cb.set_label("absorption A (%)", fontsize=8.2)

    # Panel 3: Direct azimuthal ripple comparison across phi = 0, 22.5, 45 deg for s-pol and p-pol
    ax = fig.add_subplot(gs[0, 2])
    styles = [
        ("s", 0.0,  "s-pol, phi = 0 deg",    "o", "-",  "#2563eb"),
        ("s", 22.5, "s-pol, phi = 22.5 deg", "s", "--", "#38bdf8"),
        ("s", 45.0, "s-pol, phi = 45 deg",   "^", ":",  "#1d4ed8"),
        ("p", 0.0,  "p-pol, phi = 0 deg",    "o", "-",  "#dc2626"),
        ("p", 22.5, "p-pol, phi = 22.5 deg", "s", "--", "#f97316"),
        ("p", 45.0, "p-pol, phi = 45 deg",   "^", ":",  "#991b1b"),
    ]
    max_ripple = 0.0
    for pol in ("s", "p"):
        for th in thetas:
            vals = df[(df["pol"] == pol) & (np.isclose(df["theta_deg"], th))]["absorption"].to_numpy() * 100.0
            if len(vals) >= 2:
                max_ripple = max(max_ripple, float(vals.max() - vals.min()))
    for pol, ph, lab, mk, ls, col in styles:
        sub = df[(df["pol"] == pol) & (np.isclose(df["phi_deg"], ph))].sort_values("theta_deg")
        if not sub.empty:
            ax.plot(sub["theta_deg"], sub["absorption"] * 100.0, marker=mk, linestyle=ls,
                    linewidth=1.9, markersize=5.5, color=col, label=lab)
    ax.axhline(90.0, color="#64748b", lw=0.95, ls="--", label="90% (-10 dB)")
    ax.set_xlabel("incidence angle theta (deg)")
    ax.set_ylabel("3D power absorption A = 1 - R (%)")
    ax.set_xlim(-2.0, 58.0)
    ax.set_ylim(max(50.0, vmin_p - 5.0), 102.0)
    ax.set_title(f"Azimuthal Ripple (max delta 0-360 deg = {max_ripple:.2f}%)",
                 fontsize=9.6, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="lower left", ncol=2)

    fig.suptitle(
        f"{ver_tag} 3D Full-Hemisphere Polar Isotropy Audit  (D4-Symmetric Bloch-Periodic Vector Maxwell, theta = 0-55 deg, phi = 0-360 deg)",
        fontsize=11.3, fontweight="bold"
    )
    fig.savefig(out_dir / "02d_3d_angular_isotropy_polar.png", dpi=180)
    plt.close(fig)


# ===========================================================================
# FULL ENGINEERING & BENCHMARK SUITE FOR STUDY 4 (01, 03-10)
# ===========================================================================

def plot_study4_suite(data_dir: Path, out_dir: Path) -> None:
    study_dir = data_dir / "study4"
    if not study_dir.exists():
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = load_meta(study_dir)
    ver_tag = str(meta.get("version_tag", "v11"))
    prof_id = str(meta.get("profile_id", "subsonic"))
    f0_run = float(meta.get("carrier_f0", 2.64))
    sub_name = str(meta.get("substrate", "Al_7075_T6"))
    d_lam0 = float(meta.get("d_lam0", 0.44))
    d_mm = float(meta.get("d_mm_ref", 13.2))

    # --- 4-Figure 3D Visual Inspection Pack ---
    plot_02a_layer_topdown_blueprint(study_dir, out_dir, meta)
    plot_02b_3d_cutaway_and_exploded(study_dir, out_dir, meta)
    plot_02c_3d_slices_and_fields(study_dir, out_dir, meta)
    plot_02d_3d_angular_isotropy_polar(study_dir, out_dir, meta)

    # --- 01: Convergence ---
    conv_fp = study_dir / "study4_convergence.csv"
    if conv_fp.exists():
        cdf = pd.read_csv(conv_fp)
        if len(cdf) > 0:
            fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4), constrained_layout=True)

            ax = axes[0, 0]
            ax.plot(cdf["epoch"], cdf["total_loss"], lw=2.0, label="total loss")
            ax.plot(cdf["epoch"], cdf["phys_loss"], lw=1.6, ls="--", label="physics loss")
            ax.plot(cdf["epoch"], cdf["L_eroded"], ls=":", alpha=0.85, label="eroded (0 deg)")
            ax.plot(cdf["epoch"], cdf["L_dilated"], ls="-.", alpha=0.85, label="dilated (0 deg)")
            ax.set_xlabel("epoch")
            ax.set_ylabel("loss")
            ax.set_title(f"{ver_tag} 3D objective & fabrication triplet")
            ax.legend(frameon=False, fontsize=8.5)

            ax = axes[0, 1]
            for col, lab, ls in [
                ("A_0", "0 deg broadband (s=p)", "-"),
                ("A_30s", "30 deg s-pol", "--"),
                ("A_30p", "30 deg p-pol", "-."),
                ("A_45s_p0", "45 deg phi=0 s-pol", ":"),
                ("A_45p_p0", "45 deg phi=0 p-pol", "--"),
                ("A_45s_p45", "45 deg phi=45 s-pol", "-."),
                ("A_45p_p45", "45 deg phi=45 p-pol", ":"),
            ]:
                if col in cdf.columns:
                    ax.plot(cdf["epoch"], cdf[col] * 100.0, ls=ls, lw=1.6, label=lab)
            ax.axhline(90.0, color="#64748b", lw=0.9, ls="--", alpha=0.6)
            ax.set_xlabel("epoch")
            ax.set_ylabel("3D absorption A (%)")
            ax.set_ylim(20.0, 102.0)
            ax.set_title("3D multi-angle, dual-pol & azimuthal absorption")
            ax.legend(frameon=False, fontsize=7.6, ncol=2, loc="lower right")

            ax = axes[1, 0]
            ax.plot(cdf["epoch"], cdf["vol_frac"], lw=1.8, label="solid fill fraction")
            ax.plot(cdf["epoch"], cdf["grayness"], ls="--", lw=1.7, label="3D grayness")
            ax.plot(cdf["epoch"], cdf["discreteness"], ls="-.", lw=1.8, label="material discreteness")
            ax.set_xlabel("epoch")
            ax.set_ylabel("fraction")
            ax.set_ylim(0.0, 1.05)
            ax.set_title("3D binarization & layer material convergence")
            ax.legend(frameon=False, fontsize=8.4)

            ax = axes[1, 1]
            l1, = ax.plot(cdf["epoch"], cdf["areal_mass"] * d_mm, lw=1.9, color="#2563eb", label="areal mass (kg/m^2)")
            ax2 = ax.twinx()
            l2, = ax2.plot(cdf["epoch"], cdf["peak_temp"], ls="--", lw=1.8, color="#dc2626", label="peak T (deg C)")
            ax.set_xlabel("epoch")
            ax.set_ylabel("areal mass (kg/m^2 @ 10 GHz)", color="#2563eb")
            ax2.set_ylabel("peak physical temp (deg C)", color="#dc2626")
            ax.set_title("Areal mass & coupled 3D thermal trajectory")
            ax.legend([l1, l2], ["areal mass (kg/m^2)", "peak T (deg C)"], frameon=False, fontsize=8.4)

            fig.savefig(out_dir / "01_study4_convergence.png", dpi=180)
            plt.close(fig)

    # --- 03: Broadband S11(f) + 3D Tolerance Audit ---
    s11_fp = study_dir / "study4_s11_probes.csv"
    tol_fp = study_dir / "study4_tolerance_audit.csv"
    if s11_fp.exists() and tol_fp.exists():
        sdf = pd.read_csv(s11_fp)
        tdf = pd.read_csv(tol_fp)
        dt = float(meta.get("dt", 0.005))

        fig, axes = plt.subplots(1, 2, figsize=(15.0, 5.2), constrained_layout=True)

        ax = axes[0]
        fn_grid = np.linspace(0.46, 1.54, 120)
        for cname, lab, ls, lw, col in [
            ("0deg_s", "0 deg s-pol (3D broadband)", "-",  2.4, "#2563eb"),
            ("0deg_p", "0 deg p-pol (D4 exact match)", "--", 1.8, "#f97316"),
        ]:
            sub = sdf[sdf["case"] == cname].sort_values("step")
            if sub.empty:
                continue
            t = sub["t"].to_numpy()
            scat = sub["scat"].to_numpy()
            pec = sub["pec"].to_numpy()
            s11_db = []
            for fn in fn_grid:
                w = 2.0 * np.pi * fn * f0_run
                ex_w = np.exp(-1j * w * t)
                ps = np.abs(np.sum(scat * ex_w)) ** 2
                pp = max(1e-30, np.abs(np.sum(pec * ex_w)) ** 2)
                s11_db.append(10.0 * np.log10(np.clip(ps / pp, 1e-6, 10.0)))
            ax.plot(fn_grid, s11_db, ls=ls, lw=lw, color=col, label=lab)
        ax.axhline(-10.0, color="#64748b", ls="--", lw=1.0, label="-10 dB (90% abs)")
        ax.axhline(-20.0, color="#94a3b8", ls=":", lw=1.0, label="-20 dB (99% abs)")
        ax.set_xlabel(rf"normalized frequency $f / f_0$  ($f_0 = {f0_run:.2f}\,c/L$)")
        ax.set_ylabel("reflection loss S11 (dB vs PEC)")
        ax.set_ylim(-35.0, 2.0)
        ax.set_title(f"{ver_tag} 3D broadband S11(f) & D4 s/p isotropy check")
        ax.legend(frameon=False, fontsize=8.3, loc="lower left")

        ax = axes[1]
        cases_ord = ["0deg_broadband", "30deg_p0_s", "30deg_p0_p", "45deg_p0_s", "45deg_p0_p", "45deg_p45_s", "45deg_p45_p"]
        c_disp = ["0 deg\n(s=p)", "30 deg\ns-pol", "30 deg\np-pol", "45 p0\ns-pol", "45 p0\np-pol", "45 p45\ns-pol", "45 p45\np-pol"]
        vars_ord = ["nominal", "eroded", "dilated", "mat_lo", "mat_hi"]
        v_labels = ["Nominal", "Eroded", "Dilated", "Mat -10%", "Mat +10%"]
        piv = tdf.pivot(index="case", columns="variant", values="absorption").reindex(cases_ord)[vars_ord] * 100.0
        piv.index = c_disp
        piv.columns = v_labels
        piv.plot(kind="bar", ax=ax, width=0.82, color=["#2563eb", "#06b6d4", "#ef4444", "#f59e0b", "#8b5cf6"])
        ax.axhline(90.0, color="#64748b", ls="--", lw=0.9)
        ax.set_ylim(50.0, 104.0)
        ax.set_ylabel("snapped discrete 3D absorption (%)")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=0, labelsize=8.0)
        ax.set_title("Discrete 3D tolerance & permittivity/permeability audit")
        ax.legend(frameon=False, fontsize=7.6, ncol=3, loc="lower left")

        fig.savefig(out_dir / "03_study4_s11_tolerance.png", dpi=180)
        plt.close(fig)

    # --- 04: Layer Material Evolution ---
    h_fp = study_dir / "study4_layer_history.csv"
    l_fp = study_dir / "study4_layers.csv"
    if h_fp.exists() and l_fp.exists():
        hdf = pd.read_csv(h_fp)
        ldf = pd.read_csv(l_fp).sort_values("layer")
        if len(hdf) > 0:
            n_layers = len(ldf)
            p_cols = [c for c in hdf.columns if c.startswith("p_")]
            _, cat_cols = parse_catalog_colors(meta)

            fig, axes = plt.subplots(1, n_layers, figsize=(3.7 * n_layers, 4.2), constrained_layout=True, sharey=True)
            for l in range(n_layers):
                ax = axes[l]
                sub = hdf[hdf["layer"] == l].sort_values("epoch")
                for k, pc in enumerate(p_cols):
                    ax.plot(sub["epoch"], sub[pc], lw=1.9, color=cat_cols[k % len(cat_cols)], label=pc[2:])
                win_m = str(ldf.iloc[l]["material"])
                ax.set_title(f"Ply {l} -> {win_m}\n(fill {ldf.iloc[l]['fill_frac']*100:.0f}%, Tpk {ldf.iloc[l]['peak_temp_c']:.1f}C)",
                             fontsize=8.6, fontweight="bold")
                ax.set_xlabel("epoch")
                if l == 0:
                    ax.set_ylabel("softmax selection weight")
                ax.set_ylim(-0.03, 1.06)
            axes[-1].legend(frameon=False, fontsize=7.4, loc="center right")
            fig.suptitle(f"{ver_tag} Layer-Locked Material Softmax Annealing Trajectory", fontsize=11.0, fontweight="bold")
            fig.savefig(out_dir / "04_study4_layer_evolution.png", dpi=180)
            plt.close(fig)

    # --- 05: Curie Thermal Sweep ---
    th_fp = study_dir / "study4_thermal_sweep.csv"
    if th_fp.exists():
        df = pd.read_csv(th_fp)
        fig, ax = plt.subplots(figsize=(9.5, 4.8), constrained_layout=True)
        for des, cname, lab, ls, mk, col in [
            ("optimized_3d",    "0deg_broadband", f"{ver_tag} 3D (0 deg)",       "-",  "o", "#2563eb"),
            ("optimized_3d",    "45deg_p0_s",     f"{ver_tag} 3D (45 deg s)",    "--", "s", "#0891b2"),
            ("optimized_3d",    "45deg_p0_p",     f"{ver_tag} 3D (45 deg p)",    "-.", "^", "#0d9488"),
            ("ferrite_control", "0deg_broadband", "Uniform NiZn_Ferrite (0 deg)",":",  "x", "#dc2626"),
            ("ferrite_control", "45deg_p0_s",     "Uniform NiZn_Ferrite (45s)",  ":",  "d", "#f97316"),
        ]:
            sub = df[(df["design"] == des) & (df["case"] == cname)].sort_values("t_soak_c")
            if not sub.empty:
                ax.plot(sub["t_soak_c"], sub["absorption"] * 100.0, ls=ls, marker=mk, lw=1.9, color=col, label=lab)
        ax.axvline(200.0, color="#dc2626", ls="--", lw=1.1, alpha=0.75)
        ax.text(207.0, 35.0, "NiZn Ferrite\nCurie ~200 C", fontsize=8.0, color="#b91c1c")
        ax.set_xlabel("uniform soak temperature (deg C)")
        ax.set_ylabel("3D broadband absorption (%)")
        ax.set_ylim(20.0, 103.0)
        t_max_sw = int(round(float(df["t_soak_c"].max())))
        ax.set_title(f"{ver_tag} High-Temperature & Curie Stability Sweep (25 -> {t_max_sw} C)")
        ax.legend(frameon=False, fontsize=8.2, loc="lower left", ncol=2)
        fig.savefig(out_dir / "05_study4_curie_thermal_sweep.png", dpi=180)
        plt.close(fig)

    # --- 06: Amplitude Audit ---
    amp_fp = study_dir / "study4_amplitude_audit.csv"
    if amp_fp.exists():
        adf = pd.read_csv(amp_fp).sort_values("amp_scale")
        fig, ax = plt.subplots(figsize=(8.4, 4.6), constrained_layout=True)
        l1, = ax.plot(adf["amp_scale"], adf["absorption"] * 100.0, "o-", lw=2.0, color="#2563eb", label="3D 0 deg absorption (%)")
        ax.set_xlabel("incident E-field amplitude multiplier (power ~ E^2)")
        ax.set_ylabel("absorption (%)", color="#2563eb")
        ax.set_ylim(70.0, 102.0)
        ax2 = ax.twinx()
        l2, = ax2.plot(adf["amp_scale"], adf["peak_temp_c"], "s--", lw=2.0, color="#dc2626", label="peak physical temp (deg C)")
        ax2.set_ylabel("peak temperature (deg C)", color="#dc2626")
        ax.set_title(f"{ver_tag} High-Power Incident Amplitude Stress Test (1x -> 30x E, 900x Power)")
        ax.legend([l1, l2], ["3D 0 deg absorption (%)", "peak physical temp (deg C)"], frameon=False, loc="center right")
        fig.savefig(out_dir / "06_study4_amplitude_audit.png", dpi=180)
        plt.close(fig)

    # --- 07: Weather Contamination & Front Ablation ---
    wa_fp = study_dir / "study4_weather_ablation_audit.csv"
    if wa_fp.exists():
        wdf = pd.read_csv(wa_fp)
        fig, axes = plt.subplots(1, 2, figsize=(14.4, 4.8), constrained_layout=True)

        ax = axes[0]
        coat_nx_m = int(meta.get("coat_nx", 16))
        v_mm = d_mm / float(max(1, coat_nx_m))
        ab_ord = ["clean", "abl_1cell", "abl_2cell", "abl_3cell"]
        ab_lbl = ["Clean\n(0 mm)", f"1 cell\n(-{v_mm:.1f}mm)", f"2 cells\n(-{2*v_mm:.1f}mm)", f"3 cells\n(-{3*v_mm:.1f}mm)"]
        sub_a = wdf[wdf["category"] == "ablation"]
        piv_a = sub_a.pivot(index="scenario", columns="case", values="absorption").reindex(ab_ord) * 100.0
        piv_a.index = ab_lbl
        piv_a.plot(kind="bar", ax=ax, width=0.76, color=["#2563eb", "#0891b2", "#f59e0b"])
        for c in ax.containers:
            ax.bar_label(c, fmt="%.1f", fontsize=7.0, padding=1.5)
        ax.set_ylim(50.0, 106.0)
        ax.set_ylabel("3D absorption (%)")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=0)
        ax.set_title("Progressive front-face erosion / ablation")
        ax.legend(frameon=False, fontsize=7.8, loc="lower left")

        ax = axes[1]
        wt_ord = ["clean", "dirty_dust", "wet_rain", "dirty_mud_soot", "wet_salt"]
        wt_lbl = ["Clean", "Dry Dust", "Fresh Rain", "Mud+Soot", "Salt Water"]
        sub_w = wdf[wdf["scenario"].isin(wt_ord)]
        piv_w = sub_w.pivot(index="scenario", columns="case", values="absorption").reindex(wt_ord) * 100.0
        piv_w.index = wt_lbl
        piv_w.plot(kind="bar", ax=ax, width=0.78, color=["#2563eb", "#0891b2", "#f59e0b"])
        for c in ax.containers:
            ax.bar_label(c, fmt="%.1f", fontsize=7.0, padding=1.5)
        ax.set_ylim(45.0, 106.0)
        ax.set_ylabel("3D absorption (%)")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=0)
        ax.set_title("Dynamic weather & surface contamination")
        ax.legend(frameon=False, fontsize=7.8, loc="lower left")

        fig.suptitle(f"{ver_tag} 3D Front-Face Erosion & Weather Resilience Audit", fontsize=11.0, fontweight="bold")
        fig.savefig(out_dir / "07_study4_weather_ablation.png", dpi=180)
        plt.close(fig)

    # --- 08: Atmosphere, Plasma & PEC Substrate Compatibility ---
    atm_fp = study_dir / "study4_atmosphere_plasma_audit.csv"
    pec_fp = study_dir / "study4_pec_adhesion_audit.csv"
    if atm_fp.exists() and pec_fp.exists():
        adf = pd.read_csv(atm_fp)
        pdf = pd.read_csv(pec_fp)
        fig, axes = plt.subplots(1, 3, figsize=(18.0, 5.1), constrained_layout=True)

        # Panel 1: ISA Altitude Ladder
        ax = axes[0]
        alt = adf[adf["category"] == "altitude"].sort_values("alt_km")
        x = np.arange(len(alt))
        ax.bar(x, alt["absorption"] * 100.0, width=0.52, color="#2563eb", alpha=0.88, label="3D 0 deg abs (%)")
        ax2 = ax.twinx()
        l_tp, = ax2.plot(x, alt["peak_temp_c"], "o--", lw=1.8, color="#dc2626", label="peak T (deg C)")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{r['alt_km']:.0f}km\nM{r['mach']:.1f}" for _, r in alt.iterrows()], fontsize=8.0)
        ax.set_ylim(0.0, 114.0)
        ax.set_ylabel("absorption (%)")
        ax2.set_ylabel("peak physical temp (deg C)", color="#dc2626")
        ax.set_title("ISA atmospheric flight layers (0-42 km)")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l_tp], lab1 + ["peak T (deg C)"], frameon=False, fontsize=7.8, loc="center left")

        # Panel 2: Drude Plasma Sweep
        ax = axes[1]
        for cat, lab, mk, ls, col in [
            ("plasma_collisional", "Collisional 25 km (0 deg)", "o", "-",  "#2563eb"),
            ("plasma_rarefied",    "Rarefied 42 km (0 deg)",    "^", "--", "#9333ea"),
        ]:
            sub = adf[adf["category"] == cat].sort_values("fp_f0")
            if not sub.empty:
                ax.plot(sub["fp_f0"], sub["absorption"] * 100.0, marker=mk, ls=ls, lw=2.0, color=col, label=lab)
        ax.axhline(0.0, color="#64748b", lw=0.8, ls=":")
        ax.set_xlabel(r"sheath plasma frequency ratio $f_p / f_0$")
        ax.set_ylabel("3D apparent absorption 1 - R (%)")
        ax.set_ylim(-10.0, 106.0)
        ax.set_title("3D ADE-FDTD Drude plasma sweep")
        ax.legend(frameon=False, fontsize=8.0, loc="lower left")

        # Panel 3: Right-end PEC substrate compatibility in active regime
        ax = axes[2]
        if prof_id == "subsonic":
            reg_key, reg_title = "subsonic_0km_T35C", "Subsonic 0 km, 35 C"
        elif prof_id == "hypersonic":
            reg_key, reg_title = "mach48_42km_T320C", "Mach 4.8, 42 km, 320 C"
        else:
            reg_key, reg_title = "mach35_25km_T210C", "Mach 3.5, 25 km, 210 C"
        m_reg = pdf[pdf["regime"] == reg_key].copy()
        metals_ord = ["Al_7075_T6", "Ti_6Al_4V", "Inconel_718", "Metallized_CSiC"]
        m_labels = ["Al 7075-T6\n(23.6ppm, 150C)", "Ti-6Al-4V\n(8.6ppm, 425C)",
                    "Inconel 718\n(13.0ppm, 650C)", "Met. C/SiC\n(3.0ppm, 1200C)"]
        opt_sub = m_reg[m_reg["design"] == "optimized_3d"].set_index("metal").reindex(metals_ord)
        ref_sub = m_reg[m_reg["design"] == "sic_cmc_baseline"].set_index("metal").reindex(metals_ord)
        xm = np.arange(len(metals_ord))
        w = 0.34
        opt_mat = str(opt_sub["back_ply_mat"].iloc[0])
        ymax_p3 = max(76.0, float(np.max(np.minimum(110.0, opt_sub["shear_stress_mpa"].to_numpy()))) * 1.28)
        ax.bar(xm - w / 2, ref_sub["shear_stress_mpa"].to_numpy(), width=w, color="#f97316", alpha=0.85,
               label="SiC_CMC baseline (4.2ppm)")
        ax.bar(xm + w / 2, opt_sub["shear_stress_mpa"].to_numpy(), width=w, color="#b91c1c", alpha=0.92,
               label=f"{ver_tag} base ({opt_mat}, {opt_sub['ply_cte_ppm'].iloc[0]:.1f}ppm)")
        for i, m in enumerate(metals_ord):
            allow = float(opt_sub.loc[m, "tau_allow_mpa"])
            st = str(opt_sub.loc[m, "status"])
            sf = float(opt_sub.loc[m, "safety_factor"])
            v_tau = float(opt_sub.loc[m, "shear_stress_mpa"])
            r_tau = float(ref_sub.loc[m, "shear_stress_mpa"])
            ax.plot([i - 0.40, i + 0.40], [allow, allow], color="#0f172a", lw=2.0, ls="--")
            by = min(ymax_p3 - 11.5, max(allow, min(ymax_p3, v_tau), min(ymax_p3, r_tau)) + 2.0)
            bcol = "#dc2626" if "FAIL" in st else ("#d97706" if st == "MARGINAL" else "#15803d")
            if st == "THERMAL_FAIL":
                btxt = "THERMAL FAIL\n(>150 C)"
            else:
                btxt = f"{st}\n(SF={sf:.1f}x)" if sf < 99.0 else f"{st}\n(SF>99x)"
            ax.text(i, by, btxt, ha="center", va="bottom", fontsize=7.1, fontweight="bold", color=bcol)
        ax.plot([], [], color="#0f172a", lw=2.0, ls="--", label="bond shear limit (MPa)")
        ax.set_xticks(xm)
        ax.set_xticklabels(m_labels, fontsize=7.6)
        ax.set_ylabel("Volkersen edge shear stress (MPa)")
        ax.set_ylim(0.0, ymax_p3)
        ax.set_title(f"PEC substrate compatibility ({reg_title})")
        ax.legend(frameon=False, fontsize=7.4, loc="upper left")

        fig.savefig(out_dir / "08_study4_atmosphere_plasma_pec.png", dpi=180)
        plt.close(fig)

    # --- 09: 4-Tier Rozanov + Open Commercial Datasheet + Same-Grid 3D Benchmark Suite ---
    bench_fp = study_dir / "study4_benchmark.csv"
    bs11_fp = study_dir / "study4_benchmark_s11.csv"
    if bench_fp.exists() and bs11_fp.exists():
        bdf = pd.read_csv(bench_fp)
        bs11 = pd.read_csv(bs11_fp)
        fig, axes = plt.subplots(1, 3, figsize=(18.4, 5.3), constrained_layout=True)

        # Panel 1: Same-grid 3D S11(f) comparison
        ax = axes[0]
        for mkey, mlab, ls, lw, col in [
            ("optimized_3d",        f"{ver_tag} 3D optimized", "-",  2.4, "#2563eb"),
            ("flat_planar_cascade", "Flat planar cascade",     "--", 1.8, "#0d9488"),
            ("dallenbach_uniform",  "Dallenbach uniform",      "-.", 1.7, "#ea580c"),
            ("jaumann_3sheet",      "Jaumann 3-sheet",         ":",  2.0, "#7e22ce"),
        ]:
            sub = bs11[bs11["method"] == mkey].sort_values("f_norm")
            if not sub.empty:
                ax.plot(sub["f_norm"], sub["s11_db"], ls=ls, lw=lw, color=col, label=mlab)
        ax.axhline(-10.0, color="#64748b", ls="--", lw=1.0, label="-10 dB (90% abs)")
        ax.axhline(-20.0, color="#94a3b8", ls=":", lw=1.0, label="-20 dB (99% abs)")
        ax.set_xlabel(rf"normalized frequency $f / f_0$  ($f_0 = {f0_run:.2f}\,c/L$)")
        ax.set_ylabel("normal-incidence reflection loss S11 (dB vs PEC)")
        ax.set_ylim(-35.0, 2.0)
        ax.set_title("Same-grid 3D spectral S11 benchmark")
        ax.legend(frameon=False, fontsize=7.6, loc="lower left", ncol=2)

        # Panel 2: Thickness-Bandwidth Pareto vs Rozanov Ceilings + Open Datasheets + v9 + v10.1.1 + v11.1.1
        ax = axes[1]
        fbw_grid = np.linspace(15.0, 148.0, 200)
        f_frac = fbw_grid / 100.0
        d_roz_mu1 = (10.0 / 171.45) * (f_frac / np.maximum(0.05, 1.0 - 0.25 * f_frac * f_frac))
        d_roz_mu2 = d_roz_mu1 / 2.0
        d_roz_mu5 = d_roz_mu1 / 5.0
        ax.plot(d_roz_mu1, fbw_grid, color="#0f172a", ls="-", lw=1.8, label=r"Rozanov ($\mu_s=1$, -10 dB)")
        ax.plot(d_roz_mu2, fbw_grid, color="#6b21a8", ls="--", lw=1.5, label=r"Rozanov ($\mu_s=2$, -10 dB)")
        ax.plot(d_roz_mu5, fbw_grid, color="#a855f7", ls=":", lw=1.3, label=r"Rozanov ($\mu_s=5$, hi-$\mu$)")
        ax.fill_betweenx(fbw_grid, 0.0, d_roz_mu5, color="#f1f5f9", alpha=0.8)

        ax.scatter([0.25, 0.75], [74.9, 125.0], marker="D", s=44, color="#64748b", zorder=4, label="Analytical (Salisbury/Jaumann)")
        ax.annotate("Salisbury", xy=(0.25, 74.9), xytext=(6, -12), textcoords="offset points", fontsize=6.6, color="#475569")
        ax.annotate("Jaumann 3-sh", xy=(0.75, 125.0), xytext=(7, -6), textcoords="offset points", fontsize=6.6, color="#475569")

        comm_pts = [
            (0.085, 120.0, "Eccosorb FGM-125\n(3.2mm)", (7, 4)),
            (0.425, 100.0, "Eccosorb AN-73\n(10mm)", (7, 6)),
            (0.680, 135.0, "Eccosorb AN-74\n(19mm)", (7, 3)),
            (0.440,  57.0, "C-RAM AR-0.375\n(9.5mm)", (7, -10)),
            (0.550,  77.0, "C-RAM AR-0.50\n(12.7mm)", (7, -10)),
        ]
        ax.scatter([p[0] for p in comm_pts], [p[1] for p in comm_pts],
                   marker="^", s=50, color="#16a34a", edgecolor="#14532d", lw=0.7, zorder=5,
                   label="Open commercial datasheets")
        for dx_v, fb_v, txt, ofs in comm_pts:
            ax.annotate(txt, xy=(dx_v, fb_v), xytext=ofs, textcoords="offset points", fontsize=6.3, color="#166534")

        ax.scatter([1.95], [81.0], marker="s", s=54, color="#f97316", edgecolor="black", lw=0.7, zorder=6,
                   label="v9 2D ceramic (1.95 lam0)")
        ax.scatter([0.44], [91.5], marker="o", s=52, color="#0ea5e9", edgecolor="black", lw=0.8, zorder=6,
                   label="v10.1.1 2D subsonic (0.44 lam0)")
        if ver_tag != "v11.1.1":
            ax.scatter([0.44], [100.0], marker="P", s=74, color="#1d4ed8", edgecolor="black", lw=0.8, zorder=6,
                       label="v11.1.1 3D subsonic (0.44 lam0, 23% Roz.)")
        opt_row = bdf[bdf["method"] == "optimized_3d"].iloc[0]
        ax.scatter([float(opt_row["d_lam0"])], [float(opt_row["pct_band_10db"])],
                   marker="*", s=185, color="#2563eb", edgecolor="black", lw=0.8, zorder=7,
                   label=f"{ver_tag} 3D ({float(opt_row['d_lam0']):.2f} lam0, {float(opt_row['rozanov_eff_pct']):.1f}% Roz.)")
        ax.set_xlabel(r"coating electrical thickness $d / \lambda_0$")
        ax.set_ylabel("bandwidth coverage <= -10 dB (%)")
        ax.set_xlim(0.0, 2.25)
        ax.set_ylim(0.0, 155.0)
        ax.set_title("Thickness-bandwidth Pareto vs Rozanov & datasheets")
        ax.legend(frameon=False, fontsize=6.5, loc="lower right")

        # Panel 3: Apples-to-apples 3D Scorecard
        ax = axes[2]
        m_ord = ["optimized_3d", "flat_planar_cascade", "dallenbach_uniform", "jaumann_3sheet"]
        m_disp = [f"{ver_tag}\n3D opt", "Flat planar\ncascade", "Dallenbach\nuniform", "Jaumann\n3-sheet"]
        sub_b = bdf.set_index("method").reindex(m_ord)
        metrics = pd.DataFrame({
            "0 deg (%)": sub_b["abs_0"].to_numpy() * 100.0,
            "45 deg s (%)": sub_b["abs_45s"].to_numpy() * 100.0,
            "45 deg p (%)": sub_b["abs_45p"].to_numpy() * 100.0,
            "Rozanov eff. (%)": sub_b["rozanov_eff_pct"].to_numpy(),
        }, index=m_disp)
        metrics.plot(kind="bar", ax=ax, width=0.80, color=["#2563eb", "#0ea5e9", "#d97706", "#7e22ce"])
        for container in ax.containers:
            ax.bar_label(container, fmt="%.0f", padding=1.5, fontsize=6.8)
        ax.set_ylim(0.0, 120.0)
        ax.set_ylabel("score (%)")
        ax.set_xlabel("")
        ax.set_title("In-solver 3D apples-to-apples scorecard (same d)")
        ax.tick_params(axis="x", rotation=0, labelsize=8.0)
        ax.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper center")

        fig.savefig(out_dir / "09_study4_benchmark_suite.png", dpi=180)
        plt.close(fig)

    # --- 10: 6-Adhesive Bondline Audit (including PROC_FAIL check!) ---
    bond_fp = study_dir / "study4_bondline_audit.csv"
    if bond_fp.exists():
        adf = pd.read_csv(bond_fp)
        fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.0), constrained_layout=True)

        ax = axes[0]
        x = np.arange(len(adf))
        w = 0.35
        ax.bar(x - w / 2, adf["abs_0"] * 100.0, width=w, color="#2563eb", label="3D 0 deg abs (%)")
        ax.bar(x + w / 2, adf["abs_45s"] * 100.0, width=w, color="#0ea5e9", label="3D 45 deg s abs (%)")
        ax2 = ax.twinx()
        l_tb, = ax2.plot(x, adf["t_bond_peak_c"], "o-.", lw=1.8, color="#dc2626", label="bondline peak T (deg C)")
        ax.set_xticks(x)
        ax.set_xticklabels(adf["label"], rotation=18, ha="right", fontsize=8.0)
        ax.set_ylim(0.0, 118.0)
        ax.set_ylabel("3D broadband absorption (%)")
        ax2.set_ylabel("bondline peak temperature (deg C)", color="#dc2626")
        ax2.set_ylim(0.0, max(120.0, float(adf["t_bond_peak_c"].max()) * 1.38))
        ax.set_title(f"Adhesive / joining RF & thermal impact ({sub_name})")
        h1, lab1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [l_tb], lab1 + ["bondline peak T (deg C)"], frameon=False, fontsize=7.8, loc="upper center", ncol=3)

        ax = axes[1]
        tau = adf["shear_stress_mpa"].to_numpy()
        allow = adf["tau_allow_mpa"].to_numpy()
        cols = ["#16a34a" if st == "PASS" else ("#d97706" if st == "MARGINAL" else "#dc2626") for st in adf["status"]]
        ax.bar(x, tau, width=0.52, color=cols, alpha=0.88)
        h_leg = [
            patches.Patch(facecolor="#16a34a", alpha=0.88, label="edge shear (PASS)"),
            patches.Patch(facecolor="#dc2626", alpha=0.88, label="edge shear (FAIL)"),
            plt.Line2D([0], [0], color="#0f172a", lw=2.0, ls="--", label="allowable bond shear limit (MPa)"),
        ]
        ymax_b = max(65.0, float(np.max(np.maximum(tau, allow))) * 1.38)
        for i in range(len(adf)):
            ax.plot([i - 0.34, i + 0.34], [allow[i], allow[i]], color="#0f172a", lw=2.0, ls="--")
            st = str(adf["status"].iloc[i])
            sf = float(adf["safety_factor"].iloc[i])
            tproc = float(adf["t_process_c"].iloc[i]) if "t_process_c" in adf.columns else 0.0
            tlim = float(adf["t_max_bond_c"].iloc[i])
            by = min(ymax_b - 13.0, max(tau[i], allow[i]) + 1.5)
            if st == "PROC_FAIL":
                btxt = f"PROC_FAIL\n(cure {tproc:.0f}C)"
            else:
                btxt = f"{st}\nSF={sf:.1f}x\nTmax={tlim:.0f}C" if sf < 99.0 else f"{st}\nSF>99x\nTmax={tlim:.0f}C"
            bcol = "#15803d" if st == "PASS" else ("#b45309" if st == "MARGINAL" else "#b91c1c")
            ax.text(i, by, btxt, ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=bcol)
        ax.set_xticks(x)
        ax.set_xticklabels(adf["label"], rotation=18, ha="right", fontsize=8.0)
        ax.set_ylabel("Volkersen edge shear stress (MPa)")
        ax.set_ylim(0.0, ymax_b)
        ax.set_title(f"Mechanical, thermal & process check ({prof_id}, {sub_name})")
        ax.legend(handles=h_leg, frameon=False, fontsize=7.6, loc="upper left")

        fig.savefig(out_dir / "10_study4_bondline_adhesives.png", dpi=180)
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Study 4 3D fractal-metasurfaces results.")
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    sns.set_theme(style="whitegrid", context="notebook")
    plot_study4_suite(args.data, args.out)
    print(f"[plot_3d] wrote 3D visual pack + engineering plots to {args.out}")


if __name__ == "__main__":
    main()
