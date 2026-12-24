#!/usr/bin/env python3
"""Publication figure generator for BPQMC-paper.

Generates all main-text and Supplemental Material figures directly from the
curated datasets in ``reproducibility/data/``:
  Main text:
    - figures/triangular_phase.pdf (Fig. 1: triangular phase diagrams, 2D droplet density, radial decay & scaling)
    - figures/kagome_phase.pdf     (Fig. 2: kagome IPR phase diagrams, 2D PSF snapshots & L-scaling)
    - figures/kagome_collapse.pdf  (Fig. 3: hexagonal CLS mechanism, 2D QMC collapse & radial comparison)
  Supplemental Material:
    - figures/benchmark.pdf        (Fig. S1: BPQMC vs. QuSpin ED benchmarks)
    - figures/sm_triangular.pdf    (Fig. S2: triangular L-independence, compressibility, finite-size & U2 collapse)
    - figures/sm_kagome.pdf        (Fig. S3: kagome finite-size, finite-N & U2 diagnostics)
"""

from __future__ import annotations

import csv
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
from matplotlib.ticker import LogFormatterMathtext, LogLocator, NullFormatter
import numpy as np


def _apply_style() -> None:
    """Apply REVTEX-compatible 100% sans-serif typography."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 8.0,
        "axes.labelsize": 8.0,
        "axes.titlesize": 8.0,
        "legend.fontsize": 6.2,
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 6.8,
        "axes.linewidth": 0.75,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "xtick.minor.width": 0.55,
        "ytick.minor.width": 0.55,
        "xtick.major.pad": 2.2,
        "ytick.major.pad": 2.2,
        "axes.labelpad": 2.0,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def _panel_tag(ax: plt.Axes, tag: str, *, x: float = -0.18, y: float = 1.0,
               fontsize: float = 8.2, color: str = "#111827") -> None:
    """Place bold sans-serif panel tag flush with the top spine (paper_BAFQMC style)."""
    ax.text(
        x, y, tag,
        transform=ax.transAxes,
        ha="right", va="top",
        fontsize=fontsize, fontweight="bold", color=color,
        clip_on=False,
    )


def _clean_log_axes(ax: plt.Axes, *, xlog: bool = True, ylog: bool = True) -> None:
    """Format log axes with clean 10^k labels and uncrowded minor ticks."""
    if xlog:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
        ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
        ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=tuple(range(2, 10))))
        ax.xaxis.set_minor_formatter(NullFormatter())
    if ylog:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
        ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=tuple(range(2, 10))))
        ax.yaxis.set_minor_formatter(NullFormatter())


def _cell_edges(vals: np.ndarray, log: bool = True) -> np.ndarray:
    """Compute cell boundary edges for pcolormesh from 1D coordinate centers."""
    v = np.asarray(vals, dtype=float)
    if log:
        lv = np.log10(v)
        mids = 0.5 * (lv[:-1] + lv[1:])
        first = lv[0] - (mids[0] - lv[0])
        last = lv[-1] + (lv[-1] - mids[-1])
        return 10 ** np.concatenate([[first], mids, [last]])
    mids = 0.5 * (v[:-1] + v[1:])
    first = v[0] - (mids[0] - v[0])
    last = v[-1] + (v[-1] - mids[-1])
    return np.concatenate([[first], mids, [last]])


def _wrap_2d_coords(rx: np.ndarray, ry: np.ndarray, idx0: int, L: int,
                    a1: np.ndarray, a2: np.ndarray, negate: bool = False) -> np.ndarray:
    """Wrap periodic 2D coordinates onto minimal-image Wigner-Seitz displacement vectors."""
    pts = np.stack([rx - rx[idx0], ry - ry[idx0]], axis=1)
    best_pt = np.zeros_like(pts)
    best_r2 = np.full(len(rx), 1e12)
    for n1 in range(-2, 3):
        for n2 in range(-2, 3):
            cand = pts + L * (n1 * a1 + n2 * a2)
            r2 = np.sum(cand ** 2, axis=1)
            m = r2 < best_r2
            best_r2[m] = r2[m]
            best_pt[m] = cand[m]
    return -best_pt if negate else best_pt


def _tile_periodic_2d(pos: np.ndarray, vals: np.ndarray, L: int,
                      a1_a: np.ndarray, a2_a: np.ndarray, lim: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tile periodic points across a square viewport [-lim, lim]^2 so heatmaps fill cleanly."""
    xs, ys, vs = [], [], []
    for n1 in range(-1, 2):
        for n2 in range(-1, 2):
            sh = L * (n1 * a1_a + n2 * a2_a)
            p = pos + sh
            m = (np.abs(p[:, 0]) <= lim + 1.2) & (np.abs(p[:, 1]) <= lim + 1.2)
            if np.any(m):
                xs.append(p[m, 0])
                ys.append(p[m, 1])
                vs.append(vals[m])
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(vs)


def _draw_sphere(ax: plt.Axes, x: float, y: float, r: float,
                 core_color: str, rim_color: str, zorder: int = 5) -> None:
    """Draw a subtle 3D-shaded lattice site sphere."""
    ax.add_patch(Circle((x, y), r, facecolor=rim_color, edgecolor="none", zorder=zorder))
    ax.add_patch(Circle((x - 0.14 * r, y + 0.14 * r), 0.72 * r,
                        facecolor=core_color, edgecolor="none", zorder=zorder + 0.1))
    ax.add_patch(Circle((x - 0.28 * r, y + 0.28 * r), 0.26 * r,
                        facecolor="white", alpha=0.55, edgecolor="none", zorder=zorder + 0.2))


def draw_triangular(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 1: Triangular phase diagrams, 2D QMC droplet density, radial decay & scaling."""
    _apply_style()
    t_pd = np.load(data_dir / "triangular" / "tri_L36_phase_diagram.npz")
    t_n2 = np.load(data_dir / "triangular" / "tri_n2_U1_U2_L36.npz")
    tc = np.load(data_dir / "triangular" / "tri_corr_snapshots.npz")
    fit_info = json.loads((data_dir / "triangular" / "droplet_fit_summary.json").read_text(encoding="utf-8"))
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig = plt.figure(figsize=(7.05, 3.72))

    # Top row: (a) U1-n and (b) U1-U2 sharing ONE R_SF(K) colorbar
    y_top, h_top = 0.57, 0.375
    ax_a = fig.add_axes([0.090, y_top, 0.335, h_top])
    ax_b = fig.add_axes([0.555, y_top, 0.335, h_top])
    cax_top = fig.add_axes([0.903, y_top, 0.013, h_top])

    n_vals = 2.0 * t_pd["Nbos_list"] / (36.0 ** 2)
    u1_vals = t_pd["U1_list"]
    rsf = np.clip(t_pd["RtKSF_data"].T, 0.0, 1.0)
    ax_a.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), rsf,
                    cmap="RdYlBu", vmin=0.0, vmax=1.0, shading="flat")
    _clean_log_axes(ax_a, xlog=True, ylog=True)
    ax_a.set_xlabel(r"Total filling $n = N_{\mathrm{tot}}/L^2$")
    ax_a.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_a, "(a)", x=-0.19, y=1.0)
    ax_a.text(1.4, 24.0, "Superfluid Droplet", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")
    ax_a.text(2.4, 0.040, "Uniform SF", color="white", fontsize=7.2, fontweight="bold", ha="center", va="center")

    # (b) L=36 n=2 U1-|U2|/U1 (mask isolated unconverged pixel (0.5, 5.0); no dashed contour)
    u1_b = t_n2["U1_list"]
    r_all = t_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    rsf_b = np.clip(t_n2["RtKSF_data"][mask_pos, :].T, 0.0, 1.0)
    i_u_tri = int(np.argmin(np.abs(u1_b - 5.0)))
    i_r_tri = int(np.argmin(np.abs(r_pos - 0.5)))
    rsf_b_masked = np.ma.array(rsf_b, mask=np.zeros_like(rsf_b, dtype=bool))
    rsf_b_masked.mask[i_u_tri, i_r_tri] = True
    cmap_tri = plt.get_cmap("RdYlBu").copy()
    cmap_tri.set_bad(color="#F8FAFC")
    im_pd = ax_b.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), rsf_b_masked,
                            cmap=cmap_tri, vmin=0.0, vmax=1.0, shading="flat")
    _clean_log_axes(ax_b, xlog=True, ylog=True)
    ax_b.set_xlabel(r"$|U_2| / U_1$")
    ax_b.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_b, "(b)", x=-0.19, y=1.0)
    ax_b.text(0.055, 2.2, "Superfluid\nDroplet", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")
    ax_b.text(0.0052, 0.020, "Uniform SF", color="white", fontsize=7.2, fontweight="bold", ha="center", va="center")

    cb_top = fig.colorbar(im_pd, cax=cax_top)
    cb_top.set_label(r"$R_{\mathrm{SF}}(\boldsymbol{K})$", fontsize=7.2)
    cb_top.set_ticks([0.0, 0.5, 1.0])
    cb_top.ax.tick_params(labelsize=6.3)

    # Bottom row: (c) 2D QMC Droplet density correlation <n_r n_0>/n^2, (d) radial C_SF(r), (e) scaling
    y_bot, h_bot = 0.11, 0.345
    ax_c = fig.add_axes([0.095, y_bot, 0.185, h_bot])
    cax_c = fig.add_axes([0.288, y_bot, 0.011, h_bot])
    ax_d = fig.add_axes([0.415, y_bot, 0.225, h_bot])
    ax_e = fig.add_axes([0.740, y_bot, 0.235, h_bot])

    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    a1_a = a1 / 2.0
    a2_a = a2 / 2.0

    # (c) Real QMC 2D density correlation heatmap <n_r n_0>/n^2 for self-bound droplet
    rx_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__rx"]
    ry_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__ry"]
    sf_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__mean"]
    dt_dr = tc["tri_droplet_L36_n32_U1_5__dentot_corr__mean"]
    idx0_dr = int(np.argmax(sf_dr))
    pos_dr = _wrap_2d_coords(rx_dr, ry_dr, idx0_dr, 36, a1, a2) / 2.0
    nn_dr = np.maximum(1.0 + dt_dr / (32.0 ** 2), 0.0)
    tx, ty, tv = _tile_periodic_2d(pos_dr, nn_dr, 36, a1_a, a2_a, lim=15.0)
    sc_dr = ax_c.scatter(tx, ty, c=tv, cmap="YlOrRd", vmin=0.0, vmax=25.0,
                         s=6.8, marker="h", edgecolors="none")
    ax_c.set_aspect("equal")
    ax_c.set_xlim(-15.0, 15.0)
    ax_c.set_ylim(-15.0, 15.0)
    ax_c.set_xticks([-12, 0, 12])
    ax_c.set_yticks([-12, 0, 12])
    ax_c.set_xlabel(r"$r_x / a$")
    ax_c.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_c, "(c)", x=-0.34, y=1.0)

    cb_c = fig.colorbar(sc_dr, cax=cax_c)
    cb_c.set_label(r"$\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle/n^2$", fontsize=6.6, labelpad=1.5)
    cb_c.set_ticks([0, 12, 24])
    cb_c.ax.tick_params(labelsize=6.0)

    # (d) Real-space 120-deg Bragg-sublattice single-particle correlation C_SF(r)/C_SF(0) (no inset!)
    sf_sf = tc["tri_sf_L36_n1_U1_0.05__SF_corr__mean"]
    bragg_mask = sf_sf > 0.7
    for prefix, col, mk, lbl in [
        ("tri_sf_L36_n1_U1_0.05", "#1F5A8A", "o", r"SF ($U_1=0.05, n=1$)"),
        ("tri_droplet_L36_n32_U1_5", "#C05621", "s", r"Droplet ($U_1=5, n=32$)"),
    ]:
        rx = tc[f"{prefix}__SF_corr__rx"][bragg_mask]
        ry = tc[f"{prefix}__SF_corr__ry"][bragg_mask]
        sf = tc[f"{prefix}__SF_corr__mean"][bragg_mask]
        idx0 = int(np.argmax(sf))
        r_a = np.linalg.norm(_wrap_2d_coords(rx, ry, idx0, 36, a1, a2), axis=1) / 2.0
        bins: dict[float, list[float]] = {}
        for rv, sv in zip(np.round(r_a, 3), sf):
            bins.setdefault(float(rv), []).append(float(sv))
        rs = np.array(sorted(bins.keys()))
        vals = np.array([max(np.mean(bins[r]) / sf[idx0], 1e-6) for r in rs])
        ax_d.plot(rs, vals, f"{mk}-", ms=2.1, lw=0.9, color=col, mfc="white", mew=0.65, label=lbl)

    _clean_log_axes(ax_d, xlog=False, ylog=True)
    ax_d.set_xlim(-0.4, 21.2)
    ax_d.set_ylim(2e-5, 2.5)
    ax_d.set_xlabel(r"Distance $r / a$")
    ax_d.set_ylabel(r"$C_{\mathrm{SF}}(r) / C_{\mathrm{SF}}(0)$")
    _panel_tag(ax_d, "(d)", x=-0.30, y=1.0)
    ax_d.legend(frameon=False, loc="lower left", fontsize=5.4, handlelength=1.1, labelspacing=0.16)
    ax_d.grid(alpha=0.2, ls=":")

    # (e) Droplet scaling xi * U1^(1/6) vs N_tot
    palette = {5.0: "#2B6CB0", 10.0: "#2F855A", 50.0: "#C05621", 100.0: "#805AD5"}
    mk_map = {5.0: "o", 10.0: "s", 50.0: "^", 100.0: "D"}
    u50_ratios = []
    for u1_val in (5.0, 10.0, 50.0, 100.0):
        pts = []
        for r in drows:
            if float(r["U2"]) != 0.0 or abs(float(r["U1"]) - u1_val) > 1e-9:
                continue
            L_val = int(r["L"])
            N_val = float(r["N"])
            xi_val = float(r["xi"])
            xi_err = float(r["xi_err"])
            if 1000.0 <= N_val <= 1.2e5 and xi_val < 0.45 * L_val and xi_val > 1.3:
                pts.append((N_val, xi_val, xi_err))
        pts.sort()
        N_arr = np.array([p[0] for p in pts])
        y_arr = np.array([p[1] * (u1_val ** (1.0 / 6.0)) for p in pts])
        ye_arr = np.array([p[2] * (u1_val ** (1.0 / 6.0)) for p in pts])
        if abs(u1_val - 50.0) < 1e-9:
            u50_ratios = list(y_arr / (N_arr ** (1.0 / 6.0)))
        ax_e.errorbar(N_arr, y_arr, yerr=ye_arr, fmt=mk_map[u1_val], ms=2.2, mfc="white",
                      mew=0.65, color=palette[u1_val], lw=0.0, alpha=0.88,
                      label=f"$U_1={int(u1_val)}$")

    N_line = np.logspace(3.0, 5.05, 50)
    pref = float(np.median(u50_ratios)) if u50_ratios else fit_info["empirical_fits"]["varyLN_joint_U1_5_to_100"]["prefactor"]
    ax_e.plot(N_line, pref * (N_line ** (1.0 / 6.0)), "k--", lw=1.15, zorder=5,
              label=r"$\propto N_{\mathrm{tot}}^{1/6}$")
    _clean_log_axes(ax_e, xlog=True, ylog=True)
    ax_e.set_ylim(3.5, 22.0)
    ax_e.set_xlabel(r"Total boson number $N_{\mathrm{tot}}$")
    ax_e.set_ylabel(r"$\xi (U_1/t)^{1/6}$")
    _panel_tag(ax_e, "(e)", x=-0.27, y=1.0)
    ax_e.legend(frameon=False, loc="upper left", fontsize=5.2, ncol=2,
                columnspacing=0.35, handletextpad=0.2, borderpad=0.08)
    ax_e.text(0.97, 0.05,
              r"$U_1=50$: $\alpha=0.169(2)$" "\n" r"Joint: $\alpha=0.178(4),\,\beta=0.158(4)$",
              transform=ax_e.transAxes, ha="right", va="bottom", fontsize=5.0, color="#1E293B")
    ax_e.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_kagome(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 2: Kagome IPR phase diagrams (shared colorbar), L=36 2D PSF snapshots & L-scaling."""
    _apply_style()
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    kc = np.load(data_dir / "kagome" / "kag_corr_snapshots.npz")
    kv = np.load(data_dir / "kagome" / "kag_varyLU_n2.npz")
    k_hi1 = np.load(data_dir / "kagome" / "kag_varyL_U1_0.1_n2e4.npz")
    k_hi2 = np.load(data_dir / "kagome" / "kag_varyL_U1_1_n2e3.npz")

    fig = plt.figure(figsize=(7.05, 3.72))
    ipr_norm = PowerNorm(gamma=0.42, vmin=0.0, vmax=1.0)

    # Top row: 2 wide phase diagrams sharing ONE IPR colorbar
    y_top, h_top = 0.57, 0.375
    ax_a = fig.add_axes([0.090, y_top, 0.335, h_top])
    ax_b = fig.add_axes([0.555, y_top, 0.335, h_top])
    cax_ipr = fig.add_axes([0.903, y_top, 0.013, h_top])

    # (a) L=12 U1-n IPR phase diagram at U2=0 (mask isolated high-n unconverged pixel (1e4, 0.5))
    n_vals = 2.0 * k_pd["Nbos_list"] / (3.0 * (12.0 ** 2))
    u1_vals = k_pd["U1_list"]
    ipr_a = np.clip(k_pd["IPR_data"].T, 0.0, 1.0)
    iu_khi = int(np.argmin(np.abs(u1_vals - 0.5)))
    in_khi = int(np.argmin(np.abs(n_vals - 1.0e4)))
    ipr_a_masked = np.ma.array(ipr_a, mask=np.zeros_like(ipr_a, dtype=bool))
    ipr_a_masked.mask[iu_khi, in_khi] = True
    cmap_kag = plt.get_cmap("inferno").copy()
    cmap_kag.set_bad(color="#F8FAFC")
    ax_a.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), ipr_a_masked,
                    cmap=cmap_kag, norm=ipr_norm, shading="flat")
    n_edge_top = float(_cell_edges(n_vals)[-1])
    u1_edge_top = float(_cell_edges(u1_vals)[-1])
    stiff_patch = Rectangle(
        (1.0e3, 10.0),
        n_edge_top - 1.0e3,
        u1_edge_top - 10.0,
        facecolor="none", edgecolor="#94A3B8", hatch="///", linewidth=0.6, alpha=0.75, zorder=4,
    )
    ax_a.add_patch(stiff_patch)
    _clean_log_axes(ax_a, xlog=True, ylog=True)
    ax_a.set_xlabel(r"Total filling $n = N_{\mathrm{tot}}/(3L^2)$")
    ax_a.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_a, "(a)", x=-0.19, y=1.0)
    ax_a.text(14.0, 16.0, "Hexagonal Collapse", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_a.text(12.0, 0.00050, "Pair Superfluid (PSF)", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_a.text(3.2e4, 0.10, "PSF\n(high $n$)", color="white", fontsize=6.1, fontweight="bold", ha="center", va="center")
    ax_a.text(3.2e4, 220.0, "Sampling\nstiffness", color="white", fontsize=5.8, fontweight="bold", ha="center", va="center",
              bbox=dict(boxstyle="square,pad=0.14", fc="#1E293B", ec="none", alpha=0.75), zorder=5)
    ax_a.text(0.062, 240.0, "Finite-$N$\ncluster", color="#1A202C", fontsize=5.8, fontweight="bold", ha="center", va="center")

    # (b) L=12 n=2 U1-|U2|/U1 IPR phase diagram (shared norm & colorbar; mask isolated (1.0, 0.1) glitch)
    u1_b = k_n2["U1_list"]
    r_all = k_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    ipr_b = np.clip(k_n2["IPR_data"][mask_pos, :].T, 0.0, 1.0)
    i_u_kag = int(np.argmin(np.abs(u1_b - 0.1)))
    i_r_kag = int(np.argmin(np.abs(r_pos - 1.0)))
    ipr_b_masked = np.ma.array(ipr_b, mask=np.zeros_like(ipr_b, dtype=bool))
    ipr_b_masked.mask[i_u_kag, i_r_kag] = True
    im_ipr = ax_b.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), ipr_b_masked,
                             cmap=cmap_kag, norm=ipr_norm, shading="flat")
    _clean_log_axes(ax_b, xlog=True, ylog=True)
    ax_b.set_xlabel(r"$|U_2| / U_1$")
    ax_b.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_b, "(b)", x=-0.19, y=1.0)
    ax_b.text(0.0085, 0.00048, "Pair Superfluid (PSF)", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_b.text(0.015, 0.024, "Hexagonal\nCollapse", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_b.text(1.7, 0.020, "Single-Site\nCollapse", color="#1A202C", fontsize=6.8, fontweight="bold", ha="center", va="center")

    cb_ipr = fig.colorbar(im_ipr, cax=cax_ipr)
    cb_ipr.set_label(r"$\mathrm{IPR}$", fontsize=7.2)
    cb_ipr.set_ticks([0.0, 1.0 / 6.0, 0.5, 1.0])
    cb_ipr.set_ticklabels(["0", "1/6", "0.5", "1"])
    cb_ipr.ax.tick_params(labelsize=6.3)

    # Bottom row: (c) 2D QMC L=36 PSF C_PSF(r)/n^2, (d) 2D QMC L=36 PSF |C_SF(r)|/n, (e) R_PSF(Gamma) L-scaling
    y_bot, h_bot = 0.11, 0.345
    ax_c = fig.add_axes([0.090, y_bot, 0.165, h_bot])
    ax_d = fig.add_axes([0.345, y_bot, 0.165, h_bot])
    cax_2d = fig.add_axes([0.518, y_bot, 0.011, h_bot])
    ax_e = fig.add_axes([0.675, y_bot, 0.275, h_bot])

    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    a1_a = a1 / 2.0
    a2_a = a2 / 2.0
    rx = kc["kag_psf_L36_n2_U1_0.005__SF_corr__rx"]
    ry = kc["kag_psf_L36_n2_U1_0.005__SF_corr__ry"]
    sf_p = kc["kag_psf_L36_n2_U1_0.005__SF_corr__mean"]
    pf_p = kc["kag_psf_L36_n2_U1_0.005__PF_corr__mean"]
    idx0 = int(np.argmax(sf_p))
    pos_p = _wrap_2d_coords(rx, ry, idx0, 36, a1, a2) / 2.0

    # (c) 2D QMC Pair correlation C_PSF(r)/n^2 (L=36, n=2, U1=0.005)
    tx_p, ty_p, tv_pf = _tile_periodic_2d(pos_p, pf_p / (2.0 ** 2), 36, a1_a, a2_a, lim=15.0)
    sc_pf = ax_c.scatter(tx_p, ty_p, c=tv_pf,
                         cmap="viridis", vmin=0.0, vmax=0.5, s=6.5, marker="h", edgecolors="none")
    ax_c.set_aspect("equal")
    ax_c.set_xlim(-15.0, 15.0)
    ax_c.set_ylim(-15.0, 15.0)
    ax_c.set_xticks([-12, 0, 12])
    ax_c.set_yticks([-12, 0, 12])
    ax_c.set_xlabel(r"$r_x / a$")
    ax_c.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_c, "(c)", x=-0.34, y=1.0)

    # (d) 2D QMC Single-particle correlation |C_SF(r)|/n (L=36, n=2, U1=0.005)
    _, _, tv_sf = _tile_periodic_2d(pos_p, np.abs(sf_p) / 2.0, 36, a1_a, a2_a, lim=15.0)
    ax_d.scatter(tx_p, ty_p, c=tv_sf,
                 cmap="viridis", vmin=0.0, vmax=0.5, s=6.5, marker="h", edgecolors="none")
    ax_d.set_aspect("equal")
    ax_d.set_xlim(-15.0, 15.0)
    ax_d.set_ylim(-15.0, 15.0)
    ax_d.set_xticks([-12, 0, 12])
    ax_d.set_yticks([-12, 0, 12])
    ax_d.set_xlabel(r"$r_x / a$")
    ax_d.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_d, "(d)", x=-0.30, y=1.0)

    cb_2d = fig.colorbar(sc_pf, cax=cax_2d)
    cb_2d.set_label(r"$C_{\mathrm{PSF}}/n^2,\;|C_{\mathrm{SF}}|/n$", fontsize=6.4, labelpad=1.5)
    cb_2d.set_ticks([0.0, 0.25, 0.5])
    cb_2d.ax.tick_params(labelsize=6.0)

    # (e) Finite-size scaling of R_PSF(Gamma) vs U1 (n=2, L=6..36) + high-n L<=48 inset (unobstructed!)
    L_vals = kv["L_list"]
    u1_kv = kv["U1_list"]
    rpsf_kv = kv["RtPSF_data"]
    rpsf_err = kv["RtPSF_err"]
    pal_L = ["#1E3A8A", "#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L = ["o", "s", "^", "D", "v", "P"]
    for idx_L, (L_val, col_L, mk) in enumerate(zip(L_vals, pal_L, mk_L)):
        ax_e.errorbar(u1_kv, rpsf_kv[idx_L], yerr=rpsf_err[idx_L], fmt=f"{mk}-",
                      ms=2.3, mfc="white", mew=0.7, color=col_L, lw=0.85, capsize=1.1,
                      label=f"$L={int(L_val)}$")
    ax_e.axhline(0.5, color="#64748B", lw=0.75, ls="--")
    _clean_log_axes(ax_e, xlog=True, ylog=False)
    ax_e.set_ylim(-0.04, 1.06)
    ax_e.set_xlabel(r"$U_1 / t$")
    ax_e.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax_e, "(e)", x=-0.22, y=1.0)
    ax_e.legend(frameon=False, loc="lower left", fontsize=5.3, ncol=2,
                columnspacing=0.4, handlelength=1.0, labelspacing=0.16)
    ax_e.grid(alpha=0.2, ls=":")

    ins_e = ax_e.inset_axes([0.52, 0.52, 0.44, 0.42])
    ins_e.errorbar(k_hi1["L_list"], k_hi1["RtPSF_data"][0], yerr=k_hi1["RtPSF_err"][0],
                   fmt="o-", ms=2.0, lw=0.8, color="#0F766E", mfc="white",
                   label=r"$U_1\!=\!0.1, n\!=\!2\!\times\!10^4$")
    ins_e.errorbar(k_hi2["L_list"], k_hi2["RtPSF_data"][0], yerr=k_hi2["RtPSF_err"][0],
                   fmt="s--", ms=1.9, lw=0.8, color="#B45309", mfc="white",
                   label=r"$U_1\!=\!1, n\!=\!2\!\times\!10^3$")
    ins_e.set_ylim(-0.04, 1.06)
    ins_e.set_xticks([12, 24, 36, 48])
    ins_e.set_yticks([0.0, 0.5, 1.0])
    ins_e.tick_params(labelsize=5.0, pad=1.0)
    ins_e.set_xlabel(r"$L$", fontsize=5.2, labelpad=0.5)
    ins_e.legend(frameon=False, loc="lower right", fontsize=4.6, handlelength=0.95, labelspacing=0.12)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_kagome_collapse(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 3: Hexagonal CLS mechanism, real QMC 2D collapse heatmap & linear-scale radial check."""
    _apply_style()
    kc = np.load(data_dir / "kagome" / "kag_corr_snapshots.npz")

    fig = plt.figure(figsize=(7.05, 2.25))
    ax_a = fig.add_axes([0.035, 0.14, 0.235, 0.78])
    ax_b = fig.add_axes([0.335, 0.18, 0.235, 0.73])
    cax_b = fig.add_axes([0.578, 0.18, 0.011, 0.73])
    ax_c = fig.add_axes([0.740, 0.18, 0.240, 0.73])

    # (a) Clean hexagonal CLS (+,-,+,-,+,-) destructive-interference mechanism (zero text cards!)
    ax_a.set_xlim(-2.35, 2.35)
    ax_a.set_ylim(-2.15, 2.15)
    ax_a.set_aspect("equal")
    ax_a.axis("off")
    _panel_tag(ax_a, "(a)", x=-0.02, y=1.0)

    ang = np.linspace(0, 2 * np.pi, 7)[:-1]
    hx, hy = np.cos(ang), np.sin(ang)
    tips = []
    for k in range(6):
        k2 = (k + 1) % 6
        mx, my = 0.5 * (hx[k] + hx[k2]), 0.5 * (hy[k] + hy[k2])
        tx, ty = 2.0 * mx, 2.0 * my
        tips.append((tx, ty))
        ax_a.plot([hx[k], tx, hx[k2]], [hy[k], ty, hy[k2]], color="#CBD5E1", lw=0.95, zorder=1)
        ax_a.add_patch(FancyArrowPatch(
            (hx[k] * 0.92 + tx * 0.08, hy[k] * 0.92 + ty * 0.08),
            (hx[k] * 0.35 + tx * 0.65, hy[k] * 0.35 + ty * 0.65),
            arrowstyle="-|>,head_length=2.8,head_width=1.6",
            color="#64748B", lw=0.7, alpha=0.8, zorder=2,
        ))
        ax_a.add_patch(FancyArrowPatch(
            (hx[k2] * 0.92 + tx * 0.08, hy[k2] * 0.92 + ty * 0.08),
            (hx[k2] * 0.35 + tx * 0.65, hy[k2] * 0.35 + ty * 0.65),
            arrowstyle="-|>,head_length=2.8,head_width=1.6",
            color="#64748B", lw=0.7, alpha=0.8, zorder=2,
        ))
    ax_a.plot(np.append(hx, hx[0]), np.append(hy, hy[0]), color="#334155", lw=1.3, zorder=2)

    for k in range(6):
        if k % 2 == 0:
            _draw_sphere(ax_a, hx[k], hy[k], 0.21, "#60A5FA", "#1D4ED8", zorder=4)
            ax_a.text(hx[k] * 0.63, hy[k] * 0.63, "+", fontsize=8.0, fontweight="bold",
                      color="#1D4ED8", ha="center", va="center", zorder=5)
        else:
            _draw_sphere(ax_a, hx[k], hy[k], 0.21, "#FCA5A5", "#B91C1C", zorder=4)
            ax_a.text(hx[k] * 0.63, hy[k] * 0.63, "$-$", fontsize=8.0, fontweight="bold",
                      color="#B91C1C", ha="center", va="center", zorder=5)
    for tx, ty in tips:
        ax_a.add_patch(Circle((tx, ty), 0.11, facecolor="white", edgecolor="#64748B", lw=0.8, zorder=4))
    ax_a.text(0.0, 0.0, r"$|\psi_{\mathrm{hex}}\rangle$" "\n" r"$\varepsilon_{\mathrm{flat}}=-2t$",
              fontsize=6.6, color="#1E293B", ha="center", va="center", fontweight="bold")
    ax_a.text(0.0, -2.02, r"$(+) + (-) = 0$ outside", fontsize=6.4, color="#475569", ha="center")

    # (b) REAL QMC 2D Hexagonal Collapse density correlation on exact kagome sublattices
    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    rx = kc["kag_hex_L12_n2_U1_10__dencorr_up_sub11__rx"]
    ry = kc["kag_hex_L12_n2_U1_10__dencorr_up_sub11__ry"]
    s11 = kc["kag_hex_L12_n2_U1_10__dencorr_up_sub11__mean"]
    s12 = kc["kag_hex_L12_n2_U1_10__dencorr_up_sub12__mean"]
    s13 = kc["kag_hex_L12_n2_U1_10__dencorr_up_sub13__mean"]
    idx0 = int(np.argmax(s11))
    cell_pos = _wrap_2d_coords(rx, ry, idx0, 12, a1, a2, negate=True)

    deltas = [
        np.array([0.0, 0.0]),
        np.array([-0.5, -np.sqrt(3.0) / 2.0]),
        np.array([0.5, -np.sqrt(3.0) / 2.0]),
    ]
    all_x, all_y, all_v, site_pts = [], [], [], []
    for delta, arr in zip(deltas, [s11, s12, s13]):
        for i in range(len(arr)):
            pos = cell_pos[i] + delta
            if -4.0 <= pos[0] <= 4.0 and -2.9 <= pos[1] <= 2.9:
                all_x.append(pos[0])
                all_y.append(pos[1])
                all_v.append(max(float(arr[i]) + 1.0, 0.0))
                site_pts.append(pos)
    site_pts_arr = np.array(site_pts)
    for ia in range(len(site_pts_arr)):
        for ib in range(ia + 1, len(site_pts_arr)):
            dist = np.linalg.norm(site_pts_arr[ia] - site_pts_arr[ib])
            if 0.85 < dist < 1.15:
                ax_b.plot([site_pts_arr[ia, 0], site_pts_arr[ib, 0]],
                          [site_pts_arr[ia, 1], site_pts_arr[ib, 1]],
                          color="#CBD5E1", lw=0.75, zorder=1)
    sc_h = ax_b.scatter(all_x, all_y, c=all_v, cmap="YlOrRd", vmin=0.0, vmax=76.0,
                        s=32.0, edgecolors="#475569", linewidths=0.45, zorder=3)
    ax_b.set_aspect("equal")
    ax_b.set_xlim(-3.2, 3.2)
    ax_b.set_ylim(-2.2, 2.2)
    ax_b.set_xticks([-2, 0, 2])
    ax_b.set_yticks([-2, 0, 2])
    ax_b.set_xlabel(r"$r_x$")
    ax_b.set_ylabel(r"$r_y$")
    _panel_tag(ax_b, "(b)", x=-0.22, y=1.0)

    cb_h = fig.colorbar(sc_h, cax=cax_b)
    cb_h.set_label(r"$\langle \hat n_{a,0} \hat n_{a,\boldsymbol{r}}\rangle$", fontsize=6.8, labelpad=1.5)
    cb_h.set_ticks([0, 36, 72])
    cb_h.ax.tick_params(labelsize=6.1)

    # (c) Linear-scale radial comparison: L=48 PSF (C_PSF/n^2 ~ 0.30, C_SF/n -> 0) vs L=12 Hexagonal Collapse
    def _radial_shell_mean(prefix: str, L_val: int, n_val: float, key: str) -> tuple[np.ndarray, np.ndarray]:
        rx_c = kc[f"{prefix}__SF_corr__rx"]
        ry_c = kc[f"{prefix}__SF_corr__ry"]
        sf_c = kc[f"{prefix}__SF_corr__mean"]
        arr_c = kc[f"{prefix}__{key}__mean"]
        i0 = int(np.argmax(sf_c))
        r_a = np.linalg.norm(_wrap_2d_coords(rx_c, ry_c, i0, L_val, a1, a2), axis=1) / 2.0
        bins: dict[float, list[float]] = {}
        for rv, vv in zip(np.round(r_a, 2), arr_c):
            if rv < 0.05:
                continue
            bins.setdefault(float(rv), []).append(float(vv))
        rs = np.array(sorted(bins.keys()))
        denom = (n_val ** 2) if key == "PF_corr" else n_val
        vals = np.array([np.mean(bins[r]) / denom for r in rs])
        return rs, vals

    rs_p48, pf_p48 = _radial_shell_mean("kag_psf_L48_n20_U1_0.001", 48, 20.0, "PF_corr")
    _, sf_p48 = _radial_shell_mean("kag_psf_L48_n20_U1_0.001", 48, 20.0, "SF_corr")
    rs_hex, pf_hex = _radial_shell_mean("kag_hex_L12_n2_U1_10", 12, 2.0, "PF_corr")

    # Bin PSF L=48 smoothly every 2nd/3rd shell or plot clean markers out to r/a = 20
    m_p = rs_p48 <= 20.0
    step = 4
    ax_c.plot(rs_p48[m_p][::step], pf_p48[m_p][::step], "o-", ms=2.4, lw=1.0, color="#1F5A8A",
              mfc="white", mew=0.75, label=r"$C_{\mathrm{PSF}}/n^2$ (PSF, $L\!=\!48$)")
    ax_c.plot(rs_p48[m_p][::step], sf_p48[m_p][::step], "s--", ms=2.1, lw=0.85, color="#0284C7",
              mfc="white", mew=0.7, label=r"$C_{\mathrm{SF}}/n$ (PSF, $L\!=\!48$)")
    ax_c.plot(rs_hex, pf_hex, "^-", ms=2.5, lw=1.0, color="#C53030",
              mfc="white", mew=0.75, label=r"$C_{\mathrm{PSF}}/n^2$ (Hex, $L\!=\!12$)")

    ax_c.axhline(0.0, color="#94A3B8", lw=0.65, ls=":")
    ax_c.set_xlim(0.5, 20.5)
    ax_c.set_ylim(-0.08, 0.92)
    ax_c.set_xticks([0, 5, 10, 15, 20])
    ax_c.set_xlabel(r"Distance $r / a$")
    ax_c.set_ylabel("Norm. correlation")
    _panel_tag(ax_c, "(c)", x=-0.22, y=1.0)
    ax_c.legend(frameon=False, loc="upper right", fontsize=5.3, handlelength=1.15, labelspacing=0.18)
    ax_c.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_benchmark(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S1: BPQMC vs. QuSpin ED benchmarks (sans-serif, zero subplot titles)."""
    _apply_style()
    csv_path = data_dir / "benchmarks" / "observables.csv"
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    fig, axes = plt.subplots(1, 4, figsize=(7.05, 2.05))
    fig.subplots_adjust(left=0.095, right=0.988, bottom=0.22, top=0.93, wspace=0.52)

    colors = {2: "#1F5A8A", 3: "#C05621", 4: "#2F855A"}
    markers = {2: "o", 3: "s", 4: "^"}

    # (a) Triangular L=3, kinetic energy / L^2 vs U1
    ax = axes[0]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "triangular" and int(r["L"]) == 3 and int(r["Nbos"]) == nb],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        yed = np.array([float(r["ed_kin_norm"]) for r in sub])
        yq = np.array([float(r["qmc_kin_norm"]) for r in sub])
        ye = np.array([float(r["qmc_kin_norm_err"]) for r in sub])
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.88)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.2, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.65, label=f"$N_b={nb}$")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_xlabel(r"$U_1/t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    _panel_tag(ax, "(a)", x=-0.26, y=1.02)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(0.02, 0.24),
              handlelength=1.1, borderpad=0.1, fontsize=6.2)
    ax.grid(alpha=0.2, ls=":")

    # (b) Triangular L=3, S_SF(K) vs U1
    ax = axes[1]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "triangular" and int(r["L"]) == 3 and int(r["Nbos"]) == nb],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        yed = np.array([float(r["ed_SF_K"]) for r in sub])
        yq = np.array([float(r["qmc_SF_K"]) for r in sub])
        ye = np.array([float(r["qmc_SF_K_err"]) for r in sub])
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.88)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.2, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.65)
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_xlabel(r"$U_1/t$")
    ax.set_ylabel(r"$S_{\mathrm{SF}}(\boldsymbol{K})$")
    _panel_tag(ax, "(b)", x=-0.24, y=1.02)
    ax.grid(alpha=0.2, ls=":")

    # (c) Kagome L=2, U2=0: double occupancy <n_a n_b> vs U1
    ax = axes[2]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "kagome" and int(r["L"]) == 2
             and int(r["Nbos"]) == nb and abs(float(r["U2"])) < 1e-12 and float(r["beta"]) == 256.0],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        yed = np.array([float(r["ed_doubleOcc"]) for r in sub])
        yq = np.array([float(r["qmc_doubleOcc"]) for r in sub])
        ye = np.array([float(r["qmc_doubleOcc_err"]) for r in sub])
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.88)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.0, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.3, lw=0.65)
    ax.set_xlabel(r"$U_1/t$")
    ax.set_ylabel(r"$\langle \hat N_{\mathrm{dbl}} \rangle / L^2$")
    _panel_tag(ax, "(c)", x=-0.24, y=1.02)
    ax.grid(alpha=0.2, ls=":")

    # (d) Kagome L=2, U1=0: kinetic energy / L^2 vs |U2|/t
    ax = axes[3]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "kagome" and int(r["L"]) == 2
             and int(r["Nbos"]) == nb and abs(float(r["U1"])) < 1e-12 and float(r["beta"]) == 128.0],
            key=lambda x: -float(x["U2"]),
        )
        x = np.array([-float(r["U2"]) for r in sub])
        yed = np.array([float(r["ed_kin_norm"]) for r in sub])
        yq = np.array([float(r["qmc_kin_norm"]) for r in sub])
        ye = np.array([float(r["qmc_kin_norm_err"]) for r in sub])
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.88)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.0, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.3, lw=0.65)
    ax.set_xlabel(r"$|U_2|/t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    _panel_tag(ax, "(d)", x=-0.26, y=1.02)
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_triangular(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S2: Triangular L-independence, compressibility, finite-size & U2 collapse."""
    _apply_style()
    fit_info = json.loads((data_dir / "triangular" / "droplet_fit_summary.json").read_text(encoding="utf-8"))
    t_b1024 = np.load(data_dir / "triangular" / "tri_varyLU_n2_b1024.npz")
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig, axes = plt.subplots(2, 2, figsize=(7.05, 3.65))
    fig.subplots_adjust(left=0.105, right=0.975, bottom=0.11, top=0.955, wspace=0.35, hspace=0.34)

    # (a) L-independence of droplet radius xi: L=30 vs L=60 at fixed N_tot (U1=5, 10)
    ax = axes[0, 0]
    for u1_val, col_u in [(5.0, "#1F5A8A"), (10.0, "#C05621")]:
        for L_val, mk, mfc_opt in [(30, "o", "white"), (60, "s", col_u)]:
            pts = [
                (float(r["N"]), float(r["xi"]), float(r["xi_err"]))
                for r in drows
                if float(r["U2"]) == 0.0 and abs(float(r["U1"]) - u1_val) < 1e-9
                and int(r["L"]) == L_val and 200.0 <= float(r["N"]) <= 2.5e5
            ]
            pts.sort()
            N_a = np.array([p[0] for p in pts])
            xi_a = np.array([p[1] for p in pts])
            xie_a = np.array([p[2] for p in pts])
            lbl = f"$U_1={int(u1_val)}, L={L_val}$"
            ax.errorbar(N_a, xi_a, yerr=xie_a, fmt=mk, ms=3.0 if L_val == 30 else 2.4,
                        mfc=mfc_opt, mew=0.8, color=col_u, lw=0.0, alpha=0.9, label=lbl)
    N_ref = np.logspace(2.4, 5.4, 40)
    ax.plot(N_ref, 1.24 * (N_ref ** (1.0 / 6.0)), "k--", lw=1.0, label=r"$\propto N_{\mathrm{tot}}^{1/6}$")
    _clean_log_axes(ax, xlog=True, ylog=True)
    ax.set_ylim(2.0, 15.0)
    ax.set_xlabel(r"Total boson number $N_{\mathrm{tot}}$")
    ax.set_ylabel(r"Droplet extent $\xi$")
    _panel_tag(ax, "(a)", x=-0.22, y=1.0)
    ax.legend(frameon=False, loc="upper left", fontsize=5.3, ncol=2,
              columnspacing=0.35, handletextpad=0.2, labelspacing=0.18)
    ax.grid(alpha=0.2, ls=":")

    # (b) Effective internal density n_eff = N_tot / xi^2 vs N_tot showing N_tot^(2/3) compressibility
    ax = axes[0, 1]
    palette = {5.0: "#2B6CB0", 10.0: "#2F855A", 50.0: "#C05621", 100.0: "#805AD5"}
    mk_map = {5.0: "o", 10.0: "s", 50.0: "^", 100.0: "D"}
    for u1_val in (5.0, 10.0, 50.0, 100.0):
        pts = []
        for r in drows:
            if float(r["U2"]) != 0.0 or abs(float(r["U1"]) - u1_val) > 1e-9:
                continue
            L_val = int(r["L"])
            N_val = float(r["N"])
            xi_val = float(r["xi"])
            neff = float(r["n_eff"])
            neff_err = float(r["n_eff_err"])
            if 1000.0 <= N_val <= 1.2e5 and xi_val < 0.45 * L_val and xi_val > 1.3:
                pts.append((N_val, neff / (u1_val ** (1.0 / 3.0)), neff_err / (u1_val ** (1.0 / 3.0))))
        pts.sort()
        N_arr = np.array([p[0] for p in pts])
        y_arr = np.array([p[1] for p in pts])
        ye_arr = np.array([p[2] for p in pts])
        ax.errorbar(N_arr, y_arr, yerr=ye_arr, fmt=mk_map[u1_val], ms=2.6, mfc="white",
                    mew=0.7, color=palette[u1_val], lw=0.0, alpha=0.88,
                    label=f"$U_1={int(u1_val)}$")
    N_line = np.logspace(3.0, 5.05, 50)
    pref_n = 1.0 / (fit_info["empirical_fits"]["varyLN_joint_U1_5_to_100"]["prefactor"] ** 2)
    ax.plot(N_line, pref_n * (N_line ** (2.0 / 3.0)), "k--", lw=1.2, zorder=5,
            label=r"$\propto N_{\mathrm{tot}}^{2/3}$")
    _clean_log_axes(ax, xlog=True, ylog=True)
    ax.set_xlabel(r"Total boson number $N_{\mathrm{tot}}$")
    ax.set_ylabel(r"$n_{\mathrm{eff}} (U_1/t)^{-1/3}$")
    _panel_tag(ax, "(b)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="upper left", fontsize=5.8, ncol=2,
              columnspacing=0.45, handletextpad=0.25)
    ax.grid(alpha=0.2, ls=":")

    # (c) Triangular finite-size R_SF(K) crossover at n=2 (2theta=1024, L=12..42)
    ax = axes[1, 0]
    pal_L = ["#1E3A8A", "#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L = ["o", "s", "^", "D", "v", "P"]
    for idx_L, (L_val, col_L, mk) in enumerate(zip(t_b1024["L_list"], pal_L, mk_L)):
        ax.errorbar(t_b1024["U1_list"], t_b1024["RtKSF_data"][idx_L],
                    yerr=t_b1024["RtKSF_err"][idx_L], fmt=f"{mk}-",
                    ms=2.6, mfc="white", mew=0.75, color=col_L, lw=0.9, capsize=1.2,
                    label=f"$L={int(L_val)}$")
    ax.axhline(0.5, color="#64748B", lw=0.75, ls="--")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(-0.04, 1.06)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$R_{\mathrm{SF}}(\boldsymbol{K})$")
    _panel_tag(ax, "(c)", x=-0.22, y=1.0)
    ax.legend(frameon=False, loc="lower left", fontsize=5.8, ncol=2,
              columnspacing=0.45, handlelength=1.1)
    ax.grid(alpha=0.2, ls=":")

    # (d) U2 = -0.001 U1 droplet destabilization -> single-site collapse (L=18)
    ax = axes[1, 1]
    u2_pal = {1.0: "#1F5A8A", 2.0: "#2F855A", 5.0: "#C05621", 10.0: "#805AD5"}
    u2_mk = {1.0: "o", 2.0: "s", 5.0: "^", 10.0: "D"}
    for u1_val in (1.0, 2.0, 5.0, 10.0):
        sub = [r for r in drows if r["dataset"] == "L18_beta32_dtau0.005_U2ratio-0.001"
               and abs(float(r["U1"]) - u1_val) < 1e-9]
        sub.sort(key=lambda r: float(r["N"]))
        N_a = np.array([float(r["N"]) for r in sub])
        xi_a = np.array([float(r["xi"]) for r in sub])
        xie_a = np.array([float(r["xi_err"]) for r in sub])
        ax.errorbar(N_a, xi_a, yerr=xie_a, fmt=f"{u2_mk[u1_val]}-", ms=2.6, mfc="white",
                    mew=0.75, color=u2_pal[u1_val], lw=0.95, capsize=1.2,
                    label=f"$U_1={int(u1_val)}$")
    ax.axhline(1.0, color="#64748B", lw=0.75, ls=":")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(0.7, 5.4)
    ax.set_xlabel(r"Total boson number $N_{\mathrm{tot}}$")
    ax.set_ylabel(r"Droplet extent $\xi$")
    _panel_tag(ax, "(d)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="upper right", fontsize=5.9, handlelength=1.15)
    ax.text(0.97, 0.18, r"$U_2 = -10^{-3} U_1,\; L=18$",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.0, color="#334155")
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_kagome(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S3: Kagome dilute L-scaling, finite-N crossover, U2 shift & IPR/C_NN cut."""
    _apply_style()
    k_n18 = np.load(data_dir / "kagome" / "kag_varyLU_n1over18.npz")
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    k_u001 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.001.npz")
    k_u01 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.01.npz")
    k_u1 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.1.npz")

    fig, axes = plt.subplots(2, 2, figsize=(7.05, 3.65))
    fig.subplots_adjust(left=0.10, right=0.975, bottom=0.11, top=0.955, wspace=0.36, hspace=0.34)

    # (a) Kagome dilute filling n=1/18 finite-size scaling L=6..36
    ax = axes[0, 0]
    pal_L = ["#1E3A8A", "#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L = ["o", "s", "^", "D", "v", "P"]
    for idx_L, (L_val, col_L, mk) in enumerate(zip(k_n18["L_list"], pal_L, mk_L)):
        ax.errorbar(k_n18["U1_list"], k_n18["RtPSF_data"][idx_L],
                    yerr=k_n18["RtPSF_err"][idx_L], fmt=f"{mk}-",
                    ms=2.5, mfc="white", mew=0.75, color=col_L, lw=0.9, capsize=1.2,
                    label=f"$L={int(L_val)}$")
    ax.axhline(0.5, color="#64748B", lw=0.75, ls="--")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax, "(a)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="lower left", fontsize=5.8, ncol=2,
              columnspacing=0.45, handlelength=1.1)
    ax.grid(alpha=0.2, ls=":")

    # (b) Finite-N_b cluster crossover -> 1/6 hexagonal plateau -> high-n drop (L=12)
    ax = axes[0, 1]
    n_vals = 2.0 * k_pd["Nbos_list"] / (3.0 * (12.0 ** 2))
    u1_grid = k_pd["U1_list"]
    for u1_target, col, mk in [(1.0, "#0F766E", "o"), (10.0, "#2563EB", "s"),
                               (100.0, "#C05621", "^"), (1000.0, "#7C3AED", "D")]:
        iu = int(np.argmin(np.abs(u1_grid - u1_target)))
        ax.errorbar(n_vals, k_pd["C_NN_data"][:, iu], yerr=k_pd["C_NN_err"][:, iu],
                    fmt=f"{mk}-", ms=2.5, mfc="white", mew=0.75, color=col, lw=0.9, capsize=1.2,
                    label=f"$U_1={int(u1_target)}$")
    ax.axhline(1.0 / 6.0, color="#111827", lw=0.9, ls="--", label=r"CLS $1/6$")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(-0.01, 0.31)
    ax.set_xlabel(r"Total filling $n = N_{\mathrm{tot}}/(3L^2)$")
    ax.set_ylabel(r"$C_{\mathrm{NN}}$")
    _panel_tag(ax, "(b)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="upper right", fontsize=5.6, handlelength=1.15, labelspacing=0.18)
    ax.grid(alpha=0.2, ls=":")

    # (c) U2 < 0 shift of the PSF phase boundary at n=2 (L=12)
    ax = axes[1, 0]
    for zobj, lbl, col, mk in [
        (k_pd, r"$U_2/U_1 = 0$", "#1F5A8A", "o"),
        (k_u001, r"$-10^{-3}$", "#2F855A", "s"),
        (k_u01, r"$-10^{-2}$", "#D97706", "^"),
        (k_u1, r"$-10^{-1}$", "#C53030", "D"),
    ]:
        in2 = int(np.argmin(np.abs(zobj["Nbos_list"] - 432)))
        u1s = zobj["U1_list"]
        mask = u1s <= 1.0
        ax.errorbar(u1s[mask], zobj["RtPSF_data"][in2, mask], yerr=zobj["RtPSF_err"][in2, mask],
                    fmt=f"{mk}-", ms=2.6, mfc="white", mew=0.75, color=col, lw=0.95, capsize=1.2,
                    label=lbl)
    ax.axhline(0.5, color="#64748B", lw=0.75, ls="--")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(-0.04, 1.06)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax, "(c)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="upper right", fontsize=5.9, handlelength=1.2)
    ax.text(0.05, 0.14, r"$L=12,\; n=2$", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=6.0, color="#334155")
    ax.grid(alpha=0.2, ls=":")

    # (d) U1=0.1 cut of kag_n2_U1_U2_L12 showing Hex (1/6) -> single-site collapse (1), omitting unconverged |U2|/U1=1.0 outlier
    ax = axes[1, 1]
    r_all = k_n2["abs_U2_over_U1_list"]
    m_pos = (r_all > 0) & (np.abs(r_all - 1.0) > 1e-6)
    r_pos = r_all[m_pos]
    ipr_s = k_n2["IPR_data"][m_pos, -1]
    ipr_e = k_n2["IPR_err"][m_pos, -1]
    cnn_s = k_n2["C_NN_data"][m_pos, -1]
    cnn_e = k_n2["C_NN_err"][m_pos, -1]

    ax.errorbar(r_pos, ipr_s, yerr=ipr_e, fmt="o-", ms=2.8, mfc="white", mew=0.8,
                color="#1F5A8A", lw=1.0, capsize=1.2, label=r"$\mathrm{IPR}$")
    ax.errorbar(r_pos, cnn_s, yerr=cnn_e, fmt="s--", ms=2.6, mfc="white", mew=0.8,
                color="#C05621", lw=0.95, capsize=1.2, label=r"$C_{\mathrm{NN}}$")
    ax.axhline(1.0 / 6.0, color="#64748B", lw=0.7, ls=":")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlabel(r"$|U_2| / U_1$")
    ax.set_ylabel(r"$\mathrm{IPR},\; C_{\mathrm{NN}}$")
    _panel_tag(ax, "(d)", x=-0.20, y=1.0)
    ax.legend(frameon=False, loc="center left", fontsize=6.0, handlelength=1.2)
    ax.text(0.05, 0.92, r"$U_1=0.1,\; n=2,\; L=12$", transform=ax.transAxes,
            ha="left", va="top", fontsize=6.0, color="#334155")
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def build_all_figures(data_dir: pathlib.Path, out_dir: pathlib.Path) -> int:
    """Build all main-text and Supplemental Material publication figures."""
    draw_triangular(data_dir, out_dir / "triangular_phase.pdf")
    print(f"[plot] Wrote {out_dir / 'triangular_phase.pdf'}")

    draw_kagome(data_dir, out_dir / "kagome_phase.pdf")
    print(f"[plot] Wrote {out_dir / 'kagome_phase.pdf'}")

    draw_kagome_collapse(data_dir, out_dir / "kagome_collapse.pdf")
    print(f"[plot] Wrote {out_dir / 'kagome_collapse.pdf'}")

    draw_benchmark(data_dir, out_dir / "benchmark.pdf")
    print(f"[plot] Wrote {out_dir / 'benchmark.pdf'}")

    draw_sm_triangular(data_dir, out_dir / "sm_triangular.pdf")
    print(f"[plot] Wrote {out_dir / 'sm_triangular.pdf'}")

    draw_sm_kagome(data_dir, out_dir / "sm_kagome.pdf")
    print(f"[plot] Wrote {out_dir / 'sm_kagome.pdf'}")
    return 0


if __name__ == "__main__":
    root = pathlib.Path(__file__).resolve().parent.parent
    raise SystemExit(build_all_figures(root / "reproducibility" / "data", root / "figures"))
