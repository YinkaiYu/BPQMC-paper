#!/usr/bin/env python3
"""Publication figure generator for BPQMC-paper.

Generates all main-text and Supplemental Material figures directly from the
curated datasets in ``reproducibility/data/``:
  Main text:
    - figures/triangular_phase.pdf (Fig. 1: triangular phase diagrams, 2D superfluid droplet, radial contrast, multi-L scaling & strong-coupling collapse)
    - figures/kagome_phase.pdf     (Fig. 2: kagome IPR phase diagrams, momentum & real-space PSF order, multi-L scaling & flat-band hexagonal collapse mechanism)
  Supplemental Material (13 spacious subsection-inline figures):
    - figures/sm_benchmark.pdf        (Fig. S1: BPQMC vs. QuSpin ED benchmarks)
    - figures/sm_tri_uniform.pdf      (Fig. S2: triangular +-K dispersion, 2D BZ Bragg structure factor & 1/L SF scaling)
    - figures/sm_tri_droplet.pdf      (Fig. S3: 2D droplet density correlation, L=30..60 independence & compressibility collapse)
    - figures/sm_tri_u2.pdf           (Fig. S4: attractive-U2 droplet compression into single-site collapse)
    - figures/sm_kag_bands.pdf        (Fig. S5: kagome flat-band single-boson vs. inverted ab-pair dispersion)
    - figures/sm_kag_psf.pdf          (Fig. S6: kagome 1/L PSF thermodynamic-limit scaling & dilute L-scaling)
    - figures/sm_kag_hex.pdf          (Fig. S7: 2D hexagonal collapse QMC map & C_NN = 1/6 plateau)
    - figures/sm_kag_u2.pdf           (Fig. S8: attractive-U2 PSF boundary shift & hexagonal-to-single-site cut)
    - figures/sm_model_ring.pdf       (Fig. S9: square-plaquette ring exchange & 2D Bose-metal Bose surfaces)
    - figures/sm_model_biqh.pdf       (Fig. S10: opposite-flux Raman lattice & sigma_xy=2 BIQH edge currents)
    - figures/sm_model_bilayer.pdf    (Fig. S11: co-aligned out-of-plane dipolar & moire excitonic bilayers)
    - figures/sm_model_bond.pdf       (Fig. S12: correlated bond pair co-hopping & frustrated antiferromagnetic XY exchange)
    - figures/sm_model_pyrochlore.pdf (Fig. S13: 3D pyrochlore corner-sharing tetrahedra flat-band localized state)
"""

from __future__ import annotations

import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import FuncNorm, LinearSegmentedColormap, PowerNorm, TwoSlopeNorm
from matplotlib.patches import Circle, FancyArrowPatch, Polygon
from matplotlib.ticker import LogFormatterMathtext, LogLocator, NullFormatter
from matplotlib.transforms import ScaledTranslation
import numpy as np


def _apply_style() -> None:
    """Apply REVTEX-compatible 100% sans-serif typography."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 8.0,
        "axes.labelsize": 7.8,
        "axes.titlesize": 8.0,
        "legend.fontsize": 5.8,
        "xtick.labelsize": 6.6,
        "ytick.labelsize": 6.6,
        "axes.linewidth": 0.75,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "xtick.minor.width": 0.55,
        "ytick.minor.width": 0.55,
        "xtick.major.pad": 2.1,
        "ytick.major.pad": 2.1,
        "axes.labelpad": 1.8,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def _panel_tag(ax: plt.Axes, tag: str, *, dx_pt: float = -13.5, dy_pt: float = 2.5,
               fontsize: float = 8.2, color: str = "#111827", ha: str = "right") -> None:
    """Place bold sans-serif panel tag at a tight physical point offset beside ax's top-left spine."""
    trans = ax.transAxes + ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, ax.figure.dpi_scale_trans)
    ax.text(
        0.0, 1.0, tag,
        transform=trans,
        ha=ha, va="top",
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
    """Tile periodic points across a square viewport [-lim, lim]^2."""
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


def _extract_mgkm_path(z: np.lib.npyio.NpzFile, pfx: str, L: int) -> tuple[np.ndarray, list[float], np.ndarray, np.ndarray | None]:
    """Extract discrete M -> Gamma -> K -> M Brillouin-zone path from structure-factor arrays."""
    b1 = np.array([np.pi, -np.pi / np.sqrt(3.0)])
    b2 = np.array([0.0, 2.0 * np.pi / np.sqrt(3.0)])
    B = np.column_stack([b1, b2])

    kx = z[f"{pfx}__SF_structure__kx"]
    ky = z[f"{pfx}__SF_structure__ky"]
    sf = z[f"{pfx}__SF_structure__mean"]
    pf = z[f"{pfx}__PF_structure__mean"] if f"{pfx}__PF_structure__mean" in z else None
    uv = np.round(np.linalg.solve(B, np.vstack([kx, ky])) * L).astype(int) % L
    grid_sf = {(int(u), int(v)): float(val) for (u, v), val in zip(uv.T, sf)}
    grid_pf = {(int(u), int(v)): float(val) for (u, v), val in zip(uv.T, pf)} if pf is not None else None

    path_uv: list[tuple[int, int]] = []
    for j in range(L // 2, -1, -1):
        path_uv.append((j % L, 0))
    for j in range(1, L // 3 + 1):
        path_uv.append(((2 * j) % L, j % L))
    for j in range(1, L // 6 + 1):
        path_uv.append(((2 * L // 3 - j) % L, (L // 3 + j) % L))

    k_pts: list[np.ndarray] = []
    for (u, v) in path_uv:
        cands = [(u + du * L) * b1 / L + (v + dv * L) * b2 / L for du in (-1, 0, 1) for dv in (-1, 0, 1)]
        if not k_pts:
            k_best = min(cands, key=lambda c: float(np.linalg.norm(c)))
        else:
            k_best = min(cands, key=lambda c: float(np.linalg.norm(c - k_pts[-1])))
        k_pts.append(k_best)

    dists = [0.0]
    for i in range(1, len(k_pts)):
        dists.append(dists[-1] + float(np.linalg.norm(k_pts[i] - k_pts[i - 1])))
    sf_vals = np.array([grid_sf[pt] for pt in path_uv])
    pf_vals = np.array([grid_pf[pt] for pt in path_uv]) if grid_pf is not None else None
    ticks = [dists[0], dists[L // 2], dists[L // 2 + L // 3], dists[-1]]
    return np.array(dists), ticks, sf_vals, pf_vals


def _draw_sphere(ax: plt.Axes, x: float, y: float, r: float,
                 core_color: str, rim_color: str, zorder: int = 5,
                 labeled: bool = False) -> None:
    """Draw a clean 3D-shaded lattice site sphere without obscuring centered white glyphs."""
    ax.add_patch(Circle((x, y), r, facecolor=rim_color, edgecolor="none", zorder=zorder))
    if labeled:
        ax.add_patch(Circle((x - 0.06 * r, y + 0.06 * r), 0.82 * r,
                            facecolor=core_color, edgecolor="none", zorder=zorder + 0.1))
    else:
        ax.add_patch(Circle((x - 0.14 * r, y + 0.14 * r), 0.72 * r,
                            facecolor=core_color, edgecolor="none", zorder=zorder + 0.1))
        ax.add_patch(Circle((x - 0.28 * r, y + 0.28 * r), 0.25 * r,
                            facecolor="white", alpha=0.55, edgecolor="none", zorder=zorder + 0.2))


def _strong_coupling_droplet_rows(drows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Return strictly converged fixed-L=21 strong-coupling self-bound droplet points."""
    selected: list[dict[str, str]] = []
    for r in drows:
        if r["dataset"] != "L21_beta32_dtau0.005":
            continue
        u1 = float(r["U1"])
        N = float(r["N"])
        dr = abs(float(r["rel_drift"]))
        if u1 not in (50.0, 70.0, 90.0, 100.0):
            continue
        if not (2000.0 <= N <= 1.0e5):
            continue
        if dr >= 0.02 or (abs(u1 - 70.0) < 1e-9 and abs(N - 4000.0) < 1e-9):
            continue
        selected.append(r)
    return selected


def draw_triangular(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 1: 6-panel triangular phase diagrams, 2D droplet C_SF, radial contrast, multi-L scaling & collapse."""
    _apply_style()
    t_pd = np.load(data_dir / "triangular" / "tri_L36_phase_diagram.npz")
    t_n2 = np.load(data_dir / "triangular" / "tri_n2_U1_U2_L36.npz")
    t_b512 = np.load(data_dir / "triangular" / "tri_varyLU_n2_b512.npz")
    tc = np.load(data_dir / "triangular" / "tri_corr_snapshots.npz")
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig = plt.figure(figsize=(7.05, 3.60))

    # Top row: (a) U1-n (strictly converged n <= 32, xi << L) and (b) U1-|U2|/U1 sharing ONE R_SF(K) colorbar
    y_top, h_top = 0.580, 0.365
    ax_a = fig.add_axes([0.082, y_top, 0.345, h_top])
    ax_b = fig.add_axes([0.542, y_top, 0.345, h_top])
    cax_top = fig.add_axes([0.898, y_top, 0.013, h_top])

    n_all = 2.0 * t_pd["Nbos_list"] / (36.0 ** 2)
    m_tri_n = n_all <= 32.5
    n_vals = n_all[m_tri_n]
    u1_vals = t_pd["U1_list"]
    rsf = np.clip(t_pd["RtKSF_data"][m_tri_n, :].T, 0.0, 1.0)
    ax_a.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), rsf,
                    cmap="RdYlBu", vmin=0.0, vmax=1.0, shading="flat")
    _clean_log_axes(ax_a, xlog=True, ylog=True)
    ax_a.set_xlabel(r"$n$")
    ax_a.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_a, "(a)", dx_pt=-18.5, dy_pt=2.5)
    ax_a.text(1.33, 16.0, "Superfluid Droplet", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")
    ax_a.text(1.33, 0.042, "Uniform Superfluid", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")

    u1_b = t_n2["U1_list"]
    r_all = t_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    rsf_b = np.clip(t_n2["RtKSF_data"][mask_pos, :].T, 0.0, 1.0)
    im_pd = ax_b.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), rsf_b,
                            cmap="RdYlBu", vmin=0.0, vmax=1.0, shading="flat")
    _clean_log_axes(ax_b, xlog=True, ylog=True)
    ax_b.set_xlabel(r"$|U_2| / U_1$")
    ax_b.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_b, "(b)", dx_pt=-18.5, dy_pt=2.5)
    ax_b.text(0.11, 1.6, "Superfluid Droplet", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")
    ax_b.text(0.0068, 0.016, "Uniform Superfluid", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")

    cb_top = fig.colorbar(im_pd, cax=cax_top)
    cb_top.set_label(r"$R_{\mathrm{SF}}(\boldsymbol{K})$", fontsize=7.2)
    cb_top.set_ticks([0.0, 0.5, 1.0])
    cb_top.set_ticklabels(["0", "0.5", "1"])
    cb_top.ax.tick_params(labelsize=6.3)

    # Bottom row: (c) 2D droplet C_SF(r), (d) 1D radial C_SF(r)/C_SF(0), (e) multi-L R_SF(K) scaling, (f) N_tot^(1/6) collapse
    y_bot, h_bot, w_sq = 0.120, 0.305, 0.1557
    ax_c = fig.add_axes([0.065, y_bot, w_sq, h_bot])
    cax_c = fig.add_axes([0.225, y_bot, 0.009, h_bot])
    ax_d = fig.add_axes([0.354, y_bot, 0.150, h_bot])
    ax_e = fig.add_axes([0.584, y_bot, 0.165, h_bot])
    ax_f = fig.add_axes([0.825, y_bot, 0.161, h_bot])

    # (c) Superfluid Droplet: 2D real-space single-particle correlation C_SF(r) showing self-binding + 120-deg phase
    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    a1_a = a1 / 2.0
    a2_a = a2 / 2.0
    rx_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__rx"]
    ry_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__ry"]
    sf_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__mean"]
    idx0_dr = int(np.argmax(sf_dr))
    pos_dr = _wrap_2d_coords(rx_dr, ry_dr, idx0_dr, 36, a1, a2) / 2.0
    tx, ty, tv = _tile_periodic_2d(pos_dr, sf_dr, 36, a1_a, a2_a, lim=14.0)
    div_norm = TwoSlopeNorm(vmin=-16.0, vcenter=0.0, vmax=32.0)
    sc_dr = ax_c.scatter(tx, ty, c=tv, cmap="RdBu_r", norm=div_norm,
                         s=6.2, marker="h", edgecolors="none")
    ax_c.set_xlim(-14.0, 14.0)
    ax_c.set_ylim(-14.0, 14.0)
    ax_c.set_xticks([-12, 0, 12])
    ax_c.set_yticks([-12, 0, 12])
    ax_c.set_xlabel(r"$r_x / a$")
    ax_c.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_c, "(c)", dx_pt=-13.0, dy_pt=2.5)

    cb_c = fig.colorbar(sc_dr, cax=cax_c)
    cb_c.set_label(r"$C_{\mathrm{SF}}(\boldsymbol{r})$", fontsize=6.5, labelpad=1.0)
    cb_c.set_ticks([-16, 0, 16, 32])
    cb_c.ax.tick_params(labelsize=5.8)

    # (d) Radial superfluid correlation C_SF(r)/C_SF(0) along cos(K.r)=+1 sublattice
    sf_sf = tc["tri_sf_L36_n1_U1_0.05__SF_corr__mean"]
    bragg_mask = sf_sf > 0.7
    for prefix, col, mk, lbl in [
        ("tri_sf_L36_n1_U1_0.05", "#1F5A8A", "o", r"$U_1=0.05,\,n=1$"),
        ("tri_droplet_L36_n32_U1_5", "#C05621", "s", r"$U_1=5,\,n=32$"),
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
        ax_d.plot(rs, vals, f"{mk}-", ms=2.0, lw=0.85, color=col, mfc="white", mew=0.65, label=lbl)

    _clean_log_axes(ax_d, xlog=False, ylog=True)
    ax_d.set_xlim(-0.5, 21.0)
    ax_d.set_ylim(2e-5, 2.5)
    ax_d.set_xticks([0, 10, 20])
    ax_d.set_xlabel(r"$r / a$")
    ax_d.set_ylabel(r"$C_{\mathrm{SF}}(r) / C_{\mathrm{SF}}(0)$")
    _panel_tag(ax_d, "(d)", dx_pt=-16.0, dy_pt=2.5)
    ax_d.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.00, 0.02),
                fontsize=4.95, handlelength=0.95, handletextpad=0.25, borderpad=0.10, labelspacing=0.16)
    ax_d.grid(alpha=0.2, ls=":")

    # (e) Multi-L finite-size scaling of R_SF(K) vs U_1/t at n=2 across L = 12..48
    show_Ls = [12, 18, 24, 36, 48]
    pal_L5 = ["#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L5 = ["s", "^", "D", "v", "P"]
    L_arr_b512 = [int(x) for x in t_b512["L_list"]]
    for L_val, col_L, mk in zip(show_Ls, pal_L5, mk_L5):
        idx_L = L_arr_b512.index(L_val)
        ax_e.errorbar(t_b512["U1_list"], t_b512["RtKSF_data"][idx_L],
                      yerr=t_b512["RtKSF_err"][idx_L], fmt=f"{mk}-",
                      ms=2.1, mfc="white", mew=0.66, color=col_L, lw=0.82, capsize=1.0,
                      label=f"$L={L_val}$")
    _clean_log_axes(ax_e, xlog=True, ylog=False)
    ax_e.set_ylim(-0.04, 1.06)
    ax_e.set_yticks([0.0, 0.5, 1.0])
    ax_e.set_yticklabels(["0", "0.5", "1"])
    ax_e.set_xlabel(r"$U_1 / t$")
    ax_e.set_ylabel(r"$R_{\mathrm{SF}}(\boldsymbol{K})$")
    _panel_tag(ax_e, "(e)", dx_pt=-13.0, dy_pt=2.5)
    ax_e.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.01, 0.01), fontsize=5.0,
                ncol=1, handlelength=0.95, labelspacing=0.12)
    ax_e.grid(alpha=0.2, ls=":")

    # (f) Clean strong-coupling rescaled collapse xi * (U1/t)^(1/6) vs N_tot at fixed L = 21
    sc_rows = _strong_coupling_droplet_rows(drows)
    palette = {50.0: "#1F5A8A", 70.0: "#2F855A", 90.0: "#C05621", 100.0: "#7C3AED"}
    mk_map = {50.0: "o", 70.0: "s", 90.0: "^", 100.0: "D"}
    all_c16: list[float] = []
    for u1_val in (50.0, 70.0, 90.0, 100.0):
        pts = sorted(
            [(float(r["N"]), float(r["xi"]), float(r["xi_err"])) for r in sc_rows if abs(float(r["U1"]) - u1_val) < 1e-9],
            key=lambda x: x[0],
        )
        N_arr = np.array([p[0] for p in pts])
        y_arr = np.array([p[1] * (u1_val ** (1.0 / 6.0)) for p in pts])
        ye_arr = np.array([p[2] * (u1_val ** (1.0 / 6.0)) for p in pts])
        all_c16.extend(list(y_arr / (N_arr ** (1.0 / 6.0))))
        ax_f.errorbar(N_arr, y_arr, yerr=ye_arr, fmt=mk_map[u1_val], ms=2.6, mfc="white",
                      mew=0.72, color=palette[u1_val], lw=0.0, alpha=0.92,
                      label=f"$U_1={int(u1_val)}$")

    N_line = np.logspace(3.2, 5.08, 50)
    pref = float(np.mean(all_c16))
    ax_f.plot(N_line, pref * (N_line ** (1.0 / 6.0)), "k--", lw=1.05, zorder=5,
              label=r"$\propto N_{\mathrm{tot}}^{1/6}$")
    _clean_log_axes(ax_f, xlog=True, ylog=True)
    ax_f.set_xlim(1.5e3, 1.35e5)
    ax_f.set_ylim(4.6, 13.6)
    ax_f.set_yticks([5.0, 7.0, 10.0])
    ax_f.set_yticklabels(["5", "7", "10"])
    ax_f.yaxis.set_minor_formatter(NullFormatter())
    ax_f.set_xlabel(r"$N_{\mathrm{tot}}$")
    ax_f.set_ylabel(r"$\xi (U_1/t)^{1/6}$")
    _panel_tag(ax_f, "(f)", dx_pt=-13.0, dy_pt=2.5)
    ax_f.legend(frameon=False, loc="upper left", fontsize=4.95, ncol=2,
                columnspacing=0.25, handletextpad=0.16, borderpad=0.06, handlelength=1.05)
    ax_f.text(0.96, 0.08, r"$L=21$", transform=ax_f.transAxes,
              ha="right", va="bottom", fontsize=5.7, color="#334155")
    ax_f.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_kagome(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw unified Fig. 2: 6-panel Kagome IPR phase diagrams, PSF momentum/real-space order, L-scaling & CLS mechanism."""
    _apply_style()
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    kc = np.load(data_dir / "kagome" / "kag_corr_snapshots.npz")
    kv = np.load(data_dir / "kagome" / "kag_varyLU_n2.npz")

    fig = plt.figure(figsize=(7.05, 3.60))
    ipr_xp = np.array([0.0, 0.032, 0.088, 1.0 / 6.0, 0.50, 1.0])
    ipr_yp = np.array([0.0, 0.13, 0.50, 0.72, 0.86, 1.0])
    ipr_norm = FuncNorm(
        (lambda x: np.interp(x, ipr_xp, ipr_yp), lambda y: np.interp(y, ipr_yp, ipr_xp)),
        vmin=0.0, vmax=1.0,
    )
    ipr_cmap = LinearSegmentedColormap.from_list("rdylbu_r_ipr", [
        (0.00, "#313695"),
        (0.14, "#3B5BA5"),
        (0.32, "#74ADD1"),
        (0.50, "#FFFFBF"),
        (0.68, "#F46D43"),
        (0.74, "#EA5833"),
        (0.86, "#C51B24"),
        (1.00, "#6E0014"),
    ])

    # Top row: 2 wide phase diagrams sharing ONE unified RdYlBu-family IPR colorbar
    y_top, h_top = 0.580, 0.365
    ax_a = fig.add_axes([0.082, y_top, 0.345, h_top])
    ax_b = fig.add_axes([0.542, y_top, 0.345, h_top])
    cax_ipr = fig.add_axes([0.898, y_top, 0.013, h_top])

    # Strictly converged macroscopic many-body window: Nbos in [48, 21600] (n in [2/9, 100]), U1 <= 100
    n_all = 2.0 * k_pd["Nbos_list"] / (3.0 * (12.0 ** 2))
    u1_all = k_pd["U1_list"]
    m_n = (k_pd["Nbos_list"] >= 48) & (n_all <= 105.0)
    m_u = u1_all <= 105.0
    n_vals = n_all[m_n]
    u1_vals = u1_all[m_u]
    ipr_a = np.clip(k_pd["IPR_data"][np.ix_(m_n, m_u)].T, 0.0, 1.0)
    ax_a.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), ipr_a,
                    cmap=ipr_cmap, norm=ipr_norm, shading="flat")
    _clean_log_axes(ax_a, xlog=True, ylog=True)
    ax_a.set_xlabel(r"$n$")
    ax_a.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_a, "(a)", dx_pt=-18.5, dy_pt=2.5)
    ax_a.text(4.7, 1.6, "Hexagonal Collapse", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")
    ax_a.text(2.6, 0.00046, "Pair Superfluid", color="white", fontsize=7.1, fontweight="bold", ha="center", va="center")

    u1_b = k_n2["U1_list"]
    r_all = k_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    ipr_b = np.clip(k_n2["IPR_data"][mask_pos, :].T, 0.0, 1.0)
    im_ipr = ax_b.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), ipr_b,
                             cmap=ipr_cmap, norm=ipr_norm, shading="flat")
    _clean_log_axes(ax_b, xlog=True, ylog=True)
    ax_b.set_xlabel(r"$|U_2| / U_1$")
    ax_b.set_ylabel(r"$U_1 / t$")
    _panel_tag(ax_b, "(b)", dx_pt=-18.5, dy_pt=2.5)
    ax_b.text(0.0036, 0.00026, "Pair\nSuperfluid", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_b.text(0.030, 0.0028, "Hexagonal\nCollapse", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")
    ax_b.text(0.88, 0.028, "Single-Site\nCollapse", color="white", fontsize=6.8, fontweight="bold", ha="center", va="center")

    cb_ipr = fig.colorbar(im_ipr, cax=cax_ipr)
    cb_ipr.set_label(r"$\mathrm{IPR}$", fontsize=7.2)
    cb_ipr.set_ticks([0.0, 1.0 / 6.0, 0.5, 1.0])
    cb_ipr.set_ticklabels(["0", "1/6", "0.5", "1"])
    cb_ipr.ax.tick_params(labelsize=6.3)

    # Bottom row: (c) Momentum-space M-Gamma-K-M PSF peak, (d) Real-space PSF radial plateau vs vanishing SF,
    # (e) R_PSF(Gamma) L-scaling (n=2, L=12..36), (f) Flat-band Hexagonal Collapse (+,-,+,-,+,-) CLS mechanism
    y_bot, h_bot = 0.120, 0.305
    ax_c = fig.add_axes([0.082, y_bot, 0.156, h_bot])
    ax_d = fig.add_axes([0.326, y_bot, 0.158, h_bot])
    ax_e = fig.add_axes([0.568, y_bot, 0.200, h_bot])
    ax_f = fig.add_axes([0.812, 0.100, 0.176, 0.340])

    # (c) PSF momentum-space structure factors along M -> Gamma -> K -> M (L=48, n=20, U1=0.001)
    dists_k, ticks_k, sf_mgkm, pf_mgkm = _extract_mgkm_path(kc, "kag_psf_L48_n20_U1_0.001", 48)
    assert pf_mgkm is not None
    for xv in ticks_k[1:-1]:
        ax_c.axvline(xv, color="#CBD5E1", lw=0.65, ls=":")
    ax_c.plot(dists_k, pf_mgkm / (20.0 ** 2), "o-", ms=2.1, lw=0.95, color="#1F5A8A",
              mfc="white", mew=0.7, label=r"$S_{\mathrm{PSF}}(\boldsymbol{k})/n^2$")
    ax_c.plot(dists_k, sf_mgkm / 20.0, "s--", ms=1.9, lw=0.85, color="#C05621",
              mfc="white", mew=0.65, label=r"$S_{\mathrm{SF}}(\boldsymbol{k})/n$")
    ax_c.set_xlim(dists_k[0], dists_k[-1])
    ax_c.set_ylim(-0.02, 0.35)
    ax_c.set_xticks(ticks_k)
    ax_c.set_xticklabels([r"$\boldsymbol{M}$", r"$\boldsymbol{\Gamma}$", r"$\boldsymbol{K}$", r"$\boldsymbol{M}$"])
    ax_c.set_yticks([0.0, 0.15, 0.30])
    ax_c.set_yticklabels(["0", "0.15", "0.3"])
    ax_c.set_xlabel(r"$\boldsymbol{k}$")
    ax_c.set_ylabel(r"$S_{\mathrm{PSF}}/n^2,\; S_{\mathrm{SF}}/n$")
    _panel_tag(ax_c, "(c)", dx_pt=-15.5, dy_pt=2.5)
    ax_c.legend(frameon=False, loc="upper right", fontsize=5.1, handlelength=1.05, labelspacing=0.15)
    ax_c.grid(alpha=0.18, ls=":", axis="y")

    # (d) PSF real-space radial correlation plateau C_PSF(r)/n^2 vs vanishing C_SF(r)/n (L=48, n=20, U1=0.001)
    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    rx_p = kc["kag_psf_L48_n20_U1_0.001__SF_corr__rx"]
    ry_p = kc["kag_psf_L48_n20_U1_0.001__SF_corr__ry"]
    sf_p = kc["kag_psf_L48_n20_U1_0.001__SF_corr__mean"]
    pf_p = kc["kag_psf_L48_n20_U1_0.001__PF_corr__mean"]
    i0 = int(np.argmax(sf_p))
    r_a = np.linalg.norm(_wrap_2d_coords(rx_p, ry_p, i0, 48, a1, a2), axis=1) / 2.0
    rs_ring = []
    pf_rad = []
    sf_rad = []
    for k_shell in range(1, 21):
        m_ring = (r_a >= k_shell - 0.5) & (r_a < k_shell + 0.5)
        if np.any(m_ring):
            rs_ring.append(float(np.mean(r_a[m_ring])))
            pf_rad.append(float(np.mean(pf_p[m_ring])) / (20.0 ** 2))
            sf_rad.append(float(np.mean(sf_p[m_ring])) / 20.0)
    rs = np.asarray(rs_ring)
    pf_rad_arr = np.asarray(pf_rad)
    sf_rad_arr = np.asarray(sf_rad)
    ax_d.axhline(0.0, color="#94A3B8", lw=0.65, ls=":")
    ax_d.plot(rs, pf_rad_arr, "o-", ms=2.3, lw=0.95, color="#1F5A8A",
              mfc="white", mew=0.72, label=r"$C_{\mathrm{PSF}}(r)/n^2$")
    ax_d.plot(rs, sf_rad_arr, "s--", ms=2.1, lw=0.85, color="#C05621",
              mfc="white", mew=0.68, label=r"$C_{\mathrm{SF}}(r)/n$")
    ax_d.set_xlim(0.4, 20.5)
    ax_d.set_ylim(-0.10, 0.92)
    ax_d.set_xticks([0, 10, 20])
    ax_d.set_yticks([0.0, 0.4, 0.8])
    ax_d.set_yticklabels(["0", "0.4", "0.8"])
    ax_d.set_xlabel(r"$r / a$")
    ax_d.set_ylabel(r"$C_{\mathrm{PSF}}/n^2,\; C_{\mathrm{SF}}/n$")
    _panel_tag(ax_d, "(d)", dx_pt=-14.5, dy_pt=2.5)
    ax_d.legend(frameon=False, loc="upper right", fontsize=5.2, handlelength=1.05, labelspacing=0.16)
    ax_d.text(0.96, 0.50, r"$L=48$", transform=ax_d.transAxes,
              ha="right", va="center", fontsize=5.6, color="#334155")
    ax_d.grid(alpha=0.2, ls=":")

    # (e) Finite-size scaling of R_PSF(Gamma) vs U1 (n=2, L=12..36)
    L_vals = kv["L_list"]
    u1_kv = kv["U1_list"]
    rpsf_kv = kv["RtPSF_data"]
    rpsf_err = kv["RtPSF_err"]
    pal_L = ["#1E3A8A", "#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L = ["o", "s", "^", "D", "v", "P"]
    for idx_L, (L_val, col_L, mk) in enumerate(zip(L_vals, pal_L, mk_L)):
        if int(L_val) < 12:
            continue
        ax_e.errorbar(u1_kv, rpsf_kv[idx_L], yerr=rpsf_err[idx_L], fmt=f"{mk}-",
                      ms=2.3, mfc="white", mew=0.68, color=col_L, lw=0.85, capsize=1.0,
                      label=f"$L={int(L_val)}$")
    _clean_log_axes(ax_e, xlog=True, ylog=False)
    ax_e.set_xlim(7.5e-4, 1.4e-1)
    ax_e.set_ylim(-0.04, 1.06)
    ax_e.set_yticks([0.0, 0.5, 1.0])
    ax_e.set_yticklabels(["0", "0.5", "1"])
    ax_e.set_xlabel(r"$U_1 / t$")
    ax_e.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax_e, "(e)", dx_pt=-13.0, dy_pt=2.5)
    ax_e.legend(frameon=False, loc="upper right", fontsize=5.2, ncol=1,
                handlelength=1.0, labelspacing=0.14)
    ax_e.text(0.05, 0.10, r"$n=2$", transform=ax_e.transAxes,
              ha="left", va="bottom", fontsize=5.7, color="#334155")
    ax_e.grid(alpha=0.2, ls=":")

    # (f) Compact localized flat-band eigenstate (+,-,+,-,+,-) mechanism of Hexagonal Collapse
    ax_f.set_xlim(-2.20, 2.20)
    ax_f.set_ylim(-2.18, 2.18)
    ax_f.set_aspect("equal")
    ax_f.axis("off")
    _panel_tag(ax_f, "(f)", dx_pt=2.0, dy_pt=-1.5, ha="left")

    ang = np.linspace(0, 2 * np.pi, 7)[:-1]
    hx, hy = np.cos(ang), np.sin(ang)
    hex_poly = Polygon(np.column_stack([hx, hy]), closed=True,
                       facecolor="#EFF6FF", edgecolor="none", alpha=0.85, zorder=0)
    ax_f.add_patch(hex_poly)
    tips = []
    for k in range(6):
        k2 = (k + 1) % 6
        mx, my = 0.5 * (hx[k] + hx[k2]), 0.5 * (hy[k] + hy[k2])
        tx_k, ty_k = 1.96 * mx, 1.96 * my
        tips.append((tx_k, ty_k))
        ax_f.plot([hx[k], tx_k, hx[k2]], [hy[k], ty_k, hy[k2]], color="#CBD5E1", lw=0.9, zorder=1)
        ax_f.add_patch(FancyArrowPatch(
            (hx[k] * 0.84 + tx_k * 0.16, hy[k] * 0.84 + ty_k * 0.16),
            (hx[k] * 0.30 + tx_k * 0.70, hy[k] * 0.30 + ty_k * 0.70),
            arrowstyle="-|>,head_length=2.6,head_width=1.45",
            color="#64748B", lw=0.70, alpha=0.85, zorder=2,
        ))
        ax_f.add_patch(FancyArrowPatch(
            (hx[k2] * 0.84 + tx_k * 0.16, hy[k2] * 0.84 + ty_k * 0.16),
            (hx[k2] * 0.30 + tx_k * 0.70, hy[k2] * 0.30 + ty_k * 0.70),
            arrowstyle="-|>,head_length=2.6,head_width=1.45",
            color="#64748B", lw=0.70, alpha=0.85, zorder=2,
        ))
    ax_f.plot(np.append(hx, hx[0]), np.append(hy, hy[0]), color="#334155", lw=1.25, zorder=2)

    for k in range(6):
        if k % 2 == 0:
            _draw_sphere(ax_f, hx[k], hy[k], 0.235, "#3B82F6", "#1D4ED8", zorder=4, labeled=True)
            ax_f.text(hx[k], hy[k], "+", fontsize=7.8, fontweight="bold",
                      color="white", ha="center", va="center", zorder=6)
        else:
            _draw_sphere(ax_f, hx[k], hy[k], 0.235, "#EF4444", "#B91C1C", zorder=4, labeled=True)
            ax_f.text(hx[k], hy[k], "\u2212", fontsize=8.2, fontweight="bold",
                      color="white", ha="center", va="center", zorder=6)
    for tx_k, ty_k in tips:
        ax_f.add_patch(Circle((tx_k, ty_k), 0.115, facecolor="white", edgecolor="#64748B", lw=0.80, zorder=4))
    ax_f.text(0.0, 0.0, r"$|\psi_{\mathrm{hex}}\rangle$" "\n" r"$-2t$",
              fontsize=6.1, color="#1E293B", ha="center", va="center", fontweight="bold")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def _bz_gamma_m_k_gamma() -> tuple[np.ndarray, list[float], np.ndarray]:
    """Return path arc-length s_pts, tick positions, and 3-bond cosine sum along Gamma -> M -> K -> Gamma."""
    a1 = np.array([1.0, 0.0])
    a2 = np.array([0.5, np.sqrt(3.0) / 2.0])
    a3 = a2 - a1
    verts = [
        np.array([0.0, 0.0]),
        np.array([0.0, 2.0 * np.pi / np.sqrt(3.0)]),
        np.array([4.0 * np.pi / 3.0, 0.0]),
        np.array([0.0, 0.0]),
    ]
    ks_list, s_list, ticks = [], [], [0.0]
    s_acc = 0.0
    for idx_s, ns in enumerate((90, 60, 105)):
        p0, p1 = verts[idx_s], verts[idx_s + 1]
        seg_len = float(np.linalg.norm(p1 - p0))
        ts = np.linspace(0.0, 1.0, ns, endpoint=(idx_s == 2))
        for tv in ts:
            ks_list.append((1.0 - tv) * p0 + tv * p1)
            s_list.append(s_acc + tv * seg_len)
        s_acc += seg_len
        ticks.append(s_acc)
    k_pts = np.array(ks_list)
    c_sum = np.cos(k_pts @ a1) + np.cos(k_pts @ a2) + np.cos(k_pts @ a3)
    return np.array(s_list), ticks, c_sum


def draw_sm_benchmark(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S1 (Sec. I.D): Spacious 2x2 BPQMC vs. QuSpin ED validation grid."""
    _apply_style()
    with (data_dir / "benchmarks" / "observables.csv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    fig, axes = plt.subplots(2, 2, figsize=(5.10, 3.15))
    fig.subplots_adjust(left=0.130, right=0.980, bottom=0.135, top=0.950, wspace=0.38, hspace=0.38)

    colors = {2: "#1F5A8A", 3: "#C05621", 4: "#2F855A"}
    markers = {2: "o", 3: "s", 4: "^"}

    ax = axes[0, 0]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "triangular" and int(r["L"]) == 3 and int(r["Nbos"]) == nb],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        ax.plot(x, [float(r["ed_kin_norm"]) for r in sub], "-", color=colors[nb], lw=1.05, alpha=0.88)
        ax.errorbar(x, [float(r["qmc_kin_norm"]) for r in sub],
                    yerr=[float(r["qmc_kin_norm_err"]) for r in sub],
                    fmt=markers[nb], ms=3.4, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.5, lw=0.68, label=f"$N_b={nb}$")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    _panel_tag(ax, "(a)", dx_pt=-21.0, dy_pt=2.5)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(0.03, 0.25), handlelength=1.1, fontsize=6.2)
    ax.grid(alpha=0.2, ls=":")

    ax = axes[0, 1]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "triangular" and int(r["L"]) == 3 and int(r["Nbos"]) == nb],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        ax.plot(x, [float(r["ed_SF_K"]) for r in sub], "-", color=colors[nb], lw=1.05, alpha=0.88)
        ax.errorbar(x, [float(r["qmc_SF_K"]) for r in sub],
                    yerr=[float(r["qmc_SF_K_err"]) for r in sub],
                    fmt=markers[nb], ms=3.4, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.5, lw=0.68)
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$S_{\mathrm{SF}}(\boldsymbol{K})$")
    _panel_tag(ax, "(b)", dx_pt=-19.0, dy_pt=2.5)
    ax.grid(alpha=0.2, ls=":")

    ax = axes[1, 0]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "kagome" and int(r["L"]) == 2
             and int(r["Nbos"]) == nb and abs(float(r["U2"])) < 1e-12 and float(r["beta"]) == 256.0],
            key=lambda x: float(x["U1"]),
        )
        x = np.array([float(r["U1"]) for r in sub])
        ax.plot(x, [float(r["ed_doubleOcc"]) for r in sub], "-", color=colors[nb], lw=1.05, alpha=0.88)
        ax.errorbar(x, [float(r["qmc_doubleOcc"]) for r in sub],
                    yerr=[float(r["qmc_doubleOcc_err"]) for r in sub],
                    fmt=markers[nb], ms=3.2, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.68)
    ax.set_xlabel(r"$U_1 / t$")
    ax.set_ylabel(r"$\langle \hat N_{\mathrm{dbl}} \rangle / L^2$")
    _panel_tag(ax, "(c)", dx_pt=-21.0, dy_pt=2.5)
    ax.grid(alpha=0.2, ls=":")

    ax = axes[1, 1]
    for nb in (2, 3, 4):
        sub = sorted(
            [r for r in rows if r["lattice"] == "kagome" and int(r["L"]) == 2
             and int(r["Nbos"]) == nb and abs(float(r["U1"])) < 1e-12 and float(r["beta"]) == 128.0],
            key=lambda x: -float(x["U2"]),
        )
        x = np.array([-float(r["U2"]) for r in sub])
        ax.plot(x, [float(r["ed_kin_norm"]) for r in sub], "-", color=colors[nb], lw=1.05, alpha=0.88)
        ax.errorbar(x, [float(r["qmc_kin_norm"]) for r in sub],
                    yerr=[float(r["qmc_kin_norm_err"]) for r in sub],
                    fmt=markers[nb], ms=3.2, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.68)
    ax.set_xlabel(r"$|U_2| / t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    _panel_tag(ax, "(d)", dx_pt=-19.0, dy_pt=2.5)
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_tri_uniform(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S2 (Sec. III.A): Triangular +/-K dispersion, 2D BZ Bragg structure factor, and 1/L extrapolation."""
    _apply_style()
    t_b1024 = np.load(data_dir / "triangular" / "tri_varyLU_n2_b1024.npz")
    tc = np.load(data_dir / "triangular" / "tri_corr_snapshots.npz")

    fig = plt.figure(figsize=(7.05, 2.30))
    y0, h0 = 0.215, 0.705
    w_sq = h0 * 2.30 / 7.05  # exact 1:1 square = 0.2300
    ax_a = fig.add_axes([0.076, y0, 0.236, h0])
    ax_b = fig.add_axes([0.390, y0, w_sq, h0])
    cax_b = fig.add_axes([0.625, y0, 0.010, h0])
    ax_c = fig.add_axes([0.758, y0, 0.226, h0])

    # (a) Triangular single-boson dispersion (t > 0) along Gamma -> M -> K -> Gamma + 1st-BZ inset
    s_pts, ticks, c_sum = _bz_gamma_m_k_gamma()
    eps_tri = 2.0 * c_sum
    for xv in ticks[1:-1]:
        ax_a.axvline(xv, color="#CBD5E1", lw=0.65, ls=":")
    ax_a.axhline(-3.0, color="#94A3B8", lw=0.65, ls="--")
    ax_a.plot(s_pts, eps_tri, "-", color="#1F5A8A", lw=1.45)
    ax_a.plot([ticks[2]], [-3.0], "o", ms=4.4, mfc="#FEF08A", mec="#1F5A8A", mew=1.0, zorder=5)
    ax_a.text(0.50 * (ticks[1] + ticks[2]), -3.48, r"$\varepsilon_{\min}=-3t$ ($\pm\boldsymbol{K}$)",
              ha="center", va="top", fontsize=5.6, color="#1F5A8A", fontweight="bold")
    ax_a.set_xlim(ticks[0], ticks[-1])
    ax_a.set_ylim(-4.65, 6.7)
    ax_a.set_xticks(ticks)
    ax_a.set_xticklabels([r"$\boldsymbol{\Gamma}$", r"$\boldsymbol{M}$", r"$\boldsymbol{K}$", r"$\boldsymbol{\Gamma}$"])
    ax_a.set_yticks([-3, 0, 3, 6])
    ax_a.set_xlabel(r"$\boldsymbol{k}$")
    ax_a.set_ylabel(r"$\varepsilon(\boldsymbol{k}) / t$")
    _panel_tag(ax_a, "(a)", dx_pt=-13.0, dy_pt=2.5)

    ins_a = ax_a.inset_axes([0.55, 0.51, 0.42, 0.45])
    gx = np.linspace(-4.5, 4.5, 110)
    GX, GY = np.meshgrid(gx, gx)
    EZ = 2.0 * (np.cos(GX) + np.cos(0.5 * GX + (np.sqrt(3.0) / 2.0) * GY) + np.cos(-0.5 * GX + (np.sqrt(3.0) / 2.0) * GY))
    ins_a.contourf(GX, GY, EZ, levels=16, cmap="RdYlBu_r", vmin=-3.0, vmax=6.0)
    r_bz = 4.0 * np.pi / 3.0
    ang_bz = np.linspace(0.0, 2.0 * np.pi, 7)
    ins_a.plot(r_bz * np.cos(ang_bz), r_bz * np.sin(ang_bz), "-", color="white", lw=0.8)
    ins_a.scatter(r_bz * np.cos(ang_bz[:-1]), r_bz * np.sin(ang_bz[:-1]), s=7.5,
                  facecolors="#FEF08A", edgecolors="#1E3A8A", linewidths=0.45, zorder=5)
    ins_a.set_xlim(-4.6, 4.6)
    ins_a.set_ylim(-4.6, 4.6)
    ins_a.set_aspect("equal")
    ins_a.set_xticks([])
    ins_a.set_yticks([])

    # (b) 2D momentum-space structure factor S_SF(k) in Uniform Superfluid (L=36, n=1, U1=0.05)
    kx_e = tc["tri_sf_L36_n1_U1_0.05__SF_structure__kx"]
    ky_e = tc["tri_sf_L36_n1_U1_0.05__SF_structure__ky"]
    sf_k = np.maximum(tc["tri_sf_L36_n1_U1_0.05__SF_structure__mean"], 0.0)
    g1 = np.array([2.0 * np.pi, -2.0 * np.pi / np.sqrt(3.0)])
    g2 = np.array([0.0, 4.0 * np.pi / np.sqrt(3.0)])
    pts_k = 2.0 * np.column_stack([kx_e, ky_e])
    kx_t, ky_t, sk_t = [], [], []
    for n1 in range(-2, 3):
        for n2 in range(-2, 3):
            pk = pts_k + n1 * g1 + n2 * g2
            mk_b = (np.abs(pk[:, 0]) <= 5.2) & (np.abs(pk[:, 1]) <= 5.2)
            if np.any(mk_b):
                kx_t.append(pk[mk_b, 0])
                ky_t.append(pk[mk_b, 1])
                sk_t.append(sf_k[mk_b])
    kx_all, ky_all, sk_all = np.concatenate(kx_t), np.concatenate(ky_t), np.concatenate(sk_t)
    im_k = ax_b.tripcolor(kx_all, ky_all, sk_all, shading="gouraud", cmap="magma", vmin=0.0, vmax=0.50)
    ax_b.plot(r_bz * np.cos(ang_bz), r_bz * np.sin(ang_bz), "-", color="white", lw=0.85, alpha=0.88, zorder=4)
    pk_mask = sk_all > 0.25
    ax_b.scatter(kx_all[pk_mask], ky_all[pk_mask], s=14.0, facecolors="#FEF08A",
                 edgecolors="white", linewidths=0.45, zorder=5)
    ax_b.text(0.0, 0.0, r"$\boldsymbol{\Gamma}$", color="#CBD5E1", fontsize=5.8, ha="center", va="center")
    ax_b.text(3.26, 0.0, r"$\boldsymbol{K}$", color="white", fontsize=5.8, fontweight="bold", ha="center", va="center")
    ax_b.set_xlim(-4.65, 4.65)
    ax_b.set_ylim(-4.65, 4.65)
    ax_b.set_xticks([-4, 0, 4])
    ax_b.set_yticks([-4, 0, 4])
    ax_b.set_xlabel(r"$k_x a$")
    ax_b.set_ylabel(r"$k_y a$")
    _panel_tag(ax_b, "(b)", dx_pt=-12.5, dy_pt=2.5)
    cb_b = fig.colorbar(im_k, cax=cax_b)
    cb_b.set_label(r"$S_{\mathrm{SF}}(\boldsymbol{k})$", fontsize=6.4, labelpad=1.2)
    cb_b.set_ticks([0.0, 0.25, 0.50])
    cb_b.set_ticklabels(["0", "0.25", "0.5"])
    cb_b.ax.tick_params(labelsize=5.8)

    # (c) Thermodynamic-limit 1/L scaling of C_SF(L/2)/n (n=2, L=12..42)
    m_b1024 = t_b1024["L_list"] != 24
    inv_L = 1.0 / t_b1024["L_list"][m_b1024].astype(float)
    for u1_t, col, mk, lbl in [
        (0.01, "#1E3A8A", "o", r"$U_1=0.01$"),
        (0.05, "#0D9488", "s", r"$U_1=0.05$"),
        (1.0, "#D97706", "^", r"$U_1=1$"),
        (10.0, "#C53030", "D", r"$U_1=10$"),
    ]:
        iu = int(np.argmin(np.abs(t_b1024["U1_list"] - u1_t)))
        ax_c.errorbar(inv_L, t_b1024["CrSF_data"][m_b1024, iu] / 2.0,
                      yerr=t_b1024["CrSF_err"][m_b1024, iu] / 2.0, fmt=f"{mk}-",
                      ms=2.6, mfc="white", mew=0.75, color=col, lw=0.9, capsize=1.1, label=lbl)
    ax_c.axhline(0.0, color="#94A3B8", lw=0.65, ls=":")
    ax_c.set_xlim(0.0, 0.092)
    ax_c.set_ylim(-0.06, 1.08)
    ax_c.set_xticks([0.0, 0.03, 0.06, 0.09])
    ax_c.set_yticks([0.0, 0.5, 1.0])
    ax_c.set_yticklabels(["0", "0.5", "1"])
    ax_c.set_xlabel(r"$1 / L$")
    ax_c.set_ylabel(r"$C_{\mathrm{SF}}(L/2) / n$")
    _panel_tag(ax_c, "(c)", dx_pt=-13.0, dy_pt=2.5)
    ax_c.legend(frameon=False, loc="center right", fontsize=5.3, handlelength=1.05, labelspacing=0.16)
    ax_c.text(0.06, 0.54, r"$n=2$", transform=ax_c.transAxes, ha="left", va="center", fontsize=5.7, color="#334155")
    ax_c.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_tri_droplet(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S3 (Sec. III.B): 2D droplet density correlation, L=30..60 independence, and compressibility collapse."""
    _apply_style()
    tc = np.load(data_dir / "triangular" / "tri_corr_snapshots.npz")
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig = plt.figure(figsize=(7.05, 2.30))
    y0, h0 = 0.215, 0.705
    w_sq = h0 * 2.30 / 7.05  # exact 1:1 square = 0.2300
    ax_a = fig.add_axes([0.072, y0, w_sq, h0])
    cax_a = fig.add_axes([0.308, y0, 0.010, h0])
    ax_b = fig.add_axes([0.422, y0, 0.232, h0])
    ax_c = fig.add_axes([0.750, y0, 0.232, h0])

    # (a) Real-space 2D total-density correlation <n_r n_0>/n^2 for self-bound droplet
    a1, a2 = np.array([2.0, 0.0]), np.array([1.0, np.sqrt(3.0)])
    rx_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__rx"]
    ry_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__ry"]
    sf_dr = tc["tri_droplet_L36_n32_U1_5__SF_corr__mean"]
    dt_dr = tc["tri_droplet_L36_n32_U1_5__dentot_corr__mean"]
    idx0_dr = int(np.argmax(sf_dr))
    pos_dr = _wrap_2d_coords(rx_dr, ry_dr, idx0_dr, 36, a1, a2) / 2.0
    nn_dr = np.maximum(1.0 + dt_dr / (32.0 ** 2), 0.0)
    tx, ty, tv = _tile_periodic_2d(pos_dr, nn_dr, 36, a1 / 2.0, a2 / 2.0, lim=14.0)
    sc_dr = ax_a.scatter(tx, ty, c=tv, cmap="YlOrRd", vmin=0.0, vmax=25.0,
                         s=6.4, marker="h", edgecolors="none")
    ax_a.set_xlim(-14.0, 14.0)
    ax_a.set_ylim(-14.0, 14.0)
    ax_a.set_xticks([-12, 0, 12])
    ax_a.set_yticks([-12, 0, 12])
    ax_a.set_xlabel(r"$r_x / a$")
    ax_a.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_a, "(a)", dx_pt=-13.0, dy_pt=2.5)
    cb_a = fig.colorbar(sc_dr, cax=cax_a)
    cb_a.set_label(r"$\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle / n^2$", fontsize=6.3, labelpad=2.0)
    cb_a.set_ticks([0, 12, 24])
    cb_a.ax.tick_params(labelsize=5.8)

    # (b) Ambient lattice-size L-independence across L=30, 36, 42, 48, 54, 60 at U1=10
    pal_L6 = ["#1E3A8A", "#2563EB", "#0D9488", "#16A34A", "#D97706", "#DC2626"]
    mk_L6 = ["o", "s", "^", "D", "v", "P"]
    for L_val, col_L, mk in zip((30, 36, 42, 48, 54, 60), pal_L6, mk_L6):
        pts = sorted([
            (float(r["N"]), float(r["xi"]), float(r["xi_err"]))
            for r in drows
            if r["dataset"] == "varyLN_U1_10_beta32"
            and int(r["L"]) == L_val
            and 800.0 <= float(r["N"]) <= 2.5e5
            and float(r["xi"]) < 0.32 * L_val
            and abs(float(r["rel_drift"])) < 0.04
        ], key=lambda x: x[0])
        ax_b.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts],
                      fmt=mk, ms=2.6, mfc="white", mew=0.72, color=col_L, lw=0.0, alpha=0.9,
                      label=f"$L={L_val}$")
    N_ref = np.logspace(2.9, 5.4, 40)
    ax_b.plot(N_ref, 1.11 * (N_ref ** (1.0 / 6.0)), "k--", lw=1.0, label=r"$\propto N_{\mathrm{tot}}^{1/6}$")
    _clean_log_axes(ax_b, xlog=True, ylog=True)
    ax_b.set_ylim(2.7, 13.5)
    ax_b.set_xlabel(r"$N_{\mathrm{tot}}$")
    ax_b.set_ylabel(r"$\xi$")
    _panel_tag(ax_b, "(b)", dx_pt=-14.0, dy_pt=2.5)
    ax_b.legend(frameon=False, loc="upper left", fontsize=5.2, ncol=2,
                columnspacing=0.35, handletextpad=0.18, labelspacing=0.15)
    ax_b.text(0.96, 0.08, r"$U_1=10$", transform=ax_b.transAxes,
              ha="right", va="bottom", fontsize=5.8, color="#334155")
    ax_b.grid(alpha=0.2, ls=":")

    # (c) Strong-coupling internal density compressibility collapse n_eff * (U1/t)^(-1/3) vs N_tot (L=21)
    sc_rows = _strong_coupling_droplet_rows(drows)
    palette = {50.0: "#1F5A8A", 70.0: "#2F855A", 90.0: "#C05621", 100.0: "#7C3AED"}
    mk_map = {50.0: "o", 70.0: "s", 90.0: "^", 100.0: "D"}
    all_cn: list[float] = []
    for u1_val in (50.0, 70.0, 90.0, 100.0):
        pts = sorted([
            (float(r["N"]), float(r["n_eff"]) / (u1_val ** (1.0 / 3.0)), float(r["n_eff_err"]) / (u1_val ** (1.0 / 3.0)))
            for r in sc_rows if abs(float(r["U1"]) - u1_val) < 1e-9
        ], key=lambda x: x[0])
        N_arr = np.array([p[0] for p in pts])
        y_arr = np.array([p[1] for p in pts])
        all_cn.extend(list(y_arr / (N_arr ** (2.0 / 3.0))))
        ax_c.errorbar(N_arr, y_arr, yerr=[p[2] for p in pts], fmt=mk_map[u1_val], ms=2.6, mfc="white",
                      mew=0.72, color=palette[u1_val], lw=0.0, alpha=0.92, label=f"$U_1={int(u1_val)}$")
    N_line = np.logspace(3.2, 5.08, 50)
    ax_c.plot(N_line, float(np.mean(all_cn)) * (N_line ** (2.0 / 3.0)), "k--", lw=1.05, zorder=5,
              label=r"$\propto N_{\mathrm{tot}}^{2/3}$")
    _clean_log_axes(ax_c, xlog=True, ylog=True)
    ax_c.set_xlim(1.5e3, 1.35e5)
    ax_c.set_xlabel(r"$N_{\mathrm{tot}}$")
    ax_c.set_ylabel(r"$n_{\mathrm{eff}} (U_1/t)^{-1/3}$")
    _panel_tag(ax_c, "(c)", dx_pt=-15.0, dy_pt=2.5)
    ax_c.legend(frameon=False, loc="upper left", fontsize=5.2, ncol=2,
                columnspacing=0.38, handletextpad=0.20)
    ax_c.text(0.96, 0.08, r"$L=21$", transform=ax_c.transAxes,
              ha="right", va="bottom", fontsize=5.8, color="#334155")
    ax_c.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_tri_u2(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S4 (Sec. III.C): Standalone attractive-U2 droplet compression into single-site collapse."""
    _apply_style()
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig = plt.figure(figsize=(3.35, 2.22))
    ax = fig.add_axes([0.165, 0.215, 0.795, 0.725])

    u2_pal = {1.0: "#1F5A8A", 2.0: "#2F855A", 5.0: "#C05621", 10.0: "#805AD5"}
    u2_mk = {1.0: "o", 2.0: "s", 5.0: "^", 10.0: "D"}
    for u1_val in (1.0, 2.0, 5.0, 10.0):
        sub = sorted([r for r in drows if r["dataset"] == "L18_beta32_dtau0.005_U2ratio-0.001"
                      and abs(float(r["U1"]) - u1_val) < 1e-9], key=lambda r: float(r["N"]))
        ax.errorbar([float(r["N"]) for r in sub], [float(r["xi"]) for r in sub],
                    yerr=[float(r["xi_err"]) for r in sub], fmt=f"{u2_mk[u1_val]}-",
                    ms=2.8, mfc="white", mew=0.78, color=u2_pal[u1_val], lw=0.95, capsize=1.2,
                    label=f"$U_1={int(u1_val)}$")
    ax.axhline(1.0, color="#64748B", lw=0.75, ls=":")
    _clean_log_axes(ax, xlog=True, ylog=False)
    ax.set_ylim(0.7, 5.4)
    ax.set_xlabel(r"$N_{\mathrm{tot}}$")
    ax.set_ylabel(r"$\xi$")
    ax.legend(frameon=False, loc="upper right", fontsize=5.8, handlelength=1.15)
    ax.text(0.96, 0.16, r"$L=18,\; U_2 = -10^{-3} U_1$",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.9, color="#334155")
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_kag_bands(out_path: pathlib.Path) -> None:
    """Draw Fig. S5 (Sec. IV.A): Kagome flat-band single-boson dispersion vs. inverted ab-pair dispersion."""
    _apply_style()
    fig = plt.figure(figsize=(5.36, 2.22))
    y0, h0 = 0.215, 0.715
    ax_a = fig.add_axes([0.115, y0, 0.355, h0])
    ax_b = fig.add_axes([0.610, y0, 0.355, h0])

    s_pts, ticks, c_sum = _bz_gamma_m_k_gamma()
    rad_kag = np.sqrt(np.maximum(3.0 + 2.0 * c_sum, 0.0))

    # (a) Kagome single-boson dispersion (t > 0): flat band at -2t
    for xv in ticks[1:-1]:
        ax_a.axvline(xv, color="#CBD5E1", lw=0.65, ls=":")
    ax_a.plot(s_pts, 1.0 + rad_kag, "-", color="#64748B", lw=1.05)
    ax_a.plot(s_pts, 1.0 - rad_kag, "-", color="#475569", lw=1.15)
    ax_a.plot(s_pts, np.full_like(s_pts, -2.0), "-", color="#DC2626", lw=1.9, zorder=4)
    ax_a.text(0.5 * (ticks[1] + ticks[2]), -2.35, r"$\varepsilon_{\mathrm{flat}} = -2t$",
              ha="center", va="top", fontsize=6.0, color="#DC2626", fontweight="bold")
    ax_a.set_xlim(ticks[0], ticks[-1])
    ax_a.set_ylim(-3.35, 4.55)
    ax_a.set_xticks(ticks)
    ax_a.set_xticklabels([r"$\boldsymbol{\Gamma}$", r"$\boldsymbol{M}$", r"$\boldsymbol{K}$", r"$\boldsymbol{\Gamma}$"])
    ax_a.set_yticks([-2, 0, 2, 4])
    ax_a.set_xlabel(r"$\boldsymbol{k}$")
    ax_a.set_ylabel(r"$\varepsilon_n(\boldsymbol{k}) / t$")
    _panel_tag(ax_a, "(a)", dx_pt=-14.0, dy_pt=2.5)

    # (b) Kagome inverted effective ab-pair dispersion (t_pair^eff = -t^2/U_1 < 0)
    for xv in ticks[1:-1]:
        ax_b.axvline(xv, color="#CBD5E1", lw=0.65, ls=":")
    ax_b.axhline(-4.0, color="#94A3B8", lw=0.65, ls="--")
    ax_b.plot(s_pts, np.full_like(s_pts, 2.0), "--", color="#64748B", lw=1.05)
    ax_b.plot(s_pts, -1.0 + rad_kag, "-", color="#475569", lw=1.10)
    ax_b.plot(s_pts, -1.0 - rad_kag, "-", color="#0D9488", lw=1.65, zorder=4)
    ax_b.plot([ticks[0], ticks[-1]], [-4.0, -4.0], "o", ms=4.5, mfc="#FEF08A",
              mec="#0D9488", mew=1.0, clip_on=False, zorder=5)
    ax_b.text(0.5 * ticks[-1], -3.80, r"$\varepsilon_{\mathrm{pair},\min}$ ($\boldsymbol{\Gamma}$)",
              ha="center", va="bottom", fontsize=5.9, color="#0F766E", fontweight="bold")
    ax_b.text(0.5 * (ticks[1] + ticks[2]), 1.25, r"$t_{\mathrm{pair}}^{\mathrm{eff}} = -t^2/U_1 < 0$",
              ha="center", va="top", fontsize=5.8, color="#1E293B", fontweight="bold")
    ax_b.set_xlim(ticks[0], ticks[-1])
    ax_b.set_ylim(-4.55, 2.75)
    ax_b.set_xticks(ticks)
    ax_b.set_xticklabels([r"$\boldsymbol{\Gamma}$", r"$\boldsymbol{M}$", r"$\boldsymbol{K}$", r"$\boldsymbol{\Gamma}$"])
    ax_b.set_yticks([-4, -2, 0, 2])
    ax_b.set_xlabel(r"$\boldsymbol{k}$")
    ax_b.set_ylabel(r"$\varepsilon_{\mathrm{pair}}(\boldsymbol{k}) / |t_{\mathrm{pair}}^{\mathrm{eff}}|$")
    _panel_tag(ax_b, "(b)", dx_pt=-14.0, dy_pt=2.5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_kag_psf(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S6 (Sec. IV.A): Kagome PSF 1/L thermodynamic-limit extrapolation and dilute finite-size scaling."""
    _apply_style()
    k_n20 = np.load(data_dir / "kagome" / "kag_varyL_U1_0.001_n20.npz")
    k_n18 = np.load(data_dir / "kagome" / "kag_varyLU_n1over18.npz")

    fig = plt.figure(figsize=(5.36, 2.22))
    y0, h0 = 0.215, 0.715
    ax_a = fig.add_axes([0.125, y0, 0.350, h0])
    ax_b = fig.add_axes([0.615, y0, 0.355, h0])

    m_L12 = k_n20["L_list"] >= 12
    inv_L = 1.0 / k_n20["L_list"][m_L12].astype(float)
    ax_a.axhline(0.0, color="#94A3B8", lw=0.65, ls=":")
    ax_a.errorbar(inv_L, k_n20["CrPSF_data"][0][m_L12] / 400.0, yerr=k_n20["CrPSF_err"][0][m_L12] / 400.0,
                  fmt="o-", ms=2.8, mfc="white", mew=0.78, color="#1F5A8A", lw=0.95, capsize=1.2,
                  label=r"$C_{\mathrm{PSF}}(L/2)/n^2$")
    ax_a.errorbar(inv_L, k_n20["CrSF_data"][0][m_L12] / 20.0, yerr=k_n20["CrSF_err"][0][m_L12] / 20.0,
                  fmt="s--", ms=2.6, mfc="white", mew=0.75, color="#C05621", lw=0.90, capsize=1.2,
                  label=r"$C_{\mathrm{SF}}(L/2)/n$")
    ax_a.errorbar(inv_L, k_n20["RtPSF_data"][0][m_L12], yerr=k_n20["RtPSF_err"][0][m_L12],
                  fmt="^-.", ms=2.7, mfc="white", mew=0.75, color="#0D9488", lw=0.88, capsize=1.2,
                  label=r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    ax_a.set_xlim(0.0, 0.092)
    ax_a.set_ylim(-0.10, 1.08)
    ax_a.set_xticks([0.0, 0.03, 0.06, 0.09])
    ax_a.set_yticks([0.0, 0.5, 1.0])
    ax_a.set_yticklabels(["0", "0.5", "1"])
    ax_a.set_xlabel(r"$1 / L$")
    ax_a.set_ylabel(r"$C_{\mathrm{PSF}}/n^2,\; C_{\mathrm{SF}}/n,\; R_{\mathrm{PSF}}$")
    _panel_tag(ax_a, "(a)", dx_pt=-14.0, dy_pt=2.5)
    ax_a.legend(frameon=False, loc="center right", fontsize=5.4, handlelength=1.1, labelspacing=0.16)
    ax_a.text(0.05, 0.56, r"$U_1=10^{-3},\; n=20$", transform=ax_a.transAxes,
              ha="left", va="center", fontsize=5.7, color="#334155")
    ax_a.grid(alpha=0.2, ls=":")

    pal_L = ["#1E3A8A", "#2563EB", "#0D9488", "#D97706", "#DC2626", "#7C3AED"]
    mk_L = ["o", "s", "^", "D", "v", "P"]
    for idx_L, (L_val, col_L, mk) in enumerate(zip(k_n18["L_list"], pal_L, mk_L)):
        if int(L_val) < 12:
            continue
        m_u18 = k_n18["U1_list"] <= 1.2
        ax_b.errorbar(k_n18["U1_list"][m_u18], k_n18["RtPSF_data"][idx_L, m_u18],
                      yerr=k_n18["RtPSF_err"][idx_L, m_u18], fmt=f"{mk}-",
                      ms=2.5, mfc="white", mew=0.72, color=col_L, lw=0.88, capsize=1.1,
                      label=f"$L={int(L_val)}$")
    _clean_log_axes(ax_b, xlog=True, ylog=False)
    ax_b.set_xlim(7.5e-4, 1.4)
    ax_b.set_ylim(-0.04, 1.08)
    ax_b.set_yticks([0.0, 0.5, 1.0])
    ax_b.set_yticklabels(["0", "0.5", "1"])
    ax_b.set_xlabel(r"$U_1 / t$")
    ax_b.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax_b, "(b)", dx_pt=-14.0, dy_pt=2.5)
    ax_b.legend(frameon=False, loc="upper right", fontsize=5.3, ncol=1,
                handlelength=1.0, labelspacing=0.13)
    ax_b.text(0.05, 0.10, r"$n=1/18$", transform=ax_b.transAxes,
              ha="left", va="bottom", fontsize=5.7, color="#334155")
    ax_b.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_kag_hex(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S7 (Sec. IV.B): 2D real-space QMC hexagonal collapse map and C_NN = 1/6 plateau."""
    _apply_style()
    kc = np.load(data_dir / "kagome" / "kag_corr_snapshots.npz")
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")

    fig = plt.figure(figsize=(5.36, 2.28))
    y0, h0 = 0.215, 0.710
    ax_a = fig.add_axes([0.105, y0, 0.335, h0])
    cax_a = fig.add_axes([0.448, y0, 0.013, h0])
    ax_b = fig.add_axes([0.615, y0, 0.355, h0])

    a1, a2 = np.array([2.0, 0.0]), np.array([1.0, np.sqrt(3.0)])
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
                ax_a.plot([site_pts_arr[ia, 0], site_pts_arr[ib, 0]],
                          [site_pts_arr[ia, 1], site_pts_arr[ib, 1]],
                          color="#CBD5E1", lw=0.75, zorder=1)
    sc_h = ax_a.scatter(all_x, all_y, c=all_v, cmap="YlOrRd", vmin=0.0, vmax=76.0,
                        s=28.0, edgecolors="#475569", linewidths=0.45, zorder=3)
    ax_a.set_aspect("equal")
    ax_a.set_xlim(-2.55, 2.55)
    ax_a.set_ylim(-2.35, 2.35)
    ax_a.set_xticks([-2, 0, 2])
    ax_a.set_yticks([-2, 0, 2])
    ax_a.set_xlabel(r"$r_x / a$")
    ax_a.set_ylabel(r"$r_y / a$")
    _panel_tag(ax_a, "(a)", dx_pt=-13.0, dy_pt=2.5)
    cb_h = fig.colorbar(sc_h, cax=cax_a)
    cb_h.set_label(r"$\langle \hat n_{a,0} \hat n_{a,\boldsymbol{r}}\rangle$", fontsize=6.4, labelpad=1.4)
    cb_h.set_ticks([0, 36, 72])
    cb_h.ax.tick_params(labelsize=5.8)

    n_all_d = 2.0 * k_pd["Nbos_list"] / (3.0 * (12.0 ** 2))
    m_conv_d = (k_pd["Nbos_list"] >= 6) & (n_all_d <= 105.0)
    n_vals = n_all_d[m_conv_d]
    u1_grid = k_pd["U1_list"]
    for u1_target, col, mk in [(1.0, "#0F766E", "o"), (10.0, "#2563EB", "s"), (100.0, "#C05621", "^")]:
        iu = int(np.argmin(np.abs(u1_grid - u1_target)))
        ax_b.errorbar(n_vals, k_pd["C_NN_data"][m_conv_d, iu], yerr=k_pd["C_NN_err"][m_conv_d, iu],
                      fmt=f"{mk}-", ms=2.5, mfc="white", mew=0.72, color=col, lw=0.88, capsize=1.1,
                      label=f"$U_1={int(u1_target)}$")
    ax_b.axhline(1.0 / 6.0, color="#111827", lw=0.90, ls="--", label=r"$1/6$")
    _clean_log_axes(ax_b, xlog=True, ylog=False)
    ax_b.set_ylim(0.11, 0.27)
    ax_b.set_yticks([0.15, 0.20, 0.25])
    ax_b.set_yticklabels(["0.15", "0.2", "0.25"])
    ax_b.set_xlabel(r"$n$")
    ax_b.set_ylabel(r"$C_{\mathrm{NN}}$")
    _panel_tag(ax_b, "(b)", dx_pt=-16.0, dy_pt=2.5)
    ax_b.legend(frameon=False, loc="upper right", fontsize=5.5, handlelength=1.1, labelspacing=0.16)
    ax_b.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_kag_u2(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. S8 (Sec. IV.B): Attractive-U2 PSF boundary shift and hexagonal-to-single-site collapse cut."""
    _apply_style()
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    k_u001 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.001.npz")
    k_u01 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.01.npz")
    k_u1 = np.load(data_dir / "kagome" / "kag_L12_U2ratio_0.1.npz")

    fig = plt.figure(figsize=(5.36, 2.22))
    y0, h0 = 0.215, 0.715
    ax_a = fig.add_axes([0.115, y0, 0.355, h0])
    ax_b = fig.add_axes([0.610, y0, 0.355, h0])

    for zobj, lbl, col, mk in [
        (k_pd, r"$U_2/U_1 = 0$", "#1F5A8A", "o"),
        (k_u001, r"$-10^{-3}$", "#2F855A", "s"),
        (k_u01, r"$-10^{-2}$", "#D97706", "^"),
        (k_u1, r"$-10^{-1}$", "#C53030", "D"),
    ]:
        in2 = int(np.argmin(np.abs(zobj["Nbos_list"] - 432)))
        u1s = zobj["U1_list"]
        mask = u1s <= 1.0
        ax_a.errorbar(u1s[mask], zobj["RtPSF_data"][in2, mask], yerr=zobj["RtPSF_err"][in2, mask],
                      fmt=f"{mk}-", ms=2.6, mfc="white", mew=0.75, color=col, lw=0.92, capsize=1.1,
                      label=lbl)
    _clean_log_axes(ax_a, xlog=True, ylog=False)
    ax_a.set_ylim(-0.04, 1.06)
    ax_a.set_yticks([0.0, 0.5, 1.0])
    ax_a.set_yticklabels(["0", "0.5", "1"])
    ax_a.set_xlabel(r"$U_1 / t$")
    ax_a.set_ylabel(r"$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$")
    _panel_tag(ax_a, "(a)", dx_pt=-14.0, dy_pt=2.5)
    ax_a.legend(frameon=False, loc="upper right", fontsize=5.5, handlelength=1.1)
    ax_a.text(0.96, 0.42, r"$L=12,\; n=2$", transform=ax_a.transAxes,
              ha="right", va="center", fontsize=5.8, color="#334155")
    ax_a.grid(alpha=0.2, ls=":")

    r_all = k_n2["abs_U2_over_U1_list"]
    m_pos = r_all > 0
    r_pos = r_all[m_pos]
    ax_b.errorbar(r_pos, k_n2["IPR_data"][m_pos, -1], yerr=k_n2["IPR_err"][m_pos, -1],
                  fmt="o-", ms=2.8, mfc="white", mew=0.78, color="#1F5A8A", lw=0.95, capsize=1.2,
                  label=r"$\mathrm{IPR}$")
    ax_b.errorbar(r_pos, k_n2["C_NN_data"][m_pos, -1], yerr=k_n2["C_NN_err"][m_pos, -1],
                  fmt="s--", ms=2.6, mfc="white", mew=0.78, color="#C05621", lw=0.92, capsize=1.2,
                  label=r"$C_{\mathrm{NN}}$")
    ax_b.axhline(1.0 / 6.0, color="#64748B", lw=0.70, ls=":")
    _clean_log_axes(ax_b, xlog=True, ylog=False)
    ax_b.set_ylim(-0.04, 1.08)
    ax_b.set_yticks([0.0, 0.5, 1.0])
    ax_b.set_yticklabels(["0", "0.5", "1"])
    ax_b.set_xlabel(r"$|U_2| / U_1$")
    ax_b.set_ylabel(r"$\mathrm{IPR},\; C_{\mathrm{NN}}$")
    _panel_tag(ax_b, "(b)", dx_pt=-14.0, dy_pt=2.5)
    ax_b.legend(frameon=False, loc="center left", fontsize=5.8, handlelength=1.15)
    ax_b.text(0.05, 0.92, r"$U_1=0.1,\; n=2$", transform=ax_b.transAxes,
              ha="left", va="top", fontsize=5.7, color="#334155")
    ax_b.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_model_ring(out_path: pathlib.Path) -> None:
    """Draw Fig. S9 (Sec. V.A): Square-plaquette ring exchange and 2D Bose-metal momentum-space Bose surfaces."""
    _apply_style()
    fig = plt.figure(figsize=(5.30, 2.32))
    y0, h0 = 0.205, 0.715
    w_sq = h0 * 2.32 / 5.30  # exact 1:1 square = 0.3130
    ax_a = fig.add_axes([0.055, y0, 0.385, h0])
    ax_b = fig.add_axes([0.600, y0, w_sq, h0])

    ax_a.set_aspect("equal")
    ax_a.axis("off")
    _panel_tag(ax_a, "(a)", dx_pt=-4.0, dy_pt=2.5, ha="right")
    ax_a.set_xlim(-1.95, 1.95)
    ax_a.set_ylim(-1.60, 1.60)

    sq = [(-0.98, 0.92), (-0.98, -0.92), (0.98, -0.92), (0.98, 0.92)]
    for sx, sy in sq:
        ax_a.plot([sx, sx + (0.58 if sx > 0 else -0.58)], [sy, sy], color="#CBD5E1", lw=1.1, zorder=0)
        ax_a.plot([sx, sx], [sy, sy + (0.50 if sy > 0 else -0.50)], color="#CBD5E1", lw=1.1, zorder=0)
    ax_a.add_patch(Polygon(sq, closed=True, facecolor="#EFF6FF", edgecolor="#334155", lw=1.40, zorder=1))
    # Highlight opposite vertical bonds (12) and (34) used in partner bond decoupling
    ax_a.plot([-0.98, -0.98], [-0.92, 0.92], color="#0D9488", lw=4.2, alpha=0.28, solid_capstyle="round", zorder=2)
    ax_a.plot([0.98, 0.98], [-0.92, 0.92], color="#0D9488", lw=4.2, alpha=0.28, solid_capstyle="round", zorder=2)

    for lx, ly, ltxt in [(-1.34, 1.24, "1"), (-1.34, -1.24, "2"), (1.34, -1.24, "3"), (1.34, 1.24, "4")]:
        ax_a.text(lx, ly, ltxt, fontsize=8.4, color="#1E293B", fontweight="bold", ha="center", va="center")

    _draw_sphere(ax_a, -0.98, -0.92, 0.27, "#3B82F6", "#1D4ED8", zorder=5, labeled=True)
    ax_a.text(-0.98, -0.92, r"$a$", fontsize=8.6, color="white", fontweight="bold", ha="center", va="center", zorder=7)
    _draw_sphere(ax_a, 0.98, -0.92, 0.27, "#EF4444", "#B91C1C", zorder=5, labeled=True)
    ax_a.text(0.98, -0.92, r"$b$", fontsize=8.6, color="white", fontweight="bold", ha="center", va="center", zorder=7)

    ax_a.add_patch(Circle((-0.98, 0.92), 0.25, facecolor="white", edgecolor="#1D4ED8", lw=1.35, ls="--", zorder=4))
    ax_a.add_patch(Circle((0.98, 0.92), 0.25, facecolor="white", edgecolor="#B91C1C", lw=1.35, ls="--", zorder=4))

    # Perimeter-to-perimeter concerted plaquette ring-hopping arrows
    ax_a.add_patch(FancyArrowPatch(
        (-1.08, -0.61), (-1.08, 0.63), connectionstyle="arc3,rad=-0.24",
        arrowstyle="-|>,head_length=4.0,head_width=2.3", color="#1D4ED8", lw=1.50, zorder=6,
    ))
    ax_a.add_patch(FancyArrowPatch(
        (1.08, -0.61), (1.08, 0.63), connectionstyle="arc3,rad=0.24",
        arrowstyle="-|>,head_length=4.0,head_width=2.3", color="#B91C1C", lw=1.50, zorder=6,
    ))
    ax_a.text(0.0, 0.0, r"$+J_{\mathrm{ring}} > 0$", fontsize=8.5, color="#1E293B",
              fontweight="bold", ha="center", va="center", zorder=6)

    # (b) Momentum-space d-wave exciton-Bose-liquid / Bose-metal gapless Bose-surface lines sin(kx/2)=0, sin(ky/2)=0
    kx = np.linspace(-np.pi, np.pi, 140)
    KX, KY = np.meshgrid(kx, kx)
    omega_ebl = np.abs(np.sin(0.5 * KX) * np.sin(0.5 * KY))
    ax_b.contourf(KX, KY, omega_ebl, levels=14, cmap="Blues_r", alpha=0.82)
    ax_b.axhline(0.0, color="#DC2626", lw=1.9, ls="-", zorder=4)
    ax_b.axvline(0.0, color="#DC2626", lw=1.9, ls="-", zorder=4)
    ax_b.text(1.84, 1.66, "Bose\nsurface", fontsize=7.8, color="#991B1B",
              fontweight="bold", ha="center", va="center", zorder=6)
    ax_b.add_patch(FancyArrowPatch(
        (1.02, 1.66), (0.14, 1.66),
        arrowstyle="-|>,head_length=2.8,head_width=1.6", color="#991B1B", lw=0.95, zorder=6,
    ))
    ax_b.add_patch(FancyArrowPatch(
        (1.84, 0.96), (1.84, 0.14),
        arrowstyle="-|>,head_length=2.8,head_width=1.6", color="#991B1B", lw=0.95, zorder=6,
    ))
    ax_b.set_aspect("equal")
    ax_b.set_xlim(-np.pi, np.pi)
    ax_b.set_ylim(-np.pi, np.pi)
    ax_b.set_xticks([-np.pi, 0.0, np.pi])
    ax_b.set_xticklabels([r"$-\pi$", r"$0$", r"$\pi$"], fontsize=7.4)
    ax_b.set_yticks([-np.pi, 0.0, np.pi])
    ax_b.set_yticklabels([r"$-\pi$", r"$0$", r"$\pi$"], fontsize=7.4)
    ax_b.set_xlabel(r"$k_x a$", fontsize=8.2)
    ax_b.set_ylabel(r"$k_y a$", fontsize=8.2)
    _panel_tag(ax_b, "(b)", dx_pt=-16.5, dy_pt=2.5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_model_biqh(out_path: pathlib.Path) -> None:
    """Draw Fig. S10 (Sec. V.B): Opposite-flux & Raman spin-orbit lattice and sigma_xy=2 BIQH edge modes."""
    _apply_style()
    fig = plt.figure(figsize=(5.30, 2.28))
    ax_a = fig.add_axes([0.045, 0.06, 0.445, 0.86])
    ax_b = fig.add_axes([0.535, 0.06, 0.445, 0.86])

    for ax, tag in ((ax_a, "(a)"), (ax_b, "(b)")):
        ax.set_aspect("equal")
        ax.axis("off")
        _panel_tag(ax, tag, dx_pt=-2.0, dy_pt=1.0, ha="right")

    # (a) Coupled opposite-flux (+Phi counterclockwise / -Phi clockwise) & spin-flip Raman w_ij lattice
    ax_a.set_xlim(-2.05, 2.05)
    ax_a.set_ylim(-1.75, 1.72)
    top_p = [(-1.35, 0.44), (0.45, 0.44), (1.25, 1.16), (-0.55, 1.16)]
    bot_p = [(-1.35, -1.16), (0.45, -1.16), (1.25, -0.44), (-0.55, -0.44)]

    # Back-left vertical Raman rung drawn behind top plane for authentic 3D depth
    ax_a.add_patch(FancyArrowPatch(
        (bot_p[3][0], bot_p[3][1] + 0.19), (top_p[3][0], top_p[3][1] - 0.19),
        arrowstyle="<->,head_length=3.0,head_width=1.7", color="#D97706", lw=1.0, ls="--", alpha=0.45, zorder=1.5,
    ))
    ax_a.add_patch(Polygon(bot_p, closed=True, facecolor="#FEF2F2", edgecolor="#DC2626", lw=1.25, zorder=1))
    ax_a.add_patch(Polygon(top_p, closed=True, facecolor="#EFF6FF", edgecolor="#2563EB", lw=1.25, zorder=3))
    for (xt, yt), (xb, yb) in zip(top_p[:3], bot_p[:3]):
        ax_a.add_patch(FancyArrowPatch(
            (xb, yb + 0.20), (xt, yt - 0.20),
            arrowstyle="<->,head_length=3.2,head_width=1.8", color="#D97706", lw=1.15, ls="--", zorder=2.5,
        ))
    ax_a.text(1.44, 0.36, r"$w_{ij}$", fontsize=8.6, color="#B45309", fontweight="bold", ha="left", va="center")

    for x0, y0 in top_p:
        _draw_sphere(ax_a, x0, y0, 0.175, "#3B82F6", "#1D4ED8", zorder=5)
    for x0, y0 in bot_p:
        _draw_sphere(ax_a, x0, y0, 0.175, "#EF4444", "#B91C1C", zorder=2)

    # Perspective-projected elliptical flux loops centered around +Phi (CCW) and -Phi (CW) with zero text overlap
    xc_flux, rx_f, ry_f = -0.05, 0.48, 0.215
    th_ccw = np.linspace(np.deg2rad(35.0), np.deg2rad(320.0), 80)
    ax_a.plot(xc_flux + rx_f * np.cos(th_ccw), 0.80 + ry_f * np.sin(th_ccw),
              color="#1D4ED8", lw=1.25, zorder=4)
    ax_a.add_patch(FancyArrowPatch(
        (xc_flux + rx_f * np.cos(th_ccw[-3]), 0.80 + ry_f * np.sin(th_ccw[-3])),
        (xc_flux + rx_f * np.cos(th_ccw[-1]), 0.80 + ry_f * np.sin(th_ccw[-1])),
        arrowstyle="-|>,head_length=3.4,head_width=1.9", color="#1D4ED8", lw=1.25, zorder=4,
    ))
    ax_a.text(xc_flux, 0.80, r"$+\Phi$", fontsize=8.2, color="#1D4ED8",
              fontweight="bold", ha="center", va="center", zorder=5)

    th_cw = np.linspace(np.deg2rad(145.0), np.deg2rad(-140.0), 80)
    ax_a.plot(xc_flux + rx_f * np.cos(th_cw), -0.80 + ry_f * np.sin(th_cw),
              color="#B91C1C", lw=1.25, zorder=2)
    ax_a.add_patch(FancyArrowPatch(
        (xc_flux + rx_f * np.cos(th_cw[-3]), -0.80 + ry_f * np.sin(th_cw[-3])),
        (xc_flux + rx_f * np.cos(th_cw[-1]), -0.80 + ry_f * np.sin(th_cw[-1])),
        arrowstyle="-|>,head_length=3.4,head_width=1.9", color="#B91C1C", lw=1.25, zorder=2,
    ))
    ax_a.text(xc_flux, -0.80, r"$-\Phi$", fontsize=8.2, color="#B91C1C",
              fontweight="bold", ha="center", va="center", zorder=2.5)

    # Opposite Peierls hopping arrows on back edge of a and front edge of b (100% clear of vertical rungs)
    ax_a.add_patch(FancyArrowPatch(
        (-0.02, 1.16), (0.72, 1.16),
        arrowstyle="-|>,head_length=3.3,head_width=1.8", color="#1D4ED8", lw=1.35, zorder=5.5,
    ))
    ax_a.text(0.35, 1.45, r"$t_{ij}e^{+\mathrm{i}\theta_{ij}}$", fontsize=8.0, color="#1D4ED8",
              fontweight="bold", ha="center", va="center", zorder=6)
    ax_a.add_patch(FancyArrowPatch(
        (-0.82, -1.16), (-0.08, -1.16),
        arrowstyle="-|>,head_length=3.3,head_width=1.8", color="#B91C1C", lw=1.35, zorder=3,
    ))
    ax_a.text(-0.45, -1.47, r"$t_{ij}e^{-\mathrm{i}\theta_{ij}}$", fontsize=8.0, color="#B91C1C",
              fontweight="bold", ha="center", va="center", zorder=4)

    ax_a.text(-1.76, 0.80, r"$a$", fontsize=8.8, color="#1D4ED8", fontweight="bold", ha="center", va="center")
    ax_a.text(-1.76, -0.80, r"$b$", fontsize=8.8, color="#B91C1C", fontweight="bold", ha="center", va="center")

    # (b) Bosonic Integer Quantum Hall open strip (sigma_xy = 2): counter-propagating charged & neutral edge currents
    ax_b.set_xlim(-2.05, 2.05)
    ax_b.set_ylim(-1.75, 1.72)
    ax_b.add_patch(Polygon([(-1.68, -0.58), (1.68, -0.58), (1.68, 0.58), (-1.68, 0.58)],
                           closed=True, facecolor="#EFF6FF", edgecolor="none", alpha=0.70, zorder=1))
    ax_b.plot([-1.68, 1.68], [0.58, 0.58], color="#334155", lw=1.35, zorder=2)
    ax_b.plot([-1.68, 1.68], [-0.58, -0.58], color="#334155", lw=1.35, zorder=2)
    ax_b.plot([-1.68, -1.68], [-0.58, 0.58], color="#94A3B8", lw=0.95, ls=":", zorder=2)
    ax_b.plot([1.68, 1.68], [-0.58, 0.58], color="#94A3B8", lw=0.95, ls=":", zorder=2)
    ax_b.text(0.0, 0.0, r"$\sigma_{xy} = 2$", fontsize=9.0, color="#1E293B",
              fontweight="bold", ha="center", va="center", zorder=3)

    # Top boundary: downstream charged current (solid blue ->) and upstream neutral current (dashed red <-)
    ax_b.add_patch(FancyArrowPatch((-1.50, 1.04), (1.50, 1.04),
                                   arrowstyle="-|>,head_length=4.0,head_width=2.2", color="#1D4ED8", lw=1.55, zorder=4))
    ax_b.add_patch(FancyArrowPatch((1.50, 0.78), (-1.50, 0.78),
                                   arrowstyle="-|>,head_length=3.7,head_width=2.0", color="#DC2626", lw=1.30, ls="--", zorder=4))
    ax_b.text(0.0, 1.36, r"$\hat\rho_a + \hat\rho_b$", fontsize=8.5, color="#1D4ED8",
              fontweight="bold", ha="center", va="center")

    # Bottom boundary: opposite chirality (solid blue <- inside, dashed red -> outside touching its red label)
    ax_b.add_patch(FancyArrowPatch((1.50, -0.78), (-1.50, -0.78),
                                   arrowstyle="-|>,head_length=4.0,head_width=2.2", color="#1D4ED8", lw=1.55, zorder=4))
    ax_b.add_patch(FancyArrowPatch((-1.50, -1.04), (1.50, -1.04),
                                   arrowstyle="-|>,head_length=3.7,head_width=2.0", color="#DC2626", lw=1.30, ls="--", zorder=4))
    ax_b.text(0.0, -1.38, r"$\hat\rho_a - \hat\rho_b$", fontsize=8.5, color="#B91C1C",
              fontweight="bold", ha="center", va="center")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_model_bilayer(out_path: pathlib.Path) -> None:
    """Draw Fig. S11 (Sec. V.C): Co-aligned out-of-plane dipolar and moire excitonic bilayers."""
    _apply_style()
    fig = plt.figure(figsize=(4.10, 2.38))
    ax = fig.add_axes([0.02, 0.03, 0.96, 0.94])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-2.35, 2.40)
    ax.set_ylim(-1.76, 1.82)

    # Disjoint projected planes leaving a wide unobstructed corridor y in [-0.48, +0.48] between layers
    lay_top = [(-1.82, 0.52), (0.98, 0.52), (1.78, 1.20), (-1.02, 1.20)]
    lay_bot = [(-1.82, -1.20), (0.98, -1.20), (1.78, -0.52), (-1.02, -0.52)]
    ax.add_patch(Polygon(lay_bot, closed=True, facecolor="#FFF1F2", edgecolor="#F43F5E", lw=1.10, zorder=1))
    ax.add_patch(Polygon(lay_top, closed=True, facecolor="#EFF6FF", edgecolor="#3B82F6", lw=1.10, zorder=3))

    # Interlayer attractive pairing rungs (-V_inter < 0 for head-to-tail vertical dipoles)
    for x_pair in (-0.76, 0.62):
        ax.plot([x_pair, x_pair], [-0.86, 0.86], color="#0D9488", lw=3.0, alpha=0.22, zorder=2)
    ax.add_patch(FancyArrowPatch(
        (-0.76, -0.34), (-0.76, 0.42),
        arrowstyle="<->,head_length=3.4,head_width=1.9", color="#0F766E", lw=1.35, zorder=4,
    ))
    ax.text(-0.56, 0.04, r"$-V_{\mathrm{inter}}(r)$", fontsize=8.4, color="#0F766E",
            fontweight="bold", ha="left", va="center", zorder=5)

    # Co-aligned out-of-plane (+z) dipole arrows on both layers with generous clearance from interlayer arrow
    for bx, by in [(-0.76, 0.86), (0.62, 0.86)]:
        _draw_sphere(ax, bx, by, 0.20, "#3B82F6", "#1D4ED8", zorder=5)
        ax.add_patch(FancyArrowPatch(
            (bx, by - 0.29), (bx, by + 0.43),
            arrowstyle="-|>,head_length=3.3,head_width=1.85", color="#1E3A8A", lw=1.35, zorder=6,
        ))
    ax.add_patch(FancyArrowPatch(
        (-0.45, 0.86), (0.31, 0.86),
        arrowstyle="<->,head_length=3.2,head_width=1.8", color="#1D4ED8", lw=1.25, zorder=5.5,
    ))
    ax.text(-0.07, 1.52, r"$+V_{\mathrm{intra}}(r)$", fontsize=8.4, color="#1D4ED8",
            fontweight="bold", ha="center", va="center", zorder=6)

    for bx, by in [(-0.76, -0.86), (0.62, -0.86)]:
        _draw_sphere(ax, bx, by, 0.20, "#EF4444", "#B91C1C", zorder=2)
        ax.add_patch(FancyArrowPatch(
            (bx, by - 0.29), (bx, by + 0.39),
            arrowstyle="-|>,head_length=3.3,head_width=1.85", color="#991B1B", lw=1.35, zorder=2.5,
        ))

    ax.text(-1.98, 0.86, r"$a$", fontsize=8.8, color="#1D4ED8", fontweight="bold", ha="center", va="center")
    ax.text(-1.98, -0.86, r"$b$", fontsize=8.8, color="#B91C1C", fontweight="bold", ha="center", va="center")

    # Vertically aligned interlayer distance indicator d connecting back-right corners (1.78, -0.52) and (1.78, 1.20)
    ax.plot([1.83, 2.04], [1.20, 1.20], color="#64748B", lw=0.90, zorder=4)
    ax.plot([1.83, 2.04], [-0.52, -0.52], color="#64748B", lw=0.90, zorder=4)
    ax.add_patch(FancyArrowPatch((1.96, -0.52), (1.96, 1.20),
                                 arrowstyle="<->,head_length=3.2,head_width=1.8", color="#475569", lw=1.10, zorder=4))
    ax.text(2.10, 0.34, r"$d$", fontsize=8.6, color="#334155", fontweight="bold", ha="left", va="center")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_model_bond(out_path: pathlib.Path) -> None:
    """Draw Fig. S12 (Sec. V.D): Correlated bond pair co-hopping and frustrated antiferromagnetic XY exchange."""
    _apply_style()
    fig = plt.figure(figsize=(5.30, 2.15))
    ax_a = fig.add_axes([0.045, 0.05, 0.440, 0.88])
    ax_b = fig.add_axes([0.535, 0.05, 0.440, 0.88])

    for ax, tag in ((ax_a, "(a)"), (ax_b, "(b)")):
        ax.set_aspect("equal")
        ax.axis("off")
        _panel_tag(ax, tag, dx_pt=-2.0, dy_pt=1.0, ha="right")
        ax.set_xlim(-1.82, 1.82)
        ax.set_ylim(-1.18, 1.48)

    tri = [(-1.08, -0.64), (1.08, -0.64), (0.0, 1.14)]
    for ax in (ax_a, ax_b):
        ax.add_patch(Polygon(tri, closed=True, facecolor="#F8FAFC", edgecolor="#475569", lw=1.35, zorder=1))

    # (a) Coherent bond pair co-hopping -J_pair moving a bound (a, b) pair concertedly across bond (i, j)
    ax_a.add_patch(Circle((0.0, 1.14), 0.14, facecolor="white", edgecolor="#64748B", lw=1.05, zorder=4))
    ax_a.add_patch(Circle((-1.08, -0.64), 0.43, facecolor="#CCFBF1", edgecolor="#0D9488",
                          lw=0.95, alpha=0.55, zorder=2))
    _draw_sphere(ax_a, -1.23, -0.49, 0.20, "#3B82F6", "#1D4ED8", zorder=5, labeled=True)
    ax_a.text(-1.23, -0.49, r"$a$", fontsize=8.0, color="white", fontweight="bold", ha="center", va="center", zorder=7)
    _draw_sphere(ax_a, -0.93, -0.79, 0.20, "#EF4444", "#B91C1C", zorder=5, labeled=True)
    ax_a.text(-0.93, -0.79, r"$b$", fontsize=8.0, color="white", fontweight="bold", ha="center", va="center", zorder=7)

    ax_a.add_patch(Circle((1.08, -0.64), 0.43, facecolor="none", edgecolor="#0D9488",
                          lw=1.05, ls=":", zorder=2))
    ax_a.add_patch(Circle((0.93, -0.49), 0.19, facecolor="white", edgecolor="#1D4ED8", lw=1.20, ls="--", zorder=4))
    ax_a.add_patch(Circle((1.23, -0.79), 0.19, facecolor="white", edgecolor="#B91C1C", lw=1.20, ls="--", zorder=4))

    ax_a.add_patch(FancyArrowPatch(
        (-0.62, -0.44), (0.62, -0.44), connectionstyle="arc3,rad=-0.30",
        arrowstyle="-|>,head_length=4.0,head_width=2.3", color="#0F766E", lw=1.55, zorder=6,
    ))
    ax_a.text(0.0, 0.08, r"$-J_{\mathrm{pair}}$", fontsize=8.6, color="#0F766E",
              fontweight="bold", ha="center", va="center")

    # (b) Frustrated antiferromagnetic pseudospin XY exchange +J_ex > 0 around all 3 bonds of a triangular loop
    _draw_sphere(ax_b, -1.08, -0.64, 0.23, "#3B82F6", "#1D4ED8", zorder=5, labeled=True)
    ax_b.text(-1.08, -0.64, r"$a$", fontsize=8.4, color="white", fontweight="bold", ha="center", va="center", zorder=7)
    _draw_sphere(ax_b, 1.08, -0.64, 0.23, "#EF4444", "#B91C1C", zorder=5, labeled=True)
    ax_b.text(1.08, -0.64, r"$b$", fontsize=8.4, color="white", fontweight="bold", ha="center", va="center", zorder=7)
    _draw_sphere(ax_b, 0.0, 1.14, 0.23, "#64748B", "#334155", zorder=5, labeled=True)
    ax_b.text(0.0, 1.14, "?", fontsize=8.6, color="white", fontweight="bold", ha="center", va="center", zorder=7)

    # Bottom bond opposing flavor-exchange arcs + left/right frustrated exchange arcs
    ax_b.add_patch(FancyArrowPatch(
        (-0.76, -0.48), (0.76, -0.48), connectionstyle="arc3,rad=-0.26",
        arrowstyle="-|>,head_length=3.6,head_width=2.0", color="#1D4ED8", lw=1.35, zorder=6,
    ))
    ax_b.add_patch(FancyArrowPatch(
        (0.76, -0.80), (-0.76, -0.80), connectionstyle="arc3,rad=-0.26",
        arrowstyle="-|>,head_length=3.6,head_width=2.0", color="#B91C1C", lw=1.35, zorder=6,
    ))
    ax_b.add_patch(FancyArrowPatch(
        (-0.92, -0.34), (-0.18, 0.88), connectionstyle="arc3,rad=-0.18",
        arrowstyle="<->,head_length=3.2,head_width=1.8", color="#64748B", lw=1.10, ls="--", zorder=4,
    ))
    ax_b.add_patch(FancyArrowPatch(
        (0.92, -0.34), (0.18, 0.88), connectionstyle="arc3,rad=0.18",
        arrowstyle="<->,head_length=3.2,head_width=1.8", color="#64748B", lw=1.10, ls="--", zorder=4,
    ))
    ax_b.text(0.0, 0.04, r"$+J_{\mathrm{ex}} > 0$", fontsize=8.5, color="#1E293B",
              fontweight="bold", ha="center", va="center")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_sm_model_pyrochlore(out_path: pathlib.Path) -> None:
    """Draw Fig. S13 (Sec. V.E): 3D pyrochlore ring of 6 corner-sharing tetrahedra hosting flat-band localization."""
    _apply_style()
    fig = plt.figure(figsize=(4.15, 2.38))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-2.28, 2.28)
    ax.set_ylim(-1.46, 1.54)

    def _proj3d(pt: np.ndarray) -> tuple[float, float]:
        th_z, th_x = np.deg2rad(16.0), np.deg2rad(56.0)
        cz, sz = np.cos(th_z), np.sin(th_z)
        cx, sx = np.cos(th_x), np.sin(th_x)
        x1 = cz * pt[0] - sz * pt[1]
        y1 = sz * pt[0] + cz * pt[1]
        return float(1.06 * x1), float(1.06 * (cx * y1 + sx * pt[2]) + 0.04)

    r_hex = [np.array([np.cos(np.pi * m / 3.0), np.sin(np.pi * m / 3.0), 0.0]) for m in range(6)]
    tets = []
    for m in range(6):
        m2 = (m + 1) % 6
        thm = np.pi * (2 * m + 1) / 6.0
        u_m = np.sqrt(3.0) * np.array([np.cos(thm), np.sin(thm), 0.0])
        c_m = (r_hex[m] + r_hex[m2] + u_m) / 3.0
        v_m = c_m + ((-1) ** m) * np.array([0.0, 0.0, np.sqrt(2.0 / 3.0)])
        depth = float((r_hex[m][1] + r_hex[m2][1] + u_m[1] + v_m[1]) / 4.0)
        tets.append((depth, m, r_hex[m], r_hex[m2], u_m, v_m))

    for _, m, p1, p2, pu, pv in sorted(tets, key=lambda item: -item[0]):
        q1, q2, qu, qv = _proj3d(p1), _proj3d(p2), _proj3d(pu), _proj3d(pv)
        fcol = "#DBEAFE" if m % 2 == 0 else "#FEE2E2"
        for tri in ([q1, q2, qv], [q1, qu, qv], [q2, qu, qv], [q1, q2, qu]):
            ax.add_patch(Polygon(tri, closed=True, facecolor=fcol, edgecolor="#64748B",
                                 lw=0.75, alpha=0.45, zorder=2))
        # Outward hopping cancellation arrows from alternating (+) and (-) vertices onto shared 3D apices
        for q_src, col_ar in ((q1, "#1D4ED8" if m % 2 == 0 else "#B91C1C"),
                              (q2, "#B91C1C" if m % 2 == 0 else "#1D4ED8")):
            ax.add_patch(FancyArrowPatch(
                (0.76 * q_src[0] + 0.24 * qv[0], 0.76 * q_src[1] + 0.24 * qv[1]),
                (0.24 * q_src[0] + 0.76 * qv[0], 0.24 * q_src[1] + 0.76 * qv[1]),
                arrowstyle="-|>,head_length=2.5,head_width=1.4", color=col_ar, lw=0.75, alpha=0.78, zorder=3.5,
            ))
        ax.add_patch(Circle(qu, 0.092, facecolor="white", edgecolor="#64748B", lw=0.85, zorder=4))
        ax.add_patch(Circle(qv, 0.095, facecolor="white", edgecolor="#334155", lw=0.90, zorder=4))

    hex_2d = [_proj3d(p) for p in r_hex]
    ax.plot([q[0] for q in hex_2d + [hex_2d[0]]],
            [q[1] for q in hex_2d + [hex_2d[0]]], color="#1E293B", lw=1.50, zorder=5)
    for m, (qx, qy) in enumerate(hex_2d):
        if m % 2 == 0:
            _draw_sphere(ax, qx, qy, 0.205, "#3B82F6", "#1D4ED8", zorder=6, labeled=True)
            ax.text(qx, qy, "+", fontsize=8.8, fontweight="bold", color="white",
                    ha="center", va="center", zorder=8)
        else:
            _draw_sphere(ax, qx, qy, 0.205, "#EF4444", "#B91C1C", zorder=6, labeled=True)
            ax.text(qx, qy, "\u2212", fontsize=9.2, fontweight="bold", color="white",
                    ha="center", va="center", zorder=8)
    ax.text(1.52, 1.32, r"$\varepsilon_{\mathrm{flat}} = -2t$", fontsize=8.5, color="#1E293B",
            fontweight="bold", ha="center", va="center", zorder=7)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def build_all_figures(data_dir: pathlib.Path, out_dir: pathlib.Path) -> int:
    """Build all main-text master figures and subsection-inline Supplemental Material figures."""
    builders: list[tuple[str, object]] = [
        ("triangular_phase.pdf", lambda p: draw_triangular(data_dir, p)),
        ("kagome_phase.pdf", lambda p: draw_kagome(data_dir, p)),
        ("sm_benchmark.pdf", lambda p: draw_sm_benchmark(data_dir, p)),
        ("sm_tri_uniform.pdf", lambda p: draw_sm_tri_uniform(data_dir, p)),
        ("sm_tri_droplet.pdf", lambda p: draw_sm_tri_droplet(data_dir, p)),
        ("sm_tri_u2.pdf", lambda p: draw_sm_tri_u2(data_dir, p)),
        ("sm_kag_bands.pdf", draw_sm_kag_bands),
        ("sm_kag_psf.pdf", lambda p: draw_sm_kag_psf(data_dir, p)),
        ("sm_kag_hex.pdf", lambda p: draw_sm_kag_hex(data_dir, p)),
        ("sm_kag_u2.pdf", lambda p: draw_sm_kag_u2(data_dir, p)),
        ("sm_model_ring.pdf", draw_sm_model_ring),
        ("sm_model_biqh.pdf", draw_sm_model_biqh),
        ("sm_model_bilayer.pdf", draw_sm_model_bilayer),
        ("sm_model_bond.pdf", draw_sm_model_bond),
        ("sm_model_pyrochlore.pdf", draw_sm_model_pyrochlore),
    ]
    for fname, fn in builders:
        target = out_dir / fname
        fn(target)  # type: ignore[operator]
        print(f"[plot] Wrote {target}")
    return 0


if __name__ == "__main__":
    root = pathlib.Path(__file__).resolve().parent.parent
    raise SystemExit(build_all_figures(root / "reproducibility" / "data", root / "figures"))
