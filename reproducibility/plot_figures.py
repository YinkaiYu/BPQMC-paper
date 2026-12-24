#!/usr/bin/env python3
"""Publication figure generator for BPQMC-paper.

Renders schematic.pdf together with benchmark.pdf, triangular_phase.pdf, and
kagome_phase.pdf directly from curated processed datasets under
reproducibility/data/.
"""

from __future__ import annotations

import csv
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np


def _apply_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8.0,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "legend.fontsize": 6.8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "axes.linewidth": 0.75,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def draw_schematic(out_path: pathlib.Path) -> None:
    """Draw Fig. 1: Grand-canonical BAFQMC vs. Canonical Rank-1/Rank-2 BPQMC."""
    _apply_style()
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 2.95), gridspec_kw={"width_ratios": [1.0, 1.05]}
    )
    plt.subplots_adjust(left=0.02, right=0.98, top=0.91, bottom=0.04, wspace=0.10)

    ax = axes[0]
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10.4)
    ax.axis("off")
    ax.text(
        0.1, 10.15,
        "(a) From grand-canonical bounds to fixed-$N_b$ projection",
        fontsize=7.9, fontweight="bold", color="#1C355E", va="top",
    )

    gc_box = FancyBboxPatch(
        (0.2, 5.65), 9.6, 3.7,
        boxstyle="round,pad=0.16,rounding_size=0.25",
        facecolor="#F4F6FA", edgecolor="#5B769E", linewidth=1.0,
    )
    ax.add_patch(gc_box)
    ax.text(
        0.5, 9.05,
        r"Grand-canonical BAFQMC ($\mathrm{Tr}\,\mathrm{e}^{-\beta(\hat H - \mu \hat N)}$)",
        fontsize=7.2, fontweight="bold", color="#273B52", va="top",
    )
    ax.text(
        0.5, 8.05,
        r"$\bullet$ Convergence requires $\mu < \varepsilon_{\min}$ (free band edge)",
        fontsize=6.6, color="#222222", va="top",
    )
    ax.text(
        0.5, 7.15,
        r"$\bullet$ Determinant updates scale as $O(N_\tau N^3)$ per sweep",
        fontsize=6.6, color="#222222", va="top",
    )
    ax.text(
        0.5, 6.25,
        r"$\bullet$ High-density & $T \to 0$ regimes limit accessible sizes",
        fontsize=6.6, color="#4A5568", va="top",
    )

    arr = FancyArrowPatch(
        (5.0, 5.50), (5.0, 4.50),
        arrowstyle="-|>,head_length=4.5,head_width=2.8",
        color="#1F5A8A", linewidth=1.3,
    )
    ax.add_patch(arr)
    ax.text(
        5.25, 5.00,
        r"Project fixed $N_b$ at $T=0$",
        fontsize=6.8, color="#1F5A8A", va="center", fontweight="bold",
    )

    bp_box = FancyBboxPatch(
        (0.2, 0.35), 9.6, 4.0,
        boxstyle="round,pad=0.16,rounding_size=0.25",
        facecolor="#EBF4FB", edgecolor="#1F5A8A", linewidth=1.3,
    )
    ax.add_patch(bp_box)
    ax.text(
        0.5, 4.05,
        r"Canonical BPQMC ($\langle \Phi_T | \hat U(2\theta,0) | \Phi_T \rangle$)",
        fontsize=7.2, fontweight="bold", color="#103A62", va="top",
    )
    ax.text(
        0.5, 3.05,
        r"$\bullet$ Polynomial overlap $[P^\dagger \mathcal{B} P]^{N_b}$ always finite",
        fontsize=6.6, color="#111111", va="top",
    )
    ax.text(
        0.5, 2.15,
        r"$\bullet$ Rank-1/2 vector updates reduce scaling to $O(N_\tau N^2)$",
        fontsize=6.6, color="#111111", va="top",
    )
    ax.text(
        0.5, 1.25,
        r"$\bullet$ Reaches $60\times 60$ triangular & $36\times 36\times 3$ kagome",
        fontsize=6.6, color="#103A62", va="top",
    )

    ax2 = axes[1]
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10.4)
    ax2.axis("off")
    ax2.text(
        0.1, 10.15,
        r"(b) Rank-2 conjugate state & $\Theta^2=+I$ positivity",
        fontsize=7.9, fontweight="bold", color="#1C355E", va="top",
    )

    f1 = FancyBboxPatch(
        (0.2, 5.65), 9.6, 3.7,
        boxstyle="round,pad=0.15,rounding_size=0.22",
        facecolor="#FDF8F2", edgecolor="#C05621", linewidth=1.0,
    )
    ax2.add_patch(f1)
    ax2.text(
        0.5, 9.00,
        r"Trial state: $|\Phi_T\rangle = \frac{1}{N_b!}(\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle$",
        fontsize=6.9, color="#7B341E", va="top", fontweight="bold",
    )
    ax2.text(
        0.5, 7.80,
        r"$U_1 \geq 0$: $\pm\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_1 \hat n_{a,b}$ ($\Theta$-conjugate)",
        fontsize=6.6, color="#2D3748", va="top",
    )
    ax2.text(
        0.5, 6.75,
        r"$U_2 \leq 0$: $\sqrt{-2\Delta\tau U_2}\,\phi_2(\hat n_a + \hat n_b)$ ($\Theta$-even)",
        fontsize=6.6, color="#2D3748", va="top",
    )

    wb = FancyBboxPatch(
        (0.2, 2.85), 9.6, 2.25,
        boxstyle="round,pad=0.15,rounding_size=0.22",
        facecolor="#F0FFF4", edgecolor="#2F855A", linewidth=1.1,
    )
    ax2.add_patch(wb)
    ax2.text(
        5.0, 4.70,
        r"$\Theta^2 = +I \Rightarrow W(\phi) = |P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \geq 0$",
        fontsize=7.2, color="#22543D", ha="center", va="top", fontweight="bold",
    )
    ax2.text(
        5.0, 3.65,
        r"Outer-product $G$ updates; no $N\times N$ inverse required",
        fontsize=6.6, color="#276749", ha="center", va="top",
    )

    l1 = FancyBboxPatch(
        (0.2, 0.35), 4.55, 1.95,
        boxstyle="round,pad=0.12,rounding_size=0.2",
        facecolor="#EDF2F7", edgecolor="#4A5568", linewidth=0.9,
    )
    l2 = FancyBboxPatch(
        (5.25, 0.35), 4.55, 1.95,
        boxstyle="round,pad=0.12,rounding_size=0.2",
        facecolor="#EDF2F7", edgecolor="#4A5568", linewidth=0.9,
    )
    ax2.add_patch(l1)
    ax2.add_patch(l2)
    ax2.text(2.47, 1.90, "Triangular ($t>0$)", fontsize=7.1, fontweight="bold", ha="center", va="top", color="#1A202C")
    ax2.text(2.47, 1.10, r"SF $\leftrightarrow$ Droplet", fontsize=6.6, ha="center", va="top", color="#2D3748")
    ax2.text(7.53, 1.90, "Kagome ($t>0$)", fontsize=7.1, fontweight="bold", ha="center", va="top", color="#1A202C")
    ax2.text(7.53, 1.10, r"PSF $\leftrightarrow$ Hex. Collapse", fontsize=6.6, ha="center", va="top", color="#2D3748")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def draw_benchmark(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 2: BPQMC vs. QuSpin ED on triangular (L=3) and kagome (L=2)."""
    _apply_style()
    csv_path = data_dir / "benchmarks" / "observables.csv"
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    fig, axes = plt.subplots(1, 4, figsize=(7.65, 2.05), constrained_layout=True)

    colors = {1: "#718096", 2: "#1F5A8A", 3: "#C05621", 4: "#2F855A"}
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
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.85)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.0, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.65, label=f"$N_b={nb}$")
    ax.set_xscale("log")
    ax.set_xlabel("$U_1/t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    ax.set_title(r"(a) Tri. $3\times 3$ ($U_2=0$)", fontsize=7.6)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.85,
              loc="center left", bbox_to_anchor=(0.02, 0.30), handlelength=1.1, borderpad=0.12, fontsize=6.4)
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
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.85)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=3.0, mfc="white", mew=0.85,
                    color=colors[nb], capsize=1.4, lw=0.65)
    ax.set_xscale("log")
    ax.set_xlabel("$U_1/t$")
    ax.set_ylabel(r"$S_{\mathrm{SF}}(\boldsymbol{K})$")
    ax.set_title(r"(b) Tri. $3\times 3$ ($U_2=0$)", fontsize=7.6)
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
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.85)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=2.8, mfc="white", mew=0.8,
                    color=colors[nb], capsize=1.3, lw=0.6)
    ax.set_xlabel("$U_1/t$")
    ax.set_ylabel(r"$\langle \hat N_{\mathrm{dbl}} \rangle / L^2$")
    ax.set_title(r"(c) Kag. $2\times 2\times 3$ ($U_2=0$)", fontsize=7.6)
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
        ax.plot(x, yed, "-", color=colors[nb], lw=1.0, alpha=0.85)
        ax.errorbar(x, yq, yerr=ye, fmt=markers[nb], ms=2.8, mfc="white", mew=0.8,
                    color=colors[nb], capsize=1.3, lw=0.6)
    ax.set_xlabel("$|U_2|/t$")
    ax.set_ylabel(r"$E_{\mathrm{kin}} / L^2$")
    ax.set_title(r"(d) Kag. $2\times 2\times 3$ ($U_1=0$)", fontsize=7.6)
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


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


def draw_triangular(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 3: Triangular phase diagrams (L=36) and droplet scaling (L<=60)."""
    _apply_style()
    t_pd = np.load(data_dir / "triangular" / "tri_L36_phase_diagram.npz")
    t_n2 = np.load(data_dir / "triangular" / "tri_n2_U1_U2_L36.npz")
    fit_info = json.loads((data_dir / "triangular" / "droplet_fit_summary.json").read_text(encoding="utf-8"))
    with (data_dir / "triangular" / "droplet_scaling.csv").open("r", encoding="utf-8", newline="") as fh:
        drows = list(csv.DictReader(fh))

    fig, axes = plt.subplots(1, 3, figsize=(7.65, 2.48), constrained_layout=True)

    # (a) L=36 U1-n phase diagram at U2=0
    ax = axes[0]
    n_vals = 2.0 * t_pd["Nbos_list"] / (36.0 ** 2)
    u1_vals = t_pd["U1_list"]
    rsf = np.clip(t_pd["RtKSF_data"].T, 0.0, 1.0)
    im = ax.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), rsf,
                       cmap="RdYlBu", vmin=0.0, vmax=1.0, shading="flat")
    ax.contour(n_vals, u1_vals, rsf, levels=[0.5], colors="white", linewidths=1.1, linestyles="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Total filling $n = N_{\\mathrm{tot}}/L^2$")
    ax.set_ylabel("$U_1 / t$")
    ax.set_title("(a) $U_1$\u2013$n$ ($U_2=0, L=36$)", fontsize=7.8)
    ax.text(1.8, 18.0, "Superfluid\nDroplet", color="white", fontsize=7.4, fontweight="bold", ha="center")
    ax.text(2.2, 0.045, "Uniform SF ($\\boldsymbol{K}$)", color="white", fontsize=7.3, fontweight="bold", ha="center")

    # (b) L=36 n=2 U1-|U2|/U1 phase diagram
    ax = axes[1]
    u1_b = t_n2["U1_list"]
    r_all = t_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    rsf_b = np.clip(t_n2["RtKSF_data"][mask_pos, :].T, 0.0, 1.0)
    im2 = ax.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), rsf_b,
                        cmap="RdYlBu", vmin=0.0, vmax=1.0, shading="flat")
    ax.contour(r_pos, u1_b, rsf_b, levels=[0.5], colors="white", linewidths=1.1, linestyles="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$|U_2| / U_1$")
    ax.set_ylabel("$U_1 / t$")
    ax.set_title("(b) $U_1$\u2013$U_2$ at $n=2$ ($L=36$)", fontsize=7.8)
    ax.text(0.065, 3.6, "Droplet /\nCollapse", color="white", fontsize=7.2, fontweight="bold", ha="center")
    ax.text(0.0065, 0.026, "Uniform SF", color="white", fontsize=7.2, fontweight="bold", ha="center")
    cb2 = fig.colorbar(im2, ax=axes[:2], pad=0.02, fraction=0.028)
    cb2.set_label(r"$R_{\mathrm{SF}}(\boldsymbol{K})$", fontsize=7.3)
    cb2.ax.tick_params(labelsize=6.5)

    # (c) Droplet scaling xi * U1^(1/6) vs N_tot across U1=5,10,50,100 and L<=60
    ax = axes[2]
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
        if not pts:
            continue
        pts.sort()
        N_arr = np.array([p[0] for p in pts])
        y_arr = np.array([p[1] * (u1_val ** (1.0 / 6.0)) for p in pts])
        ye_arr = np.array([p[2] * (u1_val ** (1.0 / 6.0)) for p in pts])
        if abs(u1_val - 50.0) < 1e-9:
            u50_ratios = list(y_arr / (N_arr ** (1.0 / 6.0)))
        ax.errorbar(N_arr, y_arr, yerr=ye_arr, fmt=mk_map[u1_val], ms=2.8, mfc="white",
                    mew=0.75, color=palette[u1_val], lw=0.0, alpha=0.85,
                    label=f"$U_1={int(u1_val)}$")

    N_line = np.logspace(3.0, 5.05, 50)
    pref = float(np.median(u50_ratios)) if u50_ratios else fit_info["empirical_fits"]["varyLN_joint_U1_5_to_100"]["prefactor"]
    ax.plot(N_line, pref * (N_line ** (1.0 / 6.0)), "k--", lw=1.25, zorder=5,
            label=r"$\propto N_{\mathrm{tot}}^{1/6}$ (Bogoliubov)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(3.5, 22.0)
    ax.set_xlabel(r"Total boson number $N_{\mathrm{tot}}$")
    ax.set_ylabel(r"$\xi (U_1/t)^{1/6}$")
    ax.set_title("(c) Droplet scaling ($L=18$\u2013$60$)", fontsize=7.8)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.85,
              loc="upper left", fontsize=6.0, ncol=2, columnspacing=0.45, handletextpad=0.25, borderpad=0.15)
    ax.text(0.97, 0.04,
            r"Fit ($U_1=50$): $\alpha=0.169(2)$" "\n" r"Joint: $\alpha=0.178(4), \beta=0.158(4)$",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.9,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CBD5E0", alpha=0.92))
    ax.grid(alpha=0.2, ls=":")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def draw_kagome(data_dir: pathlib.Path, out_path: pathlib.Path) -> None:
    """Draw Fig. 4: Kagome phase diagrams (L=12) and PSF vs. hexagonal collapse."""
    _apply_style()
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    kc = np.load(data_dir / "kagome" / "kag_corr_snapshots.npz")

    fig, axes = plt.subplots(1, 3, figsize=(7.65, 2.48), constrained_layout=True)

    # (a) L=12 U1-n phase diagram at U2=0: C_NN + RtPSF=0.5 contour
    ax = axes[0]
    n_vals = 2.0 * k_pd["Nbos_list"] / (3.0 * (12.0 ** 2))
    u1_vals = k_pd["U1_list"]
    cnn = k_pd["C_NN_data"].T
    rpsf = k_pd["RtPSF_data"].T
    im = ax.pcolormesh(_cell_edges(n_vals), _cell_edges(u1_vals), cnn,
                       cmap="YlGnBu", vmin=0.0, vmax=0.24, shading="flat")
    ax.contour(n_vals, u1_vals, rpsf, levels=[0.5], colors="#E53E3E", linewidths=1.2, linestyles="--")
    n_edge_top = float(_cell_edges(n_vals)[-1])
    u1_edge_top = float(_cell_edges(u1_vals)[-1])
    stiff_patch = Rectangle(
        (1.0e3, 10.0),
        n_edge_top - 1.0e3,
        u1_edge_top - 10.0,
        facecolor="none",
        edgecolor="#2D3748",
        hatch="///",
        linewidth=0.65,
        alpha=0.6,
        zorder=4,
    )
    ax.add_patch(stiff_patch)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Total filling $n = N_{\mathrm{tot}}/(3L^2)$")
    ax.set_ylabel("$U_1 / t$")
    ax.set_title("(a) $U_1$\u2013$n$ ($U_2=0, L=12$)", fontsize=7.8)
    ax.text(35.0, 15.0, "Hexagonal\nCollapse", color="#1A202C", fontsize=7.0, fontweight="bold", ha="center")
    ax.text(10.0, 0.0012, "Pair Superfluid\n(PSF)", color="#1A202C", fontsize=6.8, fontweight="bold", ha="center")
    ax.text(3.5e4, 0.8, "PSF\n(high $n$)", color="#1A202C", fontsize=6.0, fontweight="bold", ha="center")
    ax.text(3.2e4, 150.0, "Sampling\nstiffness", color="#1A202C", fontsize=5.8, fontweight="bold", ha="center",
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82), zorder=5)
    ax.text(0.013, 260.0, "Finite-$N$\ncluster", color="#FEFCBF", fontsize=6.0, fontweight="bold", ha="left")
    cb = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046)
    cb.set_label(r"$C_{\mathrm{NN}}$", fontsize=7.1)
    cb.ax.tick_params(labelsize=6.4)

    # (b) L=12 n=2 U1-|U2|/U1 phase diagram: IPR with C_NN and RtPSF contours
    ax = axes[1]
    u1_b = k_n2["U1_list"]
    r_all = k_n2["abs_U2_over_U1_list"]
    mask_pos = r_all > 0
    r_pos = r_all[mask_pos]
    ipr_b = k_n2["IPR_data"][mask_pos, :].T
    rpsf_b = k_n2["RtPSF_data"][mask_pos, :].T
    im2 = ax.pcolormesh(_cell_edges(r_pos), _cell_edges(u1_b), ipr_b,
                        cmap="inferno", vmin=0.0, vmax=1.0, shading="flat")
    ax.contour(r_pos, u1_b, rpsf_b, levels=[0.5], colors="#63B3ED", linewidths=1.1, linestyles="--")
    ax.contour(r_pos, u1_b, ipr_b, levels=[0.55], colors="white", linewidths=1.1, linestyles="-.")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$|U_2| / U_1$")
    ax.set_ylabel("$U_1 / t$")
    ax.set_title("(b) $U_1$\u2013$U_2$ at $n=2$ ($L=12$)", fontsize=7.8)
    ax.text(0.008, 0.00055, "PSF", color="white", fontsize=7.4, fontweight="bold", ha="center")
    ax.text(0.020, 0.016, "Hex.\nCollapse", color="white", fontsize=6.8, fontweight="bold", ha="center")
    ax.text(1.5, 0.032, "Single-site\nCollapse", color="#1A202C", fontsize=6.8, fontweight="bold", ha="center")
    cb2 = fig.colorbar(im2, ax=ax, pad=0.02, fraction=0.046)
    cb2.set_label(r"$\mathrm{IPR}$", fontsize=7.1)
    cb2.ax.tick_params(labelsize=6.4)

    # (c) Real-space correlations: PSF long-range pairing vs Hexagonal local decay
    ax = axes[2]
    a1 = np.array([2.0, 0.0])
    a2 = np.array([1.0, np.sqrt(3.0)])
    for label_prefix, col_pf in [
        ("kag_psf_L12_n2_U1_0.001", "#1F5A8A"),
        ("kag_hex_L12_n2_U1_10", "#C53030"),
    ]:
        rx = kc[f"{label_prefix}__SF_corr__rx"]
        ry = kc[f"{label_prefix}__SF_corr__ry"]
        sf = kc[f"{label_prefix}__SF_corr__mean"]
        pf = kc[f"{label_prefix}__PF_corr__mean"]
        idx0 = int(np.argmax(sf))
        pts = np.stack([rx - rx[idx0], ry - ry[idx0]], axis=1)
        best_r = np.full(len(rx), 1e9)
        for n1 in range(-2, 3):
            for n2 in range(-2, 3):
                sh = 12 * (n1 * a1 + n2 * a2)
                best_r = np.minimum(best_r, np.linalg.norm(pts + sh, axis=1))
        bins = {}
        for rval, sval, pval in zip(np.round(best_r, 3), sf, pf):
            if rval < 0.1:
                continue
            bins.setdefault(rval, []).append((sval, pval))
        rs = np.array(sorted(bins.keys()))
        sf_b = np.array([np.mean([v[0] for v in bins[r]]) / 2.0 for r in rs])
        pf_b = np.array([np.mean([v[1] for v in bins[r]]) / (2.0 ** 2) for r in rs])
        if "psf" in label_prefix:
            ax.plot(rs, pf_b, "o-", ms=2.5, lw=1.0, color=col_pf, label=r"$C_{\mathrm{PSF}}(r)/n^2$ (PSF)")
            ax.plot(rs, np.abs(sf_b), "s--", ms=2.1, lw=0.85, color="#63B3ED", label=r"$|C_{\mathrm{SF}}(r)|/n$ (PSF)")
        else:
            ax.plot(rs, pf_b, "^-", ms=2.4, lw=0.95, color=col_pf, label=r"$C_{\mathrm{PSF}}(r)/n^2$ (Hex)")

    ax.set_yscale("log")
    ax.set_ylim(1e-5, 65.0)
    ax.set_xlabel(r"Distance $r / a$")
    ax.set_ylabel("Norm. corr.")
    ax.set_title(r"(c) PSF vs. Hex. ($n=2$)", fontsize=7.8)
    ax.legend(frameon=False, loc="lower left", fontsize=6.0, handlelength=1.4)
    ax.grid(alpha=0.2, ls=":")

    # Inset showing the 6-site hexagonal CLS pattern in clean upper-right whitespace
    ins = ax.inset_axes([0.54, 0.47, 0.43, 0.37])
    ang = np.linspace(0, 2 * np.pi, 7)[:-1]
    hx, hy = np.cos(ang), np.sin(ang)
    ins.plot(np.append(hx, hx[0]), np.append(hy, hy[0]), "-", color="#4A5568", lw=0.8, zorder=1)
    for k_i in range(6):
        sign_col = "#2B6CB0" if k_i % 2 == 0 else "#C53030"
        ins.scatter([hx[k_i]], [hy[k_i]], s=24, color=sign_col, zorder=2)
        ins.text(hx[k_i] * 0.55, hy[k_i] * 0.55, "+" if k_i % 2 == 0 else "$-$",
                 ha="center", va="center", fontsize=6.0, fontweight="bold", color=sign_col)
    ins.set_xlim(-1.4, 1.4)
    ins.set_ylim(-1.4, 1.4)
    ins.set_xticks([])
    ins.set_yticks([])
    ins.set_title("CLS ($\\mathrm{IPR}\\approx 1/6$)", fontsize=5.6, pad=2.0)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def build_all_figures(data_dir: pathlib.Path, out_dir: pathlib.Path) -> int:
    """Build all four publication figures from processed datasets."""
    draw_schematic(out_dir / "schematic.pdf")
    print(f"[plot] Wrote {out_dir / 'schematic.pdf'}")

    draw_benchmark(data_dir, out_dir / "benchmark.pdf")
    print(f"[plot] Wrote {out_dir / 'benchmark.pdf'}")

    draw_triangular(data_dir, out_dir / "triangular_phase.pdf")
    print(f"[plot] Wrote {out_dir / 'triangular_phase.pdf'}")

    draw_kagome(data_dir, out_dir / "kagome_phase.pdf")
    print(f"[plot] Wrote {out_dir / 'kagome_phase.pdf'}")
    return 0


if __name__ == "__main__":
    root = pathlib.Path(__file__).resolve().parent.parent
    raise SystemExit(build_all_figures(root / "reproducibility" / "data", root / "figures"))
