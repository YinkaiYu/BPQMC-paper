#!/usr/bin/env python3
"""Build the standalone, offline-capable BPQMC Interactive Numerical Physics Atlas.

Reads all curated datasets in ``reproducibility/data/`` and live status metadata
from ``research/PROJECT_STATE.md`` to generate ``note/atlas.html`` with zero
external CDN dependencies and strict canonical notation (t = 1 > 0, U1 >= 0 for
(n_a - n_b)^2, U2 <= 0 for (n_a + n_b)^2).
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import re
from datetime import datetime, timezone
from typing import Any

import numpy as np

# Lattice geometry (code coordinates have nearest-neighbor spacing 2 for triangular,
# so physical displacement in units of lattice constant a is r / 2).
A1 = np.array([2.0, 0.0])
A2 = np.array([1.0, math.sqrt(3.0)])
B1 = np.array([math.pi, -math.pi / math.sqrt(3.0)])
B2 = np.array([0.0, 2.0 * math.pi / math.sqrt(3.0)])


def rsig(val: Any, sig: int = 5) -> float | None:
    """Round a numeric value to ``sig`` significant figures; convert NaN/Inf/empty to None."""
    if val is None or (isinstance(val, str) and val.strip() == ""):
        return None
    x = float(val)
    if not math.isfinite(x):
        return None
    if x == 0.0 or abs(x) < 1e-35:
        return 0.0
    mag = math.floor(math.log10(abs(x)))
    ndig = sig - 1 - mag
    if ndig <= 0:
        return float(round(x, ndig))
    return float(f"{x:.{sig}g}")


def rfix(val: Any, dec: int = 3) -> float | None:
    """Round a coordinate to fixed decimal places."""
    if val is None or (isinstance(val, str) and val.strip() == ""):
        return None
    x = float(val)
    if not math.isfinite(x):
        return None
    v = round(x, dec)
    return 0.0 if v == 0.0 else float(v)


def arr_1d(a: np.ndarray, sig: int = 5) -> list[float | None]:
    return [rsig(v, sig) for v in np.asarray(a, dtype=float).ravel()]


def arr_2d(a: np.ndarray, sig: int = 4) -> list[list[float | None]]:
    m = np.asarray(a, dtype=float)
    return [[rsig(v, sig) for v in row] for row in m]


def wrap_2d_real(
    rx: np.ndarray,
    ry: np.ndarray,
    idx0: int,
    L: int,
    negate: bool = False,
) -> np.ndarray:
    """Wrap periodic 2D real-space coordinates onto minimal-image Wigner-Seitz vectors."""
    pts = np.stack([rx - rx[idx0], ry - ry[idx0]], axis=1)
    best_pt = np.zeros_like(pts)
    best_r2 = np.full(len(rx), 1e18)
    for n1 in range(-2, 3):
        for n2 in range(-2, 3):
            cand = pts + L * (n1 * A1 + n2 * A2)
            r2 = np.sum(cand ** 2, axis=1)
            mask = r2 < best_r2
            best_r2[mask] = r2[mask]
            best_pt[mask] = cand[mask]
    return -best_pt if negate else best_pt


def wrap_2d_bz(kx: np.ndarray, ky: np.ndarray) -> np.ndarray:
    """Wrap periodic 2D momentum vectors into the hexagonal 1st Brillouin zone."""
    pts = np.stack([kx, ky], axis=1)
    best_pt = np.zeros_like(pts)
    best_k2 = np.full(len(kx), 1e18)
    for m1 in range(-2, 3):
        for m2 in range(-2, 3):
            cand = pts + m1 * B1 + m2 * B2
            k2 = np.sum(cand ** 2, axis=1)
            mask = k2 < best_k2
            best_k2[mask] = k2[mask]
            best_pt[mask] = cand[mask]
    return best_pt


def sample_bz_path(
    kx: np.ndarray,
    ky: np.ndarray,
    arrays: dict[str, tuple[np.ndarray, np.ndarray]],
    L: int,
) -> dict[str, Any]:
    """Sample exact lattice k-points along M -> Gamma -> K -> M."""
    m1_pt = np.array([0.0, math.pi / math.sqrt(3.0)])
    g_pt = np.array([0.0, 0.0])
    k_pt = np.array([2.0 * math.pi / 3.0, 0.0])
    m2_pt = np.array([math.pi / 2.0, math.pi / (2.0 * math.sqrt(3.0))])

    pts = np.stack([kx, ky], axis=1)
    tiled_p = []
    tiled_idx = []
    base_idx = np.arange(len(kx))
    for i1 in range(-2, 3):
        for i2 in range(-2, 3):
            tiled_p.append(pts + i1 * B1 + i2 * B2)
            tiled_idx.append(base_idx)
    all_p = np.vstack(tiled_p)
    all_idx = np.concatenate(tiled_idx)

    segs = [
        (m1_pt, g_pt, max(2, L // 2)),
        (g_pt, k_pt, max(2, L // 3)),
        (k_pt, m2_pt, max(2, L // 6)),
    ]
    s_vals: list[float] = []
    picked: list[int] = []
    ticks: list[float] = [0.0]
    s_off = 0.0
    for iseg, (p0, p1, nstep) in enumerate(segs):
        seg_len = float(np.linalg.norm(p1 - p0))
        start_i = 0 if iseg == 0 else 1
        for i in range(start_i, nstep + 1):
            frac = i / nstep
            q = (1.0 - frac) * p0 + frac * p1
            d2 = np.sum((all_p - q) ** 2, axis=1)
            j = int(np.argmin(d2))
            s_vals.append(rfix(s_off + frac * seg_len, 4))
            picked.append(int(all_idx[j]))
        s_off += seg_len
        ticks.append(rfix(s_off, 4))

    out: dict[str, Any] = {
        "s": s_vals,
        "ticks": ticks,
        "labels": ["M", "Γ", "K", "M"],
    }
    idx_arr = np.array(picked, dtype=int)
    for name, (mean_a, err_a) in arrays.items():
        out[name] = [rsig(v, 4) for v in mean_a[idx_arr]]
        out[f"{name}_err"] = [rsig(v, 4) for v in err_a[idx_arr]]
    return out


def clean_tex_to_text(s: str) -> str:
    """Convert inline LaTeX snippets from PROJECT_STATE.md into clean Unicode text."""
    out = s.replace("`", "").replace("**", "")
    # Remove outer italic markers *...*
    out = re.sub(r"\*([^*]+)\*", r"\1", out)
    # Remove dollar delimiters while preserving content
    out = out.replace("$", "")
    repls = [
        (r"\boldsymbol{\Gamma}", "Γ"),
        (r"\boldsymbol{K}", "K"),
        (r"\Gamma", "Γ"),
        (r"\Delta\tau", "Δτ"),
        (r"\theta", "θ"),
        (r"\xi", "ξ"),
        (r"\propto", "∝"),
        (r"\le", "≤"),
        (r"\ge", "≥"),
        (r"\approx", "≈"),
        (r"\to", "→"),
        (r"\times", "×"),
        (r"\text{--}", "–"),
        (r"\mathrm{SF}", "SF"),
        (r"\mathrm{PSF}", "PSF"),
        (r"\mathrm{IPR}", "IPR"),
        (r"\mathrm{NN}", "NN"),
        (r"\mathrm{tot}", "tot"),
        (r"\mathrm{eff}", "eff"),
        (r"\mathrm{flat}", "flat"),
        (r"\varepsilon", "ε"),
        ("--", "–"),
    ]
    for src, dst in repls:
        out = out.replace(src, dst)
    out = re.sub(r"\\mathrm\{([^}]+)\}", r"\1", out)
    out = re.sub(r"\\boldsymbol\{([^}]+)\}", r"\1", out)
    out = re.sub(r"\_\{([^}]+)\}", r"_\1", out)
    out = re.sub(r"\^\{([^}]+)\}", r"^\1", out)
    return out.strip()


def parse_project_state(state_path: pathlib.Path) -> dict[str, Any]:
    """Extract Figure-to-Dataset matrix and REQ-* campaign status from PROJECT_STATE.md."""
    text = state_path.read_text(encoding="utf-8")
    reqs: list[dict[str, str]] = []
    figs: list[dict[str, str]] = []
    baseline_notes: list[str] = []

    section = ""
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if line.startswith("## "):
            section = line[3:].strip()
            continue
        if section.startswith("1.") and line.startswith("- **"):
            baseline_notes.append(clean_tex_to_text(line[2:].strip()))
        elif section.startswith("2.") and line.startswith("| **Fig."):
            parts = [p.strip() for p in line.strip("|").split("|")]
            if len(parts) >= 4:
                figs.append({
                    "figure": clean_tex_to_text(parts[0]),
                    "file": parts[1].replace("`", ""),
                    "datasets": parts[2].replace("`", ""),
                    "claim": clean_tex_to_text("|".join(parts[3:])),
                })
        elif section.startswith("3.") and line.startswith("| `REQ-"):
            # Split carefully: cells may contain |U_2|/U_1 inside inline math!
            # The 4 columns are: | `REQ-...` | Target | Description | Status |
            parts = [p.strip() for p in line.strip("|").split("|")]
            if len(parts) >= 4:
                req_id = parts[0].replace("`", "")
                target = parts[1].replace("`", "")
                # Status is the last cell containing HARVESTED/RUNNING/QUEUED, or final non-empty cell
                status_idx = len(parts) - 1
                for i in range(len(parts) - 1, 1, -1):
                    up = parts[i].upper()
                    if any(tok in up for tok in ("HARVESTED", "RUNNING", "QUEUED", "BACKFILL")):
                        status_idx = i
                        break
                desc_raw = "|".join(parts[2:status_idx])
                status_raw = "|".join(parts[status_idx:])
                up = status_raw.upper()
                status_tag = "ACTIVE"
                if "HARVESTED" in up:
                    status_tag = "HARVESTED"
                elif "RUNNING" in up:
                    status_tag = "RUNNING"
                elif "QUEUED" in up or "BACKFILL" in up:
                    status_tag = "QUEUED"
                reqs.append({
                    "id": req_id,
                    "target": target,
                    "description": clean_tex_to_text(desc_raw),
                    "status_tag": status_tag,
                    "status_detail": clean_tex_to_text(status_raw),
                })
    return {
        "baseline_notes": baseline_notes,
        "figures": figs,
        "reqs": reqs,
    }


def build_dataset_catalog(data_dir: pathlib.Path, manifest: dict[str, Any]) -> list[dict[str, Any]]:
    """Build complete catalog of all 32 curated datasets with paper/SM/Atlas badges."""
    badge_map: dict[str, tuple[list[str], str, str]] = {
        "benchmarks/ed_vs_bpqmc.json": (["SM Fig. S1"], "Benchmarks", "benchmarks"),
        "benchmarks/observables.csv": (["SM Fig. S1"], "Benchmarks", "benchmarks"),
        "triangular/phase_diagram.csv": (["Main Fig. 1"], "Triangular", "triangular"),
        "triangular/tri_L36_phase_diagram.npz": (["Main Fig. 1"], "Triangular", "triangular"),
        "triangular/n2_U1_U2_phase_diagram.csv": (["Main Fig. 1"], "Triangular", "triangular"),
        "triangular/tri_n2_U1_U2_L36.npz": (["Main Fig. 1"], "Triangular", "triangular"),
        "triangular/tri_n2_U1_U2_L18.npz": (["Extended Atlas Only"], "Triangular", "triangular"),
        "triangular/droplet_scaling.csv": (["Main Fig. 1", "SM Fig. S3", "SM Fig. S4"], "Triangular", "triangular"),
        "triangular/tri_droplet_scaling.json": (["SM Fig. S4", "Extended Atlas Only"], "Triangular", "triangular"),
        "triangular/droplet_fit_summary.json": (["Main Fig. 1", "SM Fig. S3"], "Triangular", "triangular"),
        "triangular/tri_corr_snapshots.npz": (["Main Fig. 1", "SM Fig. S2", "SM Fig. S3"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n1over18.npz": (["Extended Atlas Only"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n2.npz": (["Extended Atlas Only"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n2_b1024.npz": (["SM Fig. S2"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n2_b512.npz": (["Main Fig. 1"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n8.npz": (["Extended Atlas Only"], "Triangular", "triangular"),
        "triangular/tri_varyLU_n16.npz": (["Extended Atlas Only"], "Triangular", "triangular"),
        "kagome/phase_diagram.csv": (["Main Fig. 2", "SM Fig. S7", "SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_L12_phase_diagram.npz": (["Main Fig. 2", "SM Fig. S7", "SM Fig. S8"], "Kagome", "kagome"),
        "kagome/U1_U2_phase_diagram.csv": (["Main Fig. 2", "SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_n2_U1_U2_L12.npz": (["Main Fig. 2", "SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_L12_U2ratio_0.001.npz": (["SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_L12_U2ratio_0.01.npz": (["SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_L12_U2ratio_0.1.npz": (["SM Fig. S8"], "Kagome", "kagome"),
        "kagome/kag_varyLU_n1over18.npz": (["SM Fig. S6"], "Kagome", "kagome"),
        "kagome/kag_varyLU_n1over9.npz": (["Extended Atlas Only"], "Kagome", "kagome"),
        "kagome/kag_varyLU_n2.npz": (["Main Fig. 2"], "Kagome", "kagome"),
        "kagome/kag_varyLU_n2_fine.npz": (["Extended Atlas Only"], "Kagome", "kagome"),
        "kagome/kag_varyL_U1_0.001_n20.npz": (["SM Fig. S6"], "Kagome", "kagome"),
        "kagome/kag_varyL_U1_0.1_n2e4.npz": (["Extended Atlas Only"], "Kagome", "kagome"),
        "kagome/kag_varyL_U1_1_n2e3.npz": (["Extended Atlas Only"], "Kagome", "kagome"),
        "kagome/kag_corr_snapshots.npz": (["Main Fig. 2", "SM Fig. S7"], "Kagome", "kagome"),
    }

    rows: list[dict[str, Any]] = []
    for rel_path, desc in manifest.get("datasets", {}).items():
        fp = data_dir / rel_path
        size_kb = round(fp.stat().st_size / 1024.0, 1) if fp.exists() else 0.0
        shape_info = ""
        if fp.exists():
            if rel_path.endswith(".npz"):
                z = np.load(fp)
                keys = z.files
                shape_info = f"{len(keys)} arrays"
                if "Nbos_list" in keys and "U1_list" in keys:
                    shape_info = f"{len(z['Nbos_list'])}×{len(z['U1_list'])} grid ({len(keys)} arrays)"
                elif "abs_U2_over_U1_list" in keys and "U1_list" in keys:
                    shape_info = f"{len(z['abs_U2_over_U1_list'])}×{len(z['U1_list'])} grid ({len(keys)} arrays)"
                elif "L_list" in keys and "U1_list" in keys:
                    shape_info = f"L={list(map(int, z['L_list']))}, {len(z['U1_list'])} U1 pts"
            elif rel_path.endswith(".csv"):
                with fp.open("r", encoding="utf-8") as fh:
                    nrows = sum(1 for _ in fh) - 1
                shape_info = f"{nrows} rows CSV"
            elif rel_path.endswith(".json"):
                shape_info = "JSON archive"
        badges, cat, tab = badge_map.get(rel_path, (["Extended Atlas Only"], "Other", "overview"))
        rows.append({
            "path": rel_path,
            "category": cat,
            "tab": tab,
            "badges": badges,
            "size_kb": size_kb,
            "shape": shape_info,
            "description": desc,
        })
    return rows


def pack_phase_diagram(
    npz_path: pathlib.Path,
    *,
    ds_id: str,
    title: str,
    badge: str,
    lattice: str,
    L: int,
    x_mode: str,
    x_label: str,
    y_label: str,
    fixed_desc: str,
    u2_ratio: float | None = None,
) -> dict[str, Any]:
    """Pack a 2D phase diagram NPZ into compact JSON with all available observables."""
    z = np.load(npz_path)
    y_vals = [rsig(v, 5) for v in z["U1_list"]]
    if x_mode == "n":
        n_sites = (L * L) if lattice == "triangular" else (3 * L * L)
        nbos = [int(v) for v in z["Nbos_list"]]
        x_vals = [rsig(2.0 * nb / n_sites, 5) for nb in nbos]
        has_zero_x = False
    else:
        x_vals = [rsig(v, 5) for v in z["abs_U2_over_U1_list"]]
        nbos = None
        has_zero_x = bool(x_vals and x_vals[0] == 0.0)

    obs_specs = [
        ("R_SF_K", "RtKSF_data", "RtKSF_err", "R_SF(K)", "RdYlBu", [0.0, 1.0], "linear"),
        ("IPR", "IPR_data", "IPR_err", "IPR", "Inferno", [0.0, 1.0], "power_ipr"),
        ("xi", "xi_data", "xi_err", "ξ (extent)", "Viridis", None, "log"),
        ("C_NN", "C_NN_data", "C_NN_err", "C_NN", "YlOrRd", [0.0, 0.35], "linear"),
        ("R_PSF_Gamma", "RtPSF_data", "RtPSF_err", "R_PSF(Γ)", "RdYlBu", [0.0, 1.0], "linear"),
        ("S_PSF_Gamma", "PF_Gamma", "PF_Gamma_err", "S_PSF(Γ)", "Viridis", None, "log"),
        ("S_SF_K", "SF_K", "SF_K_err", "S_SF(K)", "Viridis", None, "log"),
        ("S_SF_Gamma", "SF_Gamma", "SF_Gamma_err", "S_SF(Γ)", "Viridis", None, "auto"),
        ("R_DW", "RtDW_data", "RtDW_err", "R_DW", "RdYlBu", [0.0, 1.0], "linear"),
        ("C_SF", "CrSF_data", "CrSF_err", "C_SF(r_max)", "Viridis", None, "auto"),
        ("C_PSF", "CrPSF_data", "CrPSF_err", "C_PSF(r_max)", "Viridis", None, "log"),
    ]

    obs_out: dict[str, Any] = {}
    for key, dk, ek, label, cmap, vlim, scale in obs_specs:
        if dk in z.files:
            obs_out[key] = {
                "label": label,
                "cmap": cmap,
                "vlim": vlim,
                "default_scale": scale,
                "val": arr_2d(z[dk], 4),
                "err": arr_2d(z[ek], 3) if ek in z.files else None,
            }

    return {
        "id": ds_id,
        "title": title,
        "badge": badge,
        "lattice": lattice,
        "L": L,
        "x_mode": x_mode,
        "x_label": x_label,
        "y_label": y_label,
        "fixed_desc": fixed_desc,
        "u2_ratio": u2_ratio,
        "has_zero_x": has_zero_x,
        "x_vals": x_vals,
        "y_vals": y_vals,
        "nbos": nbos,
        "obs": obs_out,
    }


def pack_triangular_snapshots(npz_path: pathlib.Path) -> dict[str, Any]:
    """Pack triangular real-space & momentum-space correlation snapshots."""
    tc = np.load(npz_path)
    sf_sf = tc["tri_sf_L36_n1_U1_0.05__SF_corr__mean"]
    bragg_mask = sf_sf > 0.7

    out: dict[str, Any] = {}
    configs = [
        ("sf", "tri_sf_L36_n1_U1_0.05", "Uniform SF (L=36, n=1, U₁=0.05)", 36, 1.0, 0.05, "SM Fig. S2b / Main Fig. 1d"),
        ("droplet", "tri_droplet_L36_n32_U1_5", "Superfluid Droplet (L=36, n=32, U₁=5)", 36, 32.0, 5.0, "Main Fig. 1c,d / SM Fig. S3a"),
    ]
    for key, pref, title, L, n_val, u1_val, badge in configs:
        rx = tc[f"{pref}__SF_corr__rx"]
        ry = tc[f"{pref}__SF_corr__ry"]
        sf_m = tc[f"{pref}__SF_corr__mean"]
        sf_e = tc[f"{pref}__SF_corr__err"]
        dt_m = tc[f"{pref}__dentot_corr__mean"]
        dt_e = tc[f"{pref}__dentot_corr__err"]

        idx0 = int(np.argmax(sf_m))
        sf0 = float(sf_m[idx0])
        pos_r = wrap_2d_real(rx, ry, idx0, L) / 2.0  # in units of lattice constant a

        nn_m = np.maximum(1.0 + dt_m / (n_val ** 2), 0.0)
        nn_e = dt_e / (n_val ** 2)

        kx = tc[f"{pref}__SF_structure__kx"]
        ky = tc[f"{pref}__SF_structure__ky"]
        sfk_m = tc[f"{pref}__SF_structure__mean"]
        sfk_e = tc[f"{pref}__SF_structure__err"]
        snk_m = tc[f"{pref}__dentot_structure__mean"]
        snk_e = tc[f"{pref}__dentot_structure__err"]
        pos_k = wrap_2d_bz(kx, ky)

        # 1D Bragg-sublattice radial C_SF(r)/C_SF(0)
        r_bragg = np.linalg.norm(pos_r[bragg_mask], axis=1)
        sf_bragg = sf_m[bragg_mask] / sf0
        sfe_bragg = sf_e[bragg_mask] / sf0
        rbins: dict[float, list[tuple[float, float]]] = {}
        for rv, sv, ev in zip(np.round(r_bragg, 3), sf_bragg, sfe_bragg):
            rbins.setdefault(float(rv), []).append((float(sv), float(ev)))
        rs_sf = sorted(rbins.keys())
        rad_sf_v = [rsig(np.mean([p[0] for p in rbins[r]]), 4) for r in rs_sf]
        rad_sf_e = [rsig(math.sqrt(np.mean([p[1] ** 2 for p in rbins[r]]) / len(rbins[r])), 3) for r in rs_sf]

        # 1D Radial total-density correlation <n_r n_0>/n^2
        r_all = np.linalg.norm(pos_r, axis=1)
        dbins: dict[float, list[tuple[float, float]]] = {}
        for rv, dv, ev in zip(np.round(r_all, 2), nn_m, nn_e):
            dbins.setdefault(float(rv), []).append((float(dv), float(ev)))
        rs_nn = sorted(dbins.keys())
        rad_nn_v = [rsig(np.mean([p[0] for p in dbins[r]]), 4) for r in rs_nn]
        rad_nn_e = [rsig(math.sqrt(np.mean([p[1] ** 2 for p in dbins[r]]) / len(dbins[r])), 3) for r in rs_nn]

        bz_path = sample_bz_path(
            kx, ky,
            {"sf_k": (sfk_m, sfk_e), "sn_k": (snk_m, snk_e)},
            L,
        )

        out[key] = {
            "title": title,
            "badge": badge,
            "L": L,
            "n": n_val,
            "U1": u1_val,
            "sf0": rsig(sf0, 5),
            "rx": [rfix(v, 2) for v in pos_r[:, 0]],
            "ry": [rfix(v, 2) for v in pos_r[:, 1]],
            "sf_r": [rsig(v / sf0, 4) for v in sf_m],
            "sf_r_err": [rsig(v / sf0, 3) for v in sf_e],
            "nn_r": [rsig(v, 4) for v in nn_m],
            "nn_r_err": [rsig(v, 3) for v in nn_e],
            "kx": [rfix(v, 3) for v in pos_k[:, 0]],
            "ky": [rfix(v, 3) for v in pos_k[:, 1]],
            "sf_k": [rsig(v, 4) for v in sfk_m],
            "sf_k_err": [rsig(v, 3) for v in sfk_e],
            "sn_k": [rsig(v, 4) for v in snk_m],
            "sn_k_err": [rsig(v, 3) for v in snk_e],
            "rad_sf": {"r": [rfix(r, 2) for r in rs_sf], "v": rad_sf_v, "e": rad_sf_e},
            "rad_nn": {"r": [rfix(r, 2) for r in rs_nn], "v": rad_nn_v, "e": rad_nn_e},
            "bz_path": bz_path,
        }
    return out


def pack_kagome_snapshots(npz_path: pathlib.Path) -> dict[str, Any]:
    """Pack kagome correlation snapshots including 1D BZ path, radial shells, 2D maps & 3-sublattice hex."""
    kc = np.load(npz_path)
    configs = [
        ("psf_L48", "kag_psf_L48_n20_U1_0.001", "PSF (L=48, n=20, U₁=0.001)", 48, 20.0, 0.001, "Main Fig. 2c,d / SM Fig. S6a", False),
        ("psf_L36", "kag_psf_L36_n2_U1_0.005", "PSF (L=36, n=2, U₁=0.005)", 36, 2.0, 0.005, "Extended Atlas Only", False),
        ("psf_L12", "kag_psf_L12_n2_U1_0.001", "PSF (L=12, n=2, U₁=0.001)", 12, 2.0, 0.001, "Extended Atlas Only", False),
        ("hex_L12", "kag_hex_L12_n2_U1_10", "Hexagonal Collapse (L=12, n=2, U₁=10)", 12, 2.0, 10.0, "SM Fig. S7a", True),
    ]
    out: dict[str, Any] = {}
    for key, pref, title, L, n_val, u1_val, badge, has_sub in configs:
        rx = kc[f"{pref}__SF_corr__rx"]
        ry = kc[f"{pref}__SF_corr__ry"]
        sf_m = kc[f"{pref}__SF_corr__mean"]
        sf_e = kc[f"{pref}__SF_corr__err"]
        pf_m = kc[f"{pref}__PF_corr__mean"]
        pf_e = kc[f"{pref}__PF_corr__err"]

        kx = kc[f"{pref}__SF_structure__kx"]
        ky = kc[f"{pref}__SF_structure__ky"]
        sfk_m = kc[f"{pref}__SF_structure__mean"]
        sfk_e = kc[f"{pref}__SF_structure__err"]
        pfk_m = kc[f"{pref}__PF_structure__mean"]
        pfk_e = kc[f"{pref}__PF_structure__err"]

        idx0 = int(np.argmax(sf_m))
        pos_r = wrap_2d_real(rx, ry, idx0, L) / 2.0
        pos_k = wrap_2d_bz(kx, ky)

        # Radial shells (r > 0)
        r_a = np.linalg.norm(pos_r, axis=1)
        bins_pf: dict[float, list[tuple[float, float]]] = {}
        bins_sf: dict[float, list[tuple[float, float]]] = {}
        for rv, pm, pe, sm, se in zip(np.round(r_a, 2), pf_m, pf_e, sf_m, sf_e):
            if rv < 0.05:
                continue
            bins_pf.setdefault(float(rv), []).append((float(pm), float(pe)))
            bins_sf.setdefault(float(rv), []).append((float(sm), float(se)))
        rs = sorted(bins_pf.keys())
        rad_pf = [rsig(np.mean([p[0] for p in bins_pf[r]]) / (n_val ** 2), 4) for r in rs]
        rad_pfe = [rsig(math.sqrt(np.mean([p[1] ** 2 for p in bins_pf[r]]) / len(bins_pf[r])) / (n_val ** 2), 3) for r in rs]
        rad_sf = [rsig(np.mean([p[0] for p in bins_sf[r]]) / n_val, 4) for r in rs]
        rad_sfe = [rsig(math.sqrt(np.mean([p[1] ** 2 for p in bins_sf[r]]) / len(bins_sf[r])) / n_val, 3) for r in rs]

        bz_path = sample_bz_path(
            kx, ky,
            {
                "pf_k": (pfk_m, pfk_e),
                "sf_k": (sfk_m, sfk_e),
                "pf_k_norm": (pfk_m / (n_val ** 2), pfk_e / (n_val ** 2)),
                "sf_k_norm": (sfk_m / n_val, sfk_e / n_val),
            },
            L,
        )

        # For L=48 2D map, keep all points within |rx|,|ry| <= 18 for crisp viewport while preserving full k-space
        if L > 36:
            m2d = (np.abs(pos_r[:, 0]) <= 18.5) & (np.abs(pos_r[:, 1]) <= 18.5)
        else:
            m2d = np.ones(len(rx), dtype=bool)

        entry: dict[str, Any] = {
            "title": title,
            "badge": badge,
            "L": L,
            "n": n_val,
            "U1": u1_val,
            "rad": {
                "r": [rfix(r, 2) for r in rs],
                "pf": rad_pf,
                "pf_err": rad_pfe,
                "sf": rad_sf,
                "sf_err": rad_sfe,
            },
            "bz_path": bz_path,
            "rx": [rfix(v, 2) for v in pos_r[m2d, 0]],
            "ry": [rfix(v, 2) for v in pos_r[m2d, 1]],
            "pf_r": [rsig(v / (n_val ** 2), 4) for v in pf_m[m2d]],
            "pf_r_err": [rsig(v / (n_val ** 2), 3) for v in pf_e[m2d]],
            "sf_r": [rsig(v / n_val, 4) for v in sf_m[m2d]],
            "sf_r_err": [rsig(v / n_val, 3) for v in sf_e[m2d]],
            "kx": [rfix(v, 3) for v in pos_k[:, 0]],
            "ky": [rfix(v, 3) for v in pos_k[:, 1]],
            "pf_k": [rsig(v, 4) for v in pfk_m],
            "pf_k_err": [rsig(v, 3) for v in pfk_e],
            "sf_k": [rsig(v, 4) for v in sfk_m],
            "sf_k_err": [rsig(v, 3) for v in sfk_e],
        }

        if has_sub:
            s_rx = kc[f"{pref}__dencorr_up_sub11__rx"]
            s_ry = kc[f"{pref}__dencorr_up_sub11__ry"]
            s11 = kc[f"{pref}__dencorr_up_sub11__mean"]
            s11e = kc[f"{pref}__dencorr_up_sub11__err"]
            s12 = kc[f"{pref}__dencorr_up_sub12__mean"]
            s12e = kc[f"{pref}__dencorr_up_sub12__err"]
            s13 = kc[f"{pref}__dencorr_up_sub13__mean"]
            s13e = kc[f"{pref}__dencorr_up_sub13__err"]
            i0_sub = int(np.argmax(s11))
            cell_pos = wrap_2d_real(s_rx, s_ry, i0_sub, L, negate=True)
            deltas = [
                (0, np.array([0.0, 0.0]), s11, s11e),
                (1, np.array([-0.5, -math.sqrt(3.0) / 2.0]), s12, s12e),
                (2, np.array([0.5, -math.sqrt(3.0) / 2.0]), s13, s13e),
            ]
            sx, sy, sv, se, ssub = [], [], [], [], []
            pts_list = []
            for sub_id, delta, arr_m, arr_e in deltas:
                for i in range(len(arr_m)):
                    p = cell_pos[i] + delta
                    if -4.1 <= p[0] <= 4.1 and -3.1 <= p[1] <= 3.1:
                        sx.append(rfix(p[0], 3))
                        sy.append(rfix(p[1], 3))
                        sv.append(rsig(max(float(arr_m[i]) + 1.0, 0.0), 4))
                        se.append(rsig(float(arr_e[i]), 3))
                        ssub.append(sub_id)
                        pts_list.append(p)
            pts_arr = np.array(pts_list)
            bonds: list[list[int]] = []
            for ia in range(len(pts_arr)):
                for ib in range(ia + 1, len(pts_arr)):
                    dist = float(np.linalg.norm(pts_arr[ia] - pts_arr[ib]))
                    if 0.85 < dist < 1.15:
                        bonds.append([ia, ib])
            entry["sublattice"] = {
                "x": sx,
                "y": sy,
                "v": sv,
                "e": se,
                "sub": ssub,
                "bonds": bonds,
            }

        out[key] = entry
    return out


def pack_droplet_scaling(data_dir: pathlib.Path) -> dict[str, Any]:
    """Pack droplet_scaling.csv and droplet_fit_summary.json."""
    csv_path = data_dir / "triangular" / "droplet_scaling.csv"
    fit_path = data_dir / "triangular" / "droplet_fit_summary.json"
    fit_summary = json.loads(fit_path.read_text(encoding="utf-8"))

    ds_names: list[str] = []
    ds_to_idx: dict[str, int] = {}
    rows: list[list[Any]] = []
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            ds = r["dataset"]
            if ds not in ds_to_idx:
                ds_to_idx[ds] = len(ds_names)
                ds_names.append(ds)
            rows.append([
                ds_to_idx[ds],
                int(r["L"]),
                rsig(r["beta"], 4),
                rsig(r["dtau"], 4),
                rsig(r["N"], 5),
                rsig(r["U1"], 4),
                rsig(r["U2"], 4),
                rsig(r["xi"], 4),
                rsig(r["xi_err"], 3),
                rsig(r["n_eff"], 4),
                rsig(r["n_eff_err"], 3),
                rsig(r["IPR"], 4),
                int(float(r["n_samples"])),
            ])
    return {
        "datasets": ds_names,
        "columns": ["ds", "L", "beta", "dtau", "N", "U1", "U2", "xi", "xi_err", "n_eff", "n_eff_err", "IPR", "n_samples"],
        "rows": rows,
        "fit_summary": fit_summary,
    }


def pack_vary_lu(
    npz_path: pathlib.Path,
    *,
    scan_id: str,
    title: str,
    badge: str,
    subtitle: str,
) -> dict[str, Any]:
    """Pack a varyLU NPZ scan (L_list x U1_list)."""
    z = np.load(npz_path)
    obs_specs = [
        ("R_SF_K", "RtKSF_data", "RtKSF_err", "R_SF(K)"),
        ("C_SF", "CrSF_data", "CrSF_err", "C_SF(r_max)"),
        ("R_DW", "RtDW_data", "RtDW_err", "R_DW"),
        ("R_PSF", "RtPSF_data", "RtPSF_err", "R_PSF(Γ)"),
        ("C_PSF", "CrPSF_data", "CrPSF_err", "C_PSF(r_max)"),
        ("C_DW", "CrDW_data", "CrDW_err", "C_DW(r_max)"),
    ]
    obs: dict[str, Any] = {}
    for key, dk, ek, label in obs_specs:
        if dk in z.files:
            obs[key] = {
                "label": label,
                "val": arr_2d(z[dk], 4),
                "err": arr_2d(z[ek], 3) if ek in z.files else None,
            }
    return {
        "id": scan_id,
        "title": title,
        "badge": badge,
        "subtitle": subtitle,
        "L_list": [int(v) for v in z["L_list"]],
        "U1_list": arr_1d(z["U1_list"], 5),
        "obs": obs,
    }


def pack_kag_vary_l(data_dir: pathlib.Path) -> dict[str, Any]:
    """Pack the 3 kagome varyL scans (L=6..48) plus SM Figs. S6–S8 cuts."""
    specs = [
        ("U1_0.001_n20", "kag_varyL_U1_0.001_n20.npz", "U₁=0.001, n=20 (PSF)", "SM Fig. S6a"),
        ("U1_0.1_n2e4", "kag_varyL_U1_0.1_n2e4.npz", "U₁=0.1, n=2×10⁴ (cold-start hysteresis)", "Extended Atlas Only"),
        ("U1_1_n2e3", "kag_varyL_U1_1_n2e3.npz", "U₁=1, n=2×10³ (cold-start hysteresis)", "Extended Atlas Only"),
    ]
    obs_specs = [
        ("R_PSF", "RtPSF_data", "RtPSF_err", "R_PSF(Γ)"),
        ("R_SF_G", "RtGSF_data", "RtGSF_err", "R_SF(Γ)"),
        ("R_SF_K", "RtKSF_data", "RtKSF_err", "R_SF(K)"),
        ("R_C3", "RtC3_data", "RtC3_err", "R_C3"),
        ("C_PSF", "CrPSF_data", "CrPSF_err", "C_PSF(r_max)"),
        ("C_SF", "CrSF_data", "CrSF_err", "C_SF(r_max)"),
        ("C_C3", "CrC3_data", "CrC3_err", "C_C3(r_max)"),
    ]
    vary_l: list[dict[str, Any]] = []
    for sid, fname, label, badge in specs:
        z = np.load(data_dir / "kagome" / fname)
        obs = {}
        for key, dk, ek, olbl in obs_specs:
            if dk in z.files:
                obs[key] = {
                    "label": olbl,
                    "val": arr_1d(z[dk][0], 4),
                    "err": arr_1d(z[ek][0], 3),
                }
        vary_l.append({
            "id": sid,
            "label": label,
            "badge": badge,
            "L_list": [int(v) for v in z["L_list"]],
            "obs": obs,
        })

    # SM Fig. S8(a): U2 < 0 PSF boundary shift at n=2 (L=12, Nbos=432)
    u2_shift: list[dict[str, Any]] = []
    for fname, lbl in [
        ("kag_L12_phase_diagram.npz", "U₂/U₁ = 0"),
        ("kag_L12_U2ratio_0.001.npz", "U₂/U₁ = −10⁻³"),
        ("kag_L12_U2ratio_0.01.npz", "U₂/U₁ = −10⁻²"),
        ("kag_L12_U2ratio_0.1.npz", "U₂/U₁ = −10⁻¹"),
    ]:
        z = np.load(data_dir / "kagome" / fname)
        in2 = int(np.argmin(np.abs(z["Nbos_list"] - 432)))
        u1s = z["U1_list"]
        mask = u1s <= 1.0 + 1e-9
        u2_shift.append({
            "label": lbl,
            "u1": arr_1d(u1s[mask], 5),
            "val": arr_1d(z["RtPSF_data"][in2, mask], 4),
            "err": arr_1d(z["RtPSF_err"][in2, mask], 3),
        })

    # SM Fig. S7(b): Finite-N_b CLS plateau (C_NN and IPR vs n at L=12)
    k_pd = np.load(data_dir / "kagome" / "kag_L12_phase_diagram.npz")
    n_vals = arr_1d(2.0 * k_pd["Nbos_list"] / (3.0 * 144.0), 5)
    u1_grid = k_pd["U1_list"]
    cls_curves: list[dict[str, Any]] = []
    for u1_t in (0.5, 1.0, 10.0, 100.0, 1000.0):
        iu = int(np.argmin(np.abs(u1_grid - u1_t)))
        cls_curves.append({
            "u1": u1_t,
            "label": f"U₁ = {u1_t:g}",
            "cnn": arr_1d(k_pd["C_NN_data"][:, iu], 4),
            "cnn_err": arr_1d(k_pd["C_NN_err"][:, iu], 3),
            "ipr": arr_1d(k_pd["IPR_data"][:, iu], 4),
            "ipr_err": arr_1d(k_pd["IPR_err"][:, iu], 3),
        })

    # SM Fig. S8(b): U1=0.1 cut of kag_n2_U1_U2_L12 (IPR, C_NN, R_PSF vs |U2|/U1)
    k_n2 = np.load(data_dir / "kagome" / "kag_n2_U1_U2_L12.npz")
    r_all = k_n2["abs_U2_over_U1_list"]
    m_pos = r_all > 0
    u1_cut = {
        "ratio": arr_1d(r_all[m_pos], 5),
        "ipr": arr_1d(k_n2["IPR_data"][m_pos, -1], 4),
        "ipr_err": arr_1d(k_n2["IPR_err"][m_pos, -1], 3),
        "cnn": arr_1d(k_n2["C_NN_data"][m_pos, -1], 4),
        "cnn_err": arr_1d(k_n2["C_NN_err"][m_pos, -1], 3),
        "rpsf": arr_1d(k_n2["RtPSF_data"][m_pos, -1], 4),
        "rpsf_err": arr_1d(k_n2["RtPSF_err"][m_pos, -1], 3),
    }

    return {
        "varyL": vary_l,
        "u2_shift": u2_shift,
        "cls_plateau": {"n": n_vals, "curves": cls_curves},
        "u1_01_cut": u1_cut,
    }


def pack_benchmarks(data_dir: pathlib.Path) -> dict[str, Any]:
    """Pack benchmarks/observables.csv into structured ED vs BPQMC suites."""
    csv_path = data_dir / "benchmarks" / "observables.csv"
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    obs_keys = [
        ("kin_norm", "E_kin / L²"),
        ("doubleOcc", "⟨N_dbl⟩ / L² (⟨n_a n_b⟩)"),
        ("squareOcc", "⟨(n_a + n_b)²⟩ / L²"),
        ("SF_K", "S_SF(K)"),
        ("PF_Gamma", "S_PSF(Γ)"),
    ]

    def extract_suite(
        suite_id: str,
        title: str,
        badge: str,
        x_label: str,
        x_log: bool,
        filt_fn,
        x_fn,
    ) -> dict[str, Any]:
        by_nb: dict[str, list[dict[str, Any]]] = {}
        for r in rows:
            if not filt_fn(r):
                continue
            nb = str(int(r["Nbos"]))
            by_nb.setdefault(nb, []).append(r)
        series: dict[str, Any] = {}
        for nb in sorted(by_nb.keys(), key=int):
            sub = sorted(by_nb[nb], key=x_fn)
            rec: dict[str, Any] = {"x": [rsig(x_fn(r), 5) for r in sub]}
            for ok, _ in obs_keys:
                rec[ok] = {
                    "ed": [rsig(r[f"ed_{ok}"], 5) for r in sub],
                    "qmc": [rsig(r[f"qmc_{ok}"], 5) for r in sub],
                    "err": [rsig(r[f"qmc_{ok}_err"], 3) for r in sub],
                }
            series[nb] = rec
        return {
            "id": suite_id,
            "title": title,
            "badge": badge,
            "x_label": x_label,
            "x_log": x_log,
            "series": series,
        }

    suites = [
        extract_suite(
            "tri_L3_U1",
            "Triangular L=3 (U₁ scan, U₂=0, 2θ=128)",
            "SM Fig. S1a,b",
            "U₁ / t",
            True,
            lambda r: r["lattice"] == "triangular" and int(r["L"]) == 3 and float(r["U1"]) > 0,
            lambda r: float(r["U1"]),
        ),
        extract_suite(
            "tri_L2_U1",
            "Triangular L=2 (U₁ scan, U₂=0, 2θ=32)",
            "Extended Atlas Only",
            "U₁ / t",
            False,
            lambda r: r["lattice"] == "triangular" and int(r["L"]) == 2,
            lambda r: float(r["U1"]),
        ),
        extract_suite(
            "kag_L2_U1",
            "Kagome L=2 (U₁ scan, U₂=0, 2θ=256)",
            "SM Fig. S1c",
            "U₁ / t",
            False,
            lambda r: r["lattice"] == "kagome" and int(r["L"]) == 2 and abs(float(r["U2"])) < 1e-12 and float(r["beta"]) == 256.0,
            lambda r: float(r["U1"]),
        ),
        extract_suite(
            "kag_L2_U2",
            "Kagome L=2 (|U₂| scan, U₁=0, 2θ=128)",
            "SM Fig. S1d",
            "|U₂| / t",
            False,
            lambda r: r["lattice"] == "kagome" and int(r["L"]) == 2 and abs(float(r["U1"])) < 1e-12 and float(r["beta"]) == 128.0,
            lambda r: -float(r["U2"]),
        ),
    ]
    return {
        "obs_meta": [{"key": k, "label": lbl} for k, lbl in obs_keys],
        "suites": suites,
    }


def collect_atlas_payload(repo_root: pathlib.Path) -> dict[str, Any]:
    """Assemble the complete compact JSON payload for note/atlas.html."""
    data_dir = repo_root / "reproducibility" / "data"
    manifest = json.loads((data_dir / "manifest.json").read_text(encoding="utf-8"))
    project_state = parse_project_state(repo_root / "research" / "PROJECT_STATE.md")
    catalog = build_dataset_catalog(data_dir, manifest)

    tri_pd = [
        pack_phase_diagram(
            data_dir / "triangular" / "tri_L36_phase_diagram.npz",
            ds_id="tri_L36_U1_n",
            title="Triangular L=36: U₁–n Phase Diagram (U₂ = 0)",
            badge="Main Fig. 1a",
            lattice="triangular",
            L=36,
            x_mode="n",
            x_label="Total filling n = N_tot / L²",
            y_label="U₁ / t",
            fixed_desc="L = 36 (1296 sites), U₂ = 0, β = 32, Δτ = 0.01",
            u2_ratio=0.0,
        ),
        pack_phase_diagram(
            data_dir / "triangular" / "tri_n2_U1_U2_L36.npz",
            ds_id="tri_L36_U1_U2",
            title="Triangular L=36: U₁–|U₂|/U₁ Phase Diagram (n = 2)",
            badge="Main Fig. 1b",
            lattice="triangular",
            L=36,
            x_mode="u2ratio",
            x_label="|U₂| / U₁",
            y_label="U₁ / t",
            fixed_desc="L = 36 (1296 sites), fixed filling n = 2 (N_b = 1296)",
        ),
        pack_phase_diagram(
            data_dir / "triangular" / "tri_n2_U1_U2_L18.npz",
            ds_id="tri_L18_U1_U2",
            title="Triangular L=18: U₁–|U₂|/U₁ Phase Diagram (n = 2)",
            badge="Extended Atlas Only",
            lattice="triangular",
            L=18,
            x_mode="u2ratio",
            x_label="|U₂| / U₁",
            y_label="U₁ / t",
            fixed_desc="L = 18 (324 sites), fixed filling n = 2 (N_b = 324)",
        ),
    ]

    tri_scans = [
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n2_b512.npz",
            scan_id="tri_varyLU_n2_b512",
            title="tri_varyLU_n2_b512 (2θ=512, Δτ=0.05, L=12..48, 22 fine U₁ pts)",
            badge="Main Fig. 1e",
            subtitle="Fine finite-size crossover at n = 2, U₂ = 0, 2θ = 512, Δτ = 0.05",
        ),
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n2.npz",
            scan_id="tri_varyLU_n2",
            title="tri_varyLU_n2 (β=32 / 2θ=256, L=12..60)",
            badge="Extended Atlas Only",
            subtitle="Finite-size scan at n = 2, U₂ = 0 up to L = 60",
        ),
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n2_b1024.npz",
            scan_id="tri_varyLU_n2_b1024",
            title="tri_varyLU_n2_b1024 (2θ=1024, L=12..42)",
            badge="SM Fig. S2c",
            subtitle="Long projection-time check (2θ = 1024) at n = 2, U₂ = 0",
        ),
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n1over18.npz",
            scan_id="tri_varyLU_n1over18",
            title="tri_varyLU_n1over18 (n = 1/18, L=12..42)",
            badge="Extended Atlas Only",
            subtitle="Dilute filling n = 1/18 finite-size scan at U₂ = 0",
        ),
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n8.npz",
            scan_id="tri_varyLU_n8",
            title="tri_varyLU_n8 (n = 8, L=12..42)",
            badge="Extended Atlas Only",
            subtitle="High filling n = 8 finite-size scan at U₂ = 0",
        ),
        pack_vary_lu(
            data_dir / "triangular" / "tri_varyLU_n16.npz",
            scan_id="tri_varyLU_n16",
            title="tri_varyLU_n16 (n = 16, L=12..36)",
            badge="Extended Atlas Only",
            subtitle="Higher filling n = 16 finite-size scan at U₂ = 0",
        ),
    ]

    kag_pd = [
        pack_phase_diagram(
            data_dir / "kagome" / "kag_L12_phase_diagram.npz",
            ds_id="kag_L12_U1_n",
            title="Kagome L=12: U₁–n Phase Diagram (U₂ = 0)",
            badge="Main Fig. 2a",
            lattice="kagome",
            L=12,
            x_mode="n",
            x_label="Total filling n = N_tot / (3L²)",
            y_label="U₁ / t",
            fixed_desc="L = 12 (432 sites), U₂ = 0, 2θ = 1024, Δτ = 0.1",
            u2_ratio=0.0,
        ),
        pack_phase_diagram(
            data_dir / "kagome" / "kag_n2_U1_U2_L12.npz",
            ds_id="kag_L12_U1_U2",
            title="Kagome L=12: U₁–|U₂|/U₁ Phase Diagram (n = 2)",
            badge="Main Fig. 2b",
            lattice="kagome",
            L=12,
            x_mode="u2ratio",
            x_label="|U₂| / U₁",
            y_label="U₁ / t",
            fixed_desc="L = 12 (432 sites), fixed filling n = 2 (N_b = 432)",
        ),
        pack_phase_diagram(
            data_dir / "kagome" / "kag_L12_U2ratio_0.001.npz",
            ds_id="kag_L12_U2r_0.001",
            title="Kagome L=12: U₁–n at |U₂|/U₁ = 0.001",
            badge="SM Fig. S8a / Extended",
            lattice="kagome",
            L=12,
            x_mode="n",
            x_label="Total filling n = N_tot / (3L²)",
            y_label="U₁ / t",
            fixed_desc="L = 12 (432 sites), U₂ = −0.001 U₁",
            u2_ratio=0.001,
        ),
        pack_phase_diagram(
            data_dir / "kagome" / "kag_L12_U2ratio_0.01.npz",
            ds_id="kag_L12_U2r_0.01",
            title="Kagome L=12: U₁–n at |U₂|/U₁ = 0.01",
            badge="SM Fig. S8a / Extended",
            lattice="kagome",
            L=12,
            x_mode="n",
            x_label="Total filling n = N_tot / (3L²)",
            y_label="U₁ / t",
            fixed_desc="L = 12 (432 sites), U₂ = −0.01 U₁",
            u2_ratio=0.01,
        ),
        pack_phase_diagram(
            data_dir / "kagome" / "kag_L12_U2ratio_0.1.npz",
            ds_id="kag_L12_U2r_0.1",
            title="Kagome L=12: U₁–n at |U₂|/U₁ = 0.1",
            badge="SM Fig. S8a / Extended",
            lattice="kagome",
            L=12,
            x_mode="n",
            x_label="Total filling n = N_tot / (3L²)",
            y_label="U₁ / t",
            fixed_desc="L = 12 (432 sites), U₂ = −0.1 U₁",
            u2_ratio=0.1,
        ),
    ]

    kag_vary_lu = [
        pack_vary_lu(
            data_dir / "kagome" / "kag_varyLU_n2.npz",
            scan_id="kag_varyLU_n2",
            title="kag_varyLU_n2 (n = 2, L=6..36, U₂ = 0)",
            badge="Main Fig. 2e",
            subtitle="Kagome PSF-to-Hexagonal boundary finite-size scaling at n = 2",
        ),
        pack_vary_lu(
            data_dir / "kagome" / "kag_varyLU_n2_fine.npz",
            scan_id="kag_varyLU_n2_fine",
            title="kag_varyLU_n2_fine (n = 2 fine grid, L=6..24, 15 U₁ pts)",
            badge="Extended Atlas Only",
            subtitle="Dense U₁ grid near the n = 2 PSF transition boundary",
        ),
        pack_vary_lu(
            data_dir / "kagome" / "kag_varyLU_n1over18.npz",
            scan_id="kag_varyLU_n1over18",
            title="kag_varyLU_n1over18 (dilute n = 1/18, L=6..36)",
            badge="SM Fig. S6b",
            subtitle="Dilute filling n = 1/18 finite-size scaling at U₂ = 0 (L≥12 in publication)",
        ),
        pack_vary_lu(
            data_dir / "kagome" / "kag_varyLU_n1over9.npz",
            scan_id="kag_varyLU_n1over9",
            title="kag_varyLU_n1over9 (dilute n = 1/9, L=6..36)",
            badge="Extended Atlas Only",
            subtitle="Dilute filling n = 1/9 finite-size scaling at U₂ = 0",
        ),
    ]

    return {
        "meta": {
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "schema_version": manifest.get("schema_version", "bpqmc_paper_data_v1"),
            "n_datasets": len(catalog),
            "provenance_updates": manifest.get("provenance_updates", []),
        },
        "overview": {
            "catalog": catalog,
            "project_state": project_state,
        },
        "tri_pd": tri_pd,
        "tri_snap": pack_triangular_snapshots(data_dir / "triangular" / "tri_corr_snapshots.npz"),
        "droplet": pack_droplet_scaling(data_dir),
        "tri_scans": tri_scans,
        "kag_pd": kag_pd,
        "kag_snap": pack_kagome_snapshots(data_dir / "kagome" / "kag_corr_snapshots.npz"),
        "kag_vary_lu": kag_vary_lu,
        "kag_diag": pack_kag_vary_l(data_dir),
        "benchmarks": pack_benchmarks(data_dir),
    }


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>BPQMC Numerical Physics Atlas — Interactive Collaborator Dashboard</title>
<style>
:root {
  --bg: #f6f8fb;
  --surface: #ffffff;
  --surface-alt: #f1f5f9;
  --border: #dbe3ee;
  --border-strong: #c2cfdf;
  --text: #0f172a;
  --text-muted: #475569;
  --text-soft: #64748b;
  --accent: #1d4ed8;
  --accent-soft: #eff6ff;
  --accent-border: #bfdbfe;
  --teal: #0f766e;
  --amber: #b45309;
  --crimson: #b91c1c;
  --purple: #6d28d9;
  --shadow: 0 1px 3px rgba(15, 23, 42, 0.06), 0 1px 2px rgba(15, 23, 42, 0.04);
  --radius: 10px;
  --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", monospace;
  --sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
}
* { box-sizing: border-box; }
html, body {
  margin: 0;
  padding: 0;
  background: var(--bg);
  color: var(--text);
  font-family: var(--sans);
  font-size: 14px;
  line-height: 1.5;
  -webkit-font-smoothing: antialiased;
}
header.topbar {
  background: linear-gradient(135deg, #0f172a 0%, #1e293b 55%, #1e3a5f 100%);
  color: #f8fafc;
  padding: 18px 24px 14px;
  border-bottom: 1px solid #334155;
}
.topbar-inner {
  max-width: 1440px;
  margin: 0 auto;
}
.title-row {
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  justify-content: space-between;
  gap: 12px;
}
.title-row h1 {
  margin: 0;
  font-size: 20px;
  font-weight: 700;
  letter-spacing: -0.01em;
}
.title-row .subtitle {
  font-size: 12.5px;
  color: #cbd5e1;
}
.ham-bar {
  margin-top: 8px;
  padding: 8px 12px;
  background: rgba(15, 23, 42, 0.45);
  border: 1px solid rgba(148, 163, 184, 0.28);
  border-radius: 7px;
  font-family: var(--mono);
  font-size: 12.2px;
  color: #e2e8f0;
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  gap: 8px;
}
.ham-bar .conv {
  color: #93c5fd;
}
nav.tab-bar {
  background: var(--surface);
  border-bottom: 1px solid var(--border);
  position: sticky;
  top: 0;
  z-index: 40;
  box-shadow: 0 2px 6px rgba(15, 23, 42, 0.04);
}
.tab-bar-inner {
  max-width: 1440px;
  margin: 0 auto;
  padding: 8px 24px;
  display: flex;
  flex-wrap: wrap;
  gap: 8px;
  align-items: center;
  justify-content: space-between;
}
.tab-group {
  display: flex;
  flex-wrap: wrap;
  gap: 6px;
}
.tab-btn {
  appearance: none;
  border: 1px solid transparent;
  background: transparent;
  color: var(--text-muted);
  font-family: var(--sans);
  font-size: 13.5px;
  font-weight: 600;
  padding: 7px 14px;
  border-radius: 999px;
  cursor: pointer;
  transition: all 0.14s ease;
}
.tab-btn:hover {
  background: var(--surface-alt);
  color: var(--text);
}
.tab-btn.active {
  background: var(--accent);
  color: #ffffff;
  box-shadow: 0 1px 3px rgba(29, 78, 216, 0.3);
}
.offline-pill {
  font-size: 11.5px;
  color: var(--teal);
  background: #f0fdfa;
  border: 1px solid #99f6e4;
  padding: 3px 10px;
  border-radius: 999px;
  font-weight: 600;
}
main.container {
  max-width: 1440px;
  margin: 0 auto;
  padding: 18px 24px 48px;
}
.tab-panel { display: none; }
.tab-panel.active { display: block; }

/* Cards & Grid */
.card {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  box-shadow: var(--shadow);
  padding: 16px 18px;
  margin-bottom: 18px;
}
.card-head {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  margin-bottom: 12px;
  padding-bottom: 10px;
  border-bottom: 1px solid var(--surface-alt);
}
.card-title {
  margin: 0;
  font-size: 15.5px;
  font-weight: 700;
  color: var(--text);
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 8px;
}
.card-desc {
  margin: 2px 0 0;
  font-size: 12.5px;
  color: var(--text-muted);
}
.kpi-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(210px, 1fr));
  gap: 12px;
  margin-bottom: 18px;
}
.kpi {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  padding: 14px 16px;
  box-shadow: var(--shadow);
}
.kpi-label {
  font-size: 11.5px;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--text-soft);
  font-weight: 600;
}
.kpi-val {
  font-size: 24px;
  font-weight: 800;
  color: var(--text);
  margin: 4px 0 2px;
  letter-spacing: -0.02em;
}
.kpi-sub {
  font-size: 12px;
  color: var(--text-muted);
}

/* Badges */
.badge {
  display: inline-block;
  font-size: 11px;
  font-weight: 700;
  padding: 2px 8px;
  border-radius: 999px;
  white-space: nowrap;
  border: 1px solid transparent;
}
.badge-main { background: #dbeafe; color: #1e40af; border-color: #93c5fd; }
.badge-sm { background: #ede9fe; color: #5b21b6; border-color: #c4b5fd; }
.badge-atlas { background: #f1f5f9; color: #475569; border-color: #cbd5e1; }
.badge-harvested { background: #dcfce7; color: #166534; border-color: #86efac; }
.badge-running { background: #fef3c7; color: #92400e; border-color: #fcd34d; }
.badge-queued { background: #e0f2fe; color: #075985; border-color: #7dd3fc; }

/* Controls */
.controls {
  display: flex;
  flex-wrap: wrap;
  gap: 10px 14px;
  align-items: center;
  margin-bottom: 12px;
  padding: 10px 12px;
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-radius: 8px;
}
.ctrl-group {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 6px;
}
.ctrl-label {
  font-size: 12px;
  font-weight: 700;
  color: var(--text-muted);
  margin-right: 2px;
}
select.ctrl-select, input.ctrl-input {
  font-family: var(--sans);
  font-size: 12.8px;
  padding: 5px 10px;
  border: 1px solid var(--border-strong);
  border-radius: 6px;
  background: var(--surface);
  color: var(--text);
  outline: none;
}
select.ctrl-select:focus, input.ctrl-input:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px rgba(29, 78, 216, 0.12);
}
.pill-btn {
  appearance: none;
  border: 1px solid var(--border-strong);
  background: var(--surface);
  color: var(--text-muted);
  font-family: var(--sans);
  font-size: 12px;
  font-weight: 600;
  padding: 4px 10px;
  border-radius: 999px;
  cursor: pointer;
  transition: all 0.12s ease;
}
.pill-btn:hover:not(:disabled) {
  border-color: var(--accent);
  color: var(--accent);
}
.pill-btn.active {
  background: var(--accent);
  border-color: var(--accent);
  color: #ffffff;
}
.pill-btn:disabled {
  opacity: 0.38;
  cursor: not-allowed;
}
.check-pill {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  font-size: 12px;
  font-weight: 600;
  padding: 3px 8px;
  border-radius: 6px;
  background: var(--surface);
  border: 1px solid var(--border);
  cursor: pointer;
  user-select: none;
}
.check-pill input { margin: 0; accent-color: var(--accent); cursor: pointer; }
.swatch {
  display: inline-block;
  width: 9px;
  height: 9px;
  border-radius: 2px;
}
.mini-btn {
  appearance: none;
  border: 1px solid var(--border-strong);
  background: var(--surface);
  color: var(--text-muted);
  font-size: 11px;
  font-weight: 600;
  padding: 2px 7px;
  border-radius: 5px;
  cursor: pointer;
}
.mini-btn:hover { background: var(--accent-soft); color: var(--accent); border-color: var(--accent-border); }

/* Layout splits */
.pd-layout {
  display: grid;
  grid-template-columns: minmax(0, 1fr) 310px;
  gap: 16px;
  align-items: start;
}
.two-col {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 16px;
}
.three-col {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 14px;
}
@media (max-width: 1020px) {
  .pd-layout, .two-col, .three-col { grid-template-columns: 1fr; }
}

.canvas-box {
  position: relative;
  width: 100%;
  background: #ffffff;
  border: 1px solid var(--border);
  border-radius: 8px;
  overflow: hidden;
}
.canvas-box canvas {
  display: block;
  width: 100%;
  height: 100%;
}
.panel-caption {
  font-size: 12px;
  color: var(--text-muted);
  margin: 6px 2px 0;
  display: flex;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 6px;
}

/* Inspector side card */
.inspector {
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 12px 14px;
  font-size: 12.5px;
}
.inspector h4 {
  margin: 0 0 6px;
  font-size: 13px;
  color: var(--text);
  display: flex;
  justify-content: space-between;
  align-items: center;
}
.inspector .coords {
  font-family: var(--mono);
  font-size: 12px;
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 6px;
  padding: 6px 8px;
  margin-bottom: 8px;
  color: var(--text);
}
.inspector table {
  width: 100%;
  border-collapse: collapse;
  font-size: 12px;
}
.inspector td {
  padding: 3px 4px;
  border-bottom: 1px solid #e2e8f0;
}
.inspector td.num {
  font-family: var(--mono);
  text-align: right;
  font-weight: 600;
}
.inspector tr.hl {
  background: #dbeafe;
}

/* Tables */
.table-wrap {
  overflow-x: auto;
  border: 1px solid var(--border);
  border-radius: 8px;
}
table.data-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 12.5px;
  background: var(--surface);
}
table.data-table th {
  text-align: left;
  background: var(--surface-alt);
  color: var(--text-muted);
  font-weight: 700;
  padding: 8px 10px;
  border-bottom: 1px solid var(--border);
  white-space: nowrap;
}
table.data-table td {
  padding: 7px 10px;
  border-bottom: 1px solid #eef2f7;
  vertical-align: top;
}
table.data-table tr:last-child td { border-bottom: none; }
table.data-table tr:hover td { background: #f8fafc; }
.mono { font-family: var(--mono); font-size: 12px; }

/* Collapsible Details */
details.atlas-details {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  box-shadow: var(--shadow);
  margin-bottom: 18px;
  overflow: hidden;
}
details.atlas-details > summary {
  padding: 13px 18px;
  cursor: pointer;
  font-weight: 700;
  font-size: 14.5px;
  color: var(--text);
  background: linear-gradient(180deg, #ffffff 0%, #f8fafc 100%);
  border-bottom: 1px solid transparent;
  list-style: none;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  user-select: none;
}
details.atlas-details > summary::-webkit-details-marker { display: none; }
details.atlas-details > summary::before {
  content: "▸";
  display: inline-block;
  margin-right: 8px;
  color: var(--accent);
  transition: transform 0.15s ease;
}
details.atlas-details[open] > summary {
  border-bottom-color: var(--border);
}
details.atlas-details[open] > summary::before {
  transform: rotate(90deg);
}
.details-body {
  padding: 16px 18px;
}

/* Fit readout bar */
.fit-banner {
  display: flex;
  flex-wrap: wrap;
  gap: 12px 20px;
  align-items: center;
  padding: 10px 14px;
  background: #f0f9ff;
  border: 1px solid #bae6fd;
  border-radius: 8px;
  margin-bottom: 12px;
  font-size: 12.8px;
}
.fit-stat {
  font-family: var(--mono);
  font-weight: 700;
  color: #0c4a6e;
}
.callout {
  padding: 10px 13px;
  border-radius: 7px;
  background: #fffbeb;
  border: 1px solid #fde68a;
  color: #78350f;
  font-size: 12.5px;
  margin-bottom: 12px;
}

/* Floating Tooltip */
#tooltip {
  position: fixed;
  pointer-events: none;
  z-index: 9999;
  display: none;
  max-width: 320px;
  background: rgba(15, 23, 42, 0.94);
  color: #f8fafc;
  padding: 8px 11px;
  border-radius: 7px;
  font-size: 12px;
  line-height: 1.45;
  box-shadow: 0 8px 20px rgba(15, 23, 42, 0.25);
  border: 1px solid rgba(148, 163, 184, 0.35);
}
#tooltip .tt-title {
  font-weight: 700;
  color: #93c5fd;
  margin-bottom: 3px;
}
#tooltip .tt-row {
  font-family: var(--mono);
  font-size: 11.5px;
}
footer.atlas-footer {
  max-width: 1440px;
  margin: 0 auto;
  padding: 0 24px 36px;
}
</style>
</head>
<body>

<header class="topbar">
  <div class="topbar-inner">
    <div class="title-row">
      <h1>BPQMC Numerical Physics Atlas</h1>
      <div class="subtitle" id="hdr-meta">Collaborator Interactive Dashboard · Sign-Problem-Free Bosonic Projector QMC</div>
    </div>
    <div class="ham-bar">
      <span>Ĥ = t ∑<sub>⟨ij⟩</sub>(a<sub>i</sub><sup>†</sup>a<sub>j</sub> + b<sub>i</sub><sup>†</sup>b<sub>j</sub> + h.c.) + U<sub>1</sub> ∑<sub>i</sub>(n<sub>a,i</sub> − n<sub>b,i</sub>)<sup>2</sup> + U<sub>2</sub> ∑<sub>i</sub>(n<sub>a,i</sub> + n<sub>b,i</sub>)<sup>2</sup></span>
      <span class="conv">Canonical: t = 1 &gt; 0 · U₁ ≥ 0 · U₂ ≤ 0 · N<sub>tot</sub> = 2N<sub>b</sub></span>
    </div>
  </div>
</header>

<nav class="tab-bar">
  <div class="tab-bar-inner">
    <div class="tab-group" id="main-tabs">
      <button class="tab-btn active" data-tab="overview">Overview &amp; Dataset Matrix</button>
      <button class="tab-btn" data-tab="triangular">Triangular Lattice</button>
      <button class="tab-btn" data-tab="kagome">Kagome Lattice</button>
      <button class="tab-btn" data-tab="benchmarks">ED Benchmarks &amp; Reference</button>
    </div>
    <span class="offline-pill">100% Standalone Offline HTML</span>
  </div>
</nav>

<main class="container">

<!-- ==================== TAB 1: OVERVIEW ==================== -->
<section class="tab-panel active" id="tab-overview">
  <div class="kpi-grid" id="overview-kpis"></div>

  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Active Data Campaigns &amp; Provenance Ledger <span class="badge badge-main">PROJECT_STATE.md</span></h2>
        <p class="card-desc">Live harvest status of supplementary multi-replica HPC campaigns (REQ-*) and curated provenance patches.</p>
      </div>
    </div>
    <div class="table-wrap" style="margin-bottom:14px;">
      <table class="data-table" id="req-table">
        <thead><tr><th>Request ID</th><th>Target</th><th>Description</th><th>Status</th></tr></thead>
        <tbody></tbody>
      </table>
    </div>
    <details class="atlas-details" style="margin-bottom:0; box-shadow:none;">
      <summary>Figure-to-Dataset-to-Claim Matrix &amp; Provenance Patch History</summary>
      <div class="details-body">
        <div class="table-wrap" style="margin-bottom:14px;">
          <table class="data-table" id="fig-table">
            <thead><tr><th>Figure</th><th>PDF File</th><th>Source Datasets</th><th>Physical Claim &amp; Data Status</th></tr></thead>
            <tbody></tbody>
          </table>
        </div>
        <div id="prov-list" style="font-size:12.5px; color:var(--text-muted);"></div>
      </div>
    </details>
  </div>

  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Complete Curated Dataset Matrix (<span id="ds-count">32</span> datasets in <code>reproducibility/data/</code>)</h2>
        <p class="card-desc">Every curated numerical archive mapped to Main Text, Supplemental Material, or Extended Atlas status. Click "Open" to jump straight to its interactive explorer.</p>
      </div>
      <div class="ctrl-group">
        <select class="ctrl-select" id="cat-filter">
          <option value="all">All Categories</option>
          <option value="Triangular">Triangular</option>
          <option value="Kagome">Kagome</option>
          <option value="Benchmarks">Benchmarks</option>
        </select>
        <select class="ctrl-select" id="status-filter">
          <option value="all">All Statuses</option>
          <option value="main">Main Text Figs</option>
          <option value="sm">SM Figs</option>
          <option value="atlas">Extended Atlas Only</option>
        </select>
        <input class="ctrl-input" id="ds-search" type="search" placeholder="Filter filename or description...">
      </div>
    </div>
    <div class="table-wrap">
      <table class="data-table" id="dataset-table">
        <thead>
          <tr><th>Dataset Path</th><th>Domain</th><th>Paper / Atlas Mapping</th><th>Dimensions</th><th>Size</th><th>Description</th><th>View</th></tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </div>
</section>

<!-- ==================== TAB 2: TRIANGULAR ==================== -->
<section class="tab-panel" id="tab-triangular">
  <!-- A. Phase Diagram Explorer -->
  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Interactive Triangular Phase Diagram Explorer <span id="tri-pd-badge" class="badge badge-main">Main Fig. 1a</span></h2>
        <p class="card-desc" id="tri-pd-desc">Switch dataset and observable below; hover any grid cell for exact mean ± err across all observables, or click a cell to pin it.</p>
      </div>
    </div>
    <div class="controls">
      <div class="ctrl-group">
        <span class="ctrl-label">Dataset:</span>
        <select class="ctrl-select" id="tri-pd-ds"></select>
      </div>
      <div class="ctrl-group" id="tri-pd-obs-btns"></div>
      <div class="ctrl-group">
        <span class="ctrl-label">Scale:</span>
        <select class="ctrl-select" id="tri-pd-scale">
          <option value="auto">Default</option>
          <option value="linear">Linear</option>
          <option value="log">Log₁₀</option>
        </select>
        <label class="check-pill"><input type="checkbox" id="tri-pd-labels" checked> Regime labels</label>
        <label class="check-pill" id="tri-pd-zero-wrap" style="display:none;"><input type="checkbox" id="tri-pd-zero" checked> Show U₂=0 strip</label>
      </div>
    </div>
    <div class="pd-layout">
      <div>
        <div class="canvas-box" style="height:430px;"><canvas id="tri-pd-canvas"></canvas></div>
        <div class="panel-caption" id="tri-pd-caption"></div>
      </div>
      <div class="inspector" id="tri-pd-inspector">
        <h4>Cell Inspector <button class="mini-btn" id="tri-pd-unpin" style="display:none;">Unpin</button></h4>
        <div class="coords" id="tri-pd-coords">Hover over the heatmap to inspect cell values.</div>
        <table><tbody id="tri-pd-ins-rows"></tbody></table>
      </div>
    </div>
  </div>

  <!-- B. 2D & 1D Snapshot Comparator -->
  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">2D Real-Space &amp; Momentum-Space Snapshot Comparator <span class="badge badge-main">tri_corr_snapshots.npz</span></h2>
        <p class="card-desc">Side-by-side comparison of <strong>Uniform SF (L=36, n=1, U₁=0.05)</strong> vs. <strong>Superfluid Droplet (L=36, n=32, U₁=5)</strong> across real-space correlations, 1st Brillouin-zone structure factors, and 1D cuts.</p>
      </div>
    </div>
    <div class="controls">
      <div class="ctrl-group" id="tri-snap-mode-btns">
        <button class="pill-btn active" data-mode="sf_r">1. 2D Single-Particle C_SF(r) [120° signs]</button>
        <button class="pill-btn" data-mode="nn_r">2. 2D Total-Density ⟨n_r n_0⟩/n²</button>
        <button class="pill-btn" data-mode="sf_k">3. 2D Momentum S_SF(k) [1st BZ]</button>
        <button class="pill-btn" data-mode="sn_k">4. 2D Momentum S_n(k) [1st BZ]</button>
        <button class="pill-btn" data-mode="1d">5. 1D Radial C_SF(r) &amp; BZ Path M→Γ→K→M</button>
      </div>
      <div class="ctrl-group" id="tri-snap-extra">
        <label class="check-pill" id="tri-snap-log-wrap"><input type="checkbox" id="tri-snap-log"> Log color / Y scale</label>
        <label class="check-pill" id="tri-snap-1d-obs-wrap" style="display:none;">
          <select class="ctrl-select" id="tri-snap-1d-sel" style="border:none;padding:0;background:transparent;font-size:12px;font-weight:600;">
            <option value="sf">1D: C_SF(r) &amp; S_SF(k)</option>
            <option value="nn">1D: ⟨n_r n_0⟩/n² &amp; S_n(k)</option>
          </select>
        </label>
      </div>
    </div>
    <div class="two-col">
      <div>
        <div style="font-weight:700; font-size:13px; margin-bottom:6px; display:flex; justify-content:space-between; align-items:center;">
          <span id="tri-snap-left-title">Uniform SF (L=36, n=1, U₁=0.05)</span>
          <span class="badge badge-sm" id="tri-snap-left-badge">SM Fig. S2b / Fig. 1d</span>
        </div>
        <div class="canvas-box" style="height:385px;"><canvas id="tri-snap-left"></canvas></div>
        <div class="panel-caption" id="tri-snap-left-cap"></div>
      </div>
      <div>
        <div style="font-weight:700; font-size:13px; margin-bottom:6px; display:flex; justify-content:space-between; align-items:center;">
          <span id="tri-snap-right-title">Superfluid Droplet (L=36, n=32, U₁=5)</span>
          <span class="badge badge-main" id="tri-snap-right-badge">Main Fig. 1c,d / SM Fig. S3a</span>
        </div>
        <div class="canvas-box" style="height:385px;"><canvas id="tri-snap-right"></canvas></div>
        <div class="panel-caption" id="tri-snap-right-cap"></div>
      </div>
    </div>
  </div>

  <!-- C. Droplet Power-Law Scaling Workbench -->
  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Droplet Power-Law Scaling Workbench <span class="badge badge-main">droplet_scaling.csv</span> <span class="badge badge-sm">SM Figs. S3–S4</span></h2>
        <p class="card-desc">Interactive Bogoliubov zero-point confinement scaling ξ ∝ (t/U₁)<sup>1/6</sup> N<sub>tot</sub><sup>1/6</sup> and compressibility n<sub>eff</sub> ∝ (U₁/t)<sup>1/3</sup> N<sub>tot</sub><sup>2/3</sup> across all 1,008 curated data points with live log-log OLS exponent fit.</p>
      </div>
    </div>
    <div class="controls">
      <div class="ctrl-group" id="drop-view-btns">
        <button class="pill-btn active" data-view="xi_collapse">Rescaled ξ·(U₁/t)<sup>1/6</sup> vs N<sub>tot</sub></button>
        <button class="pill-btn" data-view="xi_raw">Raw Diameter ξ vs N<sub>tot</sub></button>
        <button class="pill-btn" data-view="neff_collapse">Compressibility n<sub>eff</sub>·(U₁/t)<sup>−1/3</sup></button>
        <button class="pill-btn" data-view="neff_raw">Raw Internal Density n<sub>eff</sub></button>
        <button class="pill-btn" data-view="u2_collapse">Attractive U₂ = −10⁻³ U₁ Collapse (L=18)</button>
      </div>
    </div>
    <div class="controls" style="background:#ffffff;">
      <div class="ctrl-group">
        <span class="ctrl-label">Preset:</span>
        <select class="ctrl-select" id="drop-preset">
          <option value="main_fig1e">Joint Collapse (U₁=5,10,50,100; 10³≤N≤1.2×10⁵, ξ&lt;0.45L)</option>
          <option value="l21_strong">Strong-Coupling Converged L=21 U₁=50..100 [Main Fig. 1f / SM Fig. S3c]</option>
          <option value="l21_b256">L=21 2θ=256 Δτ=0.001 U₁=1..1000</option>
          <option value="multi_l">Multi-L Size Independence L=30..60 at U₁=5,10 [SM Fig. S3b]</option>
          <option value="l30_dt001">L=30 Δτ=0.001 U₁=50,100</option>
          <option value="unfiltered">Unfiltered Raw All-L Overlay [Diagnostic: unconverged L=54,60 &amp; box-saturated weak-U₁ scatter]</option>
        </select>
        <label class="check-pill"><input type="checkbox" id="drop-boxfilter" checked> Exclude box-saturated (ξ ≥ 0.45L)</label>
        <label class="check-pill"><input type="checkbox" id="drop-show-theory" checked> Analytical slope (1/6 or 2/3)</label>
      </div>
    </div>
    <div class="controls" style="background:#f8fafc; padding:8px 12px;">
      <div class="ctrl-group" style="width:100%;">
        <span class="ctrl-label">U₁:</span>
        <button class="mini-btn" id="drop-u1-all">All</button>
        <button class="mini-btn" id="drop-u1-none">None</button>
        <div class="ctrl-group" id="drop-u1-checks"></div>
      </div>
      <div class="ctrl-group" style="width:100%;">
        <span class="ctrl-label">L:</span>
        <button class="mini-btn" id="drop-l-all">All</button>
        <button class="mini-btn" id="drop-l-none">None</button>
        <div class="ctrl-group" id="drop-l-checks"></div>
      </div>
    </div>
    <div class="fit-banner" id="drop-fit-banner"></div>
    <div class="canvas-box" style="height:400px;"><canvas id="drop-canvas"></canvas></div>
    <div class="panel-caption" id="drop-caption"></div>
  </div>

  <!-- D. Collapsible Parameter & Finite-Size Crossover Scans -->
  <details class="atlas-details" id="tri-scans-details">
    <summary>
      <span>Triangular Parameter &amp; Finite-Size Crossover Scans (6 varyLU datasets: n = 1/18, 2 [2θ=256/512/1024], 8, 16)</span>
      <span class="badge badge-main">Main Fig. 1e</span> <span class="badge badge-sm">SM Fig. S2c</span>
    </summary>
    <div class="details-body">
      <div class="controls">
        <div class="ctrl-group">
          <span class="ctrl-label">Dataset:</span>
          <select class="ctrl-select" id="tri-scan-ds"></select>
        </div>
        <div class="ctrl-group" id="tri-scan-obs-btns"></div>
        <div class="ctrl-group">
          <label class="check-pill"><input type="checkbox" id="tri-scan-xlog" checked> Log U₁ axis</label>
          <label class="check-pill"><input type="checkbox" id="tri-scan-ref" checked> Show 0.5 guide</label>
        </div>
      </div>
      <div class="controls" style="background:#ffffff;">
        <span class="ctrl-label">Lattice sizes L:</span>
        <button class="mini-btn" id="tri-scan-l-all">All</button>
        <button class="mini-btn" id="tri-scan-l-none">None</button>
        <div class="ctrl-group" id="tri-scan-l-checks"></div>
      </div>
      <div class="canvas-box" style="height:370px;"><canvas id="tri-scan-canvas"></canvas></div>
      <div class="panel-caption" id="tri-scan-caption"></div>
    </div>
  </details>
</section>

<!-- ==================== TAB 3: KAGOME ==================== -->
<section class="tab-panel" id="tab-kagome">
  <!-- A. Phase Diagram Explorer -->
  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Interactive Kagome Phase Diagram Explorer <span id="kag-pd-badge" class="badge badge-main">Main Fig. 2a</span></h2>
        <p class="card-desc" id="kag-pd-desc">Explore Pair Superfluid (PSF), Hexagonal Collapse (IPR ≈ C_NN ≈ 1/6), and Single-Site Collapse (IPR → 1) across U₁–n, U₁–|U₂|/U₁, and fixed-|U₂|/U₁ slices.</p>
      </div>
    </div>
    <div class="controls">
      <div class="ctrl-group">
        <span class="ctrl-label">Dataset:</span>
        <select class="ctrl-select" id="kag-pd-ds"></select>
      </div>
      <div class="ctrl-group" id="kag-pd-obs-btns"></div>
      <div class="ctrl-group">
        <span class="ctrl-label">Scale:</span>
        <select class="ctrl-select" id="kag-pd-scale">
          <option value="auto">Default (γ=0.42 IPR)</option>
          <option value="linear">Linear</option>
          <option value="log">Log₁₀</option>
        </select>
        <label class="check-pill"><input type="checkbox" id="kag-pd-labels" checked> Regime labels</label>
        <label class="check-pill" id="kag-pd-zero-wrap" style="display:none;"><input type="checkbox" id="kag-pd-zero" checked> Show U₂=0 strip</label>
      </div>
    </div>
    <div class="pd-layout">
      <div>
        <div class="canvas-box" style="height:440px;"><canvas id="kag-pd-canvas"></canvas></div>
        <div class="panel-caption" id="kag-pd-caption"></div>
      </div>
      <div class="inspector" id="kag-pd-inspector">
        <h4>Cell Inspector <button class="mini-btn" id="kag-pd-unpin" style="display:none;">Unpin</button></h4>
        <div class="coords" id="kag-pd-coords">Hover over the heatmap to inspect cell values.</div>
        <table><tbody id="kag-pd-ins-rows"></tbody></table>
      </div>
    </div>
  </div>

  <!-- B. Pair Superfluid & Hexagonal Collapse Correlation Explorer -->
  <div class="card">
    <div class="card-head">
      <div>
        <h2 class="card-title">Pair Superfluid &amp; Hexagonal Collapse Correlation Explorer <span class="badge badge-main">kag_corr_snapshots.npz</span></h2>
        <p class="card-desc">Compare momentum-space pair condensation S_PSF(k) vs single-particle S_SF(k) along M → Γ → K → M, real-space radial decay, and the exact 3-sublattice kagome hexagonal CLS density footprint.</p>
      </div>
    </div>
    <div class="controls">
      <div class="ctrl-group" id="kag-snap-btns">
        <button class="pill-btn active" data-snap="psf_L48">PSF L=48, n=20, U₁=0.001 [Fig. 2c,d / SM Fig. S6a]</button>
        <button class="pill-btn" data-snap="psf_L36">PSF L=36, n=2, U₁=0.005 [Atlas]</button>
        <button class="pill-btn" data-snap="psf_L12">PSF L=12, n=2, U₁=0.001 [Atlas]</button>
        <button class="pill-btn" data-snap="hex_L12">Hexagonal Collapse L=12, n=2, U₁=10 [SM Fig. S7a]</button>
      </div>
      <div class="ctrl-group">
        <label class="check-pill"><input type="checkbox" id="kag-bz-log"> Log Y (BZ path)</label>
        <label class="check-pill"><input type="checkbox" id="kag-bz-raw"> Raw S(k) (unnormalized)</label>
        <label class="check-pill"><input type="checkbox" id="kag-rad-overlay" checked> Overlay Hex L=12 on radial</label>
      </div>
    </div>
    <div class="two-col" style="margin-bottom:14px;">
      <div>
        <div style="font-weight:700; font-size:13px; margin-bottom:6px;">1D Momentum Path M → Γ → K → M: S_PSF(k)/n² vs S_SF(k)/n</div>
        <div class="canvas-box" style="height:330px;"><canvas id="kag-bz-canvas"></canvas></div>
      </div>
      <div>
        <div style="font-weight:700; font-size:13px; margin-bottom:6px;">1D Real-Space Radial Profile: C_PSF(r)/n² vs C_SF(r)/n</div>
        <div class="canvas-box" style="height:330px;"><canvas id="kag-rad-canvas"></canvas></div>
      </div>
    </div>

    <div class="card" style="background:#f8fafc; margin-bottom:12px;">
      <div class="card-head" style="border-bottom-color:#e2e8f0;">
        <div>
          <h3 class="card-title" style="font-size:14px;">2D Kagome 3-Sublattice Density Correlation ⟨n<sub>a,0</sub> n<sub>a,r</sub>⟩ — Hexagonal Collapse (L=12, n=2, U₁=10) <span class="badge badge-sm">SM Fig. S7a</span></h3>
          <p class="card-desc">Exact kagome sublattice bond network reconstructed from <code>dencorr_up_sub11/12/13</code>, highlighting the 6-site flat-band CLS ring (IPR ≈ C_NN ≈ 1/6; two adjacent hexagons sharing the origin site).</p>
        </div>
      </div>
      <div class="canvas-box" style="height:360px; max-width:680px; margin:0 auto;"><canvas id="kag-hex-canvas"></canvas></div>
    </div>

    <details class="atlas-details" style="margin-bottom:0; box-shadow:none;" id="kag-2d-details">
      <summary>
        <span>2D Real-Space &amp; 2D Momentum-Space Diagnostic Maps (for selected kagome snapshot)</span>
        <span class="badge badge-atlas">Diagnostic 2D View</span>
      </summary>
      <div class="details-body">
        <div class="callout">
          <strong>Diagnostic Note:</strong> Inside the uniform Pair Superfluid (PSF) phase (e.g., L=36 n=2 or L=48 n=20), C_PSF(r)/n² saturates to a flat long-range ODLRO plateau (~0.30) across the whole torus while C_SF(r)/n decays rapidly to zero. Faint long-wavelength ripples visible in 2D real-space PSF maps reflect finite Monte Carlo sampling variance around this uniform plateau rather than spatial density-wave order; the sharp Γ-point peak in S_PSF(k) confirms true uniform pair condensation.
        </div>
        <div class="controls">
          <div class="ctrl-group" id="kag-2d-mode-btns">
            <button class="pill-btn active" data-mode="real">2D Real-Space: C_PSF(r)/n² vs |C_SF(r)|/n</button>
            <button class="pill-btn" data-mode="kspace">2D 1st BZ Momentum: S_PSF(k) vs S_SF(k)</button>
          </div>
          <label class="check-pill"><input type="checkbox" id="kag-2d-log"> Log color scale</label>
        </div>
        <div class="two-col">
          <div>
            <div style="font-weight:700; font-size:12.8px; margin-bottom:5px;" id="kag-2d-left-title">C_PSF(r)/n²</div>
            <div class="canvas-box" style="height:355px;"><canvas id="kag-2d-left"></canvas></div>
          </div>
          <div>
            <div style="font-weight:700; font-size:12.8px; margin-bottom:5px;" id="kag-2d-right-title">|C_SF(r)|/n</div>
            <div class="canvas-box" style="height:355px;"><canvas id="kag-2d-right"></canvas></div>
          </div>
        </div>
      </div>
    </details>
  </div>

  <!-- C. Collapsible Finite-Size, High-Filling & Attractive-U2 Diagnostics -->
  <details class="atlas-details" id="kag-diag-details">
    <summary>
      <span>Kagome Finite-Size, High-Filling (L ≤ 48) &amp; Attractive-U₂ Diagnostics (8 curated scans &amp; cuts)</span>
      <span class="badge badge-main">Main Fig. 2e</span> <span class="badge badge-sm">SM Figs. S6–S8</span>
    </summary>
    <div class="details-body">
      <div class="controls">
        <div class="ctrl-group">
          <span class="ctrl-label">Diagnostic View:</span>
          <select class="ctrl-select" id="kag-diag-mode">
            <option value="kag_varyLU_n2">1. kag_varyLU_n2 (n=2, L=6..36, U₂=0) [Main Fig. 2e, L≥12]</option>
            <option value="kag_varyLU_n2_fine">2. kag_varyLU_n2_fine (n=2 fine boundary, L=6..24, 15 U₁ pts) [Atlas]</option>
            <option value="kag_varyLU_n1over18">3. kag_varyLU_n1over18 (dilute n=1/18, L=6..36) [SM Fig. S6b, L≥12]</option>
            <option value="kag_varyLU_n1over9">4. kag_varyLU_n1over9 (dilute n=1/9, L=6..36) [Atlas]</option>
            <option value="high_n_varyL">5. High-Filling L-Scaling (n=20 [SM Fig. S6a]; n=2×10³, 2×10⁴ [cold-start hysteresis])</option>
            <option value="u2_shift">6. Attractive U₂ &lt; 0 PSF Boundary Shift (n=2, L=12) [SM Fig. S8a]</option>
            <option value="cls_plateau">7. Finite-N_b Hexagonal CLS Plateau (C_NN &amp; IPR vs n, L=12) [SM Fig. S7b]</option>
            <option value="u1_01_cut">8. U₁=0.1 |U₂|/U₁ Cut (IPR, C_NN, R_PSF: 1/6 → 1 Collapse) [SM Fig. S8b]</option>
          </select>
        </div>
        <div class="ctrl-group" id="kag-diag-obs-btns"></div>
      </div>
      <div class="controls" style="background:#ffffff;" id="kag-diag-series-bar">
        <span class="ctrl-label">Series:</span>
        <button class="mini-btn" id="kag-diag-all">All</button>
        <button class="mini-btn" id="kag-diag-none">None</button>
        <div class="ctrl-group" id="kag-diag-checks"></div>
      </div>
      <div class="canvas-box" style="height:380px;"><canvas id="kag-diag-canvas"></canvas></div>
      <div class="panel-caption" id="kag-diag-caption"></div>
    </div>
  </details>
</section>

<!-- ==================== TAB 4: ED BENCHMARKS & REFERENCE ==================== -->
<section class="tab-panel" id="tab-benchmarks">
  <details class="atlas-details" open id="bench-details">
    <summary>
      <span>BPQMC vs. QuSpin Exact Diagonalization Benchmarks (164 data points across Triangular L=2,3 &amp; Kagome L=2)</span>
      <span class="badge badge-sm">SM Fig. S1</span>
    </summary>
    <div class="details-body">
      <div class="controls">
        <div class="ctrl-group">
          <span class="ctrl-label">Cluster &amp; Scan:</span>
          <select class="ctrl-select" id="bench-suite"></select>
        </div>
        <div class="ctrl-group" id="bench-obs-btns"></div>
        <div class="ctrl-group">
          <span class="ctrl-label">N<sub>b</sub>:</span>
          <div class="ctrl-group" id="bench-nb-checks"></div>
        </div>
      </div>
      <div class="fit-banner" id="bench-stats"></div>
      <div class="canvas-box" style="height:370px;"><canvas id="bench-canvas"></canvas></div>
      <div class="panel-caption">Solid curves: exact fixed-sector QuSpin ED ground-state observables. Open markers with error bars: sign-problem-free BPQMC results.</div>
    </div>
  </details>

  <details class="atlas-details">
    <summary>
      <span>Observable Definitions &amp; Canonical vs. Legacy (RU1/RU2) Notation Cross-Reference</span>
      <span class="badge badge-atlas">docs/notation.md</span>
    </summary>
    <div class="details-body">
      <div class="two-col">
        <div>
          <h4 style="margin:0 0 8px;">Key Physical Observables</h4>
          <div class="table-wrap">
            <table class="data-table">
              <thead><tr><th>Symbol</th><th>Definition &amp; Physical Meaning</th></tr></thead>
              <tbody>
                <tr><td class="mono">R_SF(K)</td><td>Superfluid correlation ratio 1 − S<sub>SF</sub>(K + δk) / S<sub>SF</sub>(K) at frustrated 120° momentum K; → 1 in uniform SF, → 0 in localized droplet.</td></tr>
                <tr><td class="mono">R_PSF(Γ)</td><td>Pair-superfluid correlation ratio 1 − S<sub>PSF</sub>(δk) / S<sub>PSF</sub>(Γ); → 1 in uniform kagome PSF, → 0 in collapsed phases.</td></tr>
                <tr><td class="mono">IPR</td><td>Inverse participation ratio ∑<sub>i</sub> ⟨n<sub>i</sub><sup>2</sup>⟩ / N<sub>tot</sub><sup>2</sup>; → 1/N<sub>site</sub> (uniform), → 1/6 (kagome 6-site hexagonal CLS), → 1 (single-site collapse).</td></tr>
                <tr><td class="mono">ξ, n<sub>eff</sub></td><td>Droplet linear extent ξ = IPR<sup>−1/2</sup> and effective internal density n<sub>eff</sub> = N<sub>tot</sub> / ξ<sup>2</sup> = N<sub>tot</sub>·IPR.</td></tr>
                <tr><td class="mono">C_NN</td><td>Normalized nearest-neighbor density correlation; approaches 1/6 on a 6-site hexagonal CLS ring and 0 in single-site collapse.</td></tr>
              </tbody>
            </table>
          </div>
        </div>
        <div>
          <h4 style="margin:0 0 8px;">Canonical vs. Legacy Notation Map</h4>
          <div class="table-wrap">
            <table class="data-table">
              <thead><tr><th>Physical Term</th><th>Canonical (BPQMC-paper)</th><th>Legacy Code / Old Slides</th></tr></thead>
              <tbody>
                <tr><td>(n<sub>a,i</sub> − n<sub>b,i</sub>)<sup>2</sup> coupling</td><td class="mono"><strong>U₁ ≥ 0</strong></td><td class="mono">RU2, U₂<sup>old</sup> ≥ 0</td></tr>
                <tr><td>(n<sub>a,i</sub> + n<sub>b,i</sub>)<sup>2</sup> coupling</td><td class="mono"><strong>U₂ ≤ 0</strong></td><td class="mono">RU1, U₁<sup>old</sup> ≤ 0</td></tr>
                <tr><td>Phase-diagram ratio</td><td class="mono"><strong>|U₂| / U₁ = −U₂ / U₁</strong></td><td class="mono">−U₁<sup>old</sup> / U₂<sup>old</sup></td></tr>
                <tr><td>Frustrated hopping</td><td class="mono"><strong>t = +1 &gt; 0</strong></td><td class="mono">RT = +1.0 (some slides wrote −t)</td></tr>
                <tr><td>Total boson number</td><td class="mono"><strong>N<sub>tot</sub> = 2N<sub>b</sub></strong></td><td class="mono">N = 2·Nbos</td></tr>
              </tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  </details>
</section>

</main>

<footer class="atlas-footer">
  <div style="font-size:12px; color:var(--text-soft); border-top:1px solid var(--border); padding-top:12px; display:flex; flex-wrap:wrap; justify-content:space-between; gap:8px;">
    <span>Generated deterministically from <code>reproducibility/data/</code> via <code>python3 scripts/build-data-atlas.py</code>.</span>
    <span id="ftr-stamp"></span>
  </div>
</footer>

<div id="tooltip"></div>

<script id="atlas-data" type="application/json">__ATLAS_JSON__</script>
<script>
(function() {
  "use strict";

  const DATA = JSON.parse(document.getElementById("atlas-data").textContent);

  // ==================== UTILITIES & COLORMAPS ====================
  const PALETTE = [
    "#1d4ed8", "#c05621", "#0f766e", "#7c3aed",
    "#dc2626", "#ca8a04", "#0284c7", "#be185d",
    "#15803d", "#4338ca", "#b45309", "#334155"
  ];
  const MARKERS = ["circle", "square", "tri", "diamond", "invtri", "cross", "hex"];

  function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }

  function fmtNum(v, sig = 4) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "—";
    if (v === 0) return "0";
    const av = Math.abs(v);
    if (av >= 1e4 || av < 1e-3) return v.toExponential(Math.max(1, sig - 2));
    return Number(v.toPrecision(sig)).toString();
  }

  function fmtValErr(v, e) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "N/A";
    if (e === null || e === undefined || !Number.isFinite(e) || e === 0) return fmtNum(v, 4);
    return `${fmtNum(v, 4)} ± ${fmtNum(e, 2)}`;
  }

  function fmtLogTick(exp) {
    const sup = { "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };
    const s = String(exp).split("").map(c => sup[c] || c).join("");
    return `10${s}`;
  }

  const CMAPS = {
    RdYlBu: [
      [0.0, 165, 0, 38], [0.15, 215, 48, 39], [0.3, 244, 109, 67],
      [0.45, 253, 174, 97], [0.55, 254, 224, 144], [0.68, 224, 243, 248],
      [0.82, 116, 173, 209], [0.92, 69, 117, 180], [1.0, 49, 54, 149]
    ],
    RdBu: [
      [0.0, 178, 24, 43], [0.22, 239, 138, 98], [0.42, 253, 219, 199],
      [0.5, 247, 247, 247], [0.58, 209, 229, 240], [0.78, 103, 169, 207],
      [1.0, 33, 102, 172]
    ],
    Inferno: [
      [0.0, 0, 0, 4], [0.18, 40, 11, 84], [0.36, 101, 21, 110],
      [0.54, 159, 42, 99], [0.72, 212, 72, 66], [0.88, 245, 125, 21],
      [1.0, 252, 255, 164]
    ],
    YlOrRd: [
      [0.0, 255, 255, 204], [0.2, 255, 237, 160], [0.4, 254, 178, 76],
      [0.6, 253, 141, 60], [0.8, 227, 26, 28], [1.0, 128, 0, 38]
    ],
    Viridis: [
      [0.0, 68, 1, 84], [0.25, 59, 82, 139], [0.5, 33, 145, 140],
      [0.75, 94, 201, 98], [1.0, 253, 231, 37]
    ]
  };

  function sampleCmap(name, t) {
    const stops = CMAPS[name] || CMAPS.Viridis;
    const u = clamp(t, 0, 1);
    for (let i = 0; i < stops.length - 1; i++) {
      const a = stops[i], b = stops[i + 1];
      if (u <= b[0]) {
        const f = (b[0] === a[0]) ? 0 : (u - a[0]) / (b[0] - a[0]);
        const r = Math.round(a[1] + f * (b[1] - a[1]));
        const g = Math.round(a[2] + f * (b[2] - a[2]));
        const bl = Math.round(a[3] + f * (b[3] - a[3]));
        return `rgb(${r},${g},${bl})`;
      }
    }
    const last = stops[stops.length - 1];
    return `rgb(${last[1]},${last[2]},${last[3]})`;
  }

  function setupCanvas(canvas) {
    const dpr = Math.max(window.devicePixelRatio || 1, 1);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(260, Math.round(rect.width));
    const h = Math.max(200, Math.round(rect.height));
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, w, h);
    return { ctx, w, h };
  }

  // Tooltip controller
  const tooltipEl = document.getElementById("tooltip");
  function showTooltip(evt, html) {
    tooltipEl.innerHTML = html;
    tooltipEl.style.display = "block";
    const pad = 14;
    let x = evt.clientX + pad;
    let y = evt.clientY + pad;
    const tw = tooltipEl.offsetWidth;
    const th = tooltipEl.offsetHeight;
    if (x + tw > window.innerWidth - 10) x = evt.clientX - tw - pad;
    if (y + th > window.innerHeight - 10) y = evt.clientY - th - pad;
    tooltipEl.style.left = Math.max(8, x) + "px";
    tooltipEl.style.top = Math.max(8, y) + "px";
  }
  function hideTooltip() { tooltipEl.style.display = "none"; }

  function cellEdges(vals, isLog) {
    const n = vals.length;
    if (n === 1) return isLog ? [vals[0] / 1.5, vals[0] * 1.5] : [vals[0] - 0.5, vals[0] + 0.5];
    const u = isLog ? vals.map(v => Math.log10(v)) : vals.slice();
    const edges = new Array(n + 1);
    for (let i = 1; i < n; i++) edges[i] = 0.5 * (u[i - 1] + u[i]);
    edges[0] = u[0] - (edges[1] - u[0]);
    edges[n] = u[n - 1] + (u[n - 1] - edges[n - 1]);
    return edges; // in log10 space if isLog else linear
  }

  function niceLinearTicks(lo, hi, maxTicks = 6) {
    if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi <= lo) return [lo || 0];
    const span = hi - lo;
    const raw = span / Math.max(2, maxTicks - 1);
    const pow = Math.pow(10, Math.floor(Math.log10(raw)));
    const frac = raw / pow;
    let step = pow;
    if (frac <= 1.2) step = pow;
    else if (frac <= 2.5) step = 2 * pow;
    else if (frac <= 5.5) step = 5 * pow;
    else step = 10 * pow;
    const start = Math.ceil(lo / step - 1e-9) * step;
    const ticks = [];
    for (let v = start; v <= hi + 1e-9 * step; v += step) {
      ticks.push(Math.abs(v) < 1e-12 * step ? 0 : Number(v.toPrecision(6)));
    }
    return ticks;
  }

  function drawMarker(ctx, shape, x, y, r, color, filled = false) {
    ctx.save();
    ctx.strokeStyle = color;
    ctx.fillStyle = filled ? color : "#ffffff";
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    if (shape === "circle") {
      ctx.arc(x, y, r, 0, Math.PI * 2);
      ctx.fill(); ctx.stroke();
    } else if (shape === "square") {
      ctx.rect(x - r * 0.9, y - r * 0.9, r * 1.8, r * 1.8);
      ctx.fill(); ctx.stroke();
    } else if (shape === "tri") {
      ctx.moveTo(x, y - r * 1.15);
      ctx.lineTo(x + r * 1.05, y + r * 0.85);
      ctx.lineTo(x - r * 1.05, y + r * 0.85);
      ctx.closePath(); ctx.fill(); ctx.stroke();
    } else if (shape === "invtri") {
      ctx.moveTo(x, y + r * 1.15);
      ctx.lineTo(x + r * 1.05, y - r * 0.85);
      ctx.lineTo(x - r * 1.05, y - r * 0.85);
      ctx.closePath(); ctx.fill(); ctx.stroke();
    } else if (shape === "diamond") {
      ctx.moveTo(x, y - r * 1.15);
      ctx.lineTo(x + r * 1.05, y);
      ctx.lineTo(x, y + r * 1.15);
      ctx.lineTo(x - r * 1.05, y);
      ctx.closePath(); ctx.fill(); ctx.stroke();
    } else if (shape === "hex") {
      for (let k = 0; k < 6; k++) {
        const a = (Math.PI / 3) * k;
        const px = x + r * 1.05 * Math.cos(a), py = y + r * 1.05 * Math.sin(a);
        if (k === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.closePath(); ctx.fill(); ctx.stroke();
    } else {
      ctx.moveTo(x - r, y - r); ctx.lineTo(x + r, y + r);
      ctx.moveTo(x + r, y - r); ctx.lineTo(x - r, y + r);
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawColorbar(ctx, x, y, w, h, cmap, vmin, vmax, label, mode, customTicks) {
    for (let i = 0; i < h; i++) {
      const frac = 1 - i / Math.max(1, h - 1);
      ctx.fillStyle = sampleCmap(cmap, frac);
      ctx.fillRect(x, y + i, w, 1.5);
    }
    ctx.strokeStyle = "#475569";
    ctx.lineWidth = 1;
    ctx.strokeRect(x, y, w, h);

    ctx.fillStyle = "#334155";
    ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";

    let ticks = customTicks;
    if (!ticks) {
      if (mode === "log") {
        const e0 = Math.ceil(vmin), e1 = Math.floor(vmax);
        ticks = [];
        for (let e = e0; e <= e1; e++) ticks.push({ f: (e - vmin) / Math.max(1e-9, vmax - vmin), lbl: fmtLogTick(e) });
        if (ticks.length < 2) {
          ticks = [
            { f: 0, lbl: fmtNum(Math.pow(10, vmin), 2) },
            { f: 0.5, lbl: fmtNum(Math.pow(10, 0.5 * (vmin + vmax)), 2) },
            { f: 1, lbl: fmtNum(Math.pow(10, vmax), 2) }
          ];
        }
      } else {
        const ts = niceLinearTicks(vmin, vmax, 5);
        ticks = ts.map(tv => ({ f: (tv - vmin) / Math.max(1e-12, vmax - vmin), lbl: fmtNum(tv, 3) }));
      }
    }
    for (const tk of ticks) {
      if (tk.f < -0.01 || tk.f > 1.01) continue;
      const py = y + (1 - clamp(tk.f, 0, 1)) * h;
      ctx.beginPath(); ctx.moveTo(x + w, py); ctx.lineTo(x + w + 4, py); ctx.stroke();
      ctx.fillText(tk.lbl, x + w + 7, py);
    }
    // Rotated colorbar title
    ctx.save();
    ctx.translate(x + w + 46, y + h / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center";
    ctx.font = "600 11.5px " + getComputedStyle(document.body).fontFamily;
    ctx.fillText(label, 0, 0);
    ctx.restore();
  }

  // ==================== GENERIC XY PLOT RENDERER ====================
  function renderXYPlot(canvas, cfg) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pad = { l: 64, r: 22, t: 22, b: 48 };
    if (cfg.pad) Object.assign(pad, cfg.pad);
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;

    const xLog = !!cfg.xLog;
    const yLog = !!cfg.yLog;
    const allX = [], allY = [];
    for (const s of cfg.series) {
      for (const p of s.pts) {
        if (p.x === null || p.y === null || !Number.isFinite(p.x) || !Number.isFinite(p.y)) continue;
        if (xLog && p.x <= 0) continue;
        if (yLog && p.y <= 0) continue;
        allX.push(xLog ? Math.log10(p.x) : p.x);
        allY.push(yLog ? Math.log10(p.y) : p.y);
      }
    }
    if (!allX.length) {
      ctx.fillStyle = "#64748b";
      ctx.font = "13px sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(cfg.emptyText || "No valid data points selected.", w / 2, h / 2);
      canvas._xyHit = null;
      return;
    }

    let xmin = cfg.xlim ? (xLog ? Math.log10(cfg.xlim[0]) : cfg.xlim[0]) : Math.min(...allX);
    let xmax = cfg.xlim ? (xLog ? Math.log10(cfg.xlim[1]) : cfg.xlim[1]) : Math.max(...allX);
    let ymin = cfg.ylim ? (yLog ? Math.log10(cfg.ylim[0]) : cfg.ylim[0]) : Math.min(...allY);
    let ymax = cfg.ylim ? (yLog ? Math.log10(cfg.ylim[1]) : cfg.ylim[1]) : Math.max(...allY);

    if (!cfg.xlim) {
      const dx = (xmax - xmin) || 1;
      xmin -= dx * 0.05; xmax += dx * 0.05;
    }
    if (!cfg.ylim) {
      const dy = (ymax - ymin) || 1;
      ymin -= dy * 0.09; ymax += dy * 0.09;
    }

    const toPx = v => pad.l + ((xLog ? Math.log10(v) : v) - xmin) / (xmax - xmin) * pw;
    const toPy = v => pad.t + ph - ((yLog ? Math.log10(v) : v) - ymin) / (ymax - ymin) * ph;

    // Grid & ticks
    ctx.strokeStyle = "#e2e8f0";
    ctx.lineWidth = 1;
    ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
    ctx.fillStyle = "#475569";

    // X ticks
    if (cfg.customXTicks) {
      for (const tk of cfg.customXTicks) {
        const px = toPx(tk.v);
        if (px < pad.l - 2 || px > pad.l + pw + 2) continue;
        ctx.strokeStyle = "#cbd5e1";
        ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, pad.t + ph); ctx.stroke();
        ctx.textAlign = "center"; ctx.textBaseline = "top";
        ctx.fillStyle = "#1e293b";
        ctx.font = "700 12px " + getComputedStyle(document.body).fontFamily;
        ctx.fillText(tk.lbl, px, pad.t + ph + 7);
      }
      ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
      ctx.fillStyle = "#475569";
    } else if (xLog) {
      const e0 = Math.ceil(xmin), e1 = Math.floor(xmax);
      const step = Math.max(1, Math.ceil((e1 - e0) / 7));
      for (let e = e0; e <= e1; e += step) {
        const px = pad.l + (e - xmin) / (xmax - xmin) * pw;
        ctx.strokeStyle = "#edf2f7";
        ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, pad.t + ph); ctx.stroke();
        ctx.strokeStyle = "#334155";
        ctx.beginPath(); ctx.moveTo(px, pad.t + ph); ctx.lineTo(px, pad.t + ph + 4); ctx.stroke();
        ctx.textAlign = "center"; ctx.textBaseline = "top";
        ctx.fillText(fmtLogTick(e), px, pad.t + ph + 6);
      }
    } else {
      for (const tv of niceLinearTicks(xmin, xmax, 6)) {
        const px = pad.l + (tv - xmin) / (xmax - xmin) * pw;
        ctx.strokeStyle = "#edf2f7";
        ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, pad.t + ph); ctx.stroke();
        ctx.strokeStyle = "#334155";
        ctx.beginPath(); ctx.moveTo(px, pad.t + ph); ctx.lineTo(px, pad.t + ph + 4); ctx.stroke();
        ctx.textAlign = "center"; ctx.textBaseline = "top";
        ctx.fillText(fmtNum(tv, 3), px, pad.t + ph + 6);
      }
    }

    // Y ticks
    if (yLog) {
      const e0 = Math.ceil(ymin), e1 = Math.floor(ymax);
      const step = Math.max(1, Math.ceil((e1 - e0) / 6));
      for (let e = e0; e <= e1; e += step) {
        const py = pad.t + ph - (e - ymin) / (ymax - ymin) * ph;
        ctx.strokeStyle = "#edf2f7";
        ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(pad.l + pw, py); ctx.stroke();
        ctx.strokeStyle = "#334155";
        ctx.beginPath(); ctx.moveTo(pad.l - 4, py); ctx.lineTo(pad.l, py); ctx.stroke();
        ctx.textAlign = "right"; ctx.textBaseline = "middle";
        ctx.fillText(fmtLogTick(e), pad.l - 7, py);
      }
    } else {
      for (const tv of niceLinearTicks(ymin, ymax, 6)) {
        const py = pad.t + ph - (tv - ymin) / (ymax - ymin) * ph;
        ctx.strokeStyle = "#edf2f7";
        ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(pad.l + pw, py); ctx.stroke();
        ctx.strokeStyle = "#334155";
        ctx.beginPath(); ctx.moveTo(pad.l - 4, py); ctx.lineTo(pad.l, py); ctx.stroke();
        ctx.textAlign = "right"; ctx.textBaseline = "middle";
        ctx.fillText(fmtNum(tv, 3), pad.l - 7, py);
      }
    }

    // Clip to plot frame
    ctx.save();
    ctx.beginPath();
    ctx.rect(pad.l, pad.t, pw, ph);
    ctx.clip();

    // Horizontal reference lines
    if (cfg.hlines) {
      for (const hl of cfg.hlines) {
        if (yLog && hl.y <= 0) continue;
        const py = toPy(hl.y);
        ctx.save();
        ctx.strokeStyle = hl.color || "#64748b";
        ctx.lineWidth = hl.lw || 1.1;
        ctx.setLineDash(hl.dash || [5, 4]);
        ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(pad.l + pw, py); ctx.stroke();
        if (hl.label) {
          ctx.fillStyle = hl.color || "#475569";
          ctx.font = "600 10.5px sans-serif";
          ctx.textAlign = "right"; ctx.textBaseline = "bottom";
          ctx.fillText(hl.label, pad.l + pw - 5, py - 3);
        }
        ctx.restore();
      }
    }

    // Extra analytical / fit curves
    if (cfg.guides) {
      for (const g of cfg.guides) {
        ctx.save();
        ctx.strokeStyle = g.color || "#0f172a";
        ctx.lineWidth = g.lw || 1.6;
        if (g.dash) ctx.setLineDash(g.dash);
        ctx.beginPath();
        let started = false;
        for (const p of g.pts) {
          if (xLog && p.x <= 0) continue;
          if (yLog && p.y <= 0) continue;
          const px = toPx(p.x), py = toPy(p.y);
          if (!started) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
        }
        ctx.stroke();
        ctx.restore();
      }
    }

    const hitPts = [];
    for (const s of cfg.series) {
      const valid = s.pts.filter(p => p.x !== null && p.y !== null && Number.isFinite(p.x) && Number.isFinite(p.y) && (!xLog || p.x > 0) && (!yLog || p.y > 0));
      if (!valid.length) continue;

      if (s.line !== false) {
        ctx.save();
        ctx.strokeStyle = s.color;
        ctx.lineWidth = s.lw || 1.5;
        if (s.dash) ctx.setLineDash(s.dash);
        ctx.beginPath();
        valid.forEach((p, idx) => {
          const px = toPx(p.x), py = toPy(p.y);
          if (idx === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        });
        ctx.stroke();
        ctx.restore();
      }

      if (s.markers !== false) {
        for (const p of valid) {
          const px = toPx(p.x), py = toPy(p.y);
          if (p.e && Number.isFinite(p.e) && p.e > 0) {
            const yLo = yLog ? Math.max(p.y - p.e, p.y * 0.2) : (p.y - p.e);
            const yHi = p.y + p.e;
            const pyLo = toPy(yLo), pyHi = toPy(yHi);
            ctx.strokeStyle = s.color;
            ctx.lineWidth = 1.1;
            ctx.beginPath();
            ctx.moveTo(px, pyLo); ctx.lineTo(px, pyHi);
            ctx.moveTo(px - 2.6, pyLo); ctx.lineTo(px + 2.6, pyLo);
            ctx.moveTo(px - 2.6, pyHi); ctx.lineTo(px + 2.6, pyHi);
            ctx.stroke();
          }
          drawMarker(ctx, s.marker || "circle", px, py, s.ms || 3.6, s.color, !!s.filled);
          hitPts.push({ px, py, x: p.x, y: p.y, e: p.e, meta: p.meta, series: s.name, color: s.color });
        }
      }
    }
    ctx.restore();

    // Axes frame
    ctx.strokeStyle = "#334155";
    ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);

    // Axis titles
    ctx.fillStyle = "#0f172a";
    ctx.font = "600 12.2px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText(cfg.xLabel || "", pad.l + pw / 2, h - 5);

    ctx.save();
    ctx.translate(15, pad.t + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    ctx.fillText(cfg.yLabel || "", 0, 0);
    ctx.restore();

    // Legend
    const legItems = [];
    for (const s of cfg.series) {
      if (s.name && s.showInLegend !== false) legItems.push({ name: s.name, color: s.color, marker: s.marker, line: s.line !== false, dash: s.dash, markers: s.markers !== false });
    }
    if (cfg.guides) {
      for (const g of cfg.guides) {
        if (g.name) legItems.push({ name: g.name, color: g.color || "#0f172a", line: true, dash: g.dash, markers: false });
      }
    }
    if (legItems.length && cfg.legend !== false) {
      const cols = legItems.length > 6 ? 2 : 1;
      const rows = Math.ceil(legItems.length / cols);
      const colW = 138;
      const boxW = cols * colW + 14;
      const boxH = rows * 17 + 10;
      const loc = cfg.legendLoc || "tr";
      const lx = loc.includes("l") ? (pad.l + 8) : (pad.l + pw - boxW - 8);
      const ly = loc.includes("c") ? (pad.t + (ph - boxH) / 2) : (loc.includes("b") ? (pad.t + ph - boxH - 8) : (pad.t + 8));
      ctx.fillStyle = "rgba(255,255,255,0.92)";
      ctx.strokeStyle = "#cbd5e1";
      ctx.lineWidth = 1;
      ctx.fillRect(lx, ly, boxW, boxH);
      ctx.strokeRect(lx, ly, boxW, boxH);
      ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
      ctx.textAlign = "left"; ctx.textBaseline = "middle";
      legItems.forEach((it, idx) => {
        const c = Math.floor(idx / rows);
        const r = idx % rows;
        const ix = lx + 8 + c * colW;
        const iy = ly + 13 + r * 17;
        if (it.line) {
          ctx.save();
          ctx.strokeStyle = it.color;
          ctx.lineWidth = 1.6;
          if (it.dash) ctx.setLineDash(it.dash);
          ctx.beginPath(); ctx.moveTo(ix, iy); ctx.lineTo(ix + 16, iy); ctx.stroke();
          ctx.restore();
        }
        if (it.markers) drawMarker(ctx, it.marker || "circle", ix + 8, iy, 3.1, it.color, false);
        ctx.fillStyle = "#1e293b";
        ctx.fillText(it.name.slice(0, 22), ix + 21, iy);
      });
    }

    canvas._xyHit = { hitPts, xLabel: cfg.xLabel || "x", yLabel: cfg.yLabel || "y" };
    if (!canvas._xyBound) {
      canvas._xyBound = true;
      canvas.addEventListener("mousemove", evt => {
        const st = canvas._xyHit;
        if (!st || !st.hitPts.length) return hideTooltip();
        const rect = canvas.getBoundingClientRect();
        const mx = evt.clientX - rect.left;
        const my = evt.clientY - rect.top;
        let best = null, bestD2 = 16 * 16;
        for (const p of st.hitPts) {
          const d2 = (p.px - mx) ** 2 + (p.py - my) ** 2;
          if (d2 < bestD2) { bestD2 = d2; best = p; }
        }
        if (!best) return hideTooltip();
        let html = `<div class="tt-title">${best.series}</div>`;
        html += `<div class="tt-row">x: ${fmtNum(best.x, 4)}</div>`;
        html += `<div class="tt-row">y: ${fmtValErr(best.y, best.e)}</div>`;
        if (best.meta) html += `<div class="tt-row" style="color:#cbd5e1;">${best.meta}</div>`;
        showTooltip(evt, html);
      });
      canvas.addEventListener("mouseleave", hideTooltip);
    }
  }

  // ==================== PHASE DIAGRAM RENDERER ====================
  function createPhaseDiagramController(cfg) {
    const dsSel = document.getElementById(cfg.dsSelectId);
    const obsBox = document.getElementById(cfg.obsBtnsId);
    const scaleSel = document.getElementById(cfg.scaleSelectId);
    const lblChk = document.getElementById(cfg.labelsChkId);
    const zeroWrap = document.getElementById(cfg.zeroWrapId);
    const zeroChk = document.getElementById(cfg.zeroChkId);
    const canvas = document.getElementById(cfg.canvasId);
    const badgeEl = document.getElementById(cfg.badgeId);
    const descEl = document.getElementById(cfg.descId);
    const capEl = document.getElementById(cfg.captionId);
    const coordsEl = document.getElementById(cfg.coordsId);
    const insRows = document.getElementById(cfg.insRowsId);
    const unpinBtn = document.getElementById(cfg.unpinId);

    const state = {
      dsIdx: 0,
      obsKey: cfg.defaultObs,
      pinned: null,
      hover: null,
      rects: []
    };

    cfg.datasets.forEach((ds, i) => {
      const opt = document.createElement("option");
      opt.value = i;
      opt.textContent = `${ds.title} [${ds.badge}]`;
      dsSel.appendChild(opt);
    });

    function buildObsButtons() {
      const ds = cfg.datasets[state.dsIdx];
      if (!ds.obs[state.obsKey]) {
        const fallback = cfg.obsOrder.find(k => ds.obs[k]) || Object.keys(ds.obs)[0];
        state.obsKey = fallback;
      }
      obsBox.innerHTML = "";
      for (const k of cfg.obsOrder) {
        const btn = document.createElement("button");
        btn.className = "pill-btn" + (state.obsKey === k ? " active" : "");
        btn.textContent = cfg.obsLabels[k] || k;
        btn.disabled = !ds.obs[k];
        if (!ds.obs[k]) btn.title = "Not recorded in this dataset";
        btn.addEventListener("click", () => {
          state.obsKey = k;
          buildObsButtons();
          draw();
        });
        obsBox.appendChild(btn);
      }
    }

    function updateInspector(ix, iy) {
      const ds = cfg.datasets[state.dsIdx];
      if (ix === null || iy === null) return;
      const xv = ds.x_vals[ix];
      const yv = ds.y_vals[iy];
      let ctxt = "";
      if (ds.x_mode === "n") {
        const nb = ds.nbos ? ds.nbos[ix] : "—";
        const u2 = ds.u2_ratio ? (-ds.u2_ratio * yv) : 0;
        ctxt = `n = ${fmtNum(xv, 4)} (N_b = ${nb}) · U₁/t = ${fmtNum(yv, 4)} · U₂/t = ${fmtNum(u2, 3)}`;
      } else {
        const u2 = -xv * yv;
        ctxt = `|U₂|/U₁ = ${fmtNum(xv, 4)} · U₁/t = ${fmtNum(yv, 4)} · U₂/t = ${fmtNum(u2, 3)}`;
      }
      coordsEl.textContent = (state.pinned ? "📌 PINNED · " : "") + ctxt;
      unpinBtn.style.display = state.pinned ? "inline-block" : "none";

      insRows.innerHTML = "";
      for (const [ok, oobj] of Object.entries(ds.obs)) {
        const tr = document.createElement("tr");
        if (ok === state.obsKey) tr.className = "hl";
        const v = oobj.val[ix][iy];
        const e = oobj.err ? oobj.err[ix][iy] : null;
        tr.innerHTML = `<td>${oobj.label}</td><td class="num">${fmtValErr(v, e)}</td>`;
        insRows.appendChild(tr);
      }
    }

    function draw() {
      const ds = cfg.datasets[state.dsIdx];
      const ob = ds.obs[state.obsKey];
      badgeEl.textContent = ds.badge;
      badgeEl.className = "badge " + (ds.badge.includes("Main") ? "badge-main" : (ds.badge.includes("SM") ? "badge-sm" : "badge-atlas"));
      descEl.textContent = `${ds.fixed_desc}. Hover any cell for multi-observable readout; click to pin.`;
      zeroWrap.style.display = ds.has_zero_x ? "inline-flex" : "none";

      const { ctx, w, h } = setupCanvas(canvas);
      const showZero = ds.has_zero_x && zeroChk.checked;
      const pad = { l: 64, r: 92, t: 18, b: 48 };
      const zeroW = showZero ? 32 : 0;
      const gapW = showZero ? 10 : 0;
      const plotL = pad.l + zeroW + gapW;
      const pw = w - plotL - pad.r;
      const ph = h - pad.t - pad.b;

      const xPosIdx = [];
      const xPosVals = [];
      ds.x_vals.forEach((v, i) => { if (v > 0) { xPosIdx.push(i); xPosVals.push(v); } });
      const xEdges = cellEdges(xPosVals, true);
      const yEdges = cellEdges(ds.y_vals, true);
      const xMin = xEdges[0], xMax = xEdges[xEdges.length - 1];
      const yMin = yEdges[0], yMax = yEdges[yEdges.length - 1];

      const mapX = lv => plotL + (lv - xMin) / (xMax - xMin) * pw;
      const mapY = lv => pad.t + ph - (lv - yMin) / (yMax - yMin) * ph;

      // Determine scale and value range
      let scaleMode = scaleSel.value;
      if (scaleMode === "auto") scaleMode = ob.default_scale || "linear";

      const allVals = [];
      for (let ix = 0; ix < ds.x_vals.length; ix++) {
        if (!showZero && ds.x_vals[ix] <= 0) continue;
        for (let iy = 0; iy < ds.y_vals.length; iy++) {
          const v = ob.val[ix][iy];
          if (v !== null && Number.isFinite(v)) allVals.push(v);
        }
      }
      let vmin = ob.vlim ? ob.vlim[0] : Math.min(...allVals);
      let vmax = ob.vlim ? ob.vlim[1] : Math.max(...allVals);
      if (scaleMode === "log") {
        const pos = allVals.filter(v => v > 0);
        vmin = pos.length ? Math.log10(Math.min(...pos)) : -4;
        vmax = pos.length ? Math.log10(Math.max(...pos)) : 1;
        if (vmax <= vmin) vmax = vmin + 1;
      } else if (vmax <= vmin) {
        vmax = vmin + 1;
      }

      function valToFrac(v) {
        if (v === null || !Number.isFinite(v)) return null;
        if (scaleMode === "power_ipr") {
          return Math.pow(clamp((v - vmin) / (vmax - vmin), 0, 1), 0.42);
        }
        if (scaleMode === "log") {
          if (v <= 0) return 0;
          return clamp((Math.log10(v) - vmin) / (vmax - vmin), 0, 1);
        }
        return clamp((v - vmin) / (vmax - vmin), 0, 1);
      }

      const rects = [];
      // Draw positive log-x cells
      for (let pi = 0; pi < xPosIdx.length; pi++) {
        const ix = xPosIdx[pi];
        const x0 = mapX(xEdges[pi]), x1 = mapX(xEdges[pi + 1]);
        for (let iy = 0; iy < ds.y_vals.length; iy++) {
          const y1 = mapY(yEdges[iy]), y0 = mapY(yEdges[iy + 1]);
          const v = ob.val[ix][iy];
          const f = valToFrac(v);
          ctx.fillStyle = (f === null) ? "#e2e8f0" : sampleCmap(ob.cmap, f);
          ctx.fillRect(x0, y0, x1 - x0 + 0.5, y1 - y0 + 0.5);
          rects.push({ x0, y0, x1, y1, ix, iy });
        }
      }

      // Optional U2 = 0 strip on the left
      if (showZero) {
        const ix0 = 0;
        const x0 = pad.l, x1 = pad.l + zeroW;
        for (let iy = 0; iy < ds.y_vals.length; iy++) {
          const y1 = mapY(yEdges[iy]), y0 = mapY(yEdges[iy + 1]);
          const v = ob.val[ix0][iy];
          const f = valToFrac(v);
          ctx.fillStyle = (f === null) ? "#e2e8f0" : sampleCmap(ob.cmap, f);
          ctx.fillRect(x0, y0, x1 - x0, y1 - y0 + 0.5);
          rects.push({ x0, y0, x1, y1, ix: ix0, iy });
        }
        ctx.strokeStyle = "#334155";
        ctx.lineWidth = 1;
        ctx.strokeRect(x0, pad.t, zeroW, ph);
        ctx.fillStyle = "#1e293b";
        ctx.font = "700 10.5px sans-serif";
        ctx.textAlign = "center"; ctx.textBaseline = "top";
        ctx.fillText("0", x0 + zeroW / 2, pad.t + ph + 6);
      }

      // Hatching marks raw kagome L=12 U1-n region excluded from Fig. 2a (iniHam=0 cold-start hysteresis at n > 100)
      if (ds.id === "kag_L12_U1_n") {
        const sx0 = clamp(mapX(Math.log10(100)), plotL, plotL + pw);
        const sy1 = pad.t + ph;
        ctx.save();
        ctx.beginPath();
        ctx.rect(sx0, pad.t, plotL + pw - sx0, sy1 - pad.t);
        ctx.clip();
        ctx.strokeStyle = "rgba(226,232,240,0.55)";
        ctx.lineWidth = 1;
        for (let d = -400; d < 400; d += 10) {
          ctx.beginPath();
          ctx.moveTo(sx0 + d, pad.t);
          ctx.lineTo(sx0 + d + 200, pad.t + 200);
          ctx.stroke();
        }
        ctx.restore();
        ctx.strokeStyle = "#cbd5e1";
        ctx.lineWidth = 1;
        ctx.strokeRect(sx0, pad.t, plotL + pw - sx0, sy1 - pad.t);
      }

      // Regime labels
      if (lblChk.checked && cfg.regimeLabels && cfg.regimeLabels[ds.id]) {
        for (const rl of cfg.regimeLabels[ds.id]) {
          const px = mapX(Math.log10(rl.x));
          const py = mapY(Math.log10(rl.y));
          if (px < plotL || px > plotL + pw || py < pad.t || py > pad.t + ph) continue;
          ctx.save();
          ctx.font = "700 11.5px " + getComputedStyle(document.body).fontFamily;
          ctx.textAlign = "center"; ctx.textBaseline = "middle";
          const lines = rl.text.split("\n");
          const bw = Math.max(...lines.map(l => ctx.measureText(l).width)) + 12;
          const bh = lines.length * 14 + 6;
          ctx.fillStyle = "rgba(15, 23, 42, 0.58)";
          ctx.fillRect(px - bw / 2, py - bh / 2, bw, bh);
          ctx.fillStyle = "#ffffff";
          lines.forEach((l, li) => ctx.fillText(l, px, py - ((lines.length - 1) * 7) + li * 14));
          ctx.restore();
        }
      }

      // Highlight hovered / pinned cell
      const hl = state.pinned || state.hover;
      if (hl) {
        const r = rects.find(q => q.ix === hl.ix && q.iy === hl.iy);
        if (r) {
          ctx.strokeStyle = state.pinned ? "#facc15" : "#ffffff";
          ctx.lineWidth = 2.4;
          ctx.strokeRect(r.x0 + 1, r.y0 + 1, r.x1 - r.x0 - 2, r.y1 - r.y0 - 2);
          ctx.strokeStyle = "#0f172a";
          ctx.lineWidth = 1;
          ctx.strokeRect(r.x0, r.y0, r.x1 - r.x0, r.y1 - r.y0);
        }
      }

      // Axes border & ticks
      ctx.strokeStyle = "#334155";
      ctx.lineWidth = 1.1;
      ctx.strokeRect(plotL, pad.t, pw, ph);
      ctx.fillStyle = "#334155";
      ctx.font = "11px " + getComputedStyle(document.body).fontFamily;

      const xe0 = Math.ceil(xMin), xe1 = Math.floor(xMax);
      const xstep = Math.max(1, Math.ceil((xe1 - xe0) / 7));
      for (let e = xe0; e <= xe1; e += xstep) {
        const px = mapX(e);
        ctx.beginPath(); ctx.moveTo(px, pad.t + ph); ctx.lineTo(px, pad.t + ph + 4); ctx.stroke();
        ctx.textAlign = "center"; ctx.textBaseline = "top";
        ctx.fillText(fmtLogTick(e), px, pad.t + ph + 6);
      }
      const ye0 = Math.ceil(yMin), ye1 = Math.floor(yMax);
      const ystep = Math.max(1, Math.ceil((ye1 - ye0) / 7));
      for (let e = ye0; e <= ye1; e += ystep) {
        const py = mapY(e);
        ctx.beginPath(); ctx.moveTo(pad.l - 4, py); ctx.lineTo(pad.l, py); ctx.stroke();
        ctx.textAlign = "right"; ctx.textBaseline = "middle";
        ctx.fillText(fmtLogTick(e), pad.l - 7, py);
      }

      ctx.fillStyle = "#0f172a";
      ctx.font = "600 12.2px " + getComputedStyle(document.body).fontFamily;
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      ctx.fillText(ds.x_label, plotL + pw / 2, h - 5);
      ctx.save();
      ctx.translate(15, pad.t + ph / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      ctx.fillText(ds.y_label, 0, 0);
      ctx.restore();

      // Colorbar
      let customTicks = null;
      if (scaleMode === "power_ipr") {
        customTicks = [
          { f: 0, lbl: "0" },
          { f: Math.pow(1 / 6, 0.42), lbl: "1/6" },
          { f: Math.pow(0.5, 0.42), lbl: "0.5" },
          { f: 1, lbl: "1" }
        ];
      }
      drawColorbar(ctx, plotL + pw + 14, pad.t, 14, ph, ob.cmap, vmin, vmax, ob.label, scaleMode, customTicks);

      state.rects = rects;
      capEl.innerHTML = `<span>Grid: <strong>${ds.x_vals.length} × ${ds.y_vals.length}</strong> (${ds.x_vals.length * ds.y_vals.length} points) · Observable: <strong>${ob.label}</strong></span><span>Click any cell to pin values in inspector</span>`;
      if (state.pinned) updateInspector(state.pinned.ix, state.pinned.iy);
    }

    function hitCell(evt) {
      const rect = canvas.getBoundingClientRect();
      const mx = evt.clientX - rect.left;
      const my = evt.clientY - rect.top;
      return state.rects.find(r => mx >= r.x0 && mx <= r.x1 && my >= r.y0 && my <= r.y1) || null;
    }

    canvas.addEventListener("mousemove", evt => {
      const hit = hitCell(evt);
      if (!hit) {
        if (state.hover) { state.hover = null; draw(); }
        return hideTooltip();
      }
      const ds = cfg.datasets[state.dsIdx];
      const ob = ds.obs[state.obsKey];
      const v = ob.val[hit.ix][hit.iy];
      const e = ob.err ? ob.err[hit.ix][hit.iy] : null;
      const xname = ds.x_mode === "n" ? "n" : "|U₂|/U₁";
      showTooltip(evt, `<div class="tt-title">${ob.label}</div>
        <div class="tt-row">${xname} = ${fmtNum(ds.x_vals[hit.ix], 4)}, U₁/t = ${fmtNum(ds.y_vals[hit.iy], 4)}</div>
        <div class="tt-row">value = ${fmtValErr(v, e)}</div>`);
      if (!state.hover || state.hover.ix !== hit.ix || state.hover.iy !== hit.iy) {
        state.hover = { ix: hit.ix, iy: hit.iy };
        if (!state.pinned) updateInspector(hit.ix, hit.iy);
        draw();
      }
    });
    canvas.addEventListener("mouseleave", () => {
      hideTooltip();
      if (state.hover) { state.hover = null; draw(); }
    });
    canvas.addEventListener("click", evt => {
      const hit = hitCell(evt);
      if (!hit) return;
      state.pinned = { ix: hit.ix, iy: hit.iy };
      updateInspector(hit.ix, hit.iy);
      draw();
    });
    unpinBtn.addEventListener("click", () => {
      state.pinned = null;
      unpinBtn.style.display = "none";
      draw();
    });

    dsSel.addEventListener("change", () => {
      state.dsIdx = Number(dsSel.value);
      state.pinned = null;
      state.hover = null;
      unpinBtn.style.display = "none";
      buildObsButtons();
      draw();
    });
    scaleSel.addEventListener("change", draw);
    lblChk.addEventListener("change", draw);
    zeroChk.addEventListener("change", draw);

    buildObsButtons();
    return { draw, selectDatasetById: id => { const i = cfg.datasets.findIndex(d => d.id === id); if (i >= 0) { state.dsIdx = i; dsSel.value = i; buildObsButtons(); draw(); } } };
  }

  // ==================== 2D HEXAGONAL & 1ST BZ RENDERER ====================
  function renderHex2D(canvas, cfg) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pad = { l: 50, r: 82, t: 18, b: 42 };
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;
    const size = Math.min(pw, ph);
    const ox = pad.l + (pw - size) / 2;
    const oy = pad.t + (ph - size) / 2;

    const lim = cfg.lim;
    const toPx = x => ox + (x + lim) / (2 * lim) * size;
    const toPy = y => oy + size - (y + lim) / (2 * lim) * size;

    const vals = cfg.vals;
    const finiteVals = vals.filter(v => v !== null && Number.isFinite(v));
    const useLog = !!cfg.log && !cfg.diverging;
    let vmin = cfg.vlim ? cfg.vlim[0] : (finiteVals.length ? Math.min(...finiteVals) : 0);
    let vmax = cfg.vlim ? cfg.vlim[1] : (finiteVals.length ? Math.max(...finiteVals) : 1);
    if (useLog) {
      const pos = finiteVals.filter(v => v > 0);
      const lo = pos.length ? Math.max(Math.min(...pos), Math.max(...pos) * 1e-4) : 1e-4;
      vmin = Math.log10(lo);
      vmax = Math.log10(pos.length ? Math.max(...pos) : 1);
      if (vmax <= vmin) vmax = vmin + 1;
    } else if (cfg.diverging) {
      const m = cfg.vlim ? Math.max(Math.abs(cfg.vlim[0]), Math.abs(cfg.vlim[1])) : Math.max(Math.abs(vmin), Math.abs(vmax), 1e-9);
      vmin = -m; vmax = m;
    } else if (vmax <= vmin) {
      vmax = vmin + 1;
    }

    function colorOf(v) {
      if (v === null || !Number.isFinite(v)) return "#e2e8f0";
      let f;
      if (useLog) {
        f = v <= 0 ? 0 : clamp((Math.log10(v) - vmin) / (vmax - vmin), 0, 1);
      } else {
        f = clamp((v - vmin) / (vmax - vmin), 0, 1);
      }
      return sampleCmap(cfg.cmap, f);
    }

    ctx.fillStyle = "#f8fafc";
    ctx.fillRect(ox, oy, size, size);

    ctx.save();
    ctx.beginPath();
    ctx.rect(ox, oy, size, size);
    ctx.clip();

    const rHex = cfg.hexR || Math.max(2.3, size / (2 * lim) * 0.58);
    const hitPts = [];
    // Periodic tiling for hexagonal real-space lattices so square [-lim, lim]^2 fills seamlessly
    const shifts = [];
    if (cfg.tileL) {
      const L = cfg.tileL;
      const a1x = L, a1y = 0, a2x = 0.5 * L, a2y = 0.5 * Math.sqrt(3) * L;
      for (let n1 = -1; n1 <= 1; n1++) {
        for (let n2 = -1; n2 <= 1; n2++) {
          shifts.push([n1 * a1x + n2 * a2x, n1 * a1y + n2 * a2y]);
        }
      }
    } else if (cfg.drawBZ) {
      const b1x = Math.PI, b1y = -Math.PI / Math.sqrt(3), b2x = 0, b2y = 2 * Math.PI / Math.sqrt(3);
      for (let m1 = -1; m1 <= 1; m1++) {
        for (let m2 = -1; m2 <= 1; m2++) {
          shifts.push([m1 * b1x + m2 * b2x, m1 * b1y + m2 * b2y]);
        }
      }
    } else {
      shifts.push([0, 0]);
    }
    for (const [sx, sy] of shifts) {
      for (let i = 0; i < cfg.xs.length; i++) {
        const x = cfg.xs[i] + sx, y = cfg.ys[i] + sy;
        if (Math.abs(x) > lim + 0.7 || Math.abs(y) > lim + 0.7) continue;
        const px = toPx(x), py = toPy(y);
        ctx.fillStyle = colorOf(vals[i]);
        ctx.beginPath();
        for (let k = 0; k < 6; k++) {
          const a = Math.PI / 6 + k * Math.PI / 3;
          const hx = px + rHex * Math.cos(a), hy = py + rHex * Math.sin(a);
          if (k === 0) ctx.moveTo(hx, hy); else ctx.lineTo(hx, hy);
        }
        ctx.closePath();
        ctx.fill();
        hitPts.push({ px, py, x, y, v: vals[i], e: cfg.errs ? cfg.errs[i] : null });
      }
    }

    // Draw hexagonal 1st Brillouin Zone overlay if momentum space
    if (cfg.drawBZ) {
      const Klen = 2 * Math.PI / 3;
      const verts = [];
      for (let k = 0; k < 6; k++) {
        const ang = k * Math.PI / 3;
        verts.push([Klen * Math.cos(ang), Klen * Math.sin(ang)]);
      }
      ctx.strokeStyle = "#0f172a";
      ctx.lineWidth = 1.6;
      ctx.setLineDash([5, 3]);
      ctx.beginPath();
      verts.forEach((v, idx) => {
        const px = toPx(v[0]), py = toPy(v[1]);
        if (idx === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      });
      ctx.closePath();
      ctx.stroke();
      ctx.setLineDash([]);

      // Symmetry markers: Gamma, +K, -K, M
      const marks = [
        { x: 0, y: 0, lbl: "Γ" },
        { x: Klen, y: 0, lbl: "+K" },
        { x: -Klen, y: 0, lbl: "−K" },
        { x: 0, y: Math.PI / Math.sqrt(3), lbl: "M" }
      ];
      ctx.font = "700 11px sans-serif";
      for (const mk of marks) {
        const px = toPx(mk.x), py = toPy(mk.y);
        ctx.fillStyle = "#ffffff";
        ctx.strokeStyle = "#0f172a";
        ctx.lineWidth = 1.2;
        ctx.beginPath(); ctx.arc(px, py, 3.2, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        ctx.fillStyle = "#0f172a";
        ctx.textAlign = "center"; ctx.textBaseline = "bottom";
        ctx.fillText(mk.lbl, px, py - 5);
      }
    }
    ctx.restore();

    // Frame & ticks
    ctx.strokeStyle = "#334155";
    ctx.lineWidth = 1.1;
    ctx.strokeRect(ox, oy, size, size);
    const ticks = cfg.ticks || niceLinearTicks(-lim, lim, 5);
    ctx.fillStyle = "#334155";
    ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
    for (const tv of ticks) {
      if (tv < -lim - 1e-6 || tv > lim + 1e-6) continue;
      const px = toPx(tv), py = toPy(tv);
      ctx.beginPath(); ctx.moveTo(px, oy + size); ctx.lineTo(px, oy + size + 4); ctx.stroke();
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      ctx.fillText(fmtNum(tv, 3), px, oy + size + 5);
      ctx.beginPath(); ctx.moveTo(ox - 4, py); ctx.lineTo(ox, py); ctx.stroke();
      ctx.textAlign = "right"; ctx.textBaseline = "middle";
      ctx.fillText(fmtNum(tv, 3), ox - 6, py);
    }

    ctx.fillStyle = "#0f172a";
    ctx.font = "600 12px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText(cfg.xLabel, ox + size / 2, h - 4);
    ctx.save();
    ctx.translate(14, oy + size / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    ctx.fillText(cfg.yLabel, 0, 0);
    ctx.restore();

    drawColorbar(ctx, ox + size + 12, oy, 13, size, cfg.cmap, vmin, vmax, cfg.cbLabel, useLog ? "log" : "linear");

    canvas._hexHit = { hitPts, xUnit: cfg.xLabel, yUnit: cfg.yLabel, cbLabel: cfg.cbLabel, extraNote: cfg.extraNote || "" };
    if (!canvas._hexBound) {
      canvas._hexBound = true;
      canvas.addEventListener("mousemove", evt => {
        const st = canvas._hexHit;
        if (!st || !st.hitPts.length) return hideTooltip();
        const rect = canvas.getBoundingClientRect();
        const mx = evt.clientX - rect.left, my = evt.clientY - rect.top;
        let best = null, bestD2 = 16 * 16;
        for (const p of st.hitPts) {
          const d2 = (p.px - mx) ** 2 + (p.py - my) ** 2;
          if (d2 < bestD2) { bestD2 = d2; best = p; }
        }
        if (!best) return hideTooltip();
        showTooltip(evt, `<div class="tt-title">${st.cbLabel}</div>
          <div class="tt-row">(${fmtNum(best.x, 3)}, ${fmtNum(best.y, 3)})</div>
          <div class="tt-row">val = ${fmtValErr(best.v, best.e)}</div>
          ${st.extraNote ? `<div class="tt-row" style="color:#cbd5e1;">${st.extraNote}</div>` : ""}`);
      });
      canvas.addEventListener("mouseleave", hideTooltip);
    }
  }

  // ==================== KAGOME 3-SUBLATTICE HEXAGONAL RENDERER ====================
  function renderKagomeSublattice(canvas, sub) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pad = { l: 52, r: 86, t: 18, b: 42 };
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;
    const xlim = 2.65, ylim = 2.28;
    const scale = Math.min(pw / (2 * xlim), ph / (2 * ylim));
    const cx = pad.l + pw / 2, cy = pad.t + ph / 2;
    const toPx = x => cx + x * scale;
    const toPy = y => cy - y * scale;

    const bx = cx - xlim * scale, by = cy - ylim * scale, bw = 2 * xlim * scale, bh = 2 * ylim * scale;
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(bx, by, bw, bh);

    ctx.save();
    ctx.beginPath(); ctx.rect(bx, by, bw, bh); ctx.clip();

    // Bonds
    ctx.strokeStyle = "#cbd5e1";
    ctx.lineWidth = 1.4;
    for (const [ia, ib] of sub.bonds) {
      ctx.beginPath();
      ctx.moveTo(toPx(sub.x[ia]), toPy(sub.y[ia]));
      ctx.lineTo(toPx(sub.x[ib]), toPy(sub.y[ib]));
      ctx.stroke();
    }

    const vmax = 76.0;
    const hitPts = [];
    for (let i = 0; i < sub.x.length; i++) {
      const px = toPx(sub.x[i]), py = toPy(sub.y[i]);
      const v = sub.v[i];
      ctx.fillStyle = sampleCmap("YlOrRd", clamp(v / vmax, 0, 1));
      ctx.strokeStyle = "#334155";
      ctx.lineWidth = 1.1;
      ctx.beginPath(); ctx.arc(px, py, 8.2, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      hitPts.push({ px, py, x: sub.x[i], y: sub.y[i], v, e: sub.e[i], sub: sub.sub[i] + 1 });
    }
    ctx.restore();

    ctx.strokeStyle = "#334155";
    ctx.lineWidth = 1.1;
    ctx.strokeRect(bx, by, bw, bh);
    ctx.fillStyle = "#334155";
    ctx.font = "11px " + getComputedStyle(document.body).fontFamily;
    for (const tv of [-2, -1, 0, 1, 2]) {
      const px = toPx(tv), py = toPy(tv);
      ctx.beginPath(); ctx.moveTo(px, by + bh); ctx.lineTo(px, by + bh + 4); ctx.stroke();
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      ctx.fillText(String(tv), px, by + bh + 5);
      ctx.beginPath(); ctx.moveTo(bx - 4, py); ctx.lineTo(bx, py); ctx.stroke();
      ctx.textAlign = "right"; ctx.textBaseline = "middle";
      ctx.fillText(String(tv), bx - 6, py);
    }
    ctx.fillStyle = "#0f172a";
    ctx.font = "600 12px sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("r_x (bond units)", cx, h - 4);
    ctx.save();
    ctx.translate(15, cy);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    ctx.fillText("r_y (bond units)", 0, 0);
    ctx.restore();

    drawColorbar(ctx, bx + bw + 14, by, 14, bh, "YlOrRd", 0, vmax, "⟨n_{a,0} n_{a,r}⟩", "linear");

    canvas._subHit = hitPts;
    if (!canvas._subBound) {
      canvas._subBound = true;
      canvas.addEventListener("mousemove", evt => {
        const pts = canvas._subHit || [];
        const rect = canvas.getBoundingClientRect();
        const mx = evt.clientX - rect.left, my = evt.clientY - rect.top;
        let best = null, bestD2 = 14 * 14;
        for (const p of pts) {
          const d2 = (p.px - mx) ** 2 + (p.py - my) ** 2;
          if (d2 < bestD2) { bestD2 = d2; best = p; }
        }
        if (!best) return hideTooltip();
        showTooltip(evt, `<div class="tt-title">Kagome Sublattice ${best.sub}</div>
          <div class="tt-row">r = (${fmtNum(best.x, 3)}, ${fmtNum(best.y, 3)})</div>
          <div class="tt-row">⟨n_{a,0} n_{a,r}⟩ = ${fmtValErr(best.v, best.e)}</div>`);
      });
      canvas.addEventListener("mouseleave", hideTooltip);
    }
  }

  // ==================== TAB NAVIGATION ====================
  let activeTab = "overview";
  const tabRedrawHooks = {};

  function switchTab(tabName) {
    activeTab = tabName;
    document.querySelectorAll("#main-tabs .tab-btn").forEach(b => {
      b.classList.toggle("active", b.dataset.tab === tabName);
    });
    document.querySelectorAll(".tab-panel").forEach(p => {
      p.classList.toggle("active", p.id === "tab-" + tabName);
    });
    requestAnimationFrame(() => {
      if (tabRedrawHooks[tabName]) tabRedrawHooks[tabName]();
    });
  }

  document.querySelectorAll("#main-tabs .tab-btn").forEach(btn => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  // ==================== INIT TAB 1: OVERVIEW ====================
  function initOverview() {
    document.getElementById("ftr-stamp").textContent = `Built ${DATA.meta.generated_utc} · Schema ${DATA.meta.schema_version}`;
    document.getElementById("ds-count").textContent = DATA.meta.n_datasets;

    const kpis = [
      { label: "Curated Datasets", val: DATA.meta.n_datasets, sub: "All NPZ, CSV & JSON in reproducibility/data/" },
      { label: "Triangular Lattice", val: "L ≤ 60", sub: "Up to 3,600 sites · 1,008 droplet scaling points" },
      { label: "Kagome Lattice", val: "L ≤ 48", sub: "Up to 6,912 sites · PSF, Hexagonal & Single-Site" },
      { label: "QuSpin ED Validation", val: "164 pts", sub: "Triangular L=2,3 & Kagome L=2 (U₁ & U₂ scans)" }
    ];
    const kpiEl = document.getElementById("overview-kpis");
    kpiEl.innerHTML = kpis.map(k => `<div class="kpi"><div class="kpi-label">${k.label}</div><div class="kpi-val">${k.val}</div><div class="kpi-sub">${k.sub}</div></div>`).join("");

    // REQ table
    const reqBody = document.querySelector("#req-table tbody");
    reqBody.innerHTML = DATA.overview.project_state.reqs.map(r => {
      const cls = r.status_tag === "HARVESTED" ? "badge-harvested" : (r.status_tag === "RUNNING" ? "badge-running" : "badge-queued");
      return `<tr><td class="mono"><strong>${r.id}</strong></td><td class="mono">${r.target}</td><td>${r.description}</td><td><span class="badge ${cls}">${r.status_tag}</span> <span style="font-size:11.5px;color:var(--text-muted);">${r.status_detail.replace(r.status_tag, "").trim()}</span></td></tr>`;
    }).join("");

    // Figure table
    const figBody = document.querySelector("#fig-table tbody");
    figBody.innerHTML = DATA.overview.project_state.figures.map(f => `<tr><td><strong>${f.figure}</strong></td><td class="mono">${f.file}</td><td class="mono" style="font-size:11.5px;">${f.datasets}</td><td>${f.claim}</td></tr>`).join("");

    // Provenance patches
    const provEl = document.getElementById("prov-list");
    provEl.innerHTML = "<strong>Provenance Patches Recorded in manifest.json:</strong><ul style='margin:6px 0 0;padding-left:18px;'>" +
      DATA.meta.provenance_updates.map(p => `<li><code>${p.patch_id}</code> (${p.solver_commit}): ${p.summary}</li>`).join("") + "</ul>";

    // Dataset matrix
    const catSel = document.getElementById("cat-filter");
    const stSel = document.getElementById("status-filter");
    const srch = document.getElementById("ds-search");
    const dsBody = document.querySelector("#dataset-table tbody");

    function renderDsTable() {
      const cat = catSel.value, st = stSel.value, q = srch.value.trim().toLowerCase();
      const filtered = DATA.overview.catalog.filter(d => {
        if (cat !== "all" && d.category !== cat) return false;
        if (st === "main" && !d.badges.some(b => b.includes("Main"))) return false;
        if (st === "sm" && !d.badges.some(b => b.includes("SM"))) return false;
        if (st === "atlas" && !d.badges.some(b => b.includes("Extended"))) return false;
        if (q && !(d.path.toLowerCase().includes(q) || d.description.toLowerCase().includes(q))) return false;
        return true;
      });
      dsBody.innerHTML = filtered.map(d => {
        const bhtml = d.badges.map(b => {
          const c = b.includes("Main") ? "badge-main" : (b.includes("SM") ? "badge-sm" : "badge-atlas");
          return `<span class="badge ${c}">${b}</span>`;
        }).join(" ");
        return `<tr>
          <td class="mono">${d.path}</td>
          <td>${d.category}</td>
          <td>${bhtml}</td>
          <td class="mono" style="font-size:11.5px;">${d.shape}</td>
          <td class="mono">${d.size_kb} KB</td>
          <td>${d.description}</td>
          <td><button class="mini-btn" data-jump="${d.tab}">Open →</button></td>
        </tr>`;
      }).join("");
      dsBody.querySelectorAll("button[data-jump]").forEach(btn => {
        btn.addEventListener("click", () => switchTab(btn.dataset.jump));
      });
    }
    catSel.addEventListener("change", renderDsTable);
    stSel.addEventListener("change", renderDsTable);
    srch.addEventListener("input", renderDsTable);
    renderDsTable();
  }

  // ==================== INIT TAB 2: TRIANGULAR ====================
  function initTriangular() {
    const triPD = createPhaseDiagramController({
      datasets: DATA.tri_pd,
      defaultObs: "R_SF_K",
      obsOrder: ["R_SF_K", "IPR", "xi", "C_NN", "S_SF_K", "S_SF_Gamma", "R_DW", "R_PSF_Gamma", "C_SF", "S_PSF_Gamma"],
      obsLabels: { R_SF_K: "R_SF(K)", IPR: "IPR", xi: "ξ", C_NN: "C_NN", S_SF_K: "S_SF(K)", S_SF_Gamma: "S_SF(Γ)", R_DW: "R_DW", R_PSF_Gamma: "R_PSF(Γ)", C_SF: "C_SF", S_PSF_Gamma: "S_PSF(Γ)" },
      dsSelectId: "tri-pd-ds", obsBtnsId: "tri-pd-obs-btns", scaleSelectId: "tri-pd-scale",
      labelsChkId: "tri-pd-labels", zeroWrapId: "tri-pd-zero-wrap", zeroChkId: "tri-pd-zero",
      canvasId: "tri-pd-canvas", badgeId: "tri-pd-badge", descId: "tri-pd-desc", captionId: "tri-pd-caption",
      coordsId: "tri-pd-coords", insRowsId: "tri-pd-ins-rows", unpinId: "tri-pd-unpin",
      regimeLabels: {
        tri_L36_U1_n: [{ x: 1.4, y: 24, text: "Superfluid Droplet" }, { x: 2.5, y: 0.04, text: "Uniform SF" }],
        tri_L36_U1_U2: [{ x: 0.05, y: 2.2, text: "Superfluid\nDroplet" }, { x: 0.005, y: 0.02, text: "Uniform SF" }],
        tri_L18_U1_U2: [{ x: 0.1, y: 2.0, text: "Localized" }, { x: 0.005, y: 0.02, text: "Uniform SF" }]
      }
    });

    // B. Triangular 2D & 1D Snapshots
    let triSnapMode = "sf_r";
    const triSnapBtns = document.querySelectorAll("#tri-snap-mode-btns .pill-btn");
    const triSnapLog = document.getElementById("tri-snap-log");
    const triSnapLogWrap = document.getElementById("tri-snap-log-wrap");
    const triSnap1dWrap = document.getElementById("tri-snap-1d-obs-wrap");
    const triSnap1dSel = document.getElementById("tri-snap-1d-sel");

    function drawTriSnapshots() {
      const cL = document.getElementById("tri-snap-left");
      const cR = document.getElementById("tri-snap-right");
      const sSF = DATA.tri_snap.sf;
      const sDR = DATA.tri_snap.droplet;
      const useLog = triSnapLog.checked;

      triSnap1dWrap.style.display = triSnapMode === "1d" ? "inline-flex" : "none";
      triSnapLogWrap.style.display = triSnapMode === "sf_r" ? "none" : "inline-flex";

      if (triSnapMode === "1d") {
        const ch = triSnap1dSel.value;
        document.getElementById("tri-snap-left-title").textContent = ch === "sf" ? "1D Radial Bragg-Sublattice C_SF(r)/C_SF(0)" : "1D Radial Density Correlation ⟨n_r n_0⟩/n²";
        document.getElementById("tri-snap-right-title").textContent = ch === "sf" ? "1D BZ Path M → Γ → K → M: S_SF(k)" : "1D BZ Path M → Γ → K → M: S_n(k)";
        document.getElementById("tri-snap-left-badge").textContent = "Main Fig. 1d";
        document.getElementById("tri-snap-right-badge").textContent = "Extended BZ Cut";

        const radKey = ch === "sf" ? "rad_sf" : "rad_nn";
        renderXYPlot(cL, {
          xLabel: "Distance r / a",
          yLabel: ch === "sf" ? "C_SF(r) / C_SF(0)" : "⟨n_r n_0⟩ / n²",
          xLog: false,
          yLog: useLog || ch === "sf",
          ylim: (useLog || ch === "sf") ? (ch === "sf" ? [2e-5, 2.5] : null) : null,
          legendLoc: ch === "sf" ? "bl" : "tr",
          series: [
            { name: "Uniform SF (U₁=0.05, n=1)", color: "#1d4ed8", marker: "circle", pts: sSF[radKey].r.map((r, i) => ({ x: r, y: Math.max(sSF[radKey].v[i], 1e-6), e: sSF[radKey].e[i] })) },
            { name: "Droplet (U₁=5, n=32)", color: "#c05621", marker: "square", pts: sDR[radKey].r.map((r, i) => ({ x: r, y: Math.max(sDR[radKey].v[i], 1e-6), e: sDR[radKey].e[i] })) }
          ]
        });

        const bzKey = ch === "sf" ? "sf_k" : "sn_k";
        const bzErr = ch === "sf" ? "sf_k_err" : "sn_k_err";
        const bz = sSF.bz_path;
        renderXYPlot(cR, {
          xLabel: "Brillouin Zone Path",
          yLabel: ch === "sf" ? "S_SF(k)" : "S_n(k)",
          xLog: false,
          yLog: useLog,
          customXTicks: bz.ticks.map((t, i) => ({ v: t, lbl: bz.labels[i] })),
          legendLoc: "tl",
          series: [
            { name: "Uniform SF (U₁=0.05, n=1)", color: "#1d4ed8", marker: "circle", pts: bz.s.map((s, i) => ({ x: s, y: sSF.bz_path[bzKey][i], e: sSF.bz_path[bzErr][i] })) },
            { name: "Droplet (U₁=5, n=32)", color: "#c05621", marker: "square", pts: bz.s.map((s, i) => ({ x: s, y: sDR.bz_path[bzKey][i], e: sDR.bz_path[bzErr][i] })) }
          ]
        });
        document.getElementById("tri-snap-left-cap").textContent = ch === "sf" ? "Uniform SF stays flat near 1; Droplet decays exponentially over droplet radius ξ." : "Uniform SF stays flat at 1; Droplet peaks sharply at ~25× background density.";
        document.getElementById("tri-snap-right-cap").textContent = "Exact L=36 reciprocal grid points along M → Γ → K → M.";
        return;
      }

      document.getElementById("tri-snap-left-title").textContent = sSF.title;
      document.getElementById("tri-snap-right-title").textContent = sDR.title;
      document.getElementById("tri-snap-left-badge").textContent = sSF.badge;
      document.getElementById("tri-snap-right-badge").textContent = sDR.badge;

      if (triSnapMode === "sf_r") {
        const drawOne = (cv, snap) => renderHex2D(cv, {
          xs: snap.rx, ys: snap.ry, vals: snap.sf_r, errs: snap.sf_r_err, tileL: snap.L,
          lim: 15, ticks: [-12, -6, 0, 6, 12], cmap: "RdBu", diverging: true, vlim: [-1, 1],
          xLabel: "r_x / a", yLabel: "r_y / a", cbLabel: "C_SF(r) / C_SF(0)",
          extraNote: `C_SF(0) = ${snap.sf0}`
        });
        drawOne(cL, sSF); drawOne(cR, sDR);
        document.getElementById("tri-snap-left-cap").textContent = "Long-range 120° 3-sublattice phase coherence (+1 blue, −1/2 red) across the full torus.";
        document.getElementById("tri-snap-right-cap").textContent = "120° phase signs preserved inside the localized droplet core, decaying to 0 (white) outside.";
      } else if (triSnapMode === "nn_r") {
        renderHex2D(cL, {
          xs: sSF.rx, ys: sSF.ry, vals: sSF.nn_r, errs: sSF.nn_r_err, tileL: sSF.L,
          lim: 15, ticks: [-12, -6, 0, 6, 12], cmap: "YlOrRd", log: useLog, vlim: useLog ? null : [0, 2.2],
          xLabel: "r_x / a", yLabel: "r_y / a", cbLabel: "⟨n_r n_0⟩ / n²"
        });
        renderHex2D(cR, {
          xs: sDR.rx, ys: sDR.ry, vals: sDR.nn_r, errs: sDR.nn_r_err, tileL: sDR.L,
          lim: 15, ticks: [-12, -6, 0, 6, 12], cmap: "YlOrRd", log: useLog, vlim: useLog ? null : [0, 25],
          xLabel: "r_x / a", yLabel: "r_y / a", cbLabel: "⟨n_r n_0⟩ / n²"
        });
        document.getElementById("tri-snap-left-cap").textContent = "Spatially uniform density (≈ 1.0 everywhere except tiny on-site bunching).";
        document.getElementById("tri-snap-right-cap").textContent = "Self-bound localized droplet core (peak ⟨n_0²⟩/n² ≈ 25.3, vacuum outside).";
      } else if (triSnapMode === "sf_k") {
        const drawK = (cv, snap) => renderHex2D(cv, {
          xs: snap.kx, ys: snap.ky, vals: snap.sf_k, errs: snap.sf_k_err,
          lim: 2.35, ticks: [-2, -1, 0, 1, 2], cmap: "Inferno", log: useLog, drawBZ: true, hexR: 4.5,
          xLabel: "k_x", yLabel: "k_y", cbLabel: "S_SF(k)"
        });
        drawK(cL, sSF); drawK(cR, sDR);
        document.getElementById("tri-snap-left-cap").textContent = "Resolution-limited Bragg peaks at ±K corners of the 1st Brillouin zone.";
        document.getElementById("tri-snap-right-cap").textContent = "Broadened ±K peaks with finite momentum width Δk ~ 1/ξ.";
      } else if (triSnapMode === "sn_k") {
        const drawK = (cv, snap) => renderHex2D(cv, {
          xs: snap.kx, ys: snap.ky, vals: snap.sn_k, errs: snap.sn_k_err,
          lim: 2.35, ticks: [-2, -1, 0, 1, 2], cmap: "Viridis", log: useLog, drawBZ: true, hexR: 4.5,
          xLabel: "k_x", yLabel: "k_y", cbLabel: "S_n(k)"
        });
        drawK(cL, sSF); drawK(cR, sDR);
        document.getElementById("tri-snap-left-cap").textContent = "Featureless density structure factor (~10⁻³) in uniform superfluid.";
        document.getElementById("tri-snap-right-cap").textContent = "Intense Γ-point form-factor peak (S_n(0) ≈ 836) signaling real-space droplet clustering.";
      }
    }

    triSnapBtns.forEach(btn => {
      btn.addEventListener("click", () => {
        triSnapMode = btn.dataset.mode;
        triSnapBtns.forEach(b => b.classList.toggle("active", b === btn));
        drawTriSnapshots();
      });
    });
    triSnapLog.addEventListener("change", drawTriSnapshots);
    triSnap1dSel.addEventListener("change", drawTriSnapshots);

    // C. Droplet Power-Law Scaling Workbench
    const dRows = DATA.droplet.rows;
    const dNames = DATA.droplet.datasets;
    const u2OnlyIdx = dNames.indexOf("L18_beta32_dtau0.005_U2ratio-0.001");
    let dropView = "xi_collapse";
    const presetSel = document.getElementById("drop-preset");
    const boxChk = document.getElementById("drop-boxfilter");
    const theoryChk = document.getElementById("drop-show-theory");
    const u1Box = document.getElementById("drop-u1-checks");
    const lBox = document.getElementById("drop-l-checks");
    const fitBanner = document.getElementById("drop-fit-banner");

    const allU1s = [...new Set(dRows.map(r => r[5]))].sort((a, b) => a - b);
    const allLs = [...new Set(dRows.map(r => r[1]))].sort((a, b) => a - b);
    const activeU1 = new Set([5, 10, 50, 100]);
    const activeL = new Set(allLs);
    let activeDatasetFilter = null; // null or Set of ds names
    let activeNRange = null; // null or [Nmin, Nmax]

    function rebuildDropChecks() {
      const isU2 = (dropView === "u2_collapse");
      const availU1 = [...new Set(dRows.filter(r => isU2 ? r[0] === u2OnlyIdx : r[0] !== u2OnlyIdx).map(r => r[5]))].sort((a, b) => a - b);
      const availL = [...new Set(dRows.filter(r => isU2 ? r[0] === u2OnlyIdx : r[0] !== u2OnlyIdx).map(r => r[1]))].sort((a, b) => a - b);

      u1Box.innerHTML = "";
      availU1.forEach((u, idx) => {
        const lbl = document.createElement("label");
        lbl.className = "check-pill";
        const col = PALETTE[idx % PALETTE.length];
        lbl.innerHTML = `<input type="checkbox" ${activeU1.has(u) ? "checked" : ""}><span class="swatch" style="background:${col};"></span>${u}`;
        lbl.querySelector("input").addEventListener("change", e => {
          if (e.target.checked) activeU1.add(u); else activeU1.delete(u);
          drawDroplet();
        });
        u1Box.appendChild(lbl);
      });

      lBox.innerHTML = "";
      availL.forEach(L => {
        const lbl = document.createElement("label");
        lbl.className = "check-pill";
        lbl.innerHTML = `<input type="checkbox" ${activeL.has(L) ? "checked" : ""}>L=${L}`;
        lbl.querySelector("input").addEventListener("change", e => {
          if (e.target.checked) activeL.add(L); else activeL.delete(L);
          drawDroplet();
        });
        lBox.appendChild(lbl);
      });
    }

    function applyDropPreset(p) {
      activeU1.clear(); activeL.clear();
      activeDatasetFilter = null; activeNRange = null;
      if (dropView === "u2_collapse") {
        [1, 2, 5, 10].forEach(v => activeU1.add(v));
        activeL.add(18);
        boxChk.checked = false;
      } else if (p === "main_fig1e") {
        [5, 10, 50, 100].forEach(v => activeU1.add(v));
        allLs.forEach(v => activeL.add(v));
        activeNRange = [1000, 1.2e5];
        boxChk.checked = true;
      } else if (p === "l21_strong") {
        [50, 70, 90, 100].forEach(v => activeU1.add(v));
        activeL.add(21);
        activeDatasetFilter = new Set(["L21_beta32_dtau0.005"]);
        activeNRange = [2000, 1e5];
        boxChk.checked = true;
      } else if (p === "l21_b256") {
        [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000].forEach(v => activeU1.add(v));
        activeL.add(21);
        activeDatasetFilter = new Set(["L21_beta256_dtau0.001"]);
        boxChk.checked = true;
      } else if (p === "multi_l") {
        [5, 10].forEach(v => activeU1.add(v));
        [30, 36, 42, 48, 54, 60].forEach(v => activeL.add(v));
        activeDatasetFilter = new Set(["varyLN_U1_5_beta32", "varyLN_U1_10_beta32"]);
        activeNRange = [200, 2.5e5];
        boxChk.checked = false;
      } else if (p === "l30_dt001") {
        [50, 100].forEach(v => activeU1.add(v));
        activeL.add(30);
        activeDatasetFilter = new Set(["varyLN_U1_50_beta32_dtau0.001", "varyLN_U1_100_beta32_dtau0.001"]);
        boxChk.checked = true;
      } else {
        // unfiltered raw diagnostic
        allU1s.forEach(v => activeU1.add(v));
        allLs.forEach(v => activeL.add(v));
        boxChk.checked = false;
      }
      rebuildDropChecks();
      drawDroplet();
    }

    function fitLogOLS(pts) {
      const valid = pts.filter(p => p.x > 0 && p.y > 0 && Number.isFinite(p.x) && Number.isFinite(p.y));
      const n = valid.length;
      if (n < 3) return null;
      let sx = 0, sy = 0;
      const lx = [], ly = [];
      for (const p of valid) {
        const a = Math.log10(p.x), b = Math.log10(p.y);
        lx.push(a); ly.push(b); sx += a; sy += b;
      }
      const mx = sx / n, my = sy / n;
      let sxx = 0, sxy = 0, syy = 0;
      for (let i = 0; i < n; i++) {
        const dx = lx[i] - mx, dy = ly[i] - my;
        sxx += dx * dx; sxy += dx * dy; syy += dy * dy;
      }
      if (sxx < 1e-12) return null;
      const slope = sxy / sxx;
      const intercept = my - slope * mx;
      let sse = 0;
      for (let i = 0; i < n; i++) {
        const r = ly[i] - (intercept + slope * lx[i]);
        sse += r * r;
      }
      const se = Math.sqrt((sse / Math.max(1, n - 2)) / sxx);
      const r2 = syy > 1e-12 ? 1 - sse / syy : 1;
      return { slope, se, intercept, r2, n, xMin: Math.pow(10, Math.min(...lx)), xMax: Math.pow(10, Math.max(...lx)) };
    }

    function drawDroplet() {
      const isU2 = (dropView === "u2_collapse");
      const filtered = dRows.filter(r => {
        const dsName = dNames[r[0]];
        if (isU2) {
          if (r[0] !== u2OnlyIdx) return false;
        } else {
          if (r[0] === u2OnlyIdx) return false;
          if (activeDatasetFilter && !activeDatasetFilter.has(dsName)) return false;
        }
        if (!activeU1.has(r[5]) || !activeL.has(r[1])) return false;
        if (activeNRange && (r[4] < activeNRange[0] || r[4] > activeNRange[1])) return false;
        if (boxChk.checked && (r[7] >= 0.45 * r[1] || r[7] <= 1.3)) return false;
        return true;
      });

      const byU1 = new Map();
      const flatPts = [];
      for (const r of filtered) {
        const dsName = dNames[r[0]], L = r[1], N = r[4], u1 = r[5], xi = r[7], xie = r[8], neff = r[9], neffe = r[10];
        let y, ye;
        if (dropView === "xi_collapse") {
          const fac = Math.pow(u1, 1 / 6);
          y = xi * fac; ye = xie * fac;
        } else if (dropView === "xi_raw" || dropView === "u2_collapse") {
          y = xi; ye = xie;
        } else if (dropView === "neff_collapse") {
          const fac = Math.pow(u1, -1 / 3);
          y = neff * fac; ye = neffe * fac;
        } else {
          y = neff; ye = neffe;
        }
        const pt = { x: N, y, e: ye, meta: `L=${L}, U₁=${u1}, ξ=${fmtNum(xi,3)}, n_eff=${fmtNum(neff,3)} (${dsName})` };
        if (!byU1.has(u1)) byU1.set(u1, []);
        byU1.get(u1).push(pt);
        flatPts.push(pt);
      }

      const sortedU1 = [...byU1.keys()].sort((a, b) => a - b);
      const availU1 = [...new Set(dRows.filter(r => isU2 ? r[0] === u2OnlyIdx : r[0] !== u2OnlyIdx).map(r => r[5]))].sort((a, b) => a - b);
      const series = sortedU1.map((u1, idx) => {
        const pts = byU1.get(u1).sort((a, b) => a.x - b.x);
        const ci = Math.max(0, availU1.indexOf(u1));
        return {
          name: `U₁=${u1}`,
          color: PALETTE[ci % PALETTE.length],
          marker: MARKERS[idx % MARKERS.length],
          line: isU2,
          pts
        };
      });

      const guides = [];
      const hlines = [];
      const fit = (!isU2) ? fitLogOLS(flatPts) : null;
      const targetSlope = (dropView.startsWith("neff")) ? (2 / 3) : (1 / 6);

      if (isU2) {
        hlines.push({ y: 1.0, color: "#64748b", label: "Single-site collapse (ξ = 1)" });
        fitBanner.innerHTML = `<span>Attractive U₂ = −10⁻³ U₁ Destabilization (L=18): <span class="fit-stat">${flatPts.length} points</span> — finite droplet collapses sharply onto single site (ξ → 1) above critical N<sub>tot</sub>.</span>`;
      } else if (fit) {
        const x0 = fit.xMin, x1 = fit.xMax;
        guides.push({
          name: `Live OLS (α=${fit.slope.toFixed(4)})`,
          color: "#dc2626",
          lw: 1.7,
          dash: [3, 3],
          pts: [
            { x: x0, y: Math.pow(10, fit.intercept + fit.slope * Math.log10(x0)) },
            { x: x1, y: Math.pow(10, fit.intercept + fit.slope * Math.log10(x1)) }
          ]
        });
        if (theoryChk.checked) {
          const midX = Math.sqrt(x0 * x1);
          const midY = Math.pow(10, fit.intercept + fit.slope * Math.log10(midX));
          const cTh = midY / Math.pow(midX, targetSlope);
          guides.push({
            name: `Bogoliubov (${dropView.startsWith("neff") ? "2/3" : "1/6"})`,
            color: "#0f172a",
            lw: 1.5,
            dash: [6, 4],
            pts: [
              { x: x0, y: cTh * Math.pow(x0, targetSlope) },
              { x: x1, y: cTh * Math.pow(x1, targetSlope) }
            ]
          });
        }
        const arch = DATA.droplet.fit_summary.empirical_fits.varyLN_joint_U1_5_to_100;
        fitBanner.innerHTML = `
          <span>Live Log-Log OLS (${fit.n} visible pts): <span class="fit-stat">slope = ${fit.slope.toFixed(4)} ± ${fit.se.toFixed(4)}</span> (R² = ${fit.r2.toFixed(4)})</span>
          <span>Bogoliubov theory: <span class="fit-stat">${dropView.startsWith("neff") ? "2/3 = 0.6667" : "1/6 = 0.1667"}</span></span>
          <span style="color:var(--text-muted);">Archived joint U₁=5..100 fit: α=${arch.alpha}±${arch.alpha_se}, β=${arch.beta}±${arch.beta_se}</span>`;
      } else {
        fitBanner.innerHTML = `<span>Select at least 3 points to compute live OLS power-law exponent.</span>`;
      }

      const yLabels = {
        xi_collapse: "Rescaled extent ξ · (U₁/t)^(1/6)",
        xi_raw: "Droplet extent ξ = IPR^(−1/2)",
        neff_collapse: "Rescaled density n_eff · (U₁/t)^(−1/3)",
        neff_raw: "Effective internal density n_eff = N_tot / ξ²",
        u2_collapse: "Droplet extent ξ (U₂ = −10⁻³ U₁, L=18)"
      };
      renderXYPlot(document.getElementById("drop-canvas"), {
        xLabel: "Total boson number N_tot = 2 N_b",
        yLabel: yLabels[dropView],
        xLog: true,
        yLog: !isU2,
        legendLoc: isU2 ? "tr" : "tl",
        series,
        guides,
        hlines
      });
      document.getElementById("drop-caption").textContent = `Showing ${flatPts.length} of ${dRows.length} total points. Hover any marker for exact (L, U₁, N_tot, ξ, n_eff, source dataset).`;
    }

    document.querySelectorAll("#drop-view-btns .pill-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        dropView = btn.dataset.view;
        document.querySelectorAll("#drop-view-btns .pill-btn").forEach(b => b.classList.toggle("active", b === btn));
        if (dropView === "u2_collapse") applyDropPreset("u2");
        else applyDropPreset(presetSel.value);
      });
    });
    presetSel.addEventListener("change", () => {
      if (dropView === "u2_collapse") {
        dropView = "xi_collapse";
        document.querySelectorAll("#drop-view-btns .pill-btn").forEach(b => b.classList.toggle("active", b.dataset.view === "xi_collapse"));
      }
      applyDropPreset(presetSel.value);
    });
    boxChk.addEventListener("change", drawDroplet);
    theoryChk.addEventListener("change", drawDroplet);
    document.getElementById("drop-u1-all").addEventListener("click", () => {
      const isU2 = (dropView === "u2_collapse");
      dRows.filter(r => isU2 ? r[0] === u2OnlyIdx : r[0] !== u2OnlyIdx).forEach(r => activeU1.add(r[5]));
      activeDatasetFilter = null; activeNRange = null;
      rebuildDropChecks(); drawDroplet();
    });
    document.getElementById("drop-u1-none").addEventListener("click", () => { activeU1.clear(); rebuildDropChecks(); drawDroplet(); });
    document.getElementById("drop-l-all").addEventListener("click", () => { allLs.forEach(L => activeL.add(L)); activeDatasetFilter = null; activeNRange = null; rebuildDropChecks(); drawDroplet(); });
    document.getElementById("drop-l-none").addEventListener("click", () => { activeL.clear(); rebuildDropChecks(); drawDroplet(); });

    // D. Triangular Collapsible Crossover Scans
    const tsSel = document.getElementById("tri-scan-ds");
    const tsObsBox = document.getElementById("tri-scan-obs-btns");
    const tsLBox = document.getElementById("tri-scan-l-checks");
    const tsXlog = document.getElementById("tri-scan-xlog");
    const tsRef = document.getElementById("tri-scan-ref");
    let tsIdx = 0, tsObs = "R_SF_K";
    const tsActiveL = new Set();

    DATA.tri_scans.forEach((sc, i) => {
      const opt = document.createElement("option");
      opt.value = i;
      opt.textContent = `${sc.title} [${sc.badge}]`;
      tsSel.appendChild(opt);
    });

    function syncTriScanControls() {
      const sc = DATA.tri_scans[tsIdx];
      if (!sc.obs[tsObs]) tsObs = Object.keys(sc.obs)[0];
      tsObsBox.innerHTML = "";
      for (const [k, ob] of Object.entries(sc.obs)) {
        const b = document.createElement("button");
        b.className = "pill-btn" + (tsObs === k ? " active" : "");
        b.textContent = ob.label;
        b.addEventListener("click", () => { tsObs = k; syncTriScanControls(); drawTriScan(); });
        tsObsBox.appendChild(b);
      }
      tsActiveL.clear();
      sc.L_list.forEach(L => tsActiveL.add(L));
      rebuildTriScanLChecks();
    }

    function rebuildTriScanLChecks() {
      const sc = DATA.tri_scans[tsIdx];
      tsLBox.innerHTML = "";
      sc.L_list.forEach((L, idx) => {
        const lbl = document.createElement("label");
        lbl.className = "check-pill";
        lbl.innerHTML = `<input type="checkbox" ${tsActiveL.has(L) ? "checked" : ""}><span class="swatch" style="background:${PALETTE[idx % PALETTE.length]};"></span>L=${L}`;
        lbl.querySelector("input").addEventListener("change", e => {
          if (e.target.checked) tsActiveL.add(L); else tsActiveL.delete(L);
          drawTriScan();
        });
        tsLBox.appendChild(lbl);
      });
    }

    function drawTriScan() {
      const sc = DATA.tri_scans[tsIdx];
      const ob = sc.obs[tsObs];
      const series = [];
      sc.L_list.forEach((L, li) => {
        if (!tsActiveL.has(L)) return;
        const pts = sc.U1_list.map((u1, ui) => ({ x: u1, y: ob.val[li][ui], e: ob.err ? ob.err[li][ui] : null, meta: `L=${L}` }));
        series.push({ name: `L=${L}`, color: PALETTE[li % PALETTE.length], marker: MARKERS[li % MARKERS.length], pts });
      });
      renderXYPlot(document.getElementById("tri-scan-canvas"), {
        xLabel: "U₁ / t",
        yLabel: ob.label,
        xLog: tsXlog.checked,
        yLog: false,
        legendLoc: "bl",
        hlines: (tsRef.checked && tsObs.startsWith("R_")) ? [{ y: 0.5, label: "0.5" }] : [],
        series
      });
      document.getElementById("tri-scan-caption").textContent = `${sc.subtitle} · ${sc.U1_list.length} U₁ points.`;
    }

    tsSel.addEventListener("change", () => { tsIdx = Number(tsSel.value); syncTriScanControls(); drawTriScan(); });
    tsXlog.addEventListener("change", drawTriScan);
    tsRef.addEventListener("change", drawTriScan);
    document.getElementById("tri-scan-l-all").addEventListener("click", () => { DATA.tri_scans[tsIdx].L_list.forEach(L => tsActiveL.add(L)); rebuildTriScanLChecks(); drawTriScan(); });
    document.getElementById("tri-scan-l-none").addEventListener("click", () => { tsActiveL.clear(); rebuildTriScanLChecks(); drawTriScan(); });
    document.getElementById("tri-scans-details").addEventListener("toggle", () => { if (document.getElementById("tri-scans-details").open) requestAnimationFrame(drawTriScan); });

    applyDropPreset("main_fig1e");
    syncTriScanControls();

    tabRedrawHooks.triangular = () => {
      triPD.draw();
      drawTriSnapshots();
      drawDroplet();
      if (document.getElementById("tri-scans-details").open) drawTriScan();
    };
  }

  // ==================== INIT TAB 3: KAGOME ====================
  function initKagome() {
    const kagPD = createPhaseDiagramController({
      datasets: DATA.kag_pd,
      defaultObs: "IPR",
      obsOrder: ["IPR", "C_NN", "R_PSF_Gamma", "S_PSF_Gamma", "S_SF_Gamma", "S_SF_K", "R_SF_K", "R_DW", "C_PSF", "C_SF"],
      obsLabels: { IPR: "IPR", C_NN: "C_NN", R_PSF_Gamma: "R_PSF(Γ)", S_PSF_Gamma: "S_PSF(Γ)", S_SF_Gamma: "S_SF(Γ)", S_SF_K: "S_SF(K)", R_SF_K: "R_SF(K)", R_DW: "R_DW", C_PSF: "C_PSF", C_SF: "C_SF" },
      dsSelectId: "kag-pd-ds", obsBtnsId: "kag-pd-obs-btns", scaleSelectId: "kag-pd-scale",
      labelsChkId: "kag-pd-labels", zeroWrapId: "kag-pd-zero-wrap", zeroChkId: "kag-pd-zero",
      canvasId: "kag-pd-canvas", badgeId: "kag-pd-badge", descId: "kag-pd-desc", captionId: "kag-pd-caption",
      coordsId: "kag-pd-coords", insRowsId: "kag-pd-ins-rows", unpinId: "kag-pd-unpin",
      regimeLabels: {
        kag_L12_U1_n: [
          { x: 4.7, y: 1.6, text: "Hexagonal Collapse" },
          { x: 2.6, y: 0.0005, text: "Pair Superfluid" },
          { x: 2e4, y: 1.0, text: "n > 100 excluded\nfrom Fig. 2a\n(cold-start hysteresis)" },
          { x: 0.055, y: 360, text: "Finite-N\ncluster" }
        ],
        kag_L12_U1_U2: [
          { x: 0.0036, y: 0.00026, text: "Pair\nSuperfluid" },
          { x: 0.030, y: 0.0028, text: "Hexagonal\nCollapse" },
          { x: 0.88, y: 0.028, text: "Single-Site\nCollapse" }
        ]
      }
    });

    // B. Kagome Correlation Explorer
    let kagSnapKey = "psf_L48";
    let kag2dMode = "real";
    const kagBzLog = document.getElementById("kag-bz-log");
    const kagBzRaw = document.getElementById("kag-bz-raw");
    const kagRadOverlay = document.getElementById("kag-rad-overlay");
    const kag2dLog = document.getElementById("kag-2d-log");

    function drawKagSnapshots() {
      const sn = DATA.kag_snap[kagSnapKey];
      const hex = DATA.kag_snap.hex_L12;
      const raw = kagBzRaw.checked;

      // 1D BZ Path
      const bz = sn.bz_path;
      const pfArr = raw ? bz.pf_k : bz.pf_k_norm;
      const pfErr = raw ? bz.pf_k_err : bz.pf_k_norm_err;
      const sfArr = raw ? bz.sf_k : bz.sf_k_norm;
      const sfErr = raw ? bz.sf_k_err : bz.sf_k_norm_err;
      renderXYPlot(document.getElementById("kag-bz-canvas"), {
        xLabel: "Brillouin Zone Path (M → Γ → K → M)",
        yLabel: raw ? "Structure factor S(k)" : "Normalized S_PSF/n², S_SF/n",
        xLog: false,
        yLog: kagBzLog.checked,
        customXTicks: bz.ticks.map((t, i) => ({ v: t, lbl: bz.labels[i] })),
        legendLoc: "tr",
        series: [
          { name: raw ? "S_PSF(k)" : "S_PSF(k) / n²", color: "#1d4ed8", marker: "circle", pts: bz.s.map((s, i) => ({ x: s, y: pfArr[i], e: pfErr[i] })) },
          { name: raw ? "S_SF(k)" : "S_SF(k) / n", color: "#c05621", marker: "square", dash: [4, 3], pts: bz.s.map((s, i) => ({ x: s, y: sfArr[i], e: sfErr[i] })) }
        ]
      });

      // 1D Radial
      const step = sn.rad.r.length > 60 ? 3 : 1;
      const rSeries = [
        { name: `C_PSF/n² (${sn.L === 48 ? "PSF L=48" : sn.title.split("(")[0].trim()})`, color: "#1d4ed8", marker: "circle", pts: sn.rad.r.filter((_, i) => i % step === 0).map((r, j) => ({ x: r, y: sn.rad.pf[j * step], e: sn.rad.pf_err[j * step] })) },
        { name: `C_SF/n`, color: "#0284c7", marker: "square", dash: [4, 3], pts: sn.rad.r.filter((_, i) => i % step === 0).map((r, j) => ({ x: r, y: sn.rad.sf[j * step], e: sn.rad.sf_err[j * step] })) }
      ];
      if (kagRadOverlay.checked && kagSnapKey !== "hex_L12") {
        rSeries.push({ name: "C_PSF/n² (Hex L=12)", color: "#dc2626", marker: "tri", pts: hex.rad.r.map((r, i) => ({ x: r, y: hex.rad.pf[i], e: hex.rad.pf_err[i] })) });
      }
      renderXYPlot(document.getElementById("kag-rad-canvas"), {
        xLabel: "Distance r / a",
        yLabel: "Normalized real-space correlation",
        xLog: false,
        yLog: false,
        xlim: [0, Math.min(20.5, Math.max(...sn.rad.r) + 0.8)],
        hlines: [{ y: 0, color: "#94a3b8", dash: [2, 3] }],
        legendLoc: "tr",
        series: rSeries
      });

      // 2D Sublattice Hexagonal Collapse
      renderKagomeSublattice(document.getElementById("kag-hex-canvas"), hex.sublattice);

      // Collapsible 2D Real/Momentum Diagnostic Maps
      if (document.getElementById("kag-2d-details").open) {
        const cL = document.getElementById("kag-2d-left");
        const cR = document.getElementById("kag-2d-right");
        const useLog = kag2dLog.checked;
        if (kag2dMode === "real") {
          const lim = sn.L <= 12 ? 6.5 : 15.0;
          const ticks = sn.L <= 12 ? [-6, -3, 0, 3, 6] : [-12, -6, 0, 6, 12];
          document.getElementById("kag-2d-left-title").textContent = `${sn.title} — 2D C_PSF(r) / n²`;
          document.getElementById("kag-2d-right-title").textContent = `${sn.title} — 2D |C_SF(r)| / n`;
          renderHex2D(cL, {
            xs: sn.rx, ys: sn.ry, vals: sn.pf_r, errs: sn.pf_r_err, tileL: sn.L <= 36 ? sn.L : 0,
            lim, ticks, cmap: "Viridis", log: useLog, vlim: useLog ? null : [0, Math.max(0.5, Math.min(2.0, Math.max(...sn.pf_r)))],
            xLabel: "r_x / a", yLabel: "r_y / a", cbLabel: "C_PSF(r) / n²"
          });
          renderHex2D(cR, {
            xs: sn.rx, ys: sn.ry, vals: sn.sf_r.map(v => Math.abs(v)), errs: sn.sf_r_err, tileL: sn.L <= 36 ? sn.L : 0,
            lim, ticks, cmap: "Viridis", log: useLog, vlim: useLog ? null : [0, 0.5],
            xLabel: "r_x / a", yLabel: "r_y / a", cbLabel: "|C_SF(r)| / n"
          });
        } else {
          document.getElementById("kag-2d-left-title").textContent = `${sn.title} — 2D S_PSF(k) [1st BZ]`;
          document.getElementById("kag-2d-right-title").textContent = `${sn.title} — 2D S_SF(k) [1st BZ]`;
          const hr = sn.L <= 12 ? 10 : (sn.L <= 36 ? 4.5 : 3.5);
          renderHex2D(cL, {
            xs: sn.kx, ys: sn.ky, vals: sn.pf_k, errs: sn.pf_k_err,
            lim: 2.35, ticks: [-2, -1, 0, 1, 2], cmap: "Inferno", log: useLog, drawBZ: true, hexR: hr,
            xLabel: "k_x", yLabel: "k_y", cbLabel: "S_PSF(k)"
          });
          renderHex2D(cR, {
            xs: sn.kx, ys: sn.ky, vals: sn.sf_k, errs: sn.sf_k_err,
            lim: 2.35, ticks: [-2, -1, 0, 1, 2], cmap: "Viridis", log: useLog, drawBZ: true, hexR: hr,
            xLabel: "k_x", yLabel: "k_y", cbLabel: "S_SF(k)"
          });
        }
      }
    }

    document.querySelectorAll("#kag-snap-btns .pill-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        kagSnapKey = btn.dataset.snap;
        document.querySelectorAll("#kag-snap-btns .pill-btn").forEach(b => b.classList.toggle("active", b === btn));
        drawKagSnapshots();
      });
    });
    document.querySelectorAll("#kag-2d-mode-btns .pill-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        kag2dMode = btn.dataset.mode;
        document.querySelectorAll("#kag-2d-mode-btns .pill-btn").forEach(b => b.classList.toggle("active", b === btn));
        drawKagSnapshots();
      });
    });
    [kagBzLog, kagBzRaw, kagRadOverlay, kag2dLog].forEach(el => el.addEventListener("change", drawKagSnapshots));
    document.getElementById("kag-2d-details").addEventListener("toggle", () => { if (document.getElementById("kag-2d-details").open) requestAnimationFrame(drawKagSnapshots); });

    // C. Kagome Finite-Size, High-Filling & Attractive-U2 Diagnostics
    const kdModeSel = document.getElementById("kag-diag-mode");
    const kdObsBox = document.getElementById("kag-diag-obs-btns");
    const kdChecks = document.getElementById("kag-diag-checks");
    let kdObs = "R_PSF";
    let kdActiveSeries = new Set();

    function getKagDiagConfig() {
      const m = kdModeSel.value;
      const vlu = DATA.kag_vary_lu.find(x => x.id === m);
      if (vlu) {
        return { kind: "varyLU", data: vlu, seriesNames: vlu.L_list.map(L => `L=${L}`), obsMap: vlu.obs };
      }
      if (m === "high_n_varyL") {
        const obsMap = {};
        for (const [k, v] of Object.entries(DATA.kag_diag.varyL[0].obs)) obsMap[k] = { label: v.label };
        return { kind: "varyL", data: DATA.kag_diag.varyL, seriesNames: DATA.kag_diag.varyL.map(x => x.label), obsMap };
      }
      if (m === "u2_shift") {
        return { kind: "u2_shift", data: DATA.kag_diag.u2_shift, seriesNames: DATA.kag_diag.u2_shift.map(x => x.label), obsMap: { R_PSF: { label: "R_PSF(Γ)" } } };
      }
      if (m === "cls_plateau") {
        return { kind: "cls_plateau", data: DATA.kag_diag.cls_plateau, seriesNames: DATA.kag_diag.cls_plateau.curves.map(c => c.label), obsMap: { C_NN: { label: "C_NN" }, IPR: { label: "IPR" } } };
      }
      return { kind: "u1_01_cut", data: DATA.kag_diag.u1_01_cut, seriesNames: ["IPR", "C_NN", "R_PSF(Γ)"], obsMap: { all: { label: "IPR, C_NN, R_PSF(Γ)" } } };
    }

    function syncKagDiagControls() {
      const c = getKagDiagConfig();
      if (!c.obsMap[kdObs]) kdObs = Object.keys(c.obsMap)[0];
      kdObsBox.innerHTML = "";
      for (const [k, v] of Object.entries(c.obsMap)) {
        const b = document.createElement("button");
        b.className = "pill-btn" + (kdObs === k ? " active" : "");
        b.textContent = v.label;
        b.addEventListener("click", () => { kdObs = k; syncKagDiagControls(); drawKagDiag(); });
        kdObsBox.appendChild(b);
      }
      kdActiveSeries = new Set(c.seriesNames);
      rebuildKagDiagChecks();
    }

    function rebuildKagDiagChecks() {
      const c = getKagDiagConfig();
      kdChecks.innerHTML = "";
      c.seriesNames.forEach((nm, idx) => {
        const lbl = document.createElement("label");
        lbl.className = "check-pill";
        lbl.innerHTML = `<input type="checkbox" ${kdActiveSeries.has(nm) ? "checked" : ""}><span class="swatch" style="background:${PALETTE[idx % PALETTE.length]};"></span>${nm}`;
        lbl.querySelector("input").addEventListener("change", e => {
          if (e.target.checked) kdActiveSeries.add(nm); else kdActiveSeries.delete(nm);
          drawKagDiag();
        });
        kdChecks.appendChild(lbl);
      });
    }

    function drawKagDiag() {
      const c = getKagDiagConfig();
      const cv = document.getElementById("kag-diag-canvas");
      const cap = document.getElementById("kag-diag-caption");
      const series = [];
      let xLabel = "U₁ / t", yLabel = c.obsMap[kdObs].label, xLog = true, yLog = false, hlines = [], legLoc = "bl";

      if (c.kind === "varyLU") {
        const sc = c.data;
        const ob = sc.obs[kdObs];
        sc.L_list.forEach((L, li) => {
          const nm = `L=${L}`;
          if (!kdActiveSeries.has(nm)) return;
          series.push({ name: nm, color: PALETTE[li % PALETTE.length], marker: MARKERS[li % MARKERS.length], pts: sc.U1_list.map((u1, ui) => ({ x: u1, y: ob.val[li][ui], e: ob.err ? ob.err[li][ui] : null, meta: nm })) });
        });
        if (kdObs.startsWith("R_")) hlines.push({ y: 0.5, label: "0.5" });
        cap.textContent = sc.subtitle;
      } else if (c.kind === "varyL") {
        xLabel = "Linear system size L (3L² sites)";
        xLog = false; legLoc = "br";
        c.data.forEach((item, idx) => {
          if (!kdActiveSeries.has(item.label)) return;
          const ob = item.obs[kdObs];
          series.push({ name: item.label, color: PALETTE[idx % PALETTE.length], marker: MARKERS[idx % MARKERS.length], pts: item.L_list.map((L, i) => ({ x: L, y: ob.val[i], e: ob.err[i], meta: `3L²=${3 * L * L} sites` })) });
        });
        if (kdObs.startsWith("R_")) hlines.push({ y: 0.5, label: "0.5" });
        cap.textContent = "High-filling PSF finite-size persistence up to L = 48 (6,912 sites) at U₂ = 0.";
      } else if (c.kind === "u2_shift") {
        xLabel = "U₁ / t"; yLabel = "R_PSF(Γ)"; legLoc = "tr";
        hlines.push({ y: 0.5, label: "0.5" });
        c.data.forEach((item, idx) => {
          if (!kdActiveSeries.has(item.label)) return;
          series.push({ name: item.label, color: PALETTE[idx % PALETTE.length], marker: MARKERS[idx % MARKERS.length], pts: item.u1.map((u, i) => ({ x: u, y: item.val[i], e: item.err[i] })) });
        });
        cap.textContent = "Attractive U₂ < 0 shifts the n = 2 (L = 12) PSF-to-Collapse boundary systematically toward smaller U₁.";
      } else if (c.kind === "cls_plateau") {
        xLabel = "Total filling n = N_tot / (3L²)";
        yLabel = kdObs === "C_NN" ? "Nearest-neighbor density correlation C_NN" : "Inverse participation ratio IPR";
        legLoc = "tr";
        hlines.push({ y: 1 / 6, color: "#0f172a", label: "Hexagonal CLS 1/6" });
        c.data.curves.forEach((cvItem, idx) => {
          if (!kdActiveSeries.has(cvItem.label)) return;
          const arr = kdObs === "C_NN" ? cvItem.cnn : cvItem.ipr;
          const err = kdObs === "C_NN" ? cvItem.cnn_err : cvItem.ipr_err;
          series.push({ name: cvItem.label, color: PALETTE[idx % PALETTE.length], marker: MARKERS[idx % MARKERS.length], pts: c.data.n.map((nv, i) => ({ x: nv, y: arr[i], e: err[i] })) });
        });
        cap.textContent = "Finite-N_b cluster crossover into the flat-band 6-site hexagonal CLS plateau (C_NN ≈ IPR ≈ 1/6) at L = 12.";
      } else {
        xLabel = "|U₂| / U₁"; yLabel = "IPR, C_NN, R_PSF(Γ)"; legLoc = "cl";
        hlines.push({ y: 1 / 6, color: "#475569", label: "Hexagonal CLS 1/6" });
        const d = c.data;
        const defs = [
          { nm: "IPR", arr: d.ipr, err: d.ipr_err, col: "#1d4ed8", mk: "circle", dash: null },
          { nm: "C_NN", arr: d.cnn, err: d.cnn_err, col: "#c05621", mk: "square", dash: [5, 3] },
          { nm: "R_PSF(Γ)", arr: d.rpsf, err: d.rpsf_err, col: "#0f766e", mk: "tri", dash: [2, 2] }
        ];
        defs.forEach(df => {
          if (!kdActiveSeries.has(df.nm)) return;
          series.push({ name: df.nm, color: df.col, marker: df.mk, dash: df.dash, pts: d.ratio.map((r, i) => ({ x: r, y: df.arr[i], e: df.err[i] })) });
        });
        cap.textContent = "U₁ = 0.1, n = 2, L = 12 cut: exact transition from 6-site Hexagonal Collapse (IPR ≈ C_NN ≈ 1/6) to Single-Site Collapse (IPR → 1, C_NN → 0), including converged Wave-1 |U₂|/U₁ = 1.0 point.";
      }

      renderXYPlot(cv, { xLabel, yLabel, xLog, yLog, hlines, legendLoc: legLoc, series });
    }

    kdModeSel.addEventListener("change", () => { syncKagDiagControls(); drawKagDiag(); });
    document.getElementById("kag-diag-all").addEventListener("click", () => { getKagDiagConfig().seriesNames.forEach(s => kdActiveSeries.add(s)); rebuildKagDiagChecks(); drawKagDiag(); });
    document.getElementById("kag-diag-none").addEventListener("click", () => { kdActiveSeries.clear(); rebuildKagDiagChecks(); drawKagDiag(); });
    document.getElementById("kag-diag-details").addEventListener("toggle", () => { if (document.getElementById("kag-diag-details").open) requestAnimationFrame(drawKagDiag); });

    syncKagDiagControls();

    tabRedrawHooks.kagome = () => {
      kagPD.draw();
      drawKagSnapshots();
      if (document.getElementById("kag-diag-details").open) drawKagDiag();
    };
  }

  // ==================== INIT TAB 4: ED BENCHMARKS ====================
  function initBenchmarks() {
    const suiteSel = document.getElementById("bench-suite");
    const obsBox = document.getElementById("bench-obs-btns");
    const nbBox = document.getElementById("bench-nb-checks");
    const statsEl = document.getElementById("bench-stats");
    let suiteIdx = 0;
    let obsKey = "kin_norm";
    const activeNb = new Set(["2", "3", "4"]);

    DATA.benchmarks.suites.forEach((s, i) => {
      const opt = document.createElement("option");
      opt.value = i;
      opt.textContent = `${s.title} [${s.badge}]`;
      suiteSel.appendChild(opt);
    });

    function suiteHasObs(suite, key) {
      return Object.values(suite.series).some(rec => rec[key] && rec[key].qmc.some(v => v !== null && Number.isFinite(v)));
    }

    function buildObsBtns() {
      const suite = DATA.benchmarks.suites[suiteIdx];
      if (!suiteHasObs(suite, obsKey)) {
        const avail = DATA.benchmarks.obs_meta.find(o => suiteHasObs(suite, o.key));
        if (avail) obsKey = avail.key;
      }
      obsBox.innerHTML = "";
      DATA.benchmarks.obs_meta.forEach(om => {
        const has = suiteHasObs(suite, om.key);
        const b = document.createElement("button");
        b.className = "pill-btn" + (obsKey === om.key ? " active" : "");
        b.textContent = om.label;
        b.disabled = !has;
        if (!has) b.title = "Not measured in this benchmark cluster";
        b.addEventListener("click", () => { obsKey = om.key; buildObsBtns(); drawBench(); });
        obsBox.appendChild(b);
      });
    }

    function buildNbChecks() {
      const suite = DATA.benchmarks.suites[suiteIdx];
      nbBox.innerHTML = "";
      Object.keys(suite.series).sort((a, b) => Number(a) - Number(b)).forEach((nb, idx) => {
        const lbl = document.createElement("label");
        lbl.className = "check-pill";
        lbl.innerHTML = `<input type="checkbox" ${activeNb.has(nb) ? "checked" : ""}><span class="swatch" style="background:${PALETTE[idx % PALETTE.length]};"></span>N_b=${nb}`;
        lbl.querySelector("input").addEventListener("change", e => {
          if (e.target.checked) activeNb.add(nb); else activeNb.delete(nb);
          drawBench();
        });
        nbBox.appendChild(lbl);
      });
    }

    function drawBench() {
      const suite = DATA.benchmarks.suites[suiteIdx];
      const om = DATA.benchmarks.obs_meta.find(o => o.key === obsKey);
      const series = [];
      const zScores = [];
      const absDiffs = [];

      Object.keys(suite.series).sort((a, b) => Number(a) - Number(b)).forEach((nb, idx) => {
        if (!activeNb.has(nb)) return;
        const rec = suite.series[nb];
        const ob = rec[obsKey];
        const col = PALETTE[idx % PALETTE.length];
        // ED solid line (no markers)
        series.push({
          name: `ED N_b=${nb}`,
          color: col,
          line: true,
          markers: false,
          lw: 1.7,
          showInLegend: false,
          pts: rec.x.map((x, i) => ({ x, y: ob.ed[i] }))
        });
        // QMC markers with error bars
        series.push({
          name: `N_b=${nb} (ED line / QMC pts)`,
          color: col,
          line: false,
          markers: true,
          marker: MARKERS[idx % MARKERS.length],
          ms: 4.0,
          pts: rec.x.map((x, i) => {
            const qv = ob.qmc[i], ev = ob.ed[i], er = ob.err[i];
            if (qv === null || ev === null || !Number.isFinite(qv) || !Number.isFinite(ev)) return { x, y: null, e: null };
            const diff = qv - ev;
            const z = (er && er > 0) ? Math.abs(diff) / er : 0;
            if (Number.isFinite(z)) zScores.push(z);
            if (Number.isFinite(diff)) absDiffs.push(Math.abs(diff));
            return { x, y: qv, e: er, meta: `ED=${fmtNum(ev, 5)}, |Δ|=${fmtNum(Math.abs(diff), 3)} (${z.toFixed(2)}σ)` };
          })
        });
      });

      if (zScores.length) {
        const rmsZ = Math.sqrt(zScores.reduce((a, b) => a + b * b, 0) / zScores.length);
        const maxZ = Math.max(...zScores);
        const maxD = Math.max(...absDiffs);
        statsEl.innerHTML = `
          <span>Checked points: <span class="fit-stat">${zScores.length}</span></span>
          <span>RMS |QMC − ED| / σ: <span class="fit-stat">${rmsZ.toFixed(2)}σ</span></span>
          <span>Max |QMC − ED| / σ: <span class="fit-stat">${maxZ.toFixed(2)}σ</span></span>
          <span>Max |QMC − ED|: <span class="fit-stat">${fmtNum(maxD, 3)}</span></span>`;
      } else {
        statsEl.innerHTML = "<span>Select at least one N_b sector.</span>";
      }

      renderXYPlot(document.getElementById("bench-canvas"), {
        xLabel: suite.x_label,
        yLabel: om.label,
        xLog: suite.x_log,
        yLog: false,
        legendLoc: "tr",
        series
      });
    }

    suiteSel.addEventListener("change", () => { suiteIdx = Number(suiteSel.value); buildObsBtns(); buildNbChecks(); drawBench(); });
    buildObsBtns();
    buildNbChecks();

    tabRedrawHooks.benchmarks = () => {
      if (document.getElementById("bench-details").open) drawBench();
    };
  }

  // ==================== BOOTSTRAP ====================
  initOverview();
  initTriangular();
  initKagome();
  initBenchmarks();

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      if (tabRedrawHooks[activeTab]) tabRedrawHooks[activeTab]();
    }, 90);
  });
})();
</script>
</body>
</html>
"""


def build_atlas(repo_root: pathlib.Path) -> pathlib.Path:
    """Build note/atlas.html and verify output integrity."""
    payload = collect_atlas_payload(repo_root)
    json_blob = json.dumps(payload, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    # Escape closing script tags defensively if any ever appeared in descriptions
    json_blob = json_blob.replace("</", "<\\/")

    html = HTML_TEMPLATE.replace("__ATLAS_JSON__", json_blob)
    out_path = repo_root / "note" / "atlas.html"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(html)

    size_kb = out_path.stat().st_size / 1024.0
    print(f"[atlas] Wrote {out_path} ({size_kb:.1f} KB, {payload['meta']['n_datasets']} datasets)")
    return out_path


def main() -> int:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    build_atlas(repo_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
