#!/usr/bin/env python3
"""Run a live BPQMC simulation for any canonical manuscript figure point.

Examples:
    python3 reproducibility/run_paper_point.py --list
    python3 reproducibility/run_paper_point.py --target fig1c_tri_uniform_sf --quick --bpqmc-root /path/to/BPQMC
    python3 reproducibility/run_paper_point.py --target figs1a_ed_tri --quick --bpqmc-root /path/to/BPQMC
    python3 reproducibility/run_paper_point.py --target fig2c_kag_psf --production --bpqmc-root /path/to/BPQMC --np 16
"""

from __future__ import annotations

import argparse
import difflib
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
from typing import Any

import numpy as np

REPRO_DIR = Path(__file__).resolve().parent
CONFIGS_DIR = REPRO_DIR / "configs"
CATALOG_PATH = CONFIGS_DIR / "parameter_catalog.json"


def _fmt_d(val: float) -> str:
    """Format a Python float using single-d Fortran double-precision notation."""
    if val == 0.0:
        return "0.0d0"
    abs_val = abs(val)
    if 1e-3 <= abs_val < 1e4:
        text = f"{val:.12g}"
        if "e" not in text and "E" not in text:
            return f"{text}d0" if "." in text else f"{text}.0d0"
    mantissa, exp = f"{val:.12e}".split("e")
    mantissa = mantissa.rstrip("0")
    if mantissa.endswith("."):
        mantissa += "0"
    exp_int = int(exp)
    return f"{mantissa}d{exp_int}"


def render_bpqmc_nml(params: dict[str, Any]) -> str:
    """Render a bpqmc_v1 Fortran namelist from a target parameter dictionary."""
    lat = str(params["lattice_type"])
    trial = str(params.get("trial_type", "rank2_product"))
    updater = str(params.get("updater", "local"))
    t_hop = float(params.get("t_hop", 1.0))
    u1 = float(params["U1"])
    u2 = float(params["U2"])
    nbos = int(params["Nbos"])
    imbalance = float(params.get("imbalance", 0.0))
    allow_sign = ".true." if params.get("allow_sign_problem", False) else ".false."

    nlx = int(params["Nlx"])
    nly = int(params.get("Nly", nlx))
    beta = float(params["Beta"])
    ltrot = int(params["Ltrot"])

    nwrap = int(params.get("Nwrap", 5))
    nbin = int(params.get("Nbin", 10))
    nsweep = int(params.get("Nsweep", 10))
    shift_loc = float(params.get("shiftLoc", 1.0))
    is_tau = ".true." if params.get("is_tau", False) else ".false."
    nthermal = int(params.get("Nthermal", 0))
    is_warm = ".true." if params.get("is_warm", True) else ".false."
    nwarm = int(params.get("Nwarm", 10))
    auto_shift = ".true." if params.get("auto_shift", True) else ".false."
    target_accept = float(params.get("target_accept", 0.50))
    shift_min = float(params.get("shift_min", 1.0e-4))
    shift_max = float(params.get("shift_max", 10.0))
    pair_move_prob = float(params.get("pair_move_prob", 0.0))

    ini_type = int(params.get("iniType", 2))
    ini_ampl = float(params.get("iniAmpl", 0.1))
    ini_ham = int(params.get("iniHam", 0))
    ini_twist = float(params.get("iniTwist", 0.0))

    lines = [
        "&bpqmc_meta",
        "    schema = 'bpqmc_v1'",
        "/",
        "&model",
        f"    lattice_type = '{lat}'",
        f"    trial_type = '{trial}'",
        f"    updater = '{updater}'",
        f"    t_hop = {_fmt_d(t_hop)}",
        f"    U1 = {_fmt_d(u1)}",
        f"    U2 = {_fmt_d(u2)}",
        f"    Nbos = {nbos}",
        f"    imbalance = {_fmt_d(imbalance)}",
        f"    allow_sign_problem = {allow_sign}",
        "/",
        "&lattice",
        f"    Nlx = {nlx}",
        f"    Nly = {nly}",
        f"    Ltrot = {ltrot}",
        f"    Beta = {_fmt_d(beta)}",
        f"    NlxTherm = {nlx}",
        f"    NlyTherm = {nly}",
        f"    LtrotTherm = {ltrot}",
        "/",
        "&sampling",
        f"    Nwrap = {nwrap}",
        f"    Nbin = {nbin}",
        f"    Nsweep = {nsweep}",
        f"    shiftLoc = {_fmt_d(shift_loc)}",
        f"    is_tau = {is_tau}",
        f"    Nthermal = {nthermal}",
        f"    is_warm = {is_warm}",
        f"    Nwarm = {nwarm}",
        f"    shiftWarm = {_fmt_d(shift_loc)}, {_fmt_d(shift_loc)}",
        f"    auto_shift = {auto_shift}",
        f"    target_accept = {_fmt_d(target_accept)}",
        f"    shift_min = {_fmt_d(shift_min)}",
        f"    shift_max = {_fmt_d(shift_max)}",
        f"    pair_move_prob = {_fmt_d(pair_move_prob)}",
        "/",
        "&hmc",
        "/",
        "&init",
        f"    iniType = {ini_type}",
        f"    iniAmpl = {_fmt_d(ini_ampl)}",
        "    iniBias = 0.0d0, 0.0d0",
        f"    iniHam = {ini_ham}",
        f"    iniTwist = {_fmt_d(ini_twist)}",
        "/",
        "",
    ]
    return "\n".join(lines)


def load_catalog(path: Path = CATALOG_PATH) -> dict[str, Any]:
    if not path.is_file():
        raise SystemExit(f"ERROR: Missing parameter catalog: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def print_catalog(catalog: dict[str, Any]) -> None:
    targets_by_fig: dict[str, list[dict[str, Any]]] = {}
    for target in catalog["targets"]:
        targets_by_fig.setdefault(target["figure"], []).append(target)

    print("BPQMC-paper runnable figure targets (canonical t=1, U1>=0, U2<=0):")
    print(f"Catalog: {CATALOG_PATH}")
    print()
    for fig_key, fig_meta in catalog["figures"].items():
        items = targets_by_fig.get(fig_key, [])
        if not items:
            continue
        print(f"  {fig_meta['label']} — {fig_meta['file']}")
        for item in items:
            p = item["production"]
            q = item["quick"]
            print(
                f"    {item['id']:24s}  [{item['panel']}]  {item['title']}\n"
                f"      prod : {p['lattice_type']} L={p['Nlx']} Nbos={p['Nbos']} "
                f"U1={p['U1']} U2={p['U2']} Beta={p['Beta']} dtau={p['dtau']}\n"
                f"      quick: {q['lattice_type']} L={q['Nlx']} Nbos={q['Nbos']} "
                f"U1={q['U1']} U2={q['U2']} Beta={q['Beta']} dtau={q['dtau']} "
                f"(Nbin={q['Nbin']}, Nsweep={q['Nsweep']})"
            )
        print()


def _resolve_bpqmc_root(arg_root: Path | None) -> Path:
    if arg_root is not None:
        return arg_root.expanduser().resolve()
    env_root = os.environ.get("BPQMC_ROOT", "").strip()
    if env_root:
        return Path(env_root).expanduser().resolve()
    raise SystemExit(
        "ERROR: No BPQMC solver path supplied.\n"
        "Pass --bpqmc-root /path/to/BPQMC or set the BPQMC_ROOT environment variable."
    )


def _mean_sem(values: np.ndarray) -> tuple[float, float]:
    n = values.size
    if n == 0:
        return float("nan"), float("nan")
    mean = float(np.mean(values))
    if n == 1:
        return mean, 0.0
    sem = float(np.std(values, ddof=1) / math.sqrt(n))
    return mean, sem


def _read_scalar_series(path: Path, col: int = 0) -> np.ndarray:
    vals = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        tok = line.split()[col].replace("D", "E").replace("d", "e")
        vals.append(float(tok))
    return np.asarray(vals, dtype=float)


def _parse_structure_file(path: Path, lq: int) -> tuple[np.ndarray, np.ndarray]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    block = 2 * lq
    if block <= 0 or len(lines) < block:
        return np.empty((0, 2)), np.empty((0, lq))
    n_bins = len(lines) // block
    ks = np.zeros((lq, 2), dtype=float)
    vals = np.zeros((n_bins, lq), dtype=float)
    for b in range(n_bins):
        base = b * block
        for i in range(lq):
            if b == 0:
                k_parts = lines[base + 2 * i].split()
                ks[i, 0] = float(k_parts[0].replace("D", "E").replace("d", "e"))
                ks[i, 1] = float(k_parts[1].replace("D", "E").replace("d", "e"))
            c_parts = lines[base + 2 * i + 1].strip("()").split(",")
            vals[b, i] = float(c_parts[0].replace("D", "E").replace("d", "e"))
    return ks, vals


def _compute_corr_ratios(run_dir: Path, params: dict[str, Any]) -> dict[str, tuple[float, float]]:
    lat = str(params["lattice_type"])
    nlx = int(params["Nlx"])
    nly = int(params.get("Nly", nlx))
    if nlx != nly or lat == "1d_chain":
        return {}
    L = nlx
    lq = L * L
    if lat == "triangular":
        b1 = np.array([2.0 * math.pi, -2.0 * math.pi / math.sqrt(3.0)])
        b2 = np.array([0.0, 4.0 * math.pi / math.sqrt(3.0)])
    else:
        b1 = np.array([math.pi, -math.pi / math.sqrt(3.0)])
        b2 = np.array([0.0, 2.0 * math.pi / math.sqrt(3.0)])
    B = np.column_stack([b1, b2])
    out: dict[str, tuple[float, float]] = {}

    for fname, mode in (("SF_structure", "K"), ("PF_structure", "Gamma")):
        fpath = run_dir / fname
        if not fpath.is_file():
            continue
        ks, vals = _parse_structure_file(fpath, lq)
        if vals.shape[0] == 0:
            continue
        uv = np.round(np.linalg.solve(B, ks.T) * L).astype(int) % L
        idx_map = {(int(uv[0, i]), int(uv[1, i])): i for i in range(lq)}
        if mode == "Gamma":
            if (0, 0) not in idx_map:
                continue
            i0 = idx_map[(0, 0)]
            nb_idx = [
                idx_map[key]
                for key in ((1, 0), (0, 1), (L - 1, 0), (0, L - 1), (1, 1), (L - 1, L - 1))
                if key in idx_map and key != (0, 0)
            ]
            if not nb_idx:
                continue
            s0 = vals[:, i0]
            s1 = np.mean(vals[:, nb_idx], axis=1)
            key_name = "R_PSF_Gamma"
        else:
            if L % 3 != 0:
                continue
            ku, kv = (2 * L // 3) % L, (L // 3) % L
            if (ku, kv) not in idx_map:
                continue
            i0 = idx_map[(ku, kv)]
            nb_idx = [
                idx_map[((ku + du) % L, (kv + dv) % L)]
                for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))
                if ((ku + du) % L, (kv + dv) % L) in idx_map
            ]
            if not nb_idx:
                continue
            s0 = vals[:, i0]
            s1 = np.mean(vals[:, nb_idx], axis=1)
            key_name = "R_SF_K"

        m0 = float(np.mean(s0))
        if abs(m0) < 1e-30:
            out[key_name] = (float("nan"), float("nan"))
            continue
        m1 = float(np.mean(s1))
        ratio = 1.0 - m1 / m0
        # Leave-one-out jackknife SEM for ratio estimator.
        n = vals.shape[0]
        if n > 1:
            sum0 = float(np.sum(s0))
            sum1 = float(np.sum(s1))
            jk = []
            for b in range(n):
                s0_b = (sum0 - float(s0[b])) / (n - 1)
                s1_b = (sum1 - float(s1[b])) / (n - 1)
                if abs(s0_b) > 1e-30:
                    jk.append(1.0 - s1_b / s0_b)
            if len(jk) > 1:
                jk_arr = np.asarray(jk, dtype=float)
                sem = float(math.sqrt((len(jk_arr) - 1) / len(jk_arr) * np.sum((jk_arr - np.mean(jk_arr)) ** 2)))
            else:
                sem = 0.0
        else:
            sem = 0.0
        out[key_name] = (ratio, sem)

    return out


def summarize_run(run_dir: Path, params: dict[str, Any]) -> dict[str, Any]:
    nlx = int(params["Nlx"])
    nly = int(params.get("Nly", nlx))
    lq = nlx * nly
    nbos = int(params["Nbos"])
    trial = str(params.get("trial_type", "rank2_product"))
    flavors = 1.0 if trial == "rank1" else 2.0
    occ_norm = flavors * float(nbos * nbos) / float(lq)

    observables: dict[str, dict[str, float]] = {}
    n_bins = 0
    for name in (
        "energy",
        "kinetic",
        "density",
        "doubleOcc",
        "squareOcc",
        "nearestOcc",
        "IPR",
        "SF_Gamma",
        "SF_K",
        "PF_Gamma",
    ):
        fpath = run_dir / name
        if not fpath.is_file():
            continue
        arr = _read_scalar_series(fpath)
        n_bins = max(n_bins, int(arr.size))
        mean, sem = _mean_sem(arr)
        observables[name] = {"mean": mean, "sem": sem}

    sign_path = run_dir / "sign_phase"
    if sign_path.is_file():
        re_arr = _read_scalar_series(sign_path, col=0)
        im_arr = _read_scalar_series(sign_path, col=1)
        observables["sign_re"] = {"mean": float(np.mean(re_arr)), "sem": _mean_sem(re_arr)[1]}
        observables["sign_im"] = {"mean": float(np.mean(im_arr)), "sem": _mean_sem(im_arr)[1]}

    derived: dict[str, dict[str, float]] = {}
    if "IPR" in observables:
        ipr_bar = observables["IPR"]["mean"]
        ipr_bar_err = observables["IPR"]["sem"]
        derived["IPR_bar"] = {"mean": ipr_bar, "sem": ipr_bar_err}
        if ipr_bar > 0.0:
            xi_bar = ipr_bar ** (-0.5)
            xi_bar_err = 0.5 * ipr_bar_err * (ipr_bar ** (-1.5))
            derived["xi_bar"] = {"mean": xi_bar, "sem": xi_bar_err}

    if "squareOcc" in observables and occ_norm > 0.0:
        ipr_sq = observables["squareOcc"]["mean"] / occ_norm
        ipr_sq_err = observables["squareOcc"]["sem"] / occ_norm
        derived["IPR_sq"] = {"mean": ipr_sq, "sem": ipr_sq_err}
        if ipr_sq > 0.0:
            xi_sq = ipr_sq ** (-0.5)
            xi_sq_err = 0.5 * ipr_sq_err * (ipr_sq ** (-1.5))
            derived["xi_sq"] = {"mean": xi_sq, "sem": xi_sq_err}

    if "nearestOcc" in observables and occ_norm > 0.0:
        derived["C_NN"] = {
            "mean": observables["nearestOcc"]["mean"] / occ_norm,
            "sem": observables["nearestOcc"]["sem"] / occ_norm,
        }

    for k, (val, err) in _compute_corr_ratios(run_dir, params).items():
        derived[k] = {"mean": val, "sem": err}

    return {"n_bins": n_bins, "raw": observables, "derived": derived}


def _run_solver(executable: Path, run_dir: Path, n_ranks: int) -> None:
    env = os.environ.copy()
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(var, "1")

    mpirun = shutil.which("mpirun")
    if mpirun is not None:
        cmd = [mpirun, "-np", str(n_ranks), str(executable)]
        subprocess.run(cmd, cwd=run_dir, env=env, check=True)
        return

    oneapi_setvars = Path("/opt/intel/oneapi/setvars.sh")
    if oneapi_setvars.is_file():
        shell_cmd = (
            f"source {shlex.quote(str(oneapi_setvars))} >/dev/null 2>&1 && "
            f"mpirun -np {int(n_ranks)} {shlex.quote(str(executable))}"
        )
        subprocess.run(["bash", "-lc", shell_cmd], cwd=run_dir, env=env, check=True)
        return

    raise SystemExit(
        "ERROR: 'mpirun' was not found on PATH and /opt/intel/oneapi/setvars.sh is absent.\n"
        "Load your MPI environment (GNU OpenMPI/MPICH or Intel oneAPI) and retry."
    )


def _print_summary(
    target: dict[str, Any],
    mode: str,
    params: dict[str, Any],
    run_dir: Path,
    summary: dict[str, Any],
) -> None:
    print()
    print(f"=== {target['id']} ({mode}) — {target['panel']} ===")
    print(f"Title       : {target['title']}")
    print(
        f"Parameters  : {params['lattice_type']} L={params['Nlx']}x{params.get('Nly', params['Nlx'])} "
        f"Nbos={params['Nbos']} U1={params['U1']} U2={params['U2']} "
        f"Beta={params['Beta']} Ltrot={params['Ltrot']} dtau={params['Beta']/params['Ltrot']:.6g}"
    )
    print(f"Run dir     : {run_dir} ({summary['n_bins']} measurement bins)")
    print()

    raw = summary["raw"]
    derived = summary["derived"]
    print("Measured observables (mean +/- SEM):")
    rows = [
        ("energy", raw.get("energy"), "total energy / unit cell"),
        ("kinetic", raw.get("kinetic"), "E_kin / unit cell"),
        ("density", raw.get("density"), "total filling per unit cell"),
        ("doubleOcc", raw.get("doubleOcc"), "<n_a n_b> / unit cell"),
        ("squareOcc", raw.get("squareOcc"), "<n_a^2 + n_b^2> / unit cell"),
        ("IPR_bar", derived.get("IPR_bar"), "shot-noise-free IPR from solver"),
        ("xi_bar", derived.get("xi_bar"), "IPR_bar^(-1/2)"),
        ("IPR_sq", derived.get("IPR_sq"), "archived squareOcc-derived IPR"),
        ("xi_sq", derived.get("xi_sq"), "IPR_sq^(-1/2)"),
        ("C_NN", derived.get("C_NN"), "NN correlation (kagome CLS = 1/6)"),
        ("SF_Gamma", raw.get("SF_Gamma"), "S_SF(Gamma)"),
        ("SF_K", raw.get("SF_K"), "S_SF(K)"),
        ("R_SF_K", derived.get("R_SF_K"), "1 - S_SF(K+dk)/S_SF(K)"),
        ("PF_Gamma", raw.get("PF_Gamma"), "S_PSF(Gamma)"),
        ("R_PSF_Gamma", derived.get("R_PSF_Gamma"), "1 - S_PSF(dk)/S_PSF(Gamma)"),
    ]
    for label, entry, note in rows:
        if entry is None:
            continue
        print(f"  {label:12s} = {entry['mean']: .8f} +/- {entry['sem']:.2e}   ({note})")

    if "sign_re" in raw:
        print(
            f"  {'sign_phase':12s} = ({raw['sign_re']['mean']:+.6f}, {raw['sign_im']['mean']:+.6f})"
            "   (exact sign-free = (+1, 0))"
        )

    refs = target.get("reference_observables")
    if refs:
        print()
        ref_note = "exact/archived production reference"
        if mode == "quick":
            ref_note += " (quick mode uses smaller L/Beta/Nbin)"
        print(f"Reference comparison ({ref_note}):")
        for key, val in refs.items():
            live = raw.get(key) or derived.get(key)
            if live is None:
                print(f"  {key:14s}: ref={val}")
            else:
                diff = live["mean"] - float(val)
                print(f"  {key:14s}: live={live['mean']: .6f}  ref={float(val): .6f}  diff={diff:+.6f}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--list", action="store_true", help="List all runnable figure targets and exit.")
    parser.add_argument("--target", type=str, help="Target ID from reproducibility/configs/parameter_catalog.json.")
    mode_group = parser.add_mutually_exclusive_group()
    mode_group.add_argument("--quick", action="store_true", help="Run laptop smoke scale (default).")
    mode_group.add_argument("--production", action="store_true", help="Run full paper production parameters.")
    parser.add_argument("--bpqmc-root", type=Path, help="Path to external BPQMC checkout (or set BPQMC_ROOT).")
    parser.add_argument("--executable", type=Path, help="Override path to bpqmc.out executable.")
    parser.add_argument("--np", type=int, default=1, help="Number of MPI ranks (default: 1).")
    parser.add_argument("--output", type=Path, help="Output directory (default: unique temporary directory).")
    parser.add_argument("--seed", type=int, default=314159, help="Base RNG seed written to seeds.txt.")
    parser.add_argument("--dry-run", action="store_true", help="Write bpqmc.nml and print command without executing.")
    parser.add_argument("--json-out", type=Path, help="Optional path to write a JSON summary report.")
    args = parser.parse_args()

    catalog = load_catalog()
    if args.list:
        print_catalog(catalog)
        return 0

    if not args.target:
        parser.error("Specify --target <id> (use --list to inspect available targets).")

    target_map = {item["id"]: item for item in catalog["targets"]}
    if args.target not in target_map:
        close = difflib.get_close_matches(args.target, sorted(target_map.keys()), n=3, cutoff=0.3)
        hint = f" Did you mean: {', '.join(close)}?" if close else " Run with --list to see all target IDs."
        raise SystemExit(f"ERROR: Unknown target '{args.target}'.{hint}")

    if args.np < 1:
        raise SystemExit("ERROR: --np must be >= 1.")

    target = target_map[args.target]
    mode = "production" if args.production else "quick"
    params = dict(target[mode])
    if "Ltrot" not in params:
        params["Ltrot"] = int(round(float(params["Beta"]) / float(params["dtau"])))

    if args.output is not None:
        run_dir = args.output.expanduser().resolve()
        run_dir.mkdir(parents=True, exist_ok=True)
    else:
        run_dir = Path(tempfile.mkdtemp(prefix=f"bpqmc_{target['id']}_{mode}_"))

    if mode == "production" and target.get("config_file"):
        cfg_src = CONFIGS_DIR / target["config_file"]
        if not cfg_src.is_file():
            raise SystemExit(f"ERROR: Missing canonical config template: {cfg_src}")
        shutil.copy2(cfg_src, run_dir / "bpqmc.nml")
    else:
        (run_dir / "bpqmc.nml").write_text(render_bpqmc_nml(params), encoding="utf-8", newline="\n")

    (run_dir / "confin.txt").write_text("0\n", encoding="utf-8", newline="\n")
    seed_lines = [str(args.seed + 10000 * rank) for rank in range(max(args.np, 4))]
    (run_dir / "seeds.txt").write_text("\n".join(seed_lines) + "\n", encoding="utf-8", newline="\n")

    if args.executable is not None:
        executable = args.executable.expanduser().resolve()
    else:
        bpqmc_root = _resolve_bpqmc_root(args.bpqmc_root)
        executable = bpqmc_root / "src" / "bpqmc" / "build" / "bpqmc.out"

    if args.dry_run:
        print(f"[dry-run] Target : {target['id']} ({mode})")
        print(f"[dry-run] Config : {run_dir / 'bpqmc.nml'}")
        print(f"[dry-run] Command: mpirun -np {args.np} {executable}")
        return 0

    if not executable.is_file():
        raise SystemExit(
            f"ERROR: BPQMC executable not found at {executable}.\n"
            "Build it inside your BPQMC checkout with 'make build', or pass --executable."
        )

    _run_solver(executable, run_dir, args.np)
    summary = summarize_run(run_dir, params)
    _print_summary(target, mode, params, run_dir, summary)

    if args.json_out is not None:
        payload = {
            "target": target["id"],
            "figure": target["figure"],
            "panel": target["panel"],
            "mode": mode,
            "parameters": params,
            "run_dir": str(run_dir),
            "summary": summary,
            "reference_observables": target.get("reference_observables"),
        }
        out_path = args.json_out.expanduser().resolve()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
        print(f"\n[json] Wrote summary to {out_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
