#!/usr/bin/env python3
"""Exact-diagonalization checks and dataset validation for BPQMC-paper."""

from __future__ import annotations

import csv
import json
import os
import pathlib
import subprocess
import tempfile
from typing import Optional

import numpy as np


def validate_data_dir(data_dir: pathlib.Path) -> int:
    """Validate processed CSV/JSON/NPZ files under reproducibility/data/."""
    if not data_dir.exists():
        print(f"[check] {data_dir} not yet populated; skipping data schema checks.")
        return 0

    errors = 0

    manifest_path = data_dir / "manifest.json"
    if not manifest_path.is_file():
        print(f"[check] ERROR: missing {manifest_path}")
        errors += 1
    else:
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            for rel in manifest.get("datasets", {}):
                if not (data_dir / rel).is_file():
                    print(f"[check] ERROR: manifest dataset missing: {rel}")
                    errors += 1
        except Exception as exc:
            print(f"[check] ERROR: invalid manifest.json: {exc}")
            errors += 1

    for csv_path in sorted(data_dir.rglob("*.csv")):
        with csv_path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            fields = reader.fieldnames or []
            if "RU1" in fields or "RU2" in fields:
                print(f"[check] ERROR: legacy header in {csv_path}: {fields}")
                errors += 1
            for row_idx, row in enumerate(reader, start=1):
                if "U1" in row and row["U1"] != "":
                    if float(row["U1"]) < -1e-12:
                        print(f"[check] ERROR: U1 < 0 in {csv_path}:{row_idx}")
                        errors += 1
                if "U2" in row and row["U2"] != "":
                    if float(row["U2"]) > 1e-12:
                        print(f"[check] ERROR: U2 > 0 in {csv_path}:{row_idx}")
                        errors += 1

    for json_path in sorted(data_dir.rglob("*.json")):
        try:
            json.loads(json_path.read_text(encoding="utf-8"))
        except Exception as exc:
            print(f"[check] ERROR: invalid JSON {json_path}: {exc}")
            errors += 1

    for npz_path in sorted(data_dir.rglob("*.npz")):
        try:
            with np.load(npz_path) as data:
                keys = list(data.keys())
                if "RU1" in keys or "RU2" in keys:
                    print(f"[check] ERROR: legacy key in {npz_path}: {keys}")
                    errors += 1
                if "U1_list" in keys and np.any(data["U1_list"] < -1e-12):
                    print(f"[check] ERROR: U1_list < 0 in {npz_path}")
                    errors += 1
                if "U2_list" in keys and np.any(data["U2_list"] > 1e-12):
                    print(f"[check] ERROR: U2_list > 0 in {npz_path}")
                    errors += 1
                for k in keys:
                    arr = data[k]
                    if np.issubdtype(arr.dtype, np.number):
                        if np.any(np.isinf(arr)):
                            print(f"[check] ERROR: Inf values in {npz_path}[{k}]")
                            errors += 1
                        if npz_path.name.endswith("_corr_snapshots.npz") and not np.all(np.isfinite(arr)):
                            print(f"[check] ERROR: non-finite values in {npz_path}[{k}]")
                            errors += 1
                        if k.endswith("_list") and not np.all(np.isfinite(arr)):
                            print(f"[check] ERROR: non-finite axis in {npz_path}[{k}]")
                            errors += 1
        except Exception as exc:
            print(f"[check] ERROR: invalid NPZ {npz_path}: {exc}")
            errors += 1

    if errors:
        print(f"[check] FAILED with {errors} error(s).")
        return 1
    print(f"[check] Validated {data_dir} successfully.")
    return 0


def _solve_bhm_ground_state(
    n_sites: int,
    bonds: list[tuple[int, int]],
    nb: int,
    t: float,
    u1: float,
    u2: float,
) -> tuple[object, object, np.ndarray, float]:
    """Build and diagonalize the canonical two-flavor BHM in fixed (Nb, Nb) sector."""
    from quspin.basis import boson_basis_general, tensor_basis
    from quspin.operators import hamiltonian

    basis_1 = boson_basis_general(n_sites, Nb=nb, sps=2 * nb + 1)
    basis = tensor_basis(basis_1, basis_1)

    hop_list = []
    for i, j in bonds:
        hop_list.append([t, i, j])
        hop_list.append([t, j, i])

    diag_n2 = []
    cross_n = []
    u_same = u1 + u2
    u_cross = 2.0 * (u2 - u1)
    for i in range(n_sites):
        if abs(u_same) > 0:
            diag_n2.append([u_same, i, i])
        if abs(u_cross) > 0:
            cross_n.append([u_cross, i, i])

    static = [["+-|", hop_list], ["|+-", hop_list]]
    if diag_n2:
        static.extend([["nn|", diag_n2], ["|nn", diag_n2]])
    if cross_n:
        static.append(["n|n", cross_n])

    H_kin = hamiltonian([["+-|", hop_list], ["|+-", hop_list]], [], basis=basis, dtype=np.float64,
                        check_symm=False, check_herm=False, check_pcon=False)
    H = hamiltonian(static, [], basis=basis, dtype=np.float64,
                    check_symm=False, check_herm=False, check_pcon=False)
    evals, evecs = H.eigsh(k=1, which="SA")
    psi0 = evecs[:, 0]
    e_kin = float(np.real(H_kin.expt_value(psi0)))
    return basis, psi0, float(evals[0]), e_kin


def triangular_ed_ground_state(lx: int, ly: int, nb: int, t: float, u1: float, u2: float) -> dict:
    """Exact diagonalization of the canonical two-flavor BHM on an Lx x Ly triangular torus."""
    from quspin.operators import hamiltonian

    n_sites = lx * ly

    def idx(x: int, y: int) -> int:
        return (x % lx) * ly + (y % ly)

    bonds = []
    for x in range(lx):
        for y in range(ly):
            i = idx(x, y)
            for dx, dy in ((1, 0), (0, 1), (1, -1)):
                bonds.append((i, idx(x + dx, y + dy)))

    basis, psi0, e0, e_kin = _solve_bhm_ground_state(n_sites, bonds, nb, t, u1, u2)
    n_op = hamiltonian([["n|", [[1.0, 0]]], ["|n", [[1.0, 0]]]], [], basis=basis, dtype=np.float64,
                       check_symm=False, check_herm=False, check_pcon=False)
    dbl_list = [[1.0, i, i] for i in range(n_sites)]
    dbl_op = hamiltonian([["n|n", dbl_list]], [], basis=basis, dtype=np.float64,
                         check_symm=False, check_herm=False, check_pcon=False)

    return {
        "E0": e0,
        "kin_norm": e_kin / n_sites,
        "density_site0": float(np.real(n_op.expt_value(psi0))),
        "double_occ_norm": float(np.real(dbl_op.expt_value(psi0))) / n_sites,
    }


def kagome_ed_ground_state(lx: int, ly: int, nb: int, t: float, u1: float, u2: float) -> dict:
    """Exact diagonalization of the canonical two-flavor BHM on an Lx x Ly kagome torus."""
    from quspin.operators import hamiltonian

    n_cells = lx * ly
    n_sites = 3 * n_cells

    def idx(x: int, y: int, sub: int) -> int:
        return 3 * ((x % lx) * ly + (y % ly)) + sub

    bonds = []
    for x in range(lx):
        for y in range(ly):
            s0 = idx(x, y, 0)
            s1 = idx(x, y, 1)
            s2 = idx(x, y, 2)
            bonds.extend([
                (s0, s1), (s0, s2), (s1, s2),
                (s1, idx(x + 1, y, 0)),
                (s2, idx(x, y + 1, 0)),
                (s2, idx(x - 1, y + 1, 1)),
            ])

    basis, psi0, e0, e_kin = _solve_bhm_ground_state(n_sites, bonds, nb, t, u1, u2)
    dbl_list = [[1.0, i, i] for i in range(n_sites)]
    dbl_op = hamiltonian([["n|n", dbl_list]], [], basis=basis, dtype=np.float64,
                         check_symm=False, check_herm=False, check_pcon=False)

    return {
        "E0": e0,
        "kin_norm": e_kin / n_cells,
        "double_occ_norm": float(np.real(dbl_op.expt_value(psi0))) / n_cells,
    }


def run_ed_suite(bpqmc_root: Optional[pathlib.Path] = None) -> int:
    """Run small-cluster QuSpin ED sanity checks against archived benchmark tables."""
    try:
        import quspin  # noqa: F401
    except ImportError:
        print("[ed] QuSpin not installed in this Python environment; skipping ED suite.")
        return 0

    for lx, ly, nb, t, u1, u2 in [
        (2, 2, 2, 1.0, 0.5, 0.0),
        (2, 2, 2, 1.0, 1.0, -0.2),
        (3, 2, 2, 1.0, 0.5, 0.0),
    ]:
        res = triangular_ed_ground_state(lx, ly, nb, t, u1, u2)
        print(
            f"[ed] triangular {lx}x{ly} Nb={nb} t={t} U1={u1} U2={u2}: "
            f"E0={res['E0']:.6f}, n0={res['density_site0']:.6f}, <na nb>={res['double_occ_norm']:.6f}"
        )

    # Cross-check against archived benchmark observables.csv
    obs_csv = pathlib.Path(__file__).resolve().parent / "data" / "benchmarks" / "observables.csv"
    if obs_csv.is_file():
        with obs_csv.open("r", encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))

        checks = [
            ("triangular", 3, 2, 1.0, 0.0, triangular_ed_ground_state(3, 3, 2, 1.0, 1.0, 0.0)),
            ("kagome", 2, 2, 0.5, 0.0, kagome_ed_ground_state(2, 2, 2, 1.0, 0.5, 0.0)),
            ("kagome", 2, 2, 0.0, -0.5, kagome_ed_ground_state(2, 2, 2, 1.0, 0.0, -0.5)),
        ]
        for lat, lval, nb, u1, u2, res in checks:
            matched = [
                r for r in rows
                if r["lattice"] == lat and int(r["L"]) == lval and int(r["Nbos"]) == nb
                and abs(float(r["U1"]) - u1) < 1e-9 and abs(float(r["U2"]) - u2) < 1e-9
            ]
            if not matched:
                print(f"[ed] WARNING: no archive row for {lat} L={lval} Nb={nb} U1={u1} U2={u2}")
                continue
            ref = matched[0]
            dkin = abs(res["kin_norm"] - float(ref["ed_kin_norm"]))
            ddbl = abs(res["double_occ_norm"] - float(ref["ed_doubleOcc"]))
            print(
                f"[ed] {lat} L={lval} Nb={nb} U1={u1} U2={u2}: "
                f"kin_norm={res['kin_norm']:.6f} (diff={dkin:.2e}), "
                f"dbl_norm={res['double_occ_norm']:.6f} (diff={ddbl:.2e})"
            )
            if dkin > 1e-5 or ddbl > 1e-5:
                print(f"[ed] ERROR: ED mismatch vs observables.csv for {lat} L={lval} Nb={nb}")
                return 1

    if bpqmc_root is not None:
        return _run_live_bpqmc_crosscheck(bpqmc_root)
    return 0


def _run_live_bpqmc_crosscheck(bpqmc_root: pathlib.Path) -> int:
    """Execute a small triangular 2x2 live BPQMC run in a temp dir and compare to QuSpin ED."""
    bpqmc_root = bpqmc_root.resolve()
    exe = bpqmc_root / "src" / "bpqmc" / "build" / "bpqmc.out"
    if not exe.is_file():
        print(f"[ed] ERROR: BPQMC binary not found at {exe}; build it first with `make build`.")
        return 1

    ed_ref = triangular_ed_ground_state(2, 2, 2, 1.0, 0.5, 0.0)
    n_sites = 4
    with tempfile.TemporaryDirectory(prefix="bpqmc_paper_ed_") as tmp:
        run_dir = pathlib.Path(tmp)
        nml = """&bpqmc_meta
    schema = 'bpqmc_v1'
/
&model
    lattice_type = 'triangular'
    trial_type = 'rank2_product'
    updater = 'local'
    t_hop = 1.0d0
    U1 = 0.5d0
    U2 = 0.0d0
    Nbos = 2
    imbalance = 0.0d0
    allow_sign_problem = .false.
/
&lattice
    Nlx = 2
    Nly = 2
    Ltrot = 160
    Beta = 8.0d0
    NlxTherm = 2
    NlyTherm = 2
    LtrotTherm = 160
/
&sampling
    Nwrap = 8
    Nbin = 20
    Nsweep = 40
    shiftLoc = 1.2d0
    is_tau = .false.
    Nthermal = 0
    is_warm = .true.
    Nwarm = 40
    shiftWarm = 1.2d0, 1.2d0
/
&hmc
/
&init
    iniType = 2
    iniAmpl = 0.1d0
    iniBias = 0.0d0, 0.0d0
    iniHam = 0
    iniTwist = 0.0d0
/
"""
        (run_dir / "bpqmc.nml").write_text(nml, encoding="utf-8")
        (run_dir / "seeds.txt").write_text("1234567\n", encoding="utf-8")
        (run_dir / "confin.txt").write_text("0\n", encoding="utf-8")
        env = dict(os.environ)
        env.update({"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
        proc = subprocess.run([str(exe)], cwd=str(run_dir), env=env, capture_output=True, text=True)
        if proc.returncode != 0:
            print(f"[ed] ERROR: live BPQMC exited {proc.returncode}:\n{proc.stderr or proc.stdout}")
            return 1

        def _read_scalar(name: str) -> tuple[float, float]:
            vals = [float(line.split()[0]) for line in (run_dir / name).read_text().splitlines() if line.strip()]
            arr = np.asarray(vals, dtype=float)
            mean = float(arr.mean())
            sem = float(arr.std(ddof=1) / np.sqrt(len(arr))) if len(arr) > 1 else 0.0
            return mean, sem

        e_mean, e_sem = _read_scalar("energy")
        k_mean, k_sem = _read_scalar("kinetic")
        d_mean, d_sem = _read_scalar("doubleOcc")
        e_ed = ed_ref["E0"] / n_sites
        k_ed = ed_ref["kin_norm"]
        d_ed = ed_ref["double_occ_norm"]
        print(
            f"[ed] Live BPQMC vs ED (triangular 2x2 Nb=2 U1=0.5): "
            f"E/N={e_mean:.4f}({e_sem:.4f}) vs {e_ed:.4f}, "
            f"E_kin/N={k_mean:.4f}({k_sem:.4f}) vs {k_ed:.4f}, "
            f"<na nb>/N={d_mean:.4f}({d_sem:.4f}) vs {d_ed:.4f}"
        )
        for label, m, s, ref in [
            ("energy", e_mean, e_sem, e_ed),
            ("kinetic", k_mean, k_sem, k_ed),
            ("doubleOcc", d_mean, d_sem, d_ed),
        ]:
            tol = max(4.0 * s, 0.08)
            if abs(m - ref) > tol:
                print(f"[ed] ERROR: live BPQMC {label} mismatch: |{m:.4f} - {ref:.4f}| > {tol:.4f}")
                return 1
    print("[ed] Live BPQMC cross-check passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_ed_suite())
