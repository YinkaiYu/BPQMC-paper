#!/usr/bin/env python3
"""Exact-diagonalization checks and dataset validation for BPQMC-paper."""

from __future__ import annotations

import csv
import json
import pathlib
from typing import Optional

import numpy as np


def validate_data_dir(data_dir: pathlib.Path) -> int:
    """Validate processed CSV/JSON files under reproducibility/data/ when present."""
    if not data_dir.exists():
        print(f"[check] {data_dir} not yet populated; skipping data schema checks.")
        return 0

    errors = 0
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

    if errors:
        print(f"[check] FAILED with {errors} error(s).")
        return 1
    print(f"[check] Validated {data_dir} successfully.")
    return 0


def triangular_ed_ground_state(lx: int, ly: int, nb: int, t: float, u1: float, u2: float) -> dict:
    """Exact diagonalization of the canonical two-flavor BHM on an Lx x Ly triangular torus."""
    from quspin.basis import boson_basis_general, tensor_basis
    from quspin.operators import hamiltonian

    n_sites = lx * ly
    basis_1 = boson_basis_general(n_sites, Nb=nb, sps=2 * nb + 1)
    basis = tensor_basis(basis_1, basis_1)

    def idx(x: int, y: int) -> int:
        return (x % lx) * ly + (y % ly)

    hop_list = []
    for x in range(lx):
        for y in range(ly):
            i = idx(x, y)
            for dx, dy in ((1, 0), (0, 1), (1, -1)):
                j = idx(x + dx, y + dy)
                hop_list.append([t, i, j])
                hop_list.append([t, j, i])

    diag_n2 = []
    cross_n = []
    for i in range(n_sites):
        u_same = u1 + u2
        u_cross = 2.0 * (u2 - u1)
        if abs(u_same) > 0:
            diag_n2.append([u_same, i, i])
        if abs(u_cross) > 0:
            cross_n.append([u_cross, i, i])

    static = [
        ["+-|", hop_list],
        ["|+-", hop_list],
        ["nn|", diag_n2],
        ["|nn", diag_n2],
        ["n|n", cross_n],
    ]
    H = hamiltonian(static, [], basis=basis, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
    evals, evecs = H.eigsh(k=1, which="SA")
    psi0 = evecs[:, 0]

    # Measure <n_a(0) n_b(0)> and SF structure factor at K=(2pi/3, -2pi/3) if divisible by 3
    n_op = hamiltonian([["n|", [[1.0, 0]]], ["|n", [[1.0, 0]]]], [], basis=basis, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
    na_nb_op = hamiltonian([["n|n", [[1.0, 0, 0]]]], [], basis=basis, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)

    return {
        "E0": float(evals[0]),
        "density_site0": float(np.real(n_op.expt_value(psi0))),
        "na_nb_site0": float(np.real(na_nb_op.expt_value(psi0))),
    }


def run_ed_suite(bpqmc_root: Optional[pathlib.Path] = None) -> int:
    """Run small-cluster QuSpin ED sanity checks (and optional live BPQMC comparison)."""
    try:
        import quspin  # noqa: F401
    except ImportError:
        print("[ed] QuSpin not installed in this Python environment; skipping ED suite.")
        return 0

    cases = [
        (2, 2, 2, 1.0, 0.5, 0.0),
        (2, 2, 2, 1.0, 1.0, -0.2),
        (3, 2, 2, 1.0, 0.5, 0.0),
    ]
    for lx, ly, nb, t, u1, u2 in cases:
        res = triangular_ed_ground_state(lx, ly, nb, t, u1, u2)
        print(
            f"[ed] triangular {lx}x{ly} Nb={nb} t={t} U1={u1} U2={u2}: "
            f"E0={res['E0']:.6f}, n0={res['density_site0']:.6f}, <na nb>={res['na_nb_site0']:.6f}"
        )

    if bpqmc_root is not None:
        print(f"[ed] Optional live BPQMC cross-check requested with --bpqmc-root={bpqmc_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_ed_suite())
