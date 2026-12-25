#!/usr/bin/env python3
"""Apply provenance-tracked HPC data patches and extensions to reproducibility/data/.

Each JSON patch under reproducibility/data/provenance_patches/*.json records
the solver version, replica/bin statistics, and exact observable updates so
multi-round data refinements remain 100% auditable across sessions.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "reproducibility" / "data"
PATCH_DIR = DATA_DIR / "provenance_patches"


def _apply_kag_u1_u2_patch(points: list[dict]) -> None:
    npz_path = DATA_DIR / "kagome" / "kag_n2_U1_U2_L12.npz"
    csv_path = DATA_DIR / "kagome" / "U1_U2_phase_diagram.csv"
    arrays = {k: np.array(v, copy=True) for k, v in np.load(npz_path).items()}
    r_list = arrays["abs_U2_over_U1_list"]
    u1_list = arrays["U1_list"]

    for pt in points:
        ir = int(np.argmin(np.abs(r_list - float(pt["abs_U2_over_U1"]))))
        iu = int(np.argmin(np.abs(u1_list - float(pt["U1"]))))
        assert abs(r_list[ir] - float(pt["abs_U2_over_U1"])) < 1e-10
        assert abs(u1_list[iu] - float(pt["U1"])) < 1e-10
        obs = pt["observables"]
        for base_k, err_k in [
            ("squareOcc", "squareOcc_err"),
            ("nearestOcc", "nearestOcc_err"),
            ("SF_K", "SF_K_err"),
            ("SF_Gamma", "SF_Gamma_err"),
            ("PF_Gamma", "PF_Gamma_err"),
            ("IPR_data", "IPR_err"),
            ("C_NN_data", "C_NN_err"),
            ("CrPSF_data", "CrPSF_err"),
            ("CrSF_data", "CrSF_err"),
            ("CrDW_data", "CrDW_err"),
            ("RtPSF_data", "RtPSF_err"),
            ("RtKSF_data", "RtKSF_err"),
            ("RtDW_data", "RtDW_err"),
        ]:
            if base_k in obs:
                arrays[base_k][ir, iu] = float(obs[base_k][0])
                arrays[err_k][ir, iu] = float(obs[base_k][1])

    np.savez(npz_path, **arrays)

    # Synchronize companion CSV
    rows = []
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        for row in reader:
            for pt in points:
                if (
                    abs(float(row["abs_U2_over_U1"]) - float(pt["abs_U2_over_U1"])) < 1e-10
                    and abs(float(row["U1"]) - float(pt["U1"])) < 1e-10
                ):
                    obs = pt["observables"]
                    row["IPR"] = repr(float(obs["IPR_data"][0]))
                    row["IPR_err"] = repr(float(obs["IPR_data"][1]))
                    row["C_NN"] = repr(float(obs["C_NN_data"][0]))
                    row["C_NN_err"] = repr(float(obs["C_NN_data"][1]))
                    row["R_PSF_Gamma"] = repr(float(obs["RtPSF_data"][0]))
                    row["R_PSF_Gamma_err"] = repr(float(obs["RtPSF_data"][1]))
                    row["C_PSF_rmax"] = repr(float(obs["CrPSF_data"][0]))
                    row["R_SF_K"] = repr(float(obs["RtKSF_data"][0]))
            rows.append(row)
    with csv_path.open("w", encoding="utf-8", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _apply_kag_L12_pd_patch(points: list[dict]) -> None:
    npz_path = DATA_DIR / "kagome" / "kag_L12_phase_diagram.npz"
    csv_path = DATA_DIR / "kagome" / "phase_diagram.csv"
    arrays = {k: np.array(v, copy=True) for k, v in np.load(npz_path).items()}
    nb_list = arrays["Nbos_list"]
    u1_list = arrays["U1_list"]

    for pt in points:
        inb = int(np.argmin(np.abs(nb_list - int(pt["Nbos"]))))
        iu = int(np.argmin(np.abs(u1_list - float(pt["U1"]))))
        assert int(nb_list[inb]) == int(pt["Nbos"])
        assert abs(u1_list[iu] - float(pt["U1"])) < 1e-10
        obs = pt["observables"]
        for base_k, err_k in [
            ("squareOcc", "squareOcc_err"),
            ("nearestOcc", "nearestOcc_err"),
            ("SF_K", "SF_K_err"),
            ("SF_Gamma", "SF_Gamma_err"),
            ("PF_Gamma", "PF_Gamma_err"),
            ("IPR_data", "IPR_err"),
            ("xi_data", "xi_err"),
            ("C_NN_data", "C_NN_err"),
            ("CrPSF_data", "CrPSF_err"),
            ("CrSF_data", "CrSF_err"),
            ("CrDW_data", "CrDW_err"),
            ("RtPSF_data", "RtPSF_err"),
            ("RtKSF_data", "RtKSF_err"),
            ("RtDW_data", "RtDW_err"),
        ]:
            if base_k in obs:
                arrays[base_k][inb, iu] = float(obs[base_k][0])
                arrays[err_k][inb, iu] = float(obs[base_k][1])

    np.savez(npz_path, **arrays)

    rows = []
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        for row in reader:
            for pt in points:
                if int(row["Nbos"]) == int(pt["Nbos"]) and abs(float(row["U1"]) - float(pt["U1"])) < 1e-10:
                    obs = pt["observables"]
                    row["IPR"] = repr(float(obs["IPR_data"][0]))
                    row["IPR_err"] = repr(float(obs["IPR_data"][1]))
                    row["xi"] = repr(float(obs["xi_data"][0]))
                    row["xi_err"] = repr(float(obs["xi_data"][1]))
                    row["C_NN"] = repr(float(obs["C_NN_data"][0]))
                    row["C_NN_err"] = repr(float(obs["C_NN_data"][1]))
                    row["R_PSF_Gamma"] = repr(float(obs["RtPSF_data"][0]))
                    row["R_PSF_Gamma_err"] = repr(float(obs["RtPSF_data"][1]))
                    row["C_PSF_rmax"] = repr(float(obs["CrPSF_data"][0]))
                    row["PF_Gamma"] = repr(float(obs["PF_Gamma"][0]))
                    row["R_SF_K"] = repr(float(obs["RtKSF_data"][0]))
                    row["C_SF_rmax"] = repr(float(obs["CrSF_data"][0]))
                    row["SF_Gamma"] = repr(float(obs["SF_Gamma"][0]))
            rows.append(row)
    with csv_path.open("w", encoding="utf-8", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _apply_tri_u1_u2_patch(points: list[dict]) -> None:
    npz_path = DATA_DIR / "triangular" / "tri_n2_U1_U2_L36.npz"
    csv_path = DATA_DIR / "triangular" / "n2_U1_U2_phase_diagram.csv"
    arrays = {k: np.array(v, copy=True) for k, v in np.load(npz_path).items()}
    r_list = arrays["abs_U2_over_U1_list"]
    u1_list = arrays["U1_list"]

    for pt in points:
        ir = int(np.argmin(np.abs(r_list - float(pt["abs_U2_over_U1"]))))
        iu = int(np.argmin(np.abs(u1_list - float(pt["U1"]))))
        assert abs(r_list[ir] - float(pt["abs_U2_over_U1"])) < 1e-10
        assert abs(u1_list[iu] - float(pt["U1"])) < 1e-10
        obs = pt["observables"]
        for base_k, err_k in [
            ("IPR_data", "IPR_err"),
            ("C_NN_data", "C_NN_err"),
            ("RtPSF_data", "RtPSF_err"),
            ("RtKSF_data", "RtKSF_err"),
        ]:
            if base_k in obs:
                arrays[base_k][ir, iu] = float(obs[base_k][0])
                arrays[err_k][ir, iu] = float(obs[base_k][1])

    np.savez(npz_path, **arrays)

    rows = []
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        for row in reader:
            for pt in points:
                if (
                    abs(float(row["abs_U2_over_U1"]) - float(pt["abs_U2_over_U1"])) < 1e-10
                    and abs(float(row["U1"]) - float(pt["U1"])) < 1e-10
                ):
                    obs = pt["observables"]
                    row["IPR"] = repr(float(obs["IPR_data"][0]))
                    row["IPR_err"] = repr(float(obs["IPR_data"][1]))
                    row["R_SF_K"] = repr(float(obs["RtKSF_data"][0]))
                    row["R_SF_K_err"] = repr(float(obs["RtKSF_data"][1]))
                    row["R_PSF_Gamma"] = repr(float(obs["RtPSF_data"][0]))
            rows.append(row)
    with csv_path.open("w", encoding="utf-8", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _apply_tri_b512_rtksf(payload: dict) -> None:
    npz_path = DATA_DIR / "triangular" / "tri_varyLU_n2_b512.npz"
    arrays = {k: np.array(v, copy=True) for k, v in np.load(npz_path).items()}
    rt = np.asarray(payload["RtKSF_data"], dtype=float)
    rte = np.asarray(payload["RtKSF_err"], dtype=float)
    assert rt.shape == arrays["RtPSF_data"].shape, f"Shape mismatch: {rt.shape} vs {arrays['RtPSF_data'].shape}"
    arrays["RtKSF_data"] = rt
    arrays["RtKSF_err"] = rte
    np.savez(npz_path, **arrays)


def apply_patch_file(patch_path: Path) -> None:
    spec = json.loads(patch_path.read_text(encoding="utf-8"))
    if "kag_n2_U1_U2_L12" in spec:
        _apply_kag_u1_u2_patch(spec["kag_n2_U1_U2_L12"])
        print(f"[patch] Updated kagome/kag_n2_U1_U2_L12.npz + U1_U2_phase_diagram.csv ({len(spec['kag_n2_U1_U2_L12'])} pts)")
    if "kag_L12_phase_diagram" in spec:
        _apply_kag_L12_pd_patch(spec["kag_L12_phase_diagram"])
        print(f"[patch] Updated kagome/kag_L12_phase_diagram.npz + phase_diagram.csv ({len(spec['kag_L12_phase_diagram'])} pts)")
    if "tri_varyLU_n2_b512_rtksf" in spec:
        _apply_tri_b512_rtksf(spec["tri_varyLU_n2_b512_rtksf"])
        print("[patch] Added 22-point L=12..48 RtKSF_data/RtKSF_err to triangular/tri_varyLU_n2_b512.npz")
    if "tri_n2_U1_U2_L36" in spec:
        _apply_tri_u1_u2_patch(spec["tri_n2_U1_U2_L36"])
        print(f"[patch] Updated triangular/tri_n2_U1_U2_L36.npz + n2_U1_U2_phase_diagram.csv ({len(spec['tri_n2_U1_U2_L36'])} pts)")

    manifest_path = DATA_DIR / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    updates = manifest.setdefault("provenance_updates", [])
    patch_id = spec["patch_id"]
    entry = {
        "patch_id": patch_id,
        "patch_file": f"provenance_patches/{patch_path.name}",
        "summary": spec["summary"],
        "solver_commit": spec.get("solver_commit", "unknown"),
    }
    updates = [u for u in updates if u.get("patch_id") != patch_id] + [entry]
    manifest["provenance_updates"] = updates
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("patches", nargs="*", type=Path, help="Specific JSON patch files (defaults to all in provenance_patches/)")
    args = ap.parse_args()
    files = args.patches or sorted(PATCH_DIR.glob("*.json"))
    for p in files:
        apply_patch_file(p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
