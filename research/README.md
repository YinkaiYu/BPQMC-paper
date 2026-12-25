# Research Knowledge & Manuscript Planning

This directory contains sanitized technical inventories, manuscript positioning notes, and title proposals for `BPQMC-paper`.

> **Public / Internal Boundary:** Public tracked files under `research/` contain zero private usernames, zero SSH host aliases, and zero cluster filesystem paths. Private cluster operations live exclusively in the gitignored file `research/local/hpc-operations.md`.

## Contents

- [`PROJECT_STATE.md`](PROJECT_STATE.md): **Live cross-session dashboard** tracking the active review baseline, Figure-to-Dataset-to-Claim matrix, manuscript-to-HPC data request ledger (`REQ-*`), companion solver state, and settled vs. open physics questions.
- `title_candidates.md`: Concise, caveat-free PRL title candidates and rationale covering both the algorithmic breakthrough and the frustrated-boson physics discoveries.
- `literature-audit.md`: Architectural citation audit (141 API-verified entries across all 5 communities), close-reading notes from `BAFQMC` and `arXiv:2410.18854`, OA PDF cache status, and M4 key-to-claim weaving map.
- `hpc-inventory.md`: Sanitized catalog of all historical production and benchmark datasets (`20251129_triangularU2map`, `20251227_triU2U1`, `20251111_U2map`, `20251219_KagU2U1`, plus supporting 1D/triangular/kagome benchmarks), legacy `RU1`/`RU2` to canonical `U1`/`U2` mappings, `FB-27` cold-start hysteresis curation notes, and exact mapping to the 15-figure architecture (`Figs. 1–2`, `SM Figs. S1–S13`) and `reproducibility/data/`.
- `local/hpc-operations.md` *(gitignored, local only)*: SSH access, Slurm queues, remote paths, `yyk_` job naming rules, and non-interference rules.
