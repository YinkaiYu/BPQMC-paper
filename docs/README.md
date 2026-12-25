# BPQMC-paper Documentation

This guide indexes the manuscript sources, live project dashboard, notation
contracts, reproduction tools, and research materials in `BPQMC-paper`.

## Quick Orientation (New Sessions & Multi-Agent Workflows)

- [Author Philosophy & AI Alignment Constitution](../research/AUTHOR_PHILOSOPHY.md):
  complete Day-1 synthesis of scientific stature, storytelling, strategic
  referee-inclusive citations, visual & schematic laws, dirty-data curation,
  and one-prompt reproducibility.
- [Live project state & figure/data ledger](../research/PROJECT_STATE.md):
  30-second cross-session snapshot of manuscript baseline, figure-to-dataset
  provenance, active `REQ-*` HPC campaigns, and settled vs. open physics.
- Run `python3 scripts/project-status.py` to inspect active Git baseline tags
  and detect uncommitted edits across concurrent agent sessions.
- Project skills: [`.agents/skills/bpqmc-prl-revision/SKILL.md`](../.agents/skills/bpqmc-prl-revision/SKILL.md)
  (PRL writing & review sync) and
  [`.agents/skills/bpqmc-data-figure-loop/SKILL.md`](../.agents/skills/bpqmc-data-figure-loop/SKILL.md)
  (HPC campaigns, atomic dataset patching, and figure QA).

## Manuscript & Review

- [Build and revise the manuscript](manuscript.md): TeX dependencies, PDF
  compilation, dual-baseline diffs, and PRL word counts.
- [Notation and legacy cross-reference](notation.md): canonical `U1`/`U2`
  Hamiltonian conventions and mapping from legacy notes and data directories.
- [Literature and references](references.md): citation verification rules and
  the gitignored local PDF cache.
- [Interactive Markdown review](../review/README.md): synchronized KaTeX mirrors
  (`review/main.md`, `review/SM.md`).

## Computational Reproduction

- [Reproduction guide](../reproducibility/README.md): self-contained datasets,
  ED checks, figure regeneration, and canonical conventions.
- [Computational resources](../reproducibility/RESOURCES.md) and
  [validation notes](../reproducibility/VALIDATION.md).

## Research & Data Provenance

- [Research notes](../note/README.md): structured mathematical derivations and
  supporting physics notes.
- [Research reports](../research/README.md) and [sanitized HPC dataset inventory](../research/hpc-inventory.md).

## Repository Map

| Location | Purpose |
|---|---|
| `main.tex`, `SM.tex`, `references.bib`, `figures/` | Canonical PRL manuscript, Supplemental Material, bibliography, and figures |
| `review/` | Synchronized KaTeX Markdown review mirrors |
| `docs/` | Maintained repository documentation and notation map |
| `note/` | Structured derivations and physics digests |
| `research/` | Sanitized inventories and literature audits (`research/local/` is gitignored) |
| `reproducibility/`, `reproduce.py` | Self-contained figure plotting and exact-diagonalization checks |
| `scripts/` | Windows + WSL build, diff, word-count, and review-sync helpers |
| `local_reference_pdfs/` | Local third-party PDF cache and manifest (gitignored) |
| `.build/`, `pdf/` | Local TeX build intermediates and output PDFs (gitignored) |

## Cross-Platform Windows + WSL Workflow

Edit and manage Git in Windows PowerShell or Linux/WSL, and run LaTeX builds
and scientific checks in Linux/WSL (directly or via `scripts/run-in-wsl.ps1`).
Maintain LF line endings per `.gitattributes` and `.editorconfig`, and verify
clean status in both Windows Git and WSL Git before committing.
