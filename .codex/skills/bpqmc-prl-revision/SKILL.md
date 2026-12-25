---
name: bpqmc-prl-revision
description: >-
  Research, draft, and revise the BPQMC PRL manuscript and lecture-note
  Supplemental Material with canonical U1/U2 notation, complete rank-1/rank-2
  and TRS (Theta^2 = +I) proofs, verified citations, and synchronized KaTeX
  bilingual review mirrors.
metadata:
  compatibility: antigravity codex opencode
---

# BPQMC Manuscript Revision

Use this project-level skill together with the global `physics-prl-writing`
skill, [`research/PROJECT_STATE.md`](../../../research/PROJECT_STATE.md), and
repository `AGENTS.md` when drafting, auditing, or revising `main.tex`,
`SM.tex`, `figures/`, `references.bib`, and `review/`. When harvesting HPC runs
or patching `reproducibility/data/`, also load
[`bpqmc-data-figure-loop`](../bpqmc-data-figure-loop/SKILL.md).

## Canonical BPQMC Physics & Notation Contract

- **Operators and parameters:**
  - Two bosonic flavors $\hat a_i, \hat b_i$ ($\hat n_{a,i} = \hat a_i^\dagger \hat a_i$, $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$), per-flavor particle number $N_b$ ($N_a = N_b$ in TRS-paired rank-2 states), and imaginary-time slice count $N_\tau$ (never collide with $L_\tau$).
  - Canonical Hamiltonian:
    $$\hat H = t\sum_{\langle ij\rangle}\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1\sum_i\left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2\sum_i\left(\hat n_{a,i} + \hat n_{b,i}\right)^2,$$
    with $t > 0$ (frustrated hopping), $U_1 \ge 0$ (repulsive relative-density channel), and $U_2 \le 0$ (attractive total-density channel).
  - **Legacy conversion rule:** Legacy `RU1`/`RU2` cross-references (`RU2 -> U1 >= 0`, `RU1 -> U2 <= 0`) belong strictly in `docs/notation.md` and `reproducibility/README.md`, never in `main.tex` or `SM.tex`.

## Reader-First PRL Craft, Figure Discipline & SM Pacing

1. **Close-read first, then tell a reader-first story:**
   Before drafting or expanding citations, drop preconceived templates and
   close-read both prior papers and landmark *Science* / *Nature* / *PRL* /
   *PRX* classics sentence by sentence. Never assume readers know an
   unpublished sibling paper, and never disparage or undercut our unpublished
   `BAFQMC` manuscript (frame finite-$T$ BAFQMC and zero-$T$ BPQMC as
   complementary pillars). Keep the Abstract strictly formula-free and the
   Introduction virtually formula-free; never put narrow internal complexity
   comparisons, self-coined method jargon, small-system ED benchmarks, or raw
   lattice sizes in the Abstract, and never write prose to appease prompt
   checklists. Whenever user feedback flags a flaw in one spot, sweep and fix
   the entire defect class across `main.tex`, `SM.tex`, and captions.
2. **PRL billboard equation discipline, inline-math restraint, & welcoming headings:**
   Craft a bold, concise, caveat-free title. Keep `\runinsection{...}` headings
   welcoming, free of unintroduced jargon, and short enough to avoid column
   overflow. Treat displayed equations in `main.tex` as visual billboards
   (~2–4 landmark equations per core method section; 5 iconic equations across
   the Letter) **without flattening removed equations into dense inline-math
   walls**—describe HS decoupling, fast updates, Bogoliubov balance, and
   observable definitions concisely in prose and point to `SM.tex` for full
   algebra. Move negative or non-working detours out of `main.tex` into
   `SM.tex`.
3. **Computational-physics curation, lecture-note SM & outlier hygiene:**
   Distill clear physical insight from raw QMC outputs: keep messy
   exploratory checks and heterogeneous regression fits strictly inside
   `note/` and `research/local/`, audit grids for isolated unconverged
   single-pixel MC glitch artifacts (never narrating them as physical signals,
   never punching glaring pure-white masked holes or drawing target reticles
   on dark heatmaps; keep honest raw heatmaps or schedule clean HPC reruns),
   and never present plots whose small $L$, parameter mismatch, or `abs(...)`
   log-scale noise floor visually contradicts the text's claim. Write `SM.tex`
   with generous explanatory prose connecting every derivation step in exact
   `main.tex` notation (never a cramped equation wall), equip `SM.tex` with
   rich supporting data figures (`Fig. S1` = `benchmark.pdf`, `Fig. S2`, ...)
   for ED benchmarks and scaling checks, delete pointless tables that echo
   equations or dump raw regression logs, and use compact APS parenthetical
   uncertainties (`0.169(2)`).
4. **PRL figure-slot discipline, phase-diagram unification & visual iron laws:**
   Never force a formula-crammed cartoon algorithm schematic as Fig. 1 when
   clean prose plus billboard equations are clearer; prefer authentic QMC data
   (such as 2D real-space correlation heatmaps) over hand-drawn cartoons
   whenever numerical data visually proves a phase or mechanism, and never
   depict a spatially uniform phase (such as a uniform pair superfluid) in a
   cartoon that looks spatially localized. Plot paired phase diagrams
   ($U_1$–$n$ and $U_1$–$U_2$) using a single unified physical observable and
   shared perceptual colorbar—dropping redundant secondary observables (`C_NN`
   when `IPR` suffices) from `main.tex` by Occam's razor—and omit artificial
   jagged dashed contour lines on coarse heatmaps. Enforce zero subplot
   titles, author-style `(a)`–`(d)` panel labels (`x=-0.12, y=1.0, va='top'`,
   flush near the top spine), zero text-boundary/contour/frame overlaps, zero
   opaque insets covering plotted curves, consistent phase naming across all
   panels, 100% sans-serif typography, and 100% print-scale PNG visual QA.
5. **Broad referee-aware citations & confident prose:**
   Weave concise, narrative-first, 100% API-verified multi-citation clusters
   spanning all relevant referee communities and flagship venues (*Nature*,
   *Science*, *Nat. Phys.*, *PRX*, *PRL*, *RMP*, *Sci. Adv.*), recording
   `unavailable_paywalled` honestly in `local_reference_pdfs/cache-manifest.tsv`
   without substitution. Use direct positive phrasing with zero `"not X, but
   Y"` / `"不是……而是……"` reversals, minimal semicolons/colons, and zero
   custom shorthand macros (`\ii`, `\ee`, `\dd`, `\mc`, `\bb`, `\hc`,
   `\trans`, `\Tr`, `\diag`, `\avg`, `\Eq`, `\Fig`).
6. **Clean-baseline, `review-r*`, & 1-to-1 bilingual review loop:**
   Run LaTeX builds (`build-manuscript`, `count-prl-words`, `build-diffs`)
   sequentially and visually inspect compiled `pdf/main.pdf` pages alongside
   figure PNGs. Generate clean-baseline mirrors (`sync-review.py --clean`,
   or automatic when `--base none` / no prior baseline exists), tag settled
   rounds on `main` (`review-r1`, `review-r2`, ...; sorted numerically
   descending by `default_base_ref()`), and keep 1-to-1 Chinese mirrors
   (`review/main_zh.md`, `review/SM_zh.md`) with exact author names
   (`余荫铠`, `魏忠超`, `李自翔`), verified via
   `python scripts/sync-review.py --check-zh` with KaTeX validation and LF
   line endings.
