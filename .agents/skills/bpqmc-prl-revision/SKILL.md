---
name: bpqmc-prl-revision
description: >-
  Research, draft, and revise the BPQMC PRL manuscript and lecture-note
  Supplemental Material with canonical U1/U2 notation, complete rank-1/rank-2
  and TRS (Theta^2 = +I) proofs, state-matched master figures, verified
  citations, and synchronized KaTeX bilingual review mirrors.
metadata:
  compatibility: antigravity codex opencode
---

# BPQMC Manuscript Revision

Use this project-level skill together with the global `physics-prl-writing`
skill, [`research/AUTHOR_PHILOSOPHY.md`](../../../research/AUTHOR_PHILOSOPHY.md),
[`research/PROJECT_STATE.md`](../../../research/PROJECT_STATE.md),
[`research/FEEDBACK_LEDGER.md`](../../../research/FEEDBACK_LEDGER.md), and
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

## Holistic PRL Craft, Master-Figure Architecture & Scientific Rigor

1. **Streaming-feedback ledger, cold-reader gate & reader-first PRL story:**
   Whenever the author streams inline or chat comments during active work,
   immediately log every point in `research/FEEDBACK_LEDGER.md`, extract the
   underlying aesthetic or scientific principle, and sweep `main.tex`,
   `SM.tex`, captions, and all figures holistically rather than applying
   recency-biased point patches. Before delivering any draft, pass the Two-Pass
   Gate: (A) verify zero dropped items in `FEEDBACK_LEDGER.md`, and (B) perform
   a continuous **Stranger-Physicist Cold Read** from line 1 to the end to
   remove any prompt-appeasing phrasing, rhetorical prompt-echoes, or
   **Zero-History Rewrite** violations (never contrast the revised text against
   its deleted earlier draft, e.g. never write `"Rather than treating A and B separately..."`
   when unifying `A` and `B`). Close-read
   prior papers and landmark *Science* / *Nature* / *PRL* / *PRX* classics
   sentence by sentence; never assume readers know an unpublished sibling paper
   or undercut our unpublished `BAFQMC` manuscript (frame finite-$T$ BAFQMC and
   zero-$T$ BPQMC as complementary pillars). Keep the Abstract strictly
   formula-free and the Introduction virtually formula-free, and ensure every
   core physical mechanism in `main.tex` is explained self-containedly in plain
   declarative physical intuition without requiring `SM.tex` to follow the
   basic physical picture.
   - **PRL Concluding Remarks stature & sovereign finale ("不怒自威"):** Give
     `Concluding Remarks` a full multi-paragraph arc worthy of a landmark
     breakthrough: (1) historical place in QMC (completing the bosonic half of
     auxiliary-field QMC at $O(N_\tau N^2)$ scaling and revealing the
     $\Theta^2=+I$ vs. Kramers/Majorana fermionic duality), (2) synthesis of
     new physical discoveries & immediate experimental guidance, and (3)
     high-altitude outlook addressing grand unsolved questions of correlated
     quantum matter (gapless Bose metals, bosonic integer and fractionalized
     topological matter, vestigial multi-boson condensates, non-Landau quantum
     criticality), backed by a dedicated `SM.tex` section proving concrete
     iconic Hamiltonians sign-free—never recycling narrow sub-models from a
     sibling paper, never inserting forced self-citations, and never closing on
     an insecure wishlist of algorithmic patches (`multi-condensate trial states,
     cluster/hybrid updates`).
2. **PRL billboard equations, minimalist quotable theorems, general headings, & zero set-notation or parameter dumps:**
   Craft a bold, concise, caveat-free title and general, system-based
   `\runinsection{...}` headings (`Triangular Lattice`, `Kagome Lattice`—never
   stuffing unfamiliar phase jargon into section headings). Define all trial
   states and symmetry notation cleanly *before* a theorem so the `\begin{theorem}`
   statement itself is a razor-clean two-sentence physical law free of inline
   operator definitions, and unify degenerate/non-degenerate cases into one
   wave-function family rather than bolting ad-hoc cases together. Treat
   displayed equations in `main.tex` as visual billboards (~2–4 landmark
   equations per core method section; ~5 iconic equations across the Letter)
   **without flattening removed equations into dense inline-math walls**. Move
   negative detours to `SM.tex`, **ban lab-report set-notation lists**
   (`$L \in \{18,\ldots,60\}$`, `$U_1 \in \{5,10,50,100\}$`), and offload
   exhaustive numerical run settings (`2\theta`, `\Delta\tau`, `Nwarm`,
   `shiftLoc`) to `reproducibility/configs/` (`run_paper_point.py`) so prose
   and captions stay uncluttered while any reader or AI agent can reproduce any
   figure in one command. Write `SM.tex` like an authentic physics supplement
   (never a math/tech report): keep proofs concise without inventing disposable
   operators, introduce physical observables with standard $\langle\cdots\rangle$
   brackets in the physics sections where they are used (never `\overline{\langle\cdots\rangle_\phi}`
   or grouped observable glossary blocks), and name SM headings after physical
   mechanisms rather than `"Derivation of..."` (`"推导"`).
3. **Main-text master figures vs. SM inline-subsection figure pacing (`FB-40`) & dramatic model-scope arcs (`FB-41`):**
   Never force a formula-crammed algorithm cartoon as `Fig. 1`. In the 4-page
   length-constrained PRL `main.tex`, consolidate one lattice/model into one
   cohesive 6-panel master figure (`Fig. 1`, `Fig. 2`) with balanced visual
   representation of competing phases, unified phase-diagram observables and
   shared perceptual colorbars, and zero jagged dashed contour lines. In
   `SM.tex` (where there is no page limit), **never** cram 4–6 panels spanning
   different subsections into a single crowded mega-figure that forces readers
   to flip pages back and forth: instead, split SM figures into spacious 1-to-3
   panel figures (or a spacious `2x2` ED benchmark grid `Fig. S1`) placed
   inline right inside the exact subsection where each physical point is
   discussed (`Figs. S1–S13`), using LaTeX `\ref{fig:sm_...}` in `main.tex` so
   cross-references never drift. When showcasing new frustrated models unlocked
   by BPQMC in `SM.tex` Section V, follow a vivid **Stakes–Impasse–Breakthrough**
   narrative arc (celebrated physical controversy -> why world-line/SSE, tensor
   networks, ED, and grand-canonical BAFQMC hit a wall -> dedicated geometric
   schematic + elementary two-line $\Theta^2=+I$ decoupling proof), back
   **every SM subsection** (including `Section V` model showcases and
   `Sections I–IV` derivations/mechanisms) with rich, CrossRef/arXiv-verified
   multi-paper citation clusters equal in rigor to `main.tex`, and enforce
   **PRL/Nature-grade schematic visual laws** (zero prose/formula footnotes
   inside figures, 1:1 print-scale font size $\ge 7.8\text{--}9.0\text{ pt}$,
   glyph-safe `labeled=True` spheres without colliding specular dots, and
   first-principles vector/arrow orientation checks such as opposite
   $+\Phi / -\Phi$ flux loops and head-to-tail vertical dipole arrows). Maintain
   first-time broad-reader zero-jargon clarity across both `main.tex` and `SM.tex`.
4. **Match plot dimensionality & observable to state symmetry (zero noise maps or trivial spikes):**
   - *Spatially uniform momentum condensates* (e.g., frustrated
     $\pm\boldsymbol{K}$ superfluid or uniform $\boldsymbol{\Gamma}$ pair
     superfluid): **never** plot 2D real-space heatmaps of a spatially uniform
     plateau, which only magnify Monte Carlo statistical fluctuations into
     distracting random splotches (`斑纹/斑块`), and never depict a uniform
     phase in a schematic that looks localized. Instead, plot **momentum-space
     structure factors**—a 2D Brillouin-zone map for nontrivial
     $\pm\boldsymbol{K}$ wave vectors, or a 1D high-symmetry BZ path
     ($\boldsymbol{M}\to\boldsymbol{\Gamma}\to\boldsymbol{K}\to\boldsymbol{M}$)
     contrasting condensing and non-condensing channels—paired with **1D
     real-space radial correlation curves**.
   - *Spatially localized / structured states* (e.g., self-bound superfluid
     droplets or compact localized flat-band states): select the 2D observable
     that reveals **both** spatial localization **and** internal quantum phase
     structure (such as diverging-colormap $C_{\mathrm{SF}}(\boldsymbol{r})$
     showing $120^\circ$ sublattice phase signs inside a superfluid droplet
     surrounded by zero vacuum, putting positive-only density maps in
     `SM.tex`). Do **not** plot ugly clipped vertical decay spikes on 1D radial
     plots just to say a compact state is localized when $\mathrm{IPR}$ and the
     localized mechanism already show it cleanly.
5. **Data-collapse rigor, mandatory $L \to \infty$ persuasion & dual-audience data atlas:**
   - **Data-collapse validity domain:** Every data-collapse plot is a
     persuasive physical argument, never a dump of raw simulation folders. Plot
     **only** converged runs inside the asymptotic validity domain of the
     analytical scaling law (e.g., strong coupling $U_1 n_{\mathrm{eff}} \gg t$
     and $\xi \ll L$ away from discrete single-site floors and periodic box
     boundaries), with unambiguous single-series legend labels and explicitly
     stated lattice size $L$.
   - **Mandatory thermodynamic-limit ($L \to \infty$) persuasion:** Every
     finite-size numerical phase diagram must proactively answer *"Does this
     phase survive as $L \to \infty$?"* across `main.tex` and `SM.tex` by
     showing finite-size trends of normalized order-parameter structure factors
     ($S_{\mathcal{O}}(\boldsymbol{k})/n^p$ staying finite vs. decaying to $0$)
     and dimensionless correlation-length ratios
     ($R_{\mathcal{O}}(\boldsymbol{k}) \to 1$ vs. $\to 0$) across system sizes
     $L$, while distinguishing genuine macroscopic phases from finite-$N$ /
     finite-$L$ crossovers.
   - **Dual-audience output architecture & outlier hygiene:** Keep
     reader-facing manuscript figures (`figures/*.pdf`) ruthlessly curated for
     clarity and persuasion, while maintaining a self-contained offline
     interactive HTML Numerical Physics Atlas (`note/atlas.html`, generated by
     `scripts/build-data-atlas.py`) with observable switchers, $L$ toggles, and
     collapsible `<details>` parameter scans so authors and collaborators
     command the full dataset inventory. Keep messy exploratory checks inside
     `note/` and `research/local/`, audit grids for isolated unconverged
     single-pixel MC glitches (never narrating glitches as physics or punching
     glaring white masked holes / target reticles on dark heatmaps; keep honest
     raw heatmaps or schedule clean HPC reruns), never present plots whose
     small $L$, parameter mismatch, or `abs(...)` log-scale noise floor
     contradicts the text's claim, write `SM.tex` with generous lecture-note
     prose and supporting data figures (`Fig. S1`, `Fig. S2`, ...) without
     pointless equation-echoing tables, and use compact APS parenthetical
     uncertainties (`0.169(2)`).
6. **Visual QA, converged-domain curation, pure-symbol axis labels, broad referee-aware citations, confident prose & bilingual review loop:**
   Enforce zero subplot titles, **pure mathematical-symbol axis labels** across every figure (`$n$`, `$U_1/t$`, `$|U_2|/U_1$`, `$r/a$`, `$N_{\mathrm{tot}}$`, `$1/L$`, `$\xi$`, `$\boldsymbol{k}$`—never stuffing English prose words like `Total filling`, `Distance`, `Boson number` or inline `=` definitions into axis labels), **tight physical-point-offset `(a)`–`(f)` panel tags** (`ScaledTranslation` anchored right beside each panel's own top-left spine so labels never drift toward a left neighbor or colorbar), **non-trivial main-text data panels** (relocating near-binary black-box Bragg-dot maps to SM in favor of informative multi-$L$ finite-size scaling curves), and **strictly converged parameter domains** (checking multi-`iniHam` trial-state hysteresis and excluding frozen-acceptance ultra-high-$N_b$ or box-overflowing columns rather than narrating MC stiffness or hatching excuses in figures). Enforce zero
   text-boundary/contour/frame overlaps, zero opaque insets covering curves,
   **whole-paper phase-diagram colorbar harmony** (unifying `Fig. 1` and
   `Fig. 2` on the bright, high-luminance `RdYlBu` palette family so extended
   superfluids are royal blue, transition boundaries glow pale gold, and
   localized/collapsed states span vibrant vermilion-coral to deep ruby-crimson—never
   dark `inferno` maps where multiple phases look gloomy), consistent full phase
   naming across all panels (writing `Pair Superfluid` and
   `Uniform Superfluid` without parenthetical `(PSF)` acronym definitions inside
   plots, and centering every phase label at the visual centroid of its uniform
   color region well clear of transition gradients), **zero arbitrary reference
   lines** (dashed/dotted `axhline` guides may only mark exact theoretical
   predictions, symmetry/geometric invariants like $1/6$ or $\xi=1$, or physical
   zero baselines—never arbitrary heuristic midpoints such as $R = 0.5$ on
   correlation-length-ratio plots), 100% sans-serif typography, and
   100% print-scale PNG + compiled `pdf/main.pdf` visual QA. Weave concise,
   100% API-verified, **selectively curated** multi-citation clusters across
   **both `main.tex` and every subsection of `SM.tex`**—prioritizing true
   field-defining foundational classics (never cutting a foundational pioneer
   merely for being old), high-stature flagship venues (*Nature*, *Science*,
   *Nat. Phys.*, *PRX*, *PRL*, *RMP*, *ARCMP*, *Sci. Adv.*), recent 2022–2026
   hotspots and arXiv preprints, active potential-referee representative works,
   and indispensable direct must-cites, while archiving older non-foundational
   follow-ups and lower-tier redundancies in `local_reference_pdfs/candidates/`
   (`candidates.bib` + `candidates-manifest.tsv`) and recording
   `unavailable_paywalled` honestly in `local_reference_pdfs/cache-manifest.tsv`
   without substitution. Use direct
   positive phrasing with zero `"not X, but Y"` / `"不是……而是……"` reversals,
   minimal semicolons/colons, and zero custom shorthand macros (`\ii`, `\ee`,
   `\dd`, `\mc`, `\bb`, `\hc`, `\trans`, `\Tr`, `\diag`, `\avg`, `\Eq`,
   `\Fig`). Run LaTeX builds (`build-manuscript`, `count-prl-words`,
   `build-diffs`) sequentially, generate clean-baseline (`--clean`) or
   integer-sorted `review-r*` mirrors, keep 1-to-1 Chinese mirrors
   (`review/main_zh.md`, `review/SM_zh.md`) with exact author names (`余荫铠`,
   `魏忠超`, `李自翔`), verified via `python scripts/sync-review.py --check-zh`
   with KaTeX validation and LF line endings, and **proactively evolve**
   `research/AUTHOR_PHILOSOPHY.md`, synchronized `.agents`/`.codex` skills,
   global `physics-prl-writing`, Overleaf sync (`scripts/sync-overleaf.py`),
   and mechanical regression gates in `scripts/test-manuscript-integrity.py`.
