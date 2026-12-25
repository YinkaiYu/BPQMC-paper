# Author Philosophy, Scientific Taste & AI Alignment Constitution

> **Mandatory Alignment Read for Every AI Agent in This Workspace:**
> Read this constitution alongside [`AGENTS.md`](../AGENTS.md),
> [`research/PROJECT_STATE.md`](PROJECT_STATE.md), and
> [`research/FEEDBACK_LEDGER.md`](FEEDBACK_LEDGER.md). Every rule here distills
> dozens of iterative design, physics, writing, visual, citation, and
> infrastructure decisions from Day 1 of the BPQMC project so any AI agent
> working in `BPQMC-paper` or `BPQMC` aligns naturally with the authors'
> scientific judgment and aesthetic standards.

---

## 1. Scientific Stature, Storytelling & Reader-First Structure

1. **Grand paradigm-shifting stature — never a narrow technical patch:**
   - Fixed-particle-number Bosonic Projector Quantum Monte Carlo (`BPQMC`) is a
     foundational advance completing the zero-temperature canonical half of
     bosonic auxiliary-field QMC alongside four decades of fermionic
     AFQMC/PQMC and finite-temperature grand-canonical `BAFQMC`.
   - **Never** frame `BPQMC` in the Abstract or Introduction as a minor patch
     on `BAFQMC`, **never** assume readers have read an unpublished sibling
     preprint, and **never** undercut sibling papers from our own group.
   - Craft a concise, bold, unconditional title (*Sign-Problem-Free Bosonic
     Projector Quantum Monte Carlo*) whose significance speaks for itself
     without qualifiers or hype adjectives.
2. **Narrative-driven Abstract & Introduction (story over lab report):**
   - Keep the Abstract **100% formula-free** and the Introduction **virtually
     formula-free**. Every sentence in the Introduction must advance a
     compelling precedent–gap–advance physical story for the broadest physics
     readership so readers naturally grasp why the problem is central and why
     our advance changes the landscape.
3. **Self-contained Main Text vs. Lecture-Note Supplemental Material:**
   - **Main text (`main.tex`, $\le 3750$ APS PRL words):** A first-time broad
     physicist reading *only* `main.tex` must understand every core physical
     picture intuitively without opening `SM.tex`—why zero-point relative-density
     fluctuations confine compressible superfluid droplets with $\xi \propto
     (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$, why kagome flat-band destructive
     interference quenches single-boson condensation at $T = 0$ while virtual
     co-hopping $-t^2/U_1 < 0$ stabilizes a $\boldsymbol{\Gamma}$-point pair
     superfluid (a zero-temperature quantum-interference counterpart to
     charge-$4e$ superconductivity), why hexagonal collapse arrests rigidly at
     six sites via $+2t N_{\mathrm{tot}}$, and why $U_2 < 0$ drives single-site
     collapse.
   - **Supplemental Material (`SM.tex`, no page limit):** Write `SM.tex` as a
     lucid, reader-friendly physics lecture note—never a cramped scratchpad or
     math/tech report. Keep proofs concise without inventing disposable
     operators; introduce observables in context with standard
     $\langle\cdots\rangle$ brackets (never `\overline{\langle\cdots\rangle_\phi}`
     Monte Carlo overline notation or grouped observable glossaries); name
     headings after physical mechanisms rather than `"Derivation of..."`
     (`"推导"`); delete pointless equation-echoing or raw-number dump tables;
     use compact APS parenthetical uncertainties (`0.169(2)`); and **ban
     curly-brace set-notation parameter lists** (`$L \in \{18,\ldots,60\}$`).
4. **General headings, minimalist quotable theorems & sovereign finale ("不怒自威"):**
   - Use general, system-based `\runinsection` headings (`Triangular Lattice`,
     `Kagome Lattice`) rather than throwing self-coined or unfamiliar phase
     names at skimming readers.
   - Define trial states and symmetry operators *before* `\begin{theorem}` so
     `Theorem 1` stands as an unforgettable two-sentence physical law.
   - Give `Concluding Remarks` a full multi-paragraph historical, experimental,
     and grand-challenge arc (Bose metals, bosonic integer/fractionalized
     quantum Hall states, dipolar/moir\'e excitonic bilayers, frustrated
     pseudospin XY magnets, 3D pyrochlore/hyperkagome flat-band matter),
     closing with calm, self-sufficient authority ("不怒自威")—never ending on
     an unconfident wishlist of algorithmic patches or forced self-citations.
   - In `SM.tex` `Section V`, present unlocked frustrated models through a
     dramatic **Stakes–Impasse–Breakthrough** arc (celebrated open controversy
     $\to$ why world-line/SSE, tensor networks, ED, and grand-canonical BAFQMC
     all stall $\to$ geometric schematic + elementary two-line $\Theta^2=+I$
     decoupling).
5. **First-time reader transparency, zero-jargon & zero-history-rewrite discipline:**
   - Eliminate insider simulation slang and unnecessary abbreviations (`TRS` in
     prose, `HS` inside theorems, `PSF` in prose, `CLS`, `BIQH` inside plots).
   - **Zero-History Rewrite Rule:** Never let author–agent chat echoes,
     `"not X, but Y"` / `"不是……而是……"` reversals, or contrasts against deleted
     earlier drafts leak into reader-facing prose.
   - Write **100% standard KaTeX-compatible LaTeX** everywhere—zero custom
     shorthand macros (never define single-command aliases for `\mathrm{i}`,
     `\mathrm{e}`, `\mathrm{d}`, `\mathcal{...}`, `\boldsymbol{...}`,
     `^\dagger`, `^\mathsf{T}`, `\operatorname{Tr}`, `\operatorname{diag}`,
     `\langle\cdots\rangle`, `Eq.~\eqref{...}`, or `Fig.~\ref{...}`).

---

## 2. Strategic, High-Stature, Foundational & Referee-Inclusive Citation Philosophy

1. **Quality and stature over indiscriminate quantity (`FB-47`):**
   - Survey broadly—building a large verified local literature library is
     always valuable—**never** dump every surveyed paper indiscriminately into
     `main.tex` or `SM.tex` just to inflate citation count.
   - Curate active manuscript citations (`references.bib`) strictly from five
     high-value categories:
     1. **Field-defining foundational classics (`领域的奠基性文献`):** Honor
        true pioneering / namesake works of our core fields and showcase arenas
        regardless of age (e.g., Stratonovich 1957, Hubbard 1959, Lee-Huang-Yang
        1957, Marshall 1955, Suzuki 1976, Valiant 1979, Blankenbecler-Scalapino-Sugar
        1981, Sugiyama-Koonin 1986, White et al. 1989, Mielke 1991, Tasaki 1992,
        Sandvik-Balents-Fisher 2002, Wu-Zhang 2005, Li-Jiang-Yao 2016)—never
        cutting a foundational classic merely because its publication year is old.
     2. **High-stature flagship papers (`咖位大`):** Landmark *Nature*,
        *Science*, *Nat. Phys.*, *Nat. Rev. Mater.*, *Rev. Mod. Phys.*, *Phys.
        Rev. X*, *Annu. Rev. Condens. Matter Phys.*, and iconic *Phys. Rev.
        Lett.* breakthroughs that anchor our paper in top-tier company.
     3. **Emerging hotspots, recent advances & recent arXiv preprints
        (`新兴热点 / 最近进展 / arXiv`):** Fresh 2022–2026 breakthroughs and
        timely arXiv preprints showing immediate relevance to active frontiers.
     4. **Strategic referee-community coverage (`潜在审稿人与同行代表作`):**
        Representative flagship works (without over-citing any single author)
        across every potential referee community: fermionic & bosonic
        AFQMC/PQMC, world-line/worm/SSE QMC, sign-problem complexity &
        Majorana/Kramers symmetry classes, tensor networks (DMRG/PEPS) & neural
        quantum states, optical lattices/dipolar gases/polar molecules/Rydberg
        arrays, LHY & lattice quantum droplets, flat-band quantum geometry &
        compact localized states, charge-$4e$/vestigial order/kagome metals,
        bosonic integer & fractional quantum Hall / synthetic gauge fields /
        SOC, semiconductor & TMD moir\'e excitons, and 3D pyrochlore/hyperkagome
        frustrated magnetism.
     5. **Indispensable direct must-cites:** Specific theoretical derivations,
        variational/DMRG benchmarks, or exact-diagonalization software (e.g.,
        QuSpin) directly invoked by a concrete claim in the text.
   - **Demote non-foundational old follow-ups & lower-tier redundancies to the
     local candidate library:** Archive older non-foundational papers,
     redundant 3rd/4th follow-ups on the same point, and lower-tier venue
     articles (when flagship *Nature*/*Science*/*PRX*/*PRL*/*RMP* works already
     cover the physics) in gitignored `local_reference_pdfs/candidates/`
     (`candidates.bib` + `candidates-manifest.tsv`) so zero surveyed knowledge
     is lost while `references.bib` remains razor-sharp.
2. **Equal citation rigor in `SM.tex` as in `main.tex`:**
   - **Never** leave `SM.tex` physics discussions, four-quadrant method
     comparisons, or `Section V` model showcases under-cited. Claiming a model
     is a "long-debated controversy" without authoritative references destroys
     credibility; every subsection of `SM.tex` must carry thoroughly surveyed,
     selectively curated literature backing.
3. **Zero tolerance for bibliographic fabrication:**
   - Verify 100% of DOIs, titles, authors, volumes, pages, and arXiv IDs via
     CrossRef/arXiv APIs, download and first-page-verify open-access PDFs in
     `local_reference_pdfs/manuscript/` with SHA-256 hashes in
     `local_reference_pdfs/cache-manifest.tsv`, and record
     `unavailable_paywalled` honestly without substitution.

---

## 3. Physical Intuition Over Dirty Numerics, $L \to \infty$ Persuasion & Dual-Audience Data

1. **Curate clean physics from dirty raw numerics:**
   - Raw QMC grids inevitably contain early-timeout outliers, ultra-high-$N_b$
     frozen-acceptance hysteresis (`iniHam` trapping), small-torus wrap-around
     ($L = 6$), and sub-asymptotic weak-coupling points. Apply physical
     intuition: **never** mistake Monte Carlo glitches for physical phases,
     **never** plot unconverged regimes with hatching excuses (`"Sampling
     stiffness"`), **never** include unconverged/sub-asymptotic points that
     ruin an analytical data collapse, and **never** include inconclusive plots
     that undermine a true physical conclusion.
   - Keep manuscript figures (`figures/*.pdf`) 100% converged and persuasive,
     while exposing all 32+ full datasets interactively for authors and
     collaborators in the offline HTML Numerical Physics Atlas
     ([`note/atlas.html`](../note/atlas.html)).
2. **Mandatory thermodynamic-limit ($L \to \infty$) persuasion:**
   - Every finite-size numerical claim must be backed across `main.tex` and
     `SM.tex` by $1/L \to 0$ extrapolations of normalized structure factors /
     long-range correlations ($C_{\mathrm{SF}}(L/2)/n$, $C_{\mathrm{PSF}}(L/2)/n^2$)
     and multi-$L$ finite-size scaling of dimensionless correlation-length
     ratios ($R_{\mathrm{SF}}(\boldsymbol{K})$, $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$).
3. **Continuous solver & HPC campaign evolution:**
   - Focus the paper and production solver (`BPQMC`) on `local` rank-1 vector
     updates enhanced by warmup `auto_shift` and exact $O(1)$ correlated
     two-site moves (`pair_move_prob`), keeping `hmc` strictly experimental.
   - Proactively harvest running Slurm waves, patch datasets atomically via
     `reproducibility/patch_phase_data.py` with full provenance, and keep the
     cluster queue stocked (`#SBATCH -J yyk_...` with finite `#SBATCH -t`
     walltimes) with larger-lattice phase diagrams ($L = 48$ triangular,
     $L = 18, 24$ kagome) and critical-window scaling scans.

---

## 4. Visual & Aesthetic Laws for Data Figures and Schematics

1. **Main-text master figures vs. SM inline-subsection figure pacing:**
   - Move small-cluster ED benchmarks to `SM Fig. S1`, and never force an
     algorithm cartoon as `Fig. 1`.
   - In the 4-page PRL `main.tex`, present each lattice in one cohesive,
     balanced 6-panel master figure (`Fig. 1`, `Fig. 2`) where every panel
     shows non-trivial quantitative data.
   - In `SM.tex` (no page limit), **never** cram multi-subsection panels into
     one composite mega-figure; split into spacious 1-to-3 panel figures
     (`Figs. S1–S13`) placed inline right inside each subsection at 1:1 print
     scale.
2. **Typography, axes, colorbars & annotations:**
   - **100% sans-serif (`DejaVu Sans`)** across every figure.
   - **Zero subplot titles**—only tight `(a)`–`(f)` panel tags anchored right
     beside each panel's own top-left spine (`ScaledTranslation`).
   - **Pure mathematical-symbol axis labels** (`$n$`, `$U_1/t$`, `$|U_2|/U_1$`,
     `$r/a$`, `$N_{\mathrm{tot}}$`, `$1/L$`, `$\xi$`, `$\boldsymbol{k}$`—zero
     English prose words or inline `=` definitions in axis labels).
   - **Whole-paper phase-diagram colorbar harmony:** Unify `Fig. 1` and
     `Fig. 2` on the bright, high-luminance `RdYlBu` palette family (royal
     sapphire blue for extended superfluids, luminous gold transition
     boundaries, vibrant warm vermilion-coral to deep crimson for localized /
     collapsed phases)—never dark `inferno` maps where two phases look gloomy,
     and zero jagged dashed contour lines.
   - **Clean phase labels & zero arbitrary reference lines:** Write full phase
     names (`Uniform Superfluid`, `Pair Superfluid`, `Hexagonal Collapse`,
     `Single-Site Collapse`) without parenthetical `(PSF)` acronyms, centered
     at uniform color centroids clear of boundaries. Never draw arbitrary
     heuristic dashed lines (such as `R = 0.5`); dashed guides mark only exact
     theoretical laws, geometric invariants (`1/6`, `\xi = 1`), or `0`.
   - **Symmetry-matched representations:** Never plot 2D real-space noise maps
     of uniform condensates, and never plot clipped vertical 1D decay spikes
     for compact localized states.
3. **PRL / Nature-grade physical schematics (`Fig. 2(f)`, `Figs. S9–S13`):**
   - **Zero** rounded text-card boxes, **zero** bulleted lists, and **zero
     tiny caption-echoing prose or formula footnotes** inside the schematic
     canvas (`"(dashed)"`, bottom operator formulas, `"3D pyrochlore: ..."`).
   - **1:1 print-scale font legibility ($\ge 7.8\text{--}9.0\text{ pt}$)** and
     glyph-safe spheres (`labeled=True` without opaque specular dots over white
     letters/signs).
   - **Exact physical arrow geometry:** Verify every vector direction from
     first principles (opposite counterclockwise $+\Phi$ vs. clockwise $-\Phi$
     flux loops, head-to-tail vertical dipole arrows for interlayer attraction
     + intralayer repulsion, perimeter-to-perimeter concerted hopping arrows,
     and 3D tetrahedral apex hopping cancellation) and visually inspect 300-DPI
     rendered PNGs + compiled PDF pages before delivery.

---

## 5. Open-Source Reproducibility, Multi-Agent Synergy & Proactive RSI

1. **One-prompt agent-ready reproducibility & distinct software identity:**
   - Keep `YinkaiYu/BPQMC` a modern, flagship open-source scientific software
     package with complete bilingual docs, tests, examples, GitHub `About` &
     `Topics` metadata, and its own clean visual identity (no `BAFQMC`-clone
     README schematic).
   - Offload exact per-panel simulation inputs (`bpqmc.nml`) into
     `reproducibility/configs/` (`run_paper_point.py` + `reproduce.py`) so any
     reader's AI agent can reproduce any figure in one command without turning
     manuscript prose into a parameter dump.
2. **Live process drafts, official Overleaf sync & streaming feedback loop:**
   - Keep `pdf/main.pdf`, bilingual KaTeX mirrors (`review/main_zh.md`,
     `review/SM_zh.md`), and official Overleaf (`scripts/sync-overleaf.py`)
     continuously synchronized so authors and collaborators can review and
     annotate live process drafts without waiting for monolithic end-of-round
     deliveries.
   - Persist every incoming comment immediately in `research/FEEDBACK_LEDGER.md`
     so streaming messages never drop earlier tasks, and proactively propagate
     every new principle into global skills (`physics-prl-writing`),
     synchronized project skills (`.agents/skills/` & `.codex/skills/`),
     documentation, and mechanical integrity tests
     (`scripts/test-manuscript-integrity.py`).
