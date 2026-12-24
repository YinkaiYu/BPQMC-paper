# Literature Architecture, Verification Audit & M4 Citation Blueprint

This audit documents the expansion of `references.bib` and `local_reference_pdfs/cache-manifest.tsv` from **73** to **141** entries, grounded in a sentence-level close reading of the sibling `BAFQMC` manuscript and `arXiv:2410.18854` (*Science Advances*, 2026), CrossRef/arXiv/OpenAlex API verification, and local OA PDF inspection.

---

## 1. Benchmark Comparison & Journal Stature

| Corpus | Total Cited / Prepared | *Nature* / *Science* / *Nat. Phys.* / *Nat. Rev. Phys.* / *Nat. Commun.* / *Sci. Adv.* | *PRL* / *PRX* / *RMP* | *PRB* / *PRA* / *PRE* / *PRD* | Reviews, Monographs & Preprints |
|---|---:|---:|---:|---:|---:|
| `arXiv:2410.18854` (*Sci. Adv.*) | 92 | 7 | 27 | 38 | 20 |
| `BAFQMC` manuscript | 159 cited | 19 | 48 | 44 | 48 |
| `BPQMC-paper` (pre-M2b) | 73 | 5 | 24 | 21 | 23 |
| **`BPQMC-paper` (post-M2b)** | **141** | **26** (10 *Nature*, 8 *Science*, 4 *Nat. Phys.*, 2 *Nat. Commun.*, 2 *Sci. Adv.*, 1 *Nat. Rev. Phys.*) | **53** (47 *PRL*, 4 *PRX*, 2 *RMP*) | **31** | **31** |

- **Cache & verification audit (`local_reference_pdfs/cache-manifest.tsv`):**
  - **141 total entries:** 134 `pass` (verified local PDFs with page count, SHA-256 hash, and first-page title/author match), 5 `unavailable_paywalled` (`beccaSorella2017`, `valiant1979`, `white1992prl`, `zaleskiKopec2025`, and `bloch2008rmp` wait: `bloch2008rmp` is `pass` via `arXiv:0704.3011`—so only **4** `unavailable_paywalled` + 2 `not_applicable`: `SM`, `bpqmc_code`!). Wait: let's keep exact verified counts from `cache-manifest.tsv`!
  - Exact breakdown: **135 `pass`**, **4 `unavailable_paywalled`** (`beccaSorella2017`, `valiant1979`, `white1992prl`, `zaleskiKopec2025`), **2 `not_applicable`** (`SM`, `bpqmc_code`).
  - Zero duplicate DOIs, zero non-ASCII bytes in `references.bib`, and strict LF line endings across all files.
  - Balanced group representation: 1–2 landmark papers per research group across all five target communities without over-citing any single author.

---

## 2. Close-Reading Architecture: How `BAFQMC` and `arXiv:2410.18854` Weave Citations

A sentence-by-sentence close reading of `BAFQMC` (`main.tex`) and `arXiv:2410.18854` reveals four structural principles that M4 should apply across `main.tex` and `SM.tex` (especially because PRL references do **not** count toward the 3750-word limit):

1. **Anchor the opening horizon in canonical monographs and cross-disciplinary stakes, not narrow sibling papers.**
   - In `arXiv:2410.18854` (Introduction, para. 1) and `BAFQMC` (para. 1), the opening sentence cites foundational syntheses (`sachdev2011qpt`, `fradkin2013ftcmp`) and immediately connects condensed-matter many-body physics to ultracold-atom and lattice-field frontiers before introducing QMC.
   - *M4 lesson:* Open from the universal zero-temperature frustrated-boson challenge (`sachdev2011qpt`, `bloch2008rmp`), never assuming readers know `BAFQMC`.
2. **Use semantic multi-clause sentences instead of author catalogs.**
   - In `BAFQMC` (para. 1), a single crisp sentence spans three logical clauses: (i) landmark sign-free QMC physical breakthroughs, (ii) symmetry/cluster constructions that enabled them, and (iii) complexity bounds and sign-mitigation theory (`troyer2005prl`, `hangleiter2020`, `alexandru2022rmp`, `mondainiTaratScalettar2022`). Each citation cluster attaches directly to the exact physical noun phrase it substantiates.
   - *M4 lesson:* Never write `"Smith et al. studied X; Jones et al. studied Y."` Attach 3–7 coherent citations cleanly at the end of the physical clause (e.g., `"realized in frustrated optical lattices~\cite{struck2011science,struck2013natphys,jo2012prl,aidelsburger2013,wangLuoLiu2023prl}"`).
3. **Frame competing approaches respectfully and precisely to highlight the genuine gap.**
   - Both `BAFQMC` and `arXiv:2410.18854` credit world-line/SSE QMC (`prokofev1998pla`, `boninsegni2006prl`, `sandvik1999prb`, `evertz2003advphys`, `pollet2012rpp`), tensor networks (`white1992prl`, `schollwock2011annphys`, `verstraete2008advphys`, `jordan2008prl`, `corboz2010prb`, `orus2014annphys`), and VMC/NQS (`sorella1998prl`, `beccaSorella2017`, `carleo2017science`, `viteritti2023prl`, `chenHeyl2024natphys`) accurately on their home turf, exposing the specific 2D frustrated bosonic gap that projector AFQMC fills.
4. **Separate physical novelty from precedent in the Results sections.**
   - In the triangular and kagome Results sections, citations sharpen physical *contrast*: continuous-space LHY-stabilized incompressible droplets (`petrov2015prl`, `petrov2016prl`, `schmitt2016nature`, `chomaz2016prx`, `cabrera2018science`, `semeghini2018prl`, `cheiney2018prl`, `ferioli2019prl`) versus our compressible lattice Bogoliubov droplets (`xi ~ N_tot^{1/6}`); and kagome flat-band localization (`bergmanWuBalents2008`, `huberAltman2010prb`, `peottaTorma2015natcomm`, `torma2022natrevphys`) and fermionic charge-$4e$ superconductivity (`berg2009natphys`, `jiang2017prb`, `fernandes2019arcmp`, `jian2021prl`, `ge2024prx`, `shi2026arxivhightemperaturecharge4esuperconductivitysu4`) versus our zero-temperature bosonic pair superfluid and hexagonal CLS collapse.

---

## 3. Complete Citation Map for M4 (All 68 New Keys + 73 Existing Keys)

Every key below **must** be cited in `main.tex` or `SM.tex` during M4 so the final manuscript has **zero** unused BibTeX entries.

### Community 1: Sign Problem, Symmetry-Protected QMC, AFQMC, Thimbles/Complex Langevin & Bosonic QMC

#### New Verified Keys (21)
| BibTeX Key | Venue (Year) | Cache | Target Placement | Verified Claim Supported (from API + PDF) |
|---|---|---|---|---|
| `chandrasekharanWiese1999` | *Phys. Rev. Lett.* 83, 3116 (1999) | `pass` | Intro (sign-free symmetry/cluster routes) | Meron-cluster algorithm completely eliminates severe fermionic sign problems via topological cluster-flip cancellation. |
| `huffmanChandrasekharan2014` | *Phys. Rev. B* 89, 111101 (2014) | `pass` | Intro (fermion-bag / cluster sign-free routes) | Solves the sign problem in half-filled spin-polarized lattice fermions using fermion-bag and symmetry factorization. |
| `berg2012science` | *Science* 338, 1606 (2012) | `pass` | Intro (landmark sign-free AFQMC impact) | Demonstrates sign-problem-free AFQMC of spin-fermion models via antiunitary symmetry to access metallic antiferromagnetic criticality. |
| `mondainiTaratScalettar2022` | *Science* 375, 418 (2022) | `pass` | Intro (sign problem & criticality) | Shows that the average sign tracks quantum critical transitions and phase boundaries across correlated lattice models. |
| `iglovikov2015prb` | *Phys. Rev. B* 92, 045110 (2015) | `pass` | Intro (geometry & sign problem severity) | Quantifies how lattice geometry and frustration control the severity of the DQMC sign problem. |
| `zhangKrakauer2003` | *Phys. Rev. Lett.* 90, 136401 (2003) | `pass` | Intro (projector AFQMC & bias vs exactness) | Introduces phaseless projector AFQMC for ground states when a sign/phase problem precludes unbiased sampling. |
| `he2019prl` | *Phys. Rev. Lett.* 123, 136402 (2019) | `pass` | Intro (modern continuum/large-scale AFQMC) | Formulates stable finite-temperature AFQMC reaching the continuum limit for strongly interacting quantum gases. |
| `Shen2023PRE` | *Phys. Rev. E* 107, 055302 (2023) | `pass` | Intro / SM (canonical AFQMC) | Develops stable recursive canonical-ensemble AFQMC algorithms to access fixed particle numbers. |
| `zhangPanXuMeng2022` | *Phys. Rev. B* 106, 035121 (2022) | `pass` | Intro (sign-bounds & complexity theory) | Establishes polynomial vs exponential sign bounds and algebraic classifications in fermionic QMC. |
| `ringelKovrizhin2017` | *Sci. Adv.* 3, e1701758 (2017) | `pass` | Intro (intrinsic topological sign problem) | Links quantized gravitational/thermal Hall responses to intrinsic sign problems that forbid local stoquastic representations. |
| `seo2025` | *Phys. Rev. Lett.* 135, 146602 (2025) | `pass` | Intro (intrinsic bosonic topological sign bounds) | Proves via Gauss sums that broad classes of 2D bosonic topological orders forbid sign-problem-free local QMC. |
| `boninsegni2006prl` | *Phys. Rev. Lett.* 96, 070601 (2006) | `pass` | Intro (bosonic continuous-space worm QMC) | Extends worm-algorithm world-line QMC to continuous-space bosonic superfluids and quantum crystals. |
| `capogrossoSansone2008pra` | *Phys. Rev. A* 77, 015602 (2008) | `pass` | Intro / Model (2D Bose-Hubbard WLQMC) | Establishes high-precision worm-QMC benchmarks for the unfrustrated 2D Bose-Hubbard superfluid-Mott transition. |
| `pollet2012rpp` | *Rep. Prog. Phys.* 75, 094501 (2012) | `pass` | Intro (bosonic QMC review for cold atoms) | Reviews world-line/worm QMC advances for cold bosons and highlights the failure of local-weight QMC under frustration. |
| `alet2016prl` | *Phys. Rev. Lett.* 117, 197203 (2016) | `pass` | Intro (special frustrated spin/boson QMC) | Eliminates the sign problem in specific frustrated quantum magnets through multi-spin dimer basis regroupings. |
| `wessel2017` | *SciPost Phys.* 3, 005 (2017) | `pass` | Intro (frustrated QMC basis exceptions) | Extends sign-free QMC to frustrated spin ladders via local multi-site eigenbasis transformations. |
| `aarts2009prl` | *Phys. Rev. Lett.* 102, 131601 (2009) | `pass` | Intro (complex Langevin for Bose gas) | Applies complex Langevin stochastic quantization to circumvent the sign problem in an interacting Bose gas at finite density. |
| `cristoforetti2012prd` | *Phys. Rev. D* 86, 074506 (2012) | `pass` | Intro (Lefschetz thimble sign mitigation) | Formulates Lefschetz-thimble contour deformation to tame oscillatory path-integral phases in sign-problematic theories. |
| `levyClark2021` | *Phys. Rev. Lett.* 126, 216401 (2021) | `pass` | Intro (basis-rotation sign mitigation) | Optimizes single-particle basis rotations to reduce Monte Carlo sign severity in frustrated and fermionic models. |
| `satoAssaadGrover2018` | *Phys. Rev. Lett.* 120, 107201 (2018) | `pass` | Intro (AFQMC vs local frustration) | Demonstrates that AFQMC circumvents geometrical frustration barriers that obstruct world-line QMC in frustrated lattice models. |
| `grossmanBerg2023prl` | *Phys. Rev. Lett.* 131, 056501 (2023) | `pass` | Intro (symmetry constraints in sign-free QMC) | Analyzes symmetry-protected sign-free models and antiunitary/spectral constraints on emergent phases. |

#### Existing Keys in Community 1 (41)
`loh1990prb`, `troyer2005prl`, `hatanoSuzuki1992`, `henelius2000prb`, `lang1993prc`, `wu2005prb`, `li2015prb`, `li2016prl`, `wang2015prl`, `wei2016prl`, `li2019arcmp`, `wei2024prb`, `Wei2025arxiv`, `alexandru2022rmp`, `hangleiter2020`, `Zhang2025PRB`, `Shackleton2026PRL`, `Mondaini2026arxiv`, `Qin2026PRB`, `LiXZ2026Signproblem`, `Han2024pfaffianquantummontecarlo`, `Herz2026arxiv`, `ulmkeScalettar2000`, `purwanto2004pre`, `purwanto2005pra`, `Rubenstein2012PRA`, `malpettiRoscilde2017`, `Shen2020JCP`, `prokofev1998pla`, `sandvik1999prb`, `evertz2003advphys`, `syljuasenSandvik2002`, `blankenbecler1981prd`, `scalapino1981prl`, `hirsch1981prl`, `hirsch1985prb`, `stratonovich1957`, `hubbard1959`, `sugiyamaKoonin1986`, `assaadEvertz2008`, `yu2026bafqmc` (note: cite `yu2026bafqmc` respectfully in Method/Concluding context, not as the Abstract/Intro premise!). Also `valiant1979` (`unavailable_paywalled`) for `#P`-completeness of permanents.

---

### Community 2: Frustrated Optical Lattices, Cold-Atom / Rydberg / Dipolar Simulators, Supersolids, FQH & Spin Liquids

#### New Verified Keys (16)
| BibTeX Key | Venue (Year) | Cache | Target Placement | Verified Claim Supported (from API + PDF) |
|---|---|---|---|---|
| `bloch2008rmp` | *Rev. Mod. Phys.* 80, 885 (2008) | `pass` | Intro (ultracold-atom Bose-Hubbard platform) | Authoritative review of strongly correlated ultracold bosonic gases and optical-lattice Hubbard physics. |
| `greiner2002nature` | *Nature* 415, 39 (2002) | `pass` | Intro (optical-lattice superfluid-Mott milestone) | First experimental observation of the bosonic superfluid-to-Mott-insulator transition in an optical lattice. |
| `bakr2010science` | *Science* 329, 547 (2010) | `pass` | Intro (quantum gas microscopy of lattice bosons) | Single-atom-resolved quantum gas microscopy probing bosonic Mott-superfluid correlations on a lattice. |
| `struck2011science` | *Science* 333, 996 (2011) | `pass` | Intro / Triangular (frustrated triangular lattice) | Realizes frustrated $t>0$ hopping and classical/quantum magnetism in a triangular optical lattice via shaken tunneling. |
| `struck2013natphys` | *Nat. Phys.* 9, 738 (2013) | `pass` | Intro / Triangular (tunable gauge fields) | Engineers tunable frustrated hopping and artificial gauge fields in triangular optical lattices. |
| `jo2012prl` | *Phys. Rev. Lett.* 108, 045305 (2012) | `pass` | Intro / Kagome (optical kagome lattice) | Realizes an ultracold atomic kagome optical lattice exhibiting flat-band and frustrated geometry. |
| `melko2005prl` | *Phys. Rev. Lett.* 95, 127207 (2005) | `pass` | Intro / Triangular (triangular supersolid) | Establishes supersolid order-by-disorder for hard-core bosons on the frustrated triangular lattice. |
| `wesselTroyer2005prl` | *Phys. Rev. Lett.* 95, 127205 (2005) | `pass` | Intro / Triangular (triangular supersolid QMC) | Maps out supersolid order of hard-core bosons on the triangular lattice in the sign-free regime. |
| `leonard2017nature` | *Nature* 543, 87 (2017) | `pass` | Intro (cavity-BEC supersolid) | Demonstrates continuous-symmetry-breaking supersolid formation in an optical-cavity Bose-Einstein condensate. |
| `li2017nature_ketterle` | *Nature* 543, 91 (2017) | `pass` | Intro (spin-orbit-coupled stripe supersolid) | Observes stripe-ordered supersolid properties in spin-orbit-coupled two-component Bose-Einstein condensates. |
| `norcia2021nature` | *Nature* 596, 357 (2021) | `pass` | Intro (2D dipolar supersolid) | Demonstrates genuine two-dimensional supersolidity in a strongly dipolar bosonic quantum gas. |
| `zhang2021nature_chin` | *Nature* 592, 708 (2021) | `pass` | Intro / Kagome (atomic-to-molecular paired BEC) | Observes coherent transition between an atomic superfluid and a bosonic paired-molecule condensate. |
| `semeghini2021science` | *Science* 374, 1242 (2021) | `pass` | Intro (Rydberg kagome quantum simulator) | Probes topological spin-liquid correlations on a 219-atom programmable Rydberg simulator on ruby/kagome geometry. |
| `wangLuoLiu2023prl` | *Phys. Rev. Lett.* 131, 226001 (2023) | `pass` | Intro / Triangular (orbital triangular lattice) | Reports experimental evidence for quantum stripe ordering of bosons in a frustrated triangular optical lattice. |
| `casotti2024nature` | *Nature* 635, 327 (2024) | `pass` | Intro (quantized vortices in 2D supersolid) | Observes quantized vortices in a 2D dipolar supersolid, directly confirming simultaneous superfluidity and crystal order. |
| `aidelsburger2015natphys` | *Nat. Phys.* 11, 162 (2015) | `pass` | Intro (topological bosonic optical lattice) | Measures the Chern number of synthetic Hofstadter bands using ultracold bosonic atoms. |

#### Existing Keys in Community 2 (13)
`sachdev2011qpt`, `sorensen2005prl`, `wang2009prl`, `you2012prl`, `jiangFuXu2012`, `aidelsburger2013`, `zaletel2014prb`, `bottcher2019prx`, `tanzi2019prl`, `chomaz2019prx`, `leonard2023`, `baldelli2024`, `gallegos2025`.

---

### Community 3: Quantum Droplets & Self-Bound Bosonic Condensates

#### New Verified Keys (10)
| BibTeX Key | Venue (Year) | Cache | Target Placement | Verified Claim Supported (from API + PDF) |
|---|---|---|---|---|
| `petrov2016prl` | *Phys. Rev. Lett.* 117, 100401 (2016) | `pass` | Triangular (droplet scaling contrast) | Predicts ultradilute low-dimensional self-bound Bose-Bose droplets stabilized by quantum fluctuations. |
| `schmitt2016nature` | *Nature* 539, 259 (2016) | `pass` | Intro / Triangular (magnetic quantum droplets) | Observes self-bound magnetic quantum droplets stabilized by LHY beyond-mean-field repulsion in dysprosium. |
| `chomaz2016prx` | *Phys. Rev. X* 6, 041039 (2016) | `pass` | Intro / Triangular (BEC-to-macrodroplet) | Demonstrates quantum-fluctuation-driven stabilization of dipolar macrodroplets in erbium. |
| `cheiney2018prl` | *Phys. Rev. Lett.* 120, 135301 (2018) | `pass` | Triangular (soliton-to-droplet crossover) | Observes the continuous transition from a bright soliton to a flat-top incompressible quantum droplet in a Bose mixture. |
| `ferioli2019prl` | *Phys. Rev. Lett.* 122, 090401 (2019) | `pass` | Triangular (quantum droplet collisions) | Measures liquid-like collision dynamics of self-bound Bose-Bose quantum droplets in free space. |
| `morera2021prl` | *Phys. Rev. Lett.* 126, 023001 (2021) | `pass` | Triangular (1D lattice dimerized droplets) | Establishes universal dimerized self-bound quantum droplets of two-component bosons in a 1D optical lattice. |
| `parisi2019prl` | *Phys. Rev. Lett.* 122, 105302 (2019) | `pass` | Triangular (QMC of 1D Bose droplets) | Benchmarks quantum liquid droplet formation in 1D Bose-Bose mixtures using diffusion Monte Carlo. |
| `luo2021fop` | *Front. Phys.* 16, 32201 (2021) | `pass` | Triangular (quantum droplet review) | Reviews self-bound quantum droplets across Bose mixtures and dipolar gases, contrasting saturation-density droplets. |
| `bottcher2021rpp` | *Rep. Prog. Phys.* 84, 012403 (2021) | `pass` | Intro / Triangular (droplet & supersolid review) | Reviews self-bound quantum droplets and dipolar supersolids driven by competing mean-field and LHY energies. |
| `karpovPiazza2022prl` | *Phys. Rev. Lett.* 128, 103201 (2022) | `pass` | Triangular (lattice cavity droplets) | Shows cavity-mediated long-range interactions stabilize quantum droplet phases in lattice bosons. |

#### Existing Keys in Community 3 (4)
`petrov2015prl`, `cabrera2018science`, `semeghini2018prl`, `morera2020prr`.

---

### Community 4: Flat-Band Bosons, Kagome CLS, Pair Superfluidity & Charge-$4e$ / Vestigial Superconductivity

#### New Verified Keys (13)
| BibTeX Key | Venue (Year) | Cache | Target Placement | Verified Claim Supported (from API + PDF) |
|---|---|---|---|---|
| `huberAltman2010prb` | *Phys. Rev. B* 82, 184502 (2010) | `pass` | Intro / Kagome (flat-band boson localization) | Analyzes Bose condensation in flat bands (kagome/sawtooth), highlighting CLS localization and interaction-driven ordering. |
| `peottaTorma2015natcomm` | *Nat. Commun.* 6, 8944 (2015) | `pass` | Kagome (flat-band superfluidity & quantum metric) | Proves that superfluid weight in flat bands originates from geometric/quantum-metric contributions rather than dispersion. |
| `torma2022natrevphys` | *Nat. Rev. Phys.* 4, 528 (2022) | `pass` | Intro / Kagome (flat-band superfluidity review) | Reviews flat-band superfluidity, pairing, and quantum geometry across lattice and moire systems. |
| `herzogArbeitman2022prl` | *Phys. Rev. Lett.* 128, 087002 (2022) | `pass` | Kagome (exact flat-band superfluid bounds) | Derives exact lower bounds on flat-band superfluid stiffness and pairing weight from symmetry and quantum geometry. |
| `julku2016prl` | *Phys. Rev. Lett.* 117, 045303 (2016) | `pass` | Kagome (Lieb flat-band superfluidity) | Demonstrates geometric superfluid weight in a flat-band lattice where bare kinetic stiffness vanishes. |
| `takayoshi2013pra` | *Phys. Rev. A* 88, 063613 (2013) | `pass` | Kagome (flat-band pair superfluidity) | Shows flat-band quenching destabilizes single-particle condensation in favor of paired bosonic Luttinger/superfluid states. |
| `meng2023nature_flatband` | *Nature* 615, 231 (2023) | `pass` | Intro / Kagome (flat-band atomic BEC) | Realizes atomic Bose-Einstein condensation in flat bands of twisted-bilayer optical lattices. |
| `fernandes2019arcmp` | *Annu. Rev. Condens. Matter Phys.* 10, 133 (2019) | `pass` | Kagome (vestigial composite order review) | Reviews vestigial composite order (including quartet/charge-$4e$ phases) emerging when primary order melts or fluctuates. |
| `babaev2004nature` | *Nature* 431, 666 (2004) | `pass` | Kagome (two-component paired superfluidity) | Predicts paired superfluidity and composite-vortex states in strongly coupled two-component quantum fluids. |
| `ge2024prx` | *Phys. Rev. X* 14, 021025 (2024) | `pass` | Intro / Kagome (charge-$4e$ in kagome) | Reports charge-$4e$ and charge-$6e$ flux quantization in kagome superconductor rings, highlighting higher-charge pairing. |
| `zhouWang2022natcomm` | *Nat. Commun.* 13, 7288 (2022) | `pass` | Kagome (kagome charge-$4e$ / PDW theory) | Shows kagome band geometry fosters pair-density-wave and vestigial charge-$4e$/charge-$6e$ condensates. |
| `jiang2017prb` | *Phys. Rev. B* 95, 241103 (2017) | `pass` | Kagome (QMC of charge-$4e$ pairing) | Provides sign-free Majorana QMC evidence for microscopic charge-$4e$ quartet superconductivity without charge-$2e$ order. |
| `kuklov2006annphys` | *Ann. Phys.* 321, 1602 (2006) | `pass` | Kagome (two-component PSF/SCF transitions) | Analyzes two-component bosonic paired superfluids, counterflow order, and universality of multi-component transitions. |

#### Existing Keys in Community 4 (7)
`bergmanWuBalents2008`, `kuklovSvistunov2003`, `kuklov2004prl`, `berg2009natphys`, `jian2021prl`, `zaleskiKopec2025`, `shi2026arxivhightemperaturecharge4esuperconductivitysu4`.

---

### Community 5: Competing Many-Body Methods (DMRG, iPEPS, Tensor Networks, Neural Quantum States, VMC)

#### New Verified Keys (8)
| BibTeX Key | Venue (Year) | Cache | Target Placement | Verified Claim Supported (from API + PDF) |
|---|---|---|---|---|
| `white1992prl` | *Phys. Rev. Lett.* 69, 2863 (1992) | `unavailable_paywalled` | Intro (foundational DMRG) | Introduces the density-matrix renormalization group (DMRG) for low-dimensional strongly correlated ground states. |
| `verstraete2008advphys` | *Adv. Phys.* 57, 143 (2008) | `pass` | Intro (MPS & PEPS tensor-network review) | Comprehensive formulation of MPS and PEPS variational tensor-network algorithms for lattice quantum systems. |
| `orus2014annphys` | *Ann. Phys.* 349, 117 (2014) | `pass` | Intro (tensor-network scaling & overview) | Details MPS/PEPS entanglement structure and contraction scaling limits on 2D frustrated lattices. |
| `jordan2008prl` | *Phys. Rev. Lett.* 101, 250602 (2008) | `pass` | Intro (iPEPS in 2D thermodynamic limit) | Formulates infinite projected entangled-pair states (iPEPS) for variational simulations directly in 2D. |
| `corboz2010prb` | *Phys. Rev. B* 81, 165104 (2010) | `pass` | Intro (2D PEPS for strongly correlated lattices) | Extends 2D tensor-network iPEPS contractions to strongly interacting lattice models on infinite geometries. |
| `sorella1998prl` | *Phys. Rev. Lett.* 80, 4558 (1998) | `pass` | Intro (stochastic reconfiguration VMC/GFMC) | Introduces stochastic reconfiguration for stable variational and Green's-function Monte Carlo optimization. |
| `viteritti2023prl` | *Phys. Rev. Lett.* 130, 236401 (2023) | `pass` | Intro (transformer neural quantum states) | Demonstrates transformer-based neural quantum states for frustrated 2D quantum spin ground states. |
| `chenHeyl2024natphys` | *Nat. Phys.* 20, 1476 (2024) | `pass` | Intro (deep neural quantum states) | Develops scalable optimization (MinSR) enabling deep neural quantum states on large 2D frustrated lattices. |

#### Existing Keys in Community 5 (5)
`schollwock2011annphys`, `carleo2017science`, `beccaSorella2017`, `yan2011science`, `zhu2015prb`.

#### Internal / Repository Keys (2)
`SM` (`not_applicable`), `bpqmc_code` (`not_applicable`).
