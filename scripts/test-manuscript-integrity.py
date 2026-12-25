"""Black-box integrity acceptance tests for BPQMC-paper."""

import os
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]

CUSTOM_MACROS = (
    "ii",
    "ee",
    "dd",
    "mc",
    "bb",
    "hc",
    "trans",
    "Tr",
    "diag",
    "avg",
    "Eq",
    "Fig",
)

AI_STATEMENT_VERBATIM = (
    "The core ideas of this work were conceived by the authors, who used "
    "Anthropic's Claude 4 series (Claude Opus 4.1), OpenAI's GPT-5 through "
    "GPT-6.1 models (including GPT-5-Codex, GPT-5.1-Codex-Max, GPT-5.4, and "
    "GPT-6.1 Sol), and Google's Gemini Neon and Gemini Carbon models to assist with discussions, "
    "mathematical derivations, code development, and manuscript preparation. "
    "The authors understand and have independently verified all derivations, "
    "codes, numerical results, and text, and take full responsibility for "
    "the entire work."
)

PRIVATE_STRINGS = (
    "iop" + "cas",
    "zxli" + "_1",
    "/home/" + "yyk",
    "node" + "6348",
    "fat" + "6348",
)

SIBLING_REPOS = (
    "BPQMC",
    "code_BPQMC",
    "paper_BAFQMC",
    "BAFQMC",
)

EXCLUDED_DIRS = (
    ".build",
    "pdf",
    "tmp",
    "local_reference_pdfs",
    "research/local",
    ".git",
)

BINARY_SUFFIXES = {".pdf", ".png", ".npz", ".pyc"}


def _iter_tracked_like_files() -> list[Path]:
    files: list[Path] = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT).as_posix()
        if any(rel == d or rel.startswith(d + "/") for d in EXCLUDED_DIRS):
            continue
        if "__pycache__" in path.parts or path.suffix.lower() in BINARY_SUFFIXES:
            continue
        files.append(path)
    return files


def _uncomment_tex(text: str) -> str:
    return re.sub(r"(?<!\\)%[^\n]*", "", text)


class ManuscriptIntegrityTests(unittest.TestCase):
    def test_zero_custom_shorthand_macros(self) -> None:
        pattern = re.compile(r"\\(?:" + "|".join(CUSTOM_MACROS) + r")\b")
        targets = [ROOT / "main.tex", ROOT / "SM.tex"]
        for folder in ("review", "docs", "note", "research"):
            targets.extend(sorted((ROOT / folder).glob("*.md")))

        hits: dict[str, list[str]] = {}
        for path in targets:
            self.assertTrue(path.is_file(), f"Missing expected file: {path}")
            text = path.read_text(encoding="utf-8")
            if path.suffix == ".tex":
                text = _uncomment_tex(text)
            found = sorted(set(pattern.findall(text)))
            if found:
                hits[path.relative_to(ROOT).as_posix()] = found
        self.assertEqual(hits, {}, f"Custom shorthand macros found: {hits}")

    def test_verbatim_ai_contribution_statement(self) -> None:
        main_tex = (ROOT / "main.tex").read_text(encoding="utf-8")
        normalized = re.sub(r"\s+", " ", main_tex)
        self.assertIn(AI_STATEMENT_VERBATIM, normalized)

    def test_citation_reconciliation(self) -> None:
        cited: set[str] = set()
        for tex_name in ("main.tex", "SM.tex"):
            tex = _uncomment_tex((ROOT / tex_name).read_text(encoding="utf-8"))
            for match in re.finditer(r"\\cite\{([^}]+)\}", tex):
                for key in match.group(1).split(","):
                    stripped = key.strip()
                    if stripped:
                        cited.add(stripped)
        self.assertTrue(cited, "Expected at least one \\cite{} key in manuscript")

        bib_text = (ROOT / "references.bib").read_text(encoding="utf-8")
        bib_keys = set(re.findall(r"@\w+\{([^,\s]+)", bib_text))
        missing_bib = sorted(cited - bib_keys)
        self.assertEqual(missing_bib, [], f"Cited keys missing from references.bib: {missing_bib}")
        unused_bib = sorted(bib_keys - cited)
        self.assertEqual(unused_bib, [], f"Unused keys in references.bib: {unused_bib}")

        manifest_path = ROOT / "local_reference_pdfs" / "cache-manifest.tsv"
        if manifest_path.is_file() or not os.environ.get("GITHUB_ACTIONS"):
            self.assertTrue(
                manifest_path.is_file(),
                "Missing local_reference_pdfs/cache-manifest.tsv",
            )
            tsv_lines = manifest_path.read_text(encoding="utf-8").splitlines()[1:]
            tsv_keys = {line.split("\t")[0] for line in tsv_lines if line.strip()}
            missing_tsv = sorted(cited - tsv_keys)
            self.assertEqual(
                missing_tsv,
                [],
                f"Cited keys missing from local_reference_pdfs/cache-manifest.tsv: {missing_tsv}",
            )

    def test_no_private_hpc_strings_or_sibling_escapes(self) -> None:
        priv_hits: list[tuple[str, str]] = []
        escape_hits: list[tuple[str, int, str]] = []
        sibling_pat = re.compile(
            r"\.\.(?:/|\\)(?:" + "|".join(re.escape(s) for s in SIBLING_REPOS) + r")\b"
        )
        rel_pat = re.compile(r"(?:\.\.(?:/|\\))+[A-Za-z0-9_.-]+(?:(?:/|\\)[A-Za-z0-9_.-]+)*")

        for path in _iter_tracked_like_files():
            rel = path.relative_to(ROOT).as_posix()
            text = path.read_text(encoding="utf-8")
            for pat in PRIVATE_STRINGS:
                if pat in text:
                    priv_hits.append((rel, pat))
            for lineno, line in enumerate(text.splitlines(), 1):
                if sibling_pat.search(line):
                    escape_hits.append((rel, lineno, line.strip()))
                    continue
                for m in rel_pat.finditer(line):
                    resolved = (path.parent / m.group(0).replace("\\", "/")).resolve()
                    if not resolved.is_relative_to(ROOT.resolve()):
                        escape_hits.append((rel, lineno, m.group(0)))

        self.assertEqual(priv_hits, [], f"Private HPC strings found: {priv_hits}")
        self.assertEqual(escape_hits, [], f"Sibling-repo ../ escape paths found: {escape_hits}")

    def test_lf_line_endings(self) -> None:
        crlf_files = [
            path.relative_to(ROOT).as_posix()
            for path in _iter_tracked_like_files()
            if b"\r" in path.read_bytes()
        ]
        self.assertEqual(crlf_files, [], f"Files with CRLF line endings: {crlf_files}")

    def test_zero_rhetorical_reversals_or_prompt_echoes(self) -> None:
        """Enforce cold-reader prose free of 'not X, but Y' reversals and prompt-appeasing echoes."""
        banned_patterns = (
            r"\b[Rr]ather than treating\b",
            r"\b[Aa] natural question is whether\b",
            r"\bnot\s+[^.,;:\n]{1,40},\s+but\b",
            r"不是[^。；\n]{1,35}而是",
            r"并非[^。；\n]{1,35}而是",
            r"无需分作",
            r"人为限制",
            r"一个自然而深刻的问题",
            r"？",
        )
        combined = re.compile("|".join(banned_patterns))
        targets = [
            ROOT / "main.tex",
            ROOT / "SM.tex",
            ROOT / "review" / "main_zh.md",
            ROOT / "review" / "SM_zh.md",
        ]
        hits: list[tuple[str, int, str]] = []
        for path in targets:
            text = path.read_text(encoding="utf-8")
            if path.suffix == ".tex":
                text = _uncomment_tex(text)
            for lineno, line in enumerate(text.splitlines(), 1):
                m = combined.search(line)
                if m:
                    hits.append((path.relative_to(ROOT).as_posix(), lineno, m.group(0)))
        self.assertEqual(
            hits,
            [],
            f"Rhetorical reversals or prompt-appeasing echoes detected in reader-facing text: {hits}",
        )

    def test_skill_mirrors_and_project_state_present(self) -> None:
        state_file = ROOT / "research" / "PROJECT_STATE.md"
        phil_file = ROOT / "research" / "AUTHOR_PHILOSOPHY.md"
        ledger_file = ROOT / "research" / "FEEDBACK_LEDGER.md"
        self.assertTrue(state_file.is_file(), "Missing research/PROJECT_STATE.md live dashboard")
        self.assertTrue(phil_file.is_file(), "Missing research/AUTHOR_PHILOSOPHY.md constitution")
        self.assertTrue(ledger_file.is_file(), "Missing research/FEEDBACK_LEDGER.md ledger")

        for doc_rel in ("AGENTS.md", "CLAUDE.md", ".github/copilot-instructions.md"):
            doc_txt = (ROOT / doc_rel).read_text(encoding="utf-8")
            self.assertIn("AUTHOR_PHILOSOPHY.md", doc_txt, f"{doc_rel} must link AUTHOR_PHILOSOPHY.md")

        agents_skills = sorted((ROOT / ".agents" / "skills").glob("*/SKILL.md"))
        self.assertGreaterEqual(len(agents_skills), 2)
        for sk in agents_skills:
            sk_txt = sk.read_text(encoding="utf-8")
            self.assertIn("AUTHOR_PHILOSOPHY.md", sk_txt, f"{sk.name} must link AUTHOR_PHILOSOPHY.md")
            mirror = ROOT / ".codex" / "skills" / sk.parent.name / "SKILL.md"
            self.assertTrue(mirror.is_file(), f"Missing .codex mirror for skill {sk.parent.name}")
            self.assertEqual(
                sk_txt,
                mirror.read_text(encoding="utf-8"),
                f"Skill drift between .agents and .codex for {sk.parent.name}",
            )

    def test_every_sm_subsection_has_verified_citations(self) -> None:
        """Enforce equal citation rigor in SM.tex: zero citation-free subsections and rich Section V backing."""
        sm_tex = _uncomment_tex((ROOT / "SM.tex").read_text(encoding="utf-8"))
        sec_blocks = re.split(r"(?=\\section\{)", sm_tex)
        empty_subsecs: list[str] = []
        thin_model_subsecs: list[tuple[str, int]] = []

        for sec_block in sec_blocks:
            sec_m = re.match(r"\\section\{([^}]+)\}", sec_block)
            sec_title = sec_m.group(1) if sec_m else ""
            is_models_sec = "Representative Frustrated Quantum Models" in sec_title
            sub_blocks = re.split(r"(?=\\subsection\{)", sec_block)
            for sub in sub_blocks[1:]:
                sub_m = re.match(r"\\subsection\{([^}]+)\}", sub)
                sub_title = sub_m.group(1) if sub_m else "unknown"
                keys: set[str] = set()
                for cm in re.finditer(r"\\cite\{([^}]+)\}", sub):
                    for k in cm.group(1).split(","):
                        if k.strip():
                            keys.add(k.strip())
                if not keys:
                    empty_subsecs.append(f"{sec_title} -> {sub_title}")
                if is_models_sec and len(keys) < 8:
                    thin_model_subsecs.append((sub_title, len(keys)))

        self.assertEqual(empty_subsecs, [], f"SM subsections with zero citations: {empty_subsecs}")
        self.assertEqual(
            thin_model_subsecs,
            [],
            f"SM Section V model subsections need >=8 verified citations each: {thin_model_subsecs}",
        )

    def test_no_set_notation_parameter_lists(self) -> None:
        """Ban lab-report set-membership parameter dumps such as L \\in \\{18,...,60\\}."""
        pat = re.compile(r"\\in\s*\\\{[^}\n]*,[^}\n]*\\\}")
        hits: list[tuple[str, int, str]] = []
        for tex_name in ("main.tex", "SM.tex"):
            tex = _uncomment_tex((ROOT / tex_name).read_text(encoding="utf-8"))
            for lineno, line in enumerate(tex.splitlines(), 1):
                # Allow mathematical edge index sets like e \in \{(12),(34)\} or \sigma \in \{a,b\}
                for m in pat.finditer(line):
                    snippet = m.group(0)
                    if re.search(r"\d+\s*,\s*\d+", snippet) and "(" not in snippet:
                        hits.append((tex_name, lineno, snippet))
        self.assertEqual(hits, [], f"Set-notation numeric parameter lists found: {hits}")

    def test_figure_and_schematic_visual_contracts(self) -> None:
        """Mechanically enforce author figure aesthetics and 1:1 print-scale schematic sizing."""
        plot_py = (ROOT / "reproducibility" / "plot_figures.py").read_text(encoding="utf-8")
        self.assertNotIn(".set_title(", plot_py, "Subplot titles (.set_title) are banned across all figures")
        self.assertNotIn("axhline(0.5", plot_py, "Arbitrary R=0.5 heuristic reference lines are banned")
        self.assertNotIn('cmap="inferno"', plot_py, "Dark inferno phase-diagram colormap is banned")
        self.assertNotIn("(PSF)", plot_py, "Parenthetical acronym definitions inside plots are banned")
        for banned_word in ("Total filling", "Distance ", "Boson number"):
            self.assertNotIn(banned_word, plot_py, f"Prose axis label '{banned_word}' is banned")

        # Verify every SM model schematic function uses print-legible font sizes >= 7.4 pt
        for m_fn in re.finditer(r"def (draw_sm_model_\w+)\([^)]*\)[\s\S]*?(?=\ndef |\Z)", plot_py):
            fn_name, body = m_fn.group(1), m_fn.group(0)
            for fm in re.finditer(r"fontsize\s*=\s*([0-9.]+)", body):
                fs = float(fm.group(1))
                self.assertGreaterEqual(
                    fs, 7.4, f"Schematic {fn_name} has small fontsize={fs} (< 7.4 pt at 1:1 print scale)"
                )

        # Verify 1:1 print-scale match between plot_figures.py figsize width and SM.tex \includegraphics width
        fn_widths: dict[str, float] = {}
        fn_map = dict(re.findall(r'\("(sm_[^"]+\.pdf)",\s*(?:lambda\s+\w+:\s*)?(draw_sm_\w+)', plot_py))
        for pdf_name, fn_name in fn_map.items():
            m_sz = re.search(rf"def {fn_name}\b[\s\S]*?figsize=\(\s*([0-9.]+)\s*,", plot_py)
            if m_sz:
                fn_widths[f"figures/{pdf_name}"] = float(m_sz.group(1))

        sm_tex = _uncomment_tex((ROOT / "SM.tex").read_text(encoding="utf-8"))
        for inc_m in re.finditer(r"\\includegraphics\[width=([0-9.]*)\\linewidth\]\{(figures/sm_[^}]+)\}", sm_tex):
            frac_str, fig_rel = inc_m.group(1), inc_m.group(2)
            frac = float(frac_str) if frac_str else 1.0
            rendered_in = frac * 7.05
            if fig_rel in fn_widths:
                ratio = rendered_in / fn_widths[fig_rel]
                self.assertTrue(
                    0.88 <= ratio <= 1.12,
                    f"{fig_rel} rendered at {rendered_in:.2f} in vs figsize {fn_widths[fig_rel]:.2f} in (ratio={ratio:.2f})",
                )


if __name__ == "__main__":
    unittest.main()
