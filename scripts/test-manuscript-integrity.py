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
        self.assertTrue(state_file.is_file(), "Missing research/PROJECT_STATE.md live dashboard")
        agents_skills = sorted((ROOT / ".agents" / "skills").glob("*/SKILL.md"))
        self.assertGreaterEqual(len(agents_skills), 2)
        for sk in agents_skills:
            mirror = ROOT / ".codex" / "skills" / sk.parent.name / "SKILL.md"
            self.assertTrue(mirror.is_file(), f"Missing .codex mirror for skill {sk.parent.name}")
            self.assertEqual(
                sk.read_text(encoding="utf-8"),
                mirror.read_text(encoding="utf-8"),
                f"Skill drift between .agents and .codex for {sk.parent.name}",
            )


if __name__ == "__main__":
    unittest.main()
