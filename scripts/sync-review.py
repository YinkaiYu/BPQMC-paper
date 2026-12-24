#!/usr/bin/env python3
"""Synchronize review/main.md and review/SM.md from main.tex and SM.tex.

Resolves exact compiled equation, section, theorem, figure, table, and citation
numbers from .build/main.aux, converts TeX expressions to standard KaTeX,
optionally highlights blocks relative to a Git baseline (default: latest
review-rN tag, arxiv-v1, or main; clean baseline when --clean, --base none,
or no prior baseline exists), and validates KaTeX + 1-to-1 bilingual mirrors.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

BADGE_DIFF = r"$\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$"


def git_output(repo: pathlib.Path, *args: str) -> str:
    return subprocess.check_output(
        ["git", "-C", str(repo), *args],
        text=True,
        encoding="utf-8",
        stderr=subprocess.DEVNULL,
    )


def sorted_review_tags(repo: pathlib.Path) -> list[str]:
    try:
        raw = git_output(repo, "tag", "-l", "review-r*")
    except subprocess.CalledProcessError:
        return []
    tagged: list[tuple[int, str]] = []
    for line in raw.splitlines():
        tag = line.strip()
        m = re.fullmatch(r"review-r(\d+)", tag)
        if m:
            tagged.append((int(m.group(1)), tag))
    tagged.sort(key=lambda pair: pair[0], reverse=True)
    return [tag for _, tag in tagged]


def default_base_ref(repo: pathlib.Path) -> str | None:
    try:
        branch = git_output(repo, "rev-parse", "--abbrev-ref", "HEAD").strip()
    except subprocess.CalledProcessError:
        return None
    review_tags = sorted_review_tags(repo)
    if branch == "main":
        candidates = [*review_tags, "arxiv-v1", "HEAD~1"]
    else:
        candidates = ["main", "master", *review_tags, "HEAD~1"]
    for ref in candidates:
        try:
            git_output(repo, "rev-parse", "--verify", ref)
            return ref
        except subprocess.CalledProcessError:
            continue
    return None


def _is_escaped(text: str, pos: int) -> bool:
    bs = 0
    j = pos - 1
    while j >= 0 and text[j] == "\\":
        bs += 1
        j -= 1
    return (bs % 2) == 1


def _brace_group_pattern(depth: int = 5) -> str:
    inner = r"[^{}]*"
    for _ in range(depth):
        inner = rf"(?:[^{{}}]|\{{{inner}\}})*"
    return inner


_BRACE_INNER = _brace_group_pattern(5)


def expand_texorpdfstring(text: str) -> str:
    """Replace brace-balanced \\texorpdfstring{tex}{pdf} with tex."""
    out: list[str] = []
    i = 0
    n = len(text)
    pat = r"\texorpdfstring"
    plen = len(pat)
    while i < n:
        idx = text.find(pat, i)
        if idx == -1:
            out.append(text[i:])
            break
        after = idx + plen
        if after < n and text[after].isalpha():
            out.append(text[i:after])
            i = after
            continue
        j = after
        while j < n and text[j] in " \t\r\n":
            j += 1
        if j >= n or text[j] != "{":
            out.append(text[i:after])
            i = after
            continue
        tex_arg, pos1 = extract_balanced_arg(text, j)
        k = pos1
        while k < n and text[k] in " \t\r\n":
            k += 1
        if k >= n or text[k] != "{":
            out.append(text[i:pos1])
            i = pos1
            continue
        _, pos2 = extract_balanced_arg(text, k)
        out.append(text[i:idx])
        out.append(expand_texorpdfstring(tex_arg))
        i = pos2
    return "".join(out)


def extract_title_and_authors(main_tex: str) -> tuple[str, str]:
    idx_t = main_tex.find(r"\title{")
    if idx_t != -1:
        title, _ = extract_balanced_arg(main_tex, idx_t + len(r"\title"))
        title = expand_texorpdfstring(re.sub(r"\s+", " ", title).strip())
    else:
        title = "Manuscript"
    authors: list[str] = []
    pos = 0
    while True:
        idx_a = main_tex.find(r"\author{", pos)
        if idx_a == -1:
            break
        raw_a, pos = extract_balanced_arg(main_tex, idx_a + len(r"\author"))
        a = re.sub(r"\\orcidlink\{[^}]*\}", "", raw_a)
        a = a.replace(r"\,", " ").replace("~", " ").strip()
        if a:
            authors.append(re.sub(r"\s+", " ", a))
    if not authors:
        authors_str = "(see main.tex)"
    elif len(authors) == 1:
        authors_str = authors[0]
    elif len(authors) == 2:
        authors_str = f"{authors[0]} and {authors[1]}"
    else:
        authors_str = ", ".join(authors[:-1]) + f", and {authors[-1]}"
    return title, authors_str


def try_git_show(repo: pathlib.Path, spec: str) -> str | None:
    try:
        return git_output(repo, "show", spec)
    except subprocess.CalledProcessError:
        return None


def parse_aux(aux_text: str) -> tuple[dict[str, str], dict[str, str]]:
    labels: dict[str, str] = {}
    for m in re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", aux_text):
        labels[m.group(1)] = m.group(2).replace(r"\,", " ")
    bibcites: dict[str, str] = {}
    for m in re.finditer(r"\\bibcite\{([^}]+)\}\{\{([^}]*)\}", aux_text):
        bibcites[m.group(1)] = m.group(2)
    return labels, bibcites


def format_cite_numbers(keys: list[str], bibcites: dict[str, str]) -> str:
    nums: list[int | str] = []
    for k in keys:
        k = k.strip()
        if not k:
            continue
        if k not in bibcites:
            raise ValueError(f"Missing bibcite for key: {k}")
        val = bibcites[k]
        nums.append(int(val) if val.isdigit() else val)
    if all(isinstance(x, int) for x in nums):
        uniq = sorted(set(nums))  # type: ignore[type-var]
        ranges: list[str] = []
        i = 0
        while i < len(uniq):
            j = i
            while j + 1 < len(uniq) and uniq[j + 1] == uniq[j] + 1:
                j += 1
            if j - i >= 2:
                ranges.append(f"{uniq[i]}–{uniq[j]}")
            elif j - i == 1:
                ranges.append(f"{uniq[i]}, {uniq[j]}")
            else:
                ranges.append(str(uniq[i]))
            i = j + 1
        return "[" + ", ".join(ranges) + "]"
    return "[" + ", ".join(str(x) for x in nums) + "]"


def replace_macro_with_arg(text: str, macro: str, fn) -> str:
    out: list[str] = []
    i = 0
    n = len(text)
    pat = "\\" + macro
    plen = len(pat)
    while i < n:
        idx = text.find(pat, i)
        if idx == -1:
            out.append(text[i:])
            break
        after = idx + plen
        if after < n and text[after].isalpha():
            out.append(text[i:after])
            i = after
            continue
        out.append(text[i:idx])
        j = after
        while j < n and text[j] in " \t":
            j += 1
        if j < n and text[j] == "{":
            depth = 1
            k = j + 1
            while k < n and depth > 0:
                if text[k] == "{" and (k == 0 or text[k - 1] != "\\"):
                    depth += 1
                elif text[k] == "}" and (k == 0 or text[k - 1] != "\\"):
                    depth -= 1
                k += 1
            out.append(fn(text[j + 1 : k - 1]))
            i = k
        else:
            if j < n and text[j] == "\\":
                k = j + 1
                while k < n and text[k].isalpha():
                    k += 1
                out.append(fn(text[j:k]))
                i = k
            elif j < n:
                out.append(fn(text[j]))
                i = j + 1
            else:
                out.append(pat)
                i = after
    return "".join(out)


def convert_math_expr(expr: str) -> str:
    expr = expand_texorpdfstring(expr)
    expr = replace_macro_with_arg(expr, "ket", lambda a: f"|{a}\\rangle")
    expr = replace_macro_with_arg(expr, "bra", lambda a: f"\\langle {a}|")
    expr = replace_macro_with_arg(expr, "mc", lambda a: f"\\mathcal{{{a}}}")
    expr = replace_macro_with_arg(expr, "bb", lambda a: f"\\boldsymbol{{{a}}}")
    expr = replace_macro_with_arg(expr, "bm", lambda a: f"\\boldsymbol{{{a}}}")
    expr = re.sub(r"\{\\rm\s+([^{}]+)\}", r"{\\mathrm{\1}}", expr)
    expr = re.sub(r"\\rm\s+([A-Za-z0-9]+)", r"\\mathrm{\1}", expr)

    def sub_cmd(s: str, cmd: str, repl: str) -> str:
        return re.sub(rf"\\{cmd}(?![A-Za-z])", lambda _: repl, s)

    expr = sub_cmd(expr, "Tr", r"\operatorname{Tr}")
    expr = sub_cmd(expr, "diag", r"\operatorname{diag}")
    expr = sub_cmd(expr, "dd", r"\mathrm{d}")
    expr = sub_cmd(expr, "ee", r"\mathrm{e}")
    expr = sub_cmd(expr, "ii", r"\mathrm{i}")
    expr = sub_cmd(expr, "hc", r"\dagger")
    expr = sub_cmd(expr, "trans", r"\mathsf{T}")
    expr = re.sub(r"\\mathbb\s+([A-Za-z])", r"\\mathbb{\1}", expr)
    expr = re.sub(r"\\frac([0-9])([0-9])", r"\\frac{\1}{\2}", expr)
    expr = re.sub(r"\\sqrt([0-9])", r"\\sqrt{\1}", expr)
    return expr


_INLINE_LIST_PAT = re.compile(r"(\\begin\{(?:enumerate|itemize)\})", re.S)
_LIST_SUB_PAT = re.compile(
    r"(\\begin\{equation\*?\}.*?\\end\{equation\*?\}"
    r"|\\begin\{align\*?\}.*?\\end\{align\*?\}"
    r"|\\begin\{(?:enumerate|itemize)\})",
    re.S,
)


def _find_matching_env_end(text: str, env_name: str, start_after_begin: int) -> int:
    begin_tok = rf"\begin{{{env_name}}}"
    end_tok = rf"\end{{{env_name}}}"
    depth = 1
    pos = start_after_begin
    n = len(text)
    while pos < n and depth > 0:
        nb = text.find(begin_tok, pos)
        ne = text.find(end_tok, pos)
        if ne == -1:
            raise ValueError(f"Unclosed \\begin{{{env_name}}}")
        if nb != -1 and nb < ne:
            depth += 1
            pos = nb + len(begin_tok)
        else:
            depth -= 1
            pos = ne + len(end_tok)
    return pos


def tokenize_tex_body(body: str, pat: re.Pattern[str]) -> list[str]:
    tokens: list[str] = []
    pos = 0
    n = len(body)
    while pos < n:
        m = pat.search(body, pos)
        if not m:
            if pos < n:
                tokens.append(body[pos:])
            break
        if m.start() > pos:
            tokens.append(body[pos:m.start()])
        tok = m.group(0)
        if tok in (r"\begin{enumerate}", r"\begin{itemize}"):
            env_name = "enumerate" if tok == r"\begin{enumerate}" else "itemize"
            end_pos = _find_matching_env_end(body, env_name, m.end())
            tokens.append(body[m.start() : end_pos])
            pos = end_pos
        else:
            tokens.append(tok)
            pos = m.end()
    return tokens


def _extract_optional_bracket_arg(text: str, pos: int) -> tuple[str | None, int]:
    n = len(text)
    k = pos
    while k < n and text[k] in " \t":
        k += 1
    if k >= n or text[k] != "[":
        return None, pos
    depth_sq = 1
    depth_br = 0
    k += 1
    start = k
    while k < n and depth_sq > 0:
        ch = text[k]
        if not _is_escaped(text, k):
            if ch == "{":
                depth_br += 1
            elif ch == "}":
                depth_br = max(0, depth_br - 1)
            elif ch == "[" and depth_br == 0:
                depth_sq += 1
            elif ch == "]" and depth_br == 0:
                depth_sq -= 1
                if depth_sq == 0:
                    return text[start:k], k + 1
        k += 1
    return None, pos


def split_list_items(inner: str) -> list[tuple[str | None, str]]:
    """Split a LaTeX enumerate/itemize body into top-level (opt_label, body) items."""
    positions: list[int] = []
    depth = 0
    i = 0
    n = len(inner)
    while i < n:
        if inner.startswith(r"\begin{enumerate}", i) or inner.startswith(r"\begin{itemize}", i):
            depth += 1
            i += 15 if inner.startswith(r"\begin{itemize}", i) else 17
        elif inner.startswith(r"\end{enumerate}", i) or inner.startswith(r"\end{itemize}", i):
            depth = max(0, depth - 1)
            i += 13 if inner.startswith(r"\end{itemize}", i) else 15
        elif depth == 0 and inner.startswith(r"\item", i) and (i + 5 >= n or not inner[i + 5].isalpha()):
            positions.append(i)
            i += 5
        else:
            i += 1

    items: list[tuple[str | None, str]] = []
    for idx, pos in enumerate(positions):
        end = positions[idx + 1] if idx + 1 < len(positions) else n
        raw = inner[pos + 5 : end]
        opt_lbl, body_start = _extract_optional_bracket_arg(raw, 0)
        items.append((opt_lbl, raw[body_start:].strip()))
    return items


def render_latex_list_block(
    block: str,
    eq_prefix: str,
    eq_num: int,
    labels: dict[str, str] | None,
    bibcites: dict[str, str] | None,
    context_label: str,
    indent: str = "",
) -> tuple[str, int, int]:
    """Render \\begin{enumerate}...\\end{enumerate} or \\begin{itemize}...\\end{itemize}
    into Markdown, preserving sequential equation numbers and label checks."""
    s = block.strip()
    m_open = re.match(r"^\\begin\{(enumerate|itemize)\}", s)
    assert m_open
    env_name = m_open.group(1)
    ordered = env_name == "enumerate"
    after_open = m_open.end()
    _, body_start = _extract_optional_bracket_arg(s, after_open)
    end_marker = rf"\end{{{env_name}}}"
    assert s.endswith(end_marker)
    inner = s[body_start : len(s) - len(end_marker)].strip()

    raw_items = split_list_items(inner)
    label_checks = 0
    rendered_items: list[list[tuple[str, str]]] = []

    for opt_lbl, item_body in raw_items:
        sub_blocks: list[tuple[str, str]] = []
        sub_tokens = tokenize_tex_body(item_body, _LIST_SUB_PAT)
        for stok in sub_tokens:
            st = stok.strip()
            if not st:
                continue
            if st.startswith(r"\begin{equation*}"):
                eq_inner = re.sub(r"^\\begin\{equation\*\}|\\end\{equation\*\}$", "", st).strip()
                eq_clean = re.sub(r"\\label\{[^}]+\}", "", eq_inner).strip()
                conv = convert_math_expr(eq_clean)
                lines = sanitize_math_lines_for_blockquote(conv.splitlines())
                sub_blocks.append(("eq", "$$\n" + "\n".join(lines) + "\n$$"))
            elif st.startswith(r"\begin{equation}"):
                eq_num += 1
                tag = f"{eq_prefix}{eq_num}"
                eq_inner = re.sub(r"^\\begin\{equation\}|\\end\{equation\}$", "", st).strip()
                if labels is not None:
                    for m_lbl in re.finditer(r"\\label\{([^}]+)\}", eq_inner):
                        if labels.get(m_lbl.group(1)) != tag:
                            raise ValueError(
                                f"{context_label} eq label mismatch {m_lbl.group(1)}: "
                                f"{tag} vs {labels.get(m_lbl.group(1))}"
                            )
                        label_checks += 1
                eq_clean = re.sub(r"\\label\{[^}]+\}", "", eq_inner).strip()
                conv = convert_math_expr(eq_clean)
                lines = sanitize_math_lines_for_blockquote(conv.splitlines())
                sub_blocks.append(("eq", "$$\n" + "\n".join(lines) + f" \\tag{{{tag}}}\n$$"))
            elif st.startswith(r"\begin{align*}"):
                eq_inner = re.sub(r"^\\begin\{align\*\}|\\end\{align\*\}$", "", st).strip()
                eq_clean = re.sub(r"\\label\{[^}]+\}", "", eq_inner).strip()
                rows = [
                    re.sub(r"\\(?:notag|nonumber)\b", "", r).strip()
                    for r in split_align_rows(eq_clean)
                    if r.strip()
                ]
                conv_rows = [convert_math_expr(r) for r in rows]
                sub_blocks.append(("eq", _render_align_group(None, conv_rows)))
            elif st.startswith(r"\begin{align}"):
                eq_inner = re.sub(r"^\\begin\{align\}|\\end\{align\}$", "", st).strip()
                eq_groups, eq_num = _align_rows_to_groups(
                    eq_inner, eq_prefix, eq_num, labels, context_label
                )
                for row in split_align_rows(eq_inner):
                    if not re.search(r"\\(?:notag|nonumber)\b", row):
                        label_checks += len(re.findall(r"\\label\{([^}]+)\}", row))
                for tag, _, conv_grp in eq_groups:
                    sub_blocks.append(("eq", _render_align_group(tag, conv_grp)))
            elif st.startswith(r"\begin{enumerate}") or st.startswith(r"\begin{itemize}"):
                nested_md, eq_num, nested_checks = render_latex_list_block(
                    st, eq_prefix, eq_num, labels, bibcites, context_label, indent=""
                )
                label_checks += nested_checks
                sub_blocks.append(("list", nested_md))
            else:
                for para in re.split(r"\n\s*\n", st):
                    p = " ".join(ln.strip() for ln in para.splitlines() if ln.strip())
                    if p:
                        sub_blocks.append(
                            ("prose", convert_inline_prose(p, labels or {}, bibcites or {}))
                        )

        if opt_lbl is not None:
            opt_md = convert_inline_prose(opt_lbl.strip(), labels or {}, bibcites or {})
            if sub_blocks and sub_blocks[0][0] == "prose":
                sub_blocks[0] = ("prose", f"**{opt_md}** {sub_blocks[0][1]}")
            else:
                sub_blocks.insert(0, ("prose", f"**{opt_md}**"))

        rendered_items.append(sub_blocks)

    is_loose = any(len(sb) > 1 or (len(sb) == 1 and sb[0][0] != "prose") for sb in rendered_items)
    item_strs: list[str] = []
    for idx, sb in enumerate(rendered_items, 1):
        marker = f"{idx}. " if ordered else "- "
        cont_indent = indent + " " * len(marker)
        if not sb:
            item_strs.append(f"{indent}{marker}".rstrip())
            continue
        lines: list[str] = []
        first_kind, first_md = sb[0]
        if first_kind == "prose":
            lines.append(f"{indent}{marker}{first_md}")
            rest_start = 1
        else:
            lines.append(f"{indent}{marker}".rstrip())
            rest_start = 0
        for _, blk_md in sb[rest_start:]:
            if lines:
                lines.append("")
            for ln in blk_md.splitlines():
                lines.append(f"{cont_indent}{ln}" if ln.strip() else "")
        item_strs.append("\n".join(lines))

    joiner = "\n\n" if is_loose else "\n"
    return joiner.join(item_strs), eq_num, label_checks


def _convert_inline_prose_chunk(
    text: str,
    labels: dict[str, str],
    bibcites: dict[str, str],
    keep_cites: bool = True,
) -> str:
    text = expand_texorpdfstring(text)
    text = re.sub(r"\\\((.*?)\\\)", lambda m: "$" + m.group(1) + "$", text, flags=re.S)
    text = replace_macro_with_arg(text, "emph", lambda a: f"*{a}*")
    text = replace_macro_with_arg(text, "textit", lambda a: f"*{a}*")
    text = replace_macro_with_arg(text, "textbf", lambda a: f"**{a}**")
    text = replace_macro_with_arg(text, "texttt", lambda a: f"`{a}`")
    parts = re.split(r"(\$(?:\\.|[^$])+\$)", text)
    out: list[str] = []
    for idx, part in enumerate(parts):
        if idx % 2 == 1:
            out.append("$" + convert_math_expr(part[1:-1]) + "$")
        else:
            p = part

            def repl_eqref(m: re.Match[str]) -> str:
                key = m.group(1)
                if key not in labels:
                    raise ValueError(f"Missing label in \\eqref: {key}")
                return f"({labels[key]})"

            def repl_ref(m: re.Match[str]) -> str:
                key = m.group(1)
                if key not in labels:
                    raise ValueError(f"Missing label in \\ref: {key}")
                return labels[key]

            p = re.sub(r"\\eqref\{([^}]+)\}", repl_eqref, p)
            p = re.sub(r"\\ref\{([^}]+)\}", repl_ref, p)
            if keep_cites:
                p = re.sub(
                    r"~?\\cite\{([^}]+)\}",
                    lambda m: " " + format_cite_numbers(m.group(1).split(","), bibcites),
                    p,
                )
            else:
                p = re.sub(r"~?\\cite\{([^}]+)\}", "", p)

            p = p.replace("~", " ")
            p = p.replace(r"\ ", " ")
            p = p.replace(r"\,", " ")
            p = p.replace("---", "—")
            p = p.replace("--", "–")
            p = p.replace("``", "“").replace("''", "”")
            p = re.sub(r"  +", " ", p)
            out.append(p)
    res = "".join(out)
    res = re.sub(r" +([.,;:)\]])", r"\1", res)
    res = res.replace("( [", "([")
    return res.strip()


def convert_inline_prose(
    text: str,
    labels: dict[str, str],
    bibcites: dict[str, str],
    keep_cites: bool = True,
) -> str:
    text = expand_texorpdfstring(text)
    if r"\begin{enumerate}" in text or r"\begin{itemize}" in text:
        blocks: list[str] = []
        for tok in tokenize_tex_body(text, _INLINE_LIST_PAT):
            st = tok.strip()
            if not st:
                continue
            if st.startswith(r"\begin{enumerate}") or st.startswith(r"\begin{itemize}"):
                list_md, _, _ = render_latex_list_block(
                    st, "", 0, labels, bibcites, "Inline"
                )
                if list_md:
                    blocks.append(list_md)
            else:
                conv = _convert_inline_prose_chunk(st, labels, bibcites, keep_cites=keep_cites)
                if conv:
                    blocks.append(conv)
        return "\n\n".join(blocks)
    return _convert_inline_prose_chunk(text, labels, bibcites, keep_cites=keep_cites)


def clean_latex_title(
    title: str,
    labels: dict[str, str],
    bibcites: dict[str, str],
) -> str:
    """Expand \\texorpdfstring and convert inline LaTeX in a section title."""
    return convert_inline_prose(expand_texorpdfstring(title), labels, bibcites)


def _extract_cmd_title(s: str, cmd: str) -> str:
    idx = s.find(cmd)
    assert idx != -1
    pos = idx + len(cmd)
    n = len(s)
    while pos < n and s[pos] in " \t\r\n":
        pos += 1
    _, pos = _extract_optional_bracket_arg(s, pos)
    while pos < n and s[pos] in " \t\r\n":
        pos += 1
    assert pos < n and s[pos] == "{"
    title, _ = extract_balanced_arg(s, pos)
    return title


def normalize_tex_for_diff(raw_tex: str) -> str:
    """Normalize a TeX unit so label/whitespace changes do not trigger false diffs."""
    s = re.sub(r"(?<!\\)%[^\n]*", "", raw_tex)
    s = re.sub(r"\\label\{[^}]+\}", "", s)
    s = re.sub(r"\\phantomsection\b", "", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def split_align_rows(inner: str) -> list[str]:
    rows: list[str] = []
    buf: list[str] = []
    depth = 0
    i = 0
    n = len(inner)
    while i < n:
        if inner.startswith(r"\begin{", i):
            depth += 1
            buf.append(r"\begin{")
            i += 7
        elif inner.startswith(r"\end{", i):
            depth -= 1
            buf.append(r"\end{")
            i += 5
        elif depth == 0 and inner.startswith(r"\\", i):
            rows.append("".join(buf))
            buf = []
            i += 2
            if i < n and inner[i] == "[":
                end_b = inner.find("]", i)
                if end_b != -1:
                    i = end_b + 1
        else:
            buf.append(inner[i])
            i += 1
    if "".join(buf).strip():
        rows.append("".join(buf))
    return rows


def extract_balanced_arg(text: str, start_brace: int) -> tuple[str, int]:
    depth = 1
    k = start_brace + 1
    n = len(text)
    while k < n and depth > 0:
        if text[k] == "{" and not _is_escaped(text, k):
            depth += 1
        elif text[k] == "}" and not _is_escaped(text, k):
            depth -= 1
        k += 1
    if depth > 0:
        raise ValueError("Unbalanced '{' in TeX argument")
    return text[start_brace + 1 : k - 1], k


def extract_caption(block: str) -> str:
    m = re.search(r"\\caption(?:\[[^\]]*\])?\{", block)
    if not m:
        return ""
    arg, _ = extract_balanced_arg(block, m.end() - 1)
    return arg


def roman(n: int) -> str:
    vals = [(10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")]
    out = []
    for v, s in vals:
        while n >= v:
            out.append(s)
            n -= v
    return "".join(out)


def sanitize_math_lines_for_blockquote(lines: list[str]) -> list[str]:
    """Prevent CommonMark from parsing a wrapped math line starting with '>' as a nested blockquote."""
    out: list[str] = []
    for ln in lines:
        s = ln.rstrip()
        if not s.strip():
            continue
        if s.lstrip().startswith(">"):
            s = re.sub(r"^(\s*)>", r"\1\\gt ", s)
        out.append(s)
    return out


def is_unchanged(norm_tex: str, base_set: set[str]) -> bool:
    return norm_tex in base_set


def blockquote_alert(blocks_md: list[str]) -> str:
    lines = ["> [!NOTE]"]
    for idx, blk in enumerate(blocks_md):
        if idx > 0:
            lines.append(">")
        for ln in blk.splitlines():
            lines.append(f"> {ln}" if ln.strip() else ">")
    return "\n".join(lines)


def group_and_render_section_items(items: list[dict]) -> list[str]:
    """Render items within a single section/subsection: plain for unchanged,
    single blue [!NOTE] alert box for each contiguous changed run.
    """
    out: list[str] = []
    run: list[dict] = []

    def flush_run() -> None:
        if not run:
            return
        out.append(blockquote_alert([it["md"] for it in run]))
        run.clear()

    for it in items:
        if it["kind"] == "table_raw":
            flush_run()
            out.append(it["md"])
            continue
        if it["changed"]:
            run.append(it)
        else:
            flush_run()
            if it["kind"] in ("theorem", "figure"):
                out.append("> " + it["md"])
            else:
                out.append(it["md"])

    flush_run()
    return out


def _align_rows_to_groups(
    inner: str,
    prefix: str,
    eq_num: int,
    labels: dict[str, str] | None,
    context_label: str,
) -> tuple[list[tuple[str, list[str], list[str]]], int]:
    eq_groups: list[tuple[str, list[str], list[str]]] = []
    cur_raw: list[str] = []
    cur_conv: list[str] = []
    for row in split_align_rows(inner):
        r = row.strip()
        if not r:
            continue
        is_un = bool(re.search(r"\\(?:notag|nonumber)\b", r))
        r_clean = re.sub(r"\\(?:notag|nonumber)\b", "", r)
        m_lbls = list(re.finditer(r"\\label\{([^}]+)\}", r_clean))
        r_clean = re.sub(r"\\label\{[^}]+\}", "", r_clean).strip()
        cur_raw.append(r_clean)
        cur_conv.append(convert_math_expr(r_clean))
        if not is_un:
            eq_num += 1
            tag = f"{prefix}{eq_num}"
            if labels is not None:
                for m_lbl in m_lbls:
                    if labels.get(m_lbl.group(1)) != tag:
                        raise ValueError(
                            f"{context_label} align label mismatch {m_lbl.group(1)}: "
                            f"{tag} vs {labels.get(m_lbl.group(1))}"
                        )
            eq_groups.append((tag, cur_raw, cur_conv))
            cur_raw = []
            cur_conv = []
    if cur_raw:
        raise ValueError(f"Trailing unnumbered row in {context_label} align")
    return eq_groups, eq_num


def _render_align_group(tag: str | None, conv_grp: list[str]) -> str:
    tag_suffix = f" \\tag{{{tag}}}" if tag is not None else ""
    if len(conv_grp) == 1:
        single = conv_grp[0].replace("={}&", "=").replace("&=", "=").replace("&", "")
        lines = sanitize_math_lines_for_blockquote(single.splitlines())
        return "$$\n" + "\n".join(lines) + f"{tag_suffix}\n$$"
    sanitized_rows: list[str] = []
    for row in conv_grp:
        sanitized_rows.extend(sanitize_math_lines_for_blockquote([row]))
    aligned_body = " \\\\\n".join(sanitized_rows)
    return f"$$\n\\begin{{aligned}}\n{aligned_body}\n\\end{{aligned}}{tag_suffix}\n$$"


def parse_main_units(tex: str, labels: dict[str, str] | None, bibcites: dict[str, str] | None):
    """Parse main.tex into structured sections/items. When labels is None, returns
    only normalized TeX units for baseline comparison."""
    items_for_base: list[str] = []

    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)
    if not m_abs:
        raise ValueError("Could not find abstract in main.tex")
    abs_tex = m_abs.group(1).strip()

    mk_idx = tex.find(r"\maketitle")
    if mk_idx == -1:
        raise ValueError("Could not find \\maketitle in main.tex")
    m_start = re.search(r"\\runinsection(?:\[[^\]]*\])?\{", tex[mk_idx:])
    m_end = re.search(r"\\pdfbookmark\[1\]\{References\}|\\bibliography\{", tex[mk_idx:])
    if not m_start or not m_end:
        raise ValueError("Could not find body boundaries in main.tex")
    body = tex[mk_idx + m_start.start() : mk_idx + m_end.start()].strip()

    pat = re.compile(
        rf"((?:\\phantomsection\\label\{{[^}}]+\}}\s*)?\\runinsection(?:\[[^\]]*\])?\{{{_BRACE_INNER}\}}"
        r"|\\begin\{theorem\}(?:\[[^\]]*\])?.*?\\end\{theorem\}"
        r"|\\begin\{figure\*?\}(?:\[[^\]]*\])?.*?\\end\{figure\*?\}"
        r"|\\begin\{table\*?\}(?:\[[^\]]*\])?.*?\\end\{table\*?\}"
        r"|\\begin\{equation\*?\}.*?\\end\{equation\*?\}"
        r"|\\begin\{align\*?\}.*?\\end\{align\*?\}"
        r"|\\begin\{(?:enumerate|itemize)\})",
        re.S,
    )
    tokens = tokenize_tex_body(body, pat)

    if labels is None or bibcites is None:
        items_for_base.append(normalize_tex_for_diff(abs_tex))
        for tok in tokens:
            s = tok.strip()
            if not s or re.match(r"(?:\\phantomsection\\label\{[^}]+\}\s*)?\\runinsection", s):
                continue
            if s.startswith(r"\begin{figure") or s.startswith(r"\begin{table"):
                items_for_base.append(normalize_tex_for_diff(extract_caption(s)))
            elif s.startswith(r"\begin{theorem"):
                inner = re.sub(
                    r"^\\begin\{theorem\}(?:\[[^\]]*\])?|\\end\{theorem\}$", "", s
                ).strip()
                items_for_base.append(normalize_tex_for_diff(inner))
            elif s.startswith(r"\begin{equation"):
                inner = re.sub(
                    r"^\\begin\{equation\*?\}|\\end\{equation\*?\}$", "", s
                ).strip()
                items_for_base.append(normalize_tex_for_diff(inner))
            elif s.startswith(r"\begin{align*}"):
                inner = re.sub(r"^\\begin\{align\*\}|\\end\{align\*\}$", "", s).strip()
                for row in split_align_rows(inner):
                    if row.strip():
                        items_for_base.append(normalize_tex_for_diff(row))
            elif s.startswith(r"\begin{align}"):
                inner = re.sub(r"^\\begin\{align\}|\\end\{align\}$", "", s).strip()
                cur_grp: list[str] = []
                for row in split_align_rows(inner):
                    r = row.strip()
                    if not r:
                        continue
                    is_un = bool(re.search(r"\\(?:notag|nonumber)\b", r))
                    r_clean = re.sub(r"\\(?:notag|nonumber)\b", "", r).strip()
                    cur_grp.append(r_clean)
                    if not is_un:
                        items_for_base.append(normalize_tex_for_diff(" \\\\ ".join(cur_grp)))
                        cur_grp = []
                if cur_grp:
                    items_for_base.append(normalize_tex_for_diff(" \\\\ ".join(cur_grp)))
            elif s.startswith(r"\begin{enumerate}") or s.startswith(r"\begin{itemize}"):
                items_for_base.append(normalize_tex_for_diff(s))
            else:
                for para in re.split(r"\n\s*\n", s):
                    p = " ".join(ln.strip() for ln in para.splitlines() if ln.strip())
                    if p:
                        items_for_base.append(normalize_tex_for_diff(p))
        return items_for_base

    sections: list[dict] = []
    sections.append(
        {
            "level": 1,
            "title": "Abstract",
            "items": [
                {
                    "kind": "prose",
                    "norm": normalize_tex_for_diff(abs_tex),
                    "md": convert_inline_prose(abs_tex, labels, bibcites, keep_cites=True),
                }
            ],
        }
    )

    eq_num = 0
    thm_num = 0
    fig_num = 0
    cur_sec: dict | None = None

    for tok in tokens:
        s = tok.strip()
        if not s:
            continue
        if re.search(r"\\runinsection(?:\[[^\]]*\])?\{", s):
            title = clean_latex_title(_extract_cmd_title(s, r"\runinsection"), labels, bibcites)
            cur_sec = {"level": 1, "title": title, "items": []}
            sections.append(cur_sec)
            continue

        assert cur_sec is not None
        if s.startswith(r"\begin{theorem}"):
            thm_num += 1
            m_opt = re.match(r"\\begin\{theorem\}\[([^\]]*)\]", s)
            opt_title = f" ({m_opt.group(1)})" if m_opt else ""
            inner = re.sub(
                r"^\\begin\{theorem\}(?:\[[^\]]*\])?|\\end\{theorem\}$", "", s
            ).strip()
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", inner):
                if labels.get(m_lbl.group(1)) != str(thm_num):
                    raise ValueError(
                        f"Theorem label mismatch {m_lbl.group(1)}: {thm_num} vs {labels.get(m_lbl.group(1))}"
                    )
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            md = f"**Theorem {thm_num}{opt_title}.** *{convert_inline_prose(inner_clean, labels, bibcites)}*"
            cur_sec["items"].append(
                {"kind": "theorem", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )
        elif s.startswith(r"\begin{figure"):
            fig_num += 1
            cap = extract_caption(s)
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", s):
                if labels.get(m_lbl.group(1)) != str(fig_num):
                    raise ValueError(
                        f"Figure label mismatch {m_lbl.group(1)}: {fig_num} vs {labels.get(m_lbl.group(1))}"
                    )
            cap_conv = convert_inline_prose(cap, labels, bibcites)
            if cap_conv.startswith("**"):
                md = f"**FIG. {fig_num}. " + cap_conv[2:]
            else:
                md = f"**FIG. {fig_num}.** " + cap_conv
            cur_sec["items"].append(
                {"kind": "figure", "norm": normalize_tex_for_diff(cap), "md": md}
            )
        elif s.startswith(r"\begin{table"):
            cap = extract_caption(s)
            cap_conv = convert_inline_prose(cap, labels, bibcites)
            if cap_conv.startswith("**"):
                md = "**TABLE. " + cap_conv[2:]
            else:
                md = "**TABLE.** " + cap_conv
            cur_sec["items"].append(
                {"kind": "figure", "norm": normalize_tex_for_diff(cap), "md": md}
            )
        elif s.startswith(r"\begin{equation*}"):
            inner = re.sub(r"^\\begin\{equation\*\}|\\end\{equation\*\}$", "", s).strip()
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            conv = convert_math_expr(inner_clean)
            lines = sanitize_math_lines_for_blockquote(conv.splitlines())
            md = "$$\n" + "\n".join(lines) + "\n$$"
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )
        elif s.startswith(r"\begin{equation}"):
            eq_num += 1
            tag = str(eq_num)
            inner = re.sub(r"^\\begin\{equation\}|\\end\{equation\}$", "", s).strip()
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", inner):
                if labels.get(m_lbl.group(1)) != tag:
                    raise ValueError(
                        f"Main eq label mismatch {m_lbl.group(1)}: {tag} vs {labels.get(m_lbl.group(1))}"
                    )
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            conv = convert_math_expr(inner_clean)
            lines = sanitize_math_lines_for_blockquote(conv.splitlines())
            md = "$$\n" + "\n".join(lines) + f" \\tag{{{tag}}}\n$$"
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )
        elif s.startswith(r"\begin{align*}"):
            inner = re.sub(r"^\\begin\{align\*\}|\\end\{align\*\}$", "", s).strip()
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            rows = [
                re.sub(r"\\(?:notag|nonumber)\b", "", r).strip()
                for r in split_align_rows(inner_clean)
                if r.strip()
            ]
            conv_rows = [convert_math_expr(r) for r in rows]
            md = _render_align_group(None, conv_rows)
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )
        elif s.startswith(r"\begin{align}"):
            inner = re.sub(r"^\\begin\{align\}|\\end\{align\}$", "", s).strip()
            eq_groups, eq_num = _align_rows_to_groups(
                inner, "", eq_num, labels, "Main"
            )
            for tag, raw_grp, conv_grp in eq_groups:
                norm = normalize_tex_for_diff(" \\\\ ".join(raw_grp))
                md = _render_align_group(tag, conv_grp)
                cur_sec["items"].append({"kind": "eq", "norm": norm, "md": md})
        elif s.startswith(r"\begin{enumerate}") or s.startswith(r"\begin{itemize}"):
            md, eq_num, _ = render_latex_list_block(
                s, "", eq_num, labels, bibcites, "Main"
            )
            cur_sec["items"].append(
                {"kind": "list", "norm": normalize_tex_for_diff(s), "md": md}
            )
        else:
            for para in re.split(r"\n\s*\n", s):
                p = " ".join(ln.strip() for ln in para.splitlines() if ln.strip())
                if not p:
                    continue
                cur_sec["items"].append(
                    {
                        "kind": "prose",
                        "norm": normalize_tex_for_diff(p),
                        "md": convert_inline_prose(p, labels, bibcites),
                    }
                )

    return sections, eq_num


def parse_sm_units(tex: str, labels: dict[str, str] | None, bibcites: dict[str, str] | None):
    toc_idx = tex.find(r"\tableofcontents")
    if toc_idx == -1:
        raise ValueError("Could not find \\tableofcontents in SM.tex")
    body = tex[toc_idx + len(r"\tableofcontents") :].strip()

    pat = re.compile(
        rf"(\\section\{{{_BRACE_INNER}\}}(?:\s*\\label\{{[^}}]+\}})*"
        rf"|\\subsection\{{{_BRACE_INNER}\}}(?:\s*\\label\{{[^}}]+\}})*"
        r"|\\begin\{theorem\}(?:\[[^\]]*\])?.*?\\end\{theorem\}"
        r"|\\begin\{proposition\}(?:\[[^\]]*\])?.*?\\end\{proposition\}"
        r"|\\begin\{figure\*?\}(?:\[[^\]]*\])?.*?\\end\{figure\*?\}"
        r"|\\begin\{table\*?\}(?:\[[^\]]*\])?.*?\\end\{table\*?\}"
        r"|\\begin\{equation\*?\}.*?\\end\{equation\*?\}"
        r"|\\begin\{align\*?\}.*?\\end\{align\*?\}"
        r"|\\begin\{(?:enumerate|itemize)\})",
        re.S,
    )
    tokens = tokenize_tex_body(body, pat)

    if labels is None or bibcites is None:
        base_units: list[str] = []
        for tok in tokens:
            s = tok.strip()
            if not s or s.startswith(r"\section{") or s.startswith(r"\subsection{"):
                continue
            if s.startswith(r"\begin{figure") or s.startswith(r"\begin{table"):
                base_units.append(normalize_tex_for_diff(extract_caption(s)))
            elif s.startswith(r"\begin{theorem}"):
                inner = re.sub(
                    r"^\\begin\{theorem\}(?:\[[^\]]*\])?|\\end\{theorem\}$", "", s
                ).strip()
                base_units.append(normalize_tex_for_diff(inner))
            elif s.startswith(r"\begin{proposition}"):
                inner = re.sub(
                    r"^\\begin\{proposition\}(?:\[[^\]]*\])?|\\end\{proposition\}$", "", s
                ).strip()
                base_units.append(normalize_tex_for_diff(inner))
            elif s.startswith(r"\begin{equation"):
                inner = re.sub(
                    r"^\\begin\{equation\*?\}|\\end\{equation\*?\}$", "", s
                ).strip()
                base_units.append(normalize_tex_for_diff(inner))
            elif s.startswith(r"\begin{align*}"):
                inner = re.sub(r"^\\begin\{align\*\}|\\end\{align\*\}$", "", s).strip()
                for row in split_align_rows(inner):
                    if row.strip():
                        base_units.append(normalize_tex_for_diff(row))
            elif s.startswith(r"\begin{align}"):
                inner = re.sub(r"^\\begin\{align\}|\\end\{align\}$", "", s).strip()
                cur_grp: list[str] = []
                for row in split_align_rows(inner):
                    r = row.strip()
                    if not r:
                        continue
                    is_un = bool(re.search(r"\\(?:notag|nonumber)\b", r))
                    r_clean = re.sub(r"\\(?:notag|nonumber)\b", "", r).strip()
                    cur_grp.append(r_clean)
                    if not is_un:
                        base_units.append(normalize_tex_for_diff(" \\\\ ".join(cur_grp)))
                        cur_grp = []
            elif s.startswith(r"\begin{enumerate}") or s.startswith(r"\begin{itemize}"):
                base_units.append(normalize_tex_for_diff(s))
            else:
                for para in re.split(r"\n\s*\n", s):
                    p = " ".join(ln.strip() for ln in para.splitlines() if ln.strip())
                    if p and p != r"\end{document}":
                        base_units.append(normalize_tex_for_diff(p))
        return base_units

    sections: list[dict] = []
    cur_sec: dict | None = None
    sec_num = 0
    sub_num = 0
    eq_num = 0
    thm_num = 0
    prop_num = 0
    fig_num = 0
    label_checks = 0

    for tok in tokens:
        s = tok.strip()
        if not s:
            continue
        if s.startswith(r"\section{"):
            sec_num += 1
            sub_num = 0
            rsec = roman(sec_num)
            title = clean_latex_title(_extract_cmd_title(s, r"\section"), labels, bibcites)
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", s):
                if labels.get(m_lbl.group(1)) != rsec:
                    raise ValueError(
                        f"SM section label mismatch {m_lbl.group(1)}: {rsec} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            cur_sec = {"level": 1, "title": f"{rsec}. {title}", "items": []}
            sections.append(cur_sec)

        elif s.startswith(r"\subsection{"):
            sub_num += 1
            sub_letter = chr(ord("A") + sub_num - 1)
            expected = f"{roman(sec_num)} {sub_letter}"
            title = clean_latex_title(_extract_cmd_title(s, r"\subsection"), labels, bibcites)
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", s):
                if labels.get(m_lbl.group(1)) != expected:
                    raise ValueError(
                        f"SM subsection label mismatch {m_lbl.group(1)}: {expected} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            cur_sec = {"level": 2, "title": f"{roman(sec_num)}.{sub_letter}. {title}", "items": []}
            sections.append(cur_sec)

        elif s.startswith(r"\begin{theorem}"):
            assert cur_sec is not None
            thm_num += 1
            tag = f"S{thm_num}"
            m_opt = re.match(r"\\begin\{theorem\}\[([^\]]*)\]", s)
            opt_title = f" ({m_opt.group(1)})" if m_opt else ""
            inner = re.sub(
                r"^\\begin\{theorem\}(?:\[[^\]]*\])?|\\end\{theorem\}$", "", s
            ).strip()
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", inner):
                if labels.get(m_lbl.group(1)) != tag:
                    raise ValueError(
                        f"SM theorem label mismatch {m_lbl.group(1)}: {tag} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            md = f"**Theorem {tag}{opt_title}.** *{convert_inline_prose(inner_clean, labels, bibcites)}*"
            cur_sec["items"].append(
                {"kind": "theorem", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )

        elif s.startswith(r"\begin{proposition}"):
            assert cur_sec is not None
            prop_num += 1
            tag = str(prop_num)
            m_opt = re.match(r"\\begin\{proposition\}\[([^\]]*)\]", s)
            opt_title = f" ({m_opt.group(1)})" if m_opt else ""
            inner = re.sub(
                r"^\\begin\{proposition\}(?:\[[^\]]*\])?|\\end\{proposition\}$", "", s
            ).strip()
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", inner):
                if labels.get(m_lbl.group(1)) != tag:
                    raise ValueError(
                        f"SM proposition label mismatch {m_lbl.group(1)}: {tag} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            md = f"**Proposition {tag}{opt_title}.** *{convert_inline_prose(inner_clean, labels, bibcites)}*"
            cur_sec["items"].append(
                {"kind": "theorem", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )

        elif s.startswith(r"\begin{figure"):
            assert cur_sec is not None
            fig_num += 1
            tag = f"S{fig_num}"
            cap = extract_caption(s)
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", s):
                if labels.get(m_lbl.group(1)) != tag:
                    raise ValueError(
                        f"SM figure label mismatch {m_lbl.group(1)}: {tag} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            cap_conv = convert_inline_prose(cap, labels, bibcites)
            if cap_conv.startswith("**"):
                md = f"**FIG. {tag}. " + cap_conv[2:]
            else:
                md = f"**FIG. {tag}.** " + cap_conv
            cur_sec["items"].append(
                {"kind": "figure", "norm": normalize_tex_for_diff(cap), "md": md}
            )

        elif s.startswith(r"\begin{table"):
            assert cur_sec is not None
            cap = extract_caption(s)
            cap_conv = convert_inline_prose(cap, labels, bibcites)
            if cap_conv.startswith("**"):
                cap_md = "**TABLE. " + cap_conv[2:]
            else:
                cap_md = "**TABLE.** " + cap_conv
            cur_sec["items"].append(
                {"kind": "figure", "norm": normalize_tex_for_diff(cap), "md": cap_md}
            )

        elif s.startswith(r"\begin{equation*}"):
            assert cur_sec is not None
            inner = re.sub(r"^\\begin\{equation\*\}|\\end\{equation\*\}$", "", s).strip()
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            conv = convert_math_expr(inner_clean)
            lines = sanitize_math_lines_for_blockquote(conv.splitlines())
            md = "$$\n" + "\n".join(lines) + "\n$$"
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )

        elif s.startswith(r"\begin{equation}"):
            assert cur_sec is not None
            eq_num += 1
            tag = f"S{eq_num}"
            inner = re.sub(r"^\\begin\{equation\}|\\end\{equation\}$", "", s).strip()
            for m_lbl in re.finditer(r"\\label\{([^}]+)\}", inner):
                if labels.get(m_lbl.group(1)) != tag:
                    raise ValueError(
                        f"SM eq label mismatch {m_lbl.group(1)}: {tag} vs {labels.get(m_lbl.group(1))}"
                    )
                label_checks += 1
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            conv = convert_math_expr(inner_clean)
            lines = sanitize_math_lines_for_blockquote(conv.splitlines())
            md = "$$\n" + "\n".join(lines) + f" \\tag{{{tag}}}\n$$"
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )

        elif s.startswith(r"\begin{align*}"):
            assert cur_sec is not None
            inner = re.sub(r"^\\begin\{align\*\}|\\end\{align\*\}$", "", s).strip()
            inner_clean = re.sub(r"\\label\{[^}]+\}", "", inner).strip()
            rows = [
                re.sub(r"\\(?:notag|nonumber)\b", "", r).strip()
                for r in split_align_rows(inner_clean)
                if r.strip()
            ]
            conv_rows = [convert_math_expr(r) for r in rows]
            md = _render_align_group(None, conv_rows)
            cur_sec["items"].append(
                {"kind": "eq", "norm": normalize_tex_for_diff(inner_clean), "md": md}
            )

        elif s.startswith(r"\begin{align}"):
            assert cur_sec is not None
            inner = re.sub(r"^\\begin\{align\}|\\end\{align\}$", "", s).strip()
            before_count = eq_num
            eq_groups, eq_num = _align_rows_to_groups(
                inner, "S", eq_num, labels, "SM"
            )
            for row in split_align_rows(inner):
                if not re.search(r"\\(?:notag|nonumber)\b", row):
                    label_checks += len(re.findall(r"\\label\{([^}]+)\}", row))
            assert eq_num >= before_count
            for tag, raw_grp, conv_grp in eq_groups:
                norm = normalize_tex_for_diff(" \\\\ ".join(raw_grp))
                md = _render_align_group(tag, conv_grp)
                cur_sec["items"].append({"kind": "eq", "norm": norm, "md": md})

        elif s.startswith(r"\begin{enumerate}") or s.startswith(r"\begin{itemize}"):
            assert cur_sec is not None
            md, eq_num, list_checks = render_latex_list_block(
                s, "S", eq_num, labels, bibcites, "SM"
            )
            label_checks += list_checks
            cur_sec["items"].append(
                {"kind": "list", "norm": normalize_tex_for_diff(s), "md": md}
            )

        else:
            assert cur_sec is not None
            for para in re.split(r"\n\s*\n", s):
                p = " ".join(ln.strip() for ln in para.splitlines() if ln.strip())
                if not p or p == r"\end{document}":
                    continue
                cur_sec["items"].append(
                    {
                        "kind": "prose",
                        "norm": normalize_tex_for_diff(p),
                        "md": convert_inline_prose(p, labels, bibcites),
                    }
                )

    return sections, eq_num, label_checks


def annotate_sections(
    sections: list[dict],
    base_units: list[str],
    clean_mode: bool = False,
) -> tuple[int, int]:
    base_set = set(base_units)
    n_same = 0
    n_changed = 0
    for sec in sections:
        has_diff = False
        for it in sec["items"]:
            if clean_mode:
                it["changed"] = False
                n_same += 1
                continue
            if it["kind"] == "table_raw":
                it["changed"] = True
                continue
            changed = not is_unchanged(it["norm"], base_set)
            it["changed"] = changed
            if changed:
                n_changed += 1
                has_diff = True
            else:
                n_same += 1
        sec["has_diff"] = False if clean_mode else has_diff
    return n_same, n_changed


def render_document(
    title: str,
    authors_str: str,
    subtitle_repo: str,
    subtitle_artifact: str,
    sections: list[dict],
    base_ref: str,
    base_sha: str,
    counts: tuple[int, int],
    clean_mode: bool = False,
) -> tuple[str, str]:
    n_same, n_changed = counts
    if clean_mode:
        if base_ref in ("initial", "none", ""):
            legend = "**Baseline:** initial — Clean baseline — zero diff highlights."
        else:
            legend = f"**Baseline:** `{base_ref}` (`{base_sha}`) — Clean baseline — zero diff highlights."
    else:
        legend = (
            f"**Diff highlight vs `{base_ref}` (`{base_sha}`):** "
            f"blue box = changed ({n_changed} blocks), plain text = unchanged ({n_same} blocks)."
        )

    toc_lines = ["## Review Map", ""]
    for sec in sections:
        indent = "" if sec["level"] == 1 else "  "
        badge = f" {BADGE_DIFF}" if (not clean_mode and sec["has_diff"]) else ""
        toc_lines.append(f"{indent}- {sec['title']}{badge}")
    toc_md = "\n".join(toc_lines)

    body_parts: list[str] = []
    for idx, sec in enumerate(sections):
        if sec["level"] == 1 and idx > 0:
            body_parts.append("---")
        prefix = "##" if sec["level"] == 1 else "###"
        body_parts.append(f"{prefix} {sec['title']}")
        body_parts.extend(group_and_render_section_items(sec["items"]))

    body_md = "\n\n".join(body_parts) + "\n"

    common_meta = (
        f"**Authors:** {authors_str}\n\n"
        + legend
        + "\n\n---\n\n"
        + toc_md
        + "\n\n---\n\n"
    )
    repo_doc = f"# {title}\n\n{subtitle_repo}\n\n{common_meta}{body_md}"
    art_doc = f"# {title}\n\n{subtitle_artifact}\n\n{common_meta}{body_md}"
    return repo_doc, art_doc


def audit_tex_shorthands(name: str, tex: str) -> None:
    """Reject custom convenience/shorthand macro definitions or uses in TeX."""
    clean = re.sub(r"(?<!\\)%[^\n]*", "", tex)
    allowed_structural = {
        "runinsection",
        "ror",
        "addcontentsline",
        "thesection",
        "thesubsection",
        "theequation",
        "thefigure",
        "thetable",
        "thetheorem",
        "theproposition",
        "thelemma",
        "thecorollary",
        "theremark",
        "theHsection",
        "theHsubsection",
        "theHequation",
        "theHfigure",
        "theHtable",
        "theHtheorem",
        "theHproposition",
        "floatpagefraction",
        "textfraction",
    }
    forbidden_shorthands = {
        "ee",
        "ii",
        "dd",
        "Tr",
        "diag",
        "mc",
        "bb",
        "hc",
        "trans",
        "avg",
        "Eq",
        "Fig",
        "Sec",
        "Ref",
        "ket",
        "bra",
        "braket",
        "rm",
    }
    defined: list[str] = []
    for pat in (
        r"\\(?:newcommand|renewcommand|providecommand|DeclareMathOperator)\*?\{\\([A-Za-z]+)\}",
        r"\\def\\([A-Za-z]+)\b",
    ):
        defined.extend(re.findall(pat, clean))
    bad_defs = [
        m for m in defined
        if m not in allowed_structural and (m in forbidden_shorthands or len(m) <= 4)
    ]
    if bad_defs:
        raise ValueError(
            f"{name}: custom shorthand macro definition(s) {sorted(set(bad_defs))} found; "
            "write standard KaTeX-compatible LaTeX directly."
        )
    bad_uses = re.findall(
        r"\\(?:ee|ii|dd|Tr|diag|mc|bb|hc|trans|avg|Eq|Fig|ket|bra|braket)\b",
        clean,
    )
    if bad_uses:
        raise ValueError(
            f"{name}: custom shorthand macro usage(s) {sorted(set(bad_uses))} found; "
            "write standard KaTeX-compatible LaTeX directly."
        )


def audit_markdown(
    name: str,
    text: str,
    raw_bytes: bytes | None = None,
    clean_mode: bool = False,
) -> None:
    if raw_bytes is not None and b"\r" in raw_bytes:
        raise ValueError(f"{name}: CRLF line endings detected; LF required")

    bad = re.findall(
        r"\\(?:ee|ii|dd|Tr|diag|mc|bb|hc|trans|avg|ket|bra|braket|rm|bm|Eq|Fig|Sec|Ref|newcommand|renewcommand|providecommand|DeclareMathOperator|def|notag|nonumber|emph|textit|textbf|texttt|ref|eqref|cite|label|textminus|texorpdfstring|item)\b",
        text,
    )
    if bad:
        raise ValueError(f"{name}: leftover custom/LaTeX macros or definitions: {sorted(set(bad))}")

    if clean_mode:
        if (
            BADGE_DIFF in text
            or re.search(r"\\textsf\{\\small\s+CHANGED\}", text)
            or re.search(r"^>\s*\[!NOTE\]", text, re.M)
            or re.search(r"^\s*-\s+.*\bCHANGED\b", text, re.M)
        ):
            raise ValueError(f"{name}: CHANGED or [!NOTE] marker found in clean baseline mode")

    in_display = False
    for lineno, raw_ln in enumerate(text.splitlines(), 1):
        ln = re.sub(r"^>\s?", "", raw_ln)
        if ln.strip() == "$$":
            in_display = not in_display
            continue
        if not in_display:
            if len(re.findall(r"(?<!\\)\$", ln)) % 2 != 0:
                raise ValueError(f"{name}:{lineno}: unbalanced $ in line: {raw_ln[:100]}")
            prose_only = re.sub(r"\$(?:\\.|[^$])+\$", "", ln)
            if "{" in prose_only or "}" in prose_only:
                raise ValueError(f"{name}:{lineno}: stray brace outside math: {raw_ln[:100]}")
    if in_display:
        raise ValueError(f"{name}: unclosed $$ display math block")

    lines = text.splitlines()
    prev_was_alert_end = False
    in_alert = False
    for lineno, ln in enumerate(lines, 1):
        if re.match(r"^>\s*>", ln):
            raise ValueError(f"{name}:{lineno}: nested blockquote detected: {ln[:80]}")
        if re.match(r"^>\s*\[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\]", ln):
            if prev_was_alert_end:
                raise ValueError(f"{name}:{lineno}: consecutive alert blocks detected")
            in_alert = True
            prev_was_alert_end = False
        elif ln.startswith(">"):
            pass
        elif ln.strip() == "":
            if in_alert:
                in_alert = False
                prev_was_alert_end = True
        else:
            in_alert = False
            prev_was_alert_end = False


def extract_math_spans(text: str) -> list[dict[str, object]]:
    """Extract all display ($$...$$) and inline ($...$) math spans from Markdown."""
    spans: list[dict[str, object]] = []
    in_display = False
    buf: list[str] = []
    for raw_ln in text.splitlines():
        ln = re.sub(r"^>\s?", "", raw_ln)
        if ln.strip() == "$$":
            if in_display:
                spans.append({"displayMode": True, "expr": "\n".join(buf)})
                buf = []
                in_display = False
            else:
                buf = []
                in_display = True
            continue
        if in_display:
            buf.append(ln)
            continue
        # Handle optional single-line $$...$$ before inline $...$
        rest = ln
        for m in re.finditer(r"\$\$(.+?)\$\$", ln):
            spans.append({"displayMode": True, "expr": m.group(1)})
        rest = re.sub(r"\$\$(.+?)\$\$", " ", rest)
        for m in re.finditer(r"(?<!\\)\$((?:\\.|[^$])+?)\$", rest):
            spans.append({"displayMode": False, "expr": m.group(1)})
    return spans


def find_katex_module(repo: pathlib.Path, explicit_path: str | None = None) -> str | None:
    node = shutil.which("node")
    if not node:
        return None
    candidates: list[pathlib.Path] = []
    if explicit_path:
        candidates.append(pathlib.Path(explicit_path))
    env_mod = os.environ.get("KATEX_MODULE")
    if env_mod:
        candidates.append(pathlib.Path(env_mod))
    candidates.append(repo / "node_modules" / "katex")
    tmp_root = pathlib.Path(tempfile.gettempdir())
    for sub in ("katex", "katex_check"):
        candidates.append(tmp_root / sub / "node_modules" / "katex")
    for cand in candidates:
        if (cand / "package.json").is_file():
            return str(cand)
    # Try Node's default resolution or global npm root
    probe = subprocess.run(
        [node, "-e", "console.log(require.resolve('katex'))"],
        capture_output=True,
        text=True,
    )
    if probe.returncode == 0 and probe.stdout.strip():
        return probe.stdout.strip()
    npm = shutil.which("npm")
    if npm:
        groot = subprocess.run([npm, "root", "-g"], capture_output=True, text=True)
        if groot.returncode == 0 and groot.stdout.strip():
            cand = pathlib.Path(groot.stdout.strip()) / "katex"
            if (cand / "package.json").is_file():
                return str(cand)
    return None


def validate_katex(name: str, text: str, katex_module: str | None) -> int | None:
    if not katex_module:
        return None
    node = shutil.which("node")
    if not node:
        return None
    spans = extract_math_spans(text)
    if not spans:
        return 0
    payload = json.dumps({"modulePath": katex_module, "spans": spans}, ensure_ascii=False)
    script = (
        "const fs = require('fs');"
        "const data = JSON.parse(fs.readFileSync(0, 'utf8'));"
        "const katex = require(data.modulePath);"
        "for (let i = 0; i < data.spans.length; i++) {"
        "  const s = data.spans[i];"
        "  try {"
        "    katex.renderToString(s.expr, {displayMode: s.displayMode, throwOnError: true, strict: 'ignore'});"
        "  } catch (e) {"
        "    console.error(`Span #${i + 1} (display=${s.displayMode}): ${e.message}\\nExpr: ${s.expr}`);"
        "    process.exit(2);"
        "  }"
        "}"
    )
    proc = subprocess.run(
        [node, "-e", script],
        input=payload,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if proc.returncode != 0:
        raise ValueError(f"{name}: KaTeX parse failure: {proc.stderr.strip()}")
    return len(spans)


def extract_review_structure(text: str) -> dict[str, list[str]]:
    headings = [m.group(1) for m in re.finditer(r"^(#{2,3})\s+.+$", text, re.M)]
    eq_tags = re.findall(r"\\tag\{([^}]+)\}", text)
    fig_tags = re.findall(r"\*\*FIG\.\s+(S?\d+)\.", text)
    thm_tags = re.findall(r"\*\*Theorem\s+(S?\d+)(?:\s*\([^)]*\))?\.", text)
    prop_tags = re.findall(r"\*\*Proposition\s+(S?\d+)(?:\s*\([^)]*\))?\.", text)
    return {
        "headings": headings,
        "eq_tags": eq_tags,
        "fig_tags": fig_tags,
        "thm_tags": thm_tags,
        "prop_tags": prop_tags,
    }


def check_bilingual_parity(
    en_name: str,
    en_text: str,
    zh_name: str,
    zh_path: pathlib.Path,
    clean_mode: bool = False,
    katex_module: str | None = None,
) -> dict[str, int | None]:
    if not zh_path.is_file():
        raise FileNotFoundError(f"Missing Chinese mirror: {zh_path}")
    zh_bytes = zh_path.read_bytes()
    zh_text = zh_bytes.decode("utf-8")
    audit_markdown(zh_name, zh_text, raw_bytes=zh_bytes, clean_mode=clean_mode)

    en_s = extract_review_structure(en_text)
    zh_s = extract_review_structure(zh_text)
    mismatches: list[str] = []
    if en_s["headings"] != zh_s["headings"]:
        mismatches.append(
            f"headings {len(en_s['headings'])} ({en_s['headings']}) vs "
            f"{len(zh_s['headings'])} ({zh_s['headings']})"
        )
    if en_s["eq_tags"] != zh_s["eq_tags"]:
        mismatches.append(f"\\tag sequence {en_s['eq_tags']} vs {zh_s['eq_tags']}")
    if en_s["fig_tags"] != zh_s["fig_tags"]:
        mismatches.append(f"FIG. sequence {en_s['fig_tags']} vs {zh_s['fig_tags']}")
    if en_s["thm_tags"] != zh_s["thm_tags"]:
        mismatches.append(f"Theorem sequence {en_s['thm_tags']} vs {zh_s['thm_tags']}")
    if en_s["prop_tags"] != zh_s["prop_tags"]:
        mismatches.append(f"Proposition sequence {en_s['prop_tags']} vs {zh_s['prop_tags']}")
    if mismatches:
        raise ValueError(
            f"Bilingual parity mismatch ({en_name} vs {zh_name}): " + "; ".join(mismatches)
        )

    katex_count = validate_katex(zh_name, zh_text, katex_module)
    return {
        "headings": len(zh_s["headings"]),
        "eqs": len(zh_s["eq_tags"]),
        "figs": len(zh_s["fig_tags"]),
        "theorems": len(zh_s["thm_tags"]),
        "katex_spans": katex_count,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base",
        default=None,
        help="Git ref for diff highlights, or 'none' for clean baseline (default: latest review-r*, arxiv-v1, or main)",
    )
    parser.add_argument(
        "--clean",
        action="store_true",
        help="Render plain Markdown with zero CHANGED boxes or badges",
    )
    parser.add_argument(
        "--diff-all",
        action="store_true",
        help="Highlight all blocks when no prior baseline exists (ignored with --clean or --base none)",
    )
    parser.add_argument(
        "--check-zh",
        action="store_true",
        help="Require and validate 1-to-1 parity and KaTeX syntax for review/main_zh.md and review/SM_zh.md",
    )
    parser.add_argument(
        "--no-check-zh",
        action="store_true",
        help="Skip automatic bilingual validation when *_zh.md files exist",
    )
    parser.add_argument(
        "--katex-path",
        default=None,
        help="Optional path to a local node_modules/katex directory for KaTeX parser validation",
    )
    parser.add_argument(
        "--artifact-dir",
        default=None,
        help="Optional directory to write main_review.md and SM_review.md",
    )
    args = parser.parse_args()

    repo = pathlib.Path(__file__).resolve().parent.parent
    aux_path = repo / ".build" / "main.aux"
    if not aux_path.exists():
        print("Error: .build/main.aux not found; run build-manuscript first.", file=sys.stderr)
        return 1

    explicit_no_base = False
    if args.base is not None:
        if args.base.strip().lower() == "none":
            base_ref = None
            explicit_no_base = True
        else:
            try:
                git_output(repo, "rev-parse", "--verify", args.base)
            except subprocess.CalledProcessError:
                print(f"Error: invalid --base Git ref: {args.base}", file=sys.stderr)
                return 1
            base_ref = args.base
    else:
        base_ref = default_base_ref(repo)

    clean_mode = bool(args.clean or explicit_no_base or (base_ref is None and not args.diff_all))
    base_sha = git_output(repo, "rev-parse", "--short", base_ref).strip() if base_ref else "none"
    labels, bibcites = parse_aux(aux_path.read_text(encoding="utf-8"))
    katex_module = find_katex_module(repo, args.katex_path)

    # --- main.tex ---
    main_new_tex = (repo / "main.tex").read_text(encoding="utf-8")
    audit_tex_shorthands("main.tex", main_new_tex)
    paper_title, authors_str = extract_title_and_authors(main_new_tex)
    main_old_tex = try_git_show(repo, f"{base_ref}:main.tex") if (base_ref and not clean_mode) else None
    main_base_units = parse_main_units(main_old_tex, None, None) if main_old_tex else []
    main_sections, main_eqs = parse_main_units(main_new_tex, labels, bibcites)
    main_counts = annotate_sections(main_sections, main_base_units, clean_mode=clean_mode)

    repo_uri = repo.as_posix()
    base_label = base_ref or ("none" if explicit_no_base else "initial")
    if clean_mode:
        main_sub_repo = (
            "*Synchronized KaTeX review mirror of [`main.tex`](../main.tex). Highlight any sentence "
            "or formula to leave inline comments; canonical edits are applied to `main.tex`, compiled "
            "to `pdf/main.pdf`, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*"
        )
        main_sub_art = (
            "*Synchronized KaTeX review copy matching "
            f"[main.tex](file:///{repo_uri}/main.tex) and the tracked repository mirror "
            f"[review/main.md](file:///{repo_uri}/review/main.md).*"
        )
    else:
        main_sub_repo = (
            "*Synchronized KaTeX review mirror of [`main.tex`](../main.tex) with diff highlights "
            f"against `{base_label}` (`{base_sha}`). Highlight any sentence or formula to leave inline "
            "comments; canonical edits are applied to `main.tex`, compiled to `pdf/main.pdf` and "
            "diff PDFs, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*"
        )
        main_sub_art = (
            "*Synchronized KaTeX review copy matching "
            f"[main.tex](file:///{repo_uri}/main.tex) and the tracked repository mirror "
            f"[review/main.md](file:///{repo_uri}/review/main.md), with diff highlights against "
            f"`{base_label}` (`{base_sha}`).*"
        )

    main_repo_md, main_art_md = render_document(
        title=paper_title,
        authors_str=authors_str,
        subtitle_repo=main_sub_repo,
        subtitle_artifact=main_sub_art,
        sections=main_sections,
        base_ref=base_label,
        base_sha=base_sha,
        counts=main_counts,
        clean_mode=clean_mode,
    )
    main_repo_bytes = main_repo_md.encode("utf-8")
    main_art_bytes = main_art_md.encode("utf-8")
    audit_markdown("review/main.md", main_repo_md, raw_bytes=main_repo_bytes, clean_mode=clean_mode)
    audit_markdown("main_review.md", main_art_md, raw_bytes=main_art_bytes, clean_mode=clean_mode)
    main_katex = validate_katex("review/main.md", main_repo_md, katex_module)

    (repo / "review").mkdir(parents=True, exist_ok=True)
    (repo / "review" / "main.md").write_bytes(main_repo_bytes)
    mode_desc = "clean baseline" if clean_mode else f"vs {base_label} ({base_sha}): {main_counts[1]} changed, {main_counts[0]} unchanged"
    katex_desc = f" | KaTeX: {main_katex} spans OK" if main_katex is not None else ""
    print(f"review/main.md: {main_eqs} eqs | {mode_desc}{katex_desc}")

    # --- Optional SM.tex ---
    sm_path = repo / "SM.tex"
    sm_repo_md: str | None = None
    sm_art_md: str | None = None
    if sm_path.exists():
        sm_new_tex = sm_path.read_text(encoding="utf-8")
        audit_tex_shorthands("SM.tex", sm_new_tex)
        sm_old_tex = try_git_show(repo, f"{base_ref}:SM.tex") if (base_ref and not clean_mode) else None
        sm_base_units = parse_sm_units(sm_old_tex, None, None) if sm_old_tex else []
        sm_sections, sm_eqs, sm_labels = parse_sm_units(sm_new_tex, labels, bibcites)
        sm_counts = annotate_sections(sm_sections, sm_base_units, clean_mode=clean_mode)

        if clean_mode:
            sm_sub_repo = (
                "*Synchronized KaTeX review mirror of [`SM.tex`](../SM.tex). Canonical edits are "
                "applied to `SM.tex` and refreshed via `scripts/sync-review.py`.*"
            )
            sm_sub_art = (
                "*Synchronized KaTeX review copy matching "
                f"[SM.tex](file:///{repo_uri}/SM.tex) and the tracked repository mirror "
                f"[review/SM.md](file:///{repo_uri}/review/SM.md).*"
            )
        else:
            sm_sub_repo = (
                "*Synchronized KaTeX review mirror of [`SM.tex`](../SM.tex) with diff highlights "
                f"against `{base_label}` (`{base_sha}`). Canonical edits are applied to `SM.tex` "
                "and refreshed via `scripts/sync-review.py`.*"
            )
            sm_sub_art = (
                "*Synchronized KaTeX review copy matching "
                f"[SM.tex](file:///{repo_uri}/SM.tex) and the tracked repository mirror "
                f"[review/SM.md](file:///{repo_uri}/review/SM.md), with diff highlights against "
                f"`{base_label}` (`{base_sha}`).*"
            )

        sm_repo_md, sm_art_md = render_document(
            title=f"Supplemental Material: {paper_title}",
            authors_str=authors_str,
            subtitle_repo=sm_sub_repo,
            subtitle_artifact=sm_sub_art,
            sections=sm_sections,
            base_ref=base_label,
            base_sha=base_sha,
            counts=sm_counts,
            clean_mode=clean_mode,
        )
        sm_repo_bytes = sm_repo_md.encode("utf-8")
        sm_art_bytes = sm_art_md.encode("utf-8")
        audit_markdown("review/SM.md", sm_repo_md, raw_bytes=sm_repo_bytes, clean_mode=clean_mode)
        audit_markdown("SM_review.md", sm_art_md, raw_bytes=sm_art_bytes, clean_mode=clean_mode)
        sm_katex = validate_katex("review/SM.md", sm_repo_md, katex_module)
        (repo / "review" / "SM.md").write_bytes(sm_repo_bytes)
        sm_mode_desc = "clean baseline" if clean_mode else f"vs {base_label} ({base_sha}): {sm_counts[1]} changed, {sm_counts[0]} unchanged"
        sm_katex_desc = f" | KaTeX: {sm_katex} spans OK" if sm_katex is not None else ""
        print(f"review/SM.md:   S{sm_eqs} eqs ({sm_labels} labels verified) | {sm_mode_desc}{sm_katex_desc}")

    if args.artifact_dir:
        adir = pathlib.Path(args.artifact_dir)
        adir.mkdir(parents=True, exist_ok=True)
        (adir / "main_review.md").write_bytes(main_art_bytes)
        if sm_art_md is not None:
            (adir / "SM_review.md").write_bytes(sm_art_md.encode("utf-8"))
        print(f"Synced artifacts in {adir}")

    # --- Bilingual parity & KaTeX audit ---
    main_zh_path = repo / "review" / "main_zh.md"
    sm_zh_path = repo / "review" / "SM_zh.md"
    if not args.no_check_zh:
        if args.check_zh or main_zh_path.exists():
            stats = check_bilingual_parity(
                "review/main.md",
                main_repo_md,
                "review/main_zh.md",
                main_zh_path,
                clean_mode=clean_mode,
                katex_module=katex_module,
            )
            kx = f", KaTeX {stats['katex_spans']} spans OK" if stats["katex_spans"] is not None else ""
            print(
                f"review/main_zh.md: parity OK "
                f"({stats['headings']} headings, {stats['eqs']} eqs, {stats['figs']} figs, {stats['theorems']} thms{kx})"
            )
        if sm_repo_md is not None and (args.check_zh or sm_zh_path.exists()):
            stats = check_bilingual_parity(
                "review/SM.md",
                sm_repo_md,
                "review/SM_zh.md",
                sm_zh_path,
                clean_mode=clean_mode,
                katex_module=katex_module,
            )
            kx = f", KaTeX {stats['katex_spans']} spans OK" if stats["katex_spans"] is not None else ""
            print(
                f"review/SM_zh.md:   parity OK "
                f"({stats['headings']} headings, {stats['eqs']} eqs, {stats['figs']} figs, {stats['theorems']} thms{kx})"
            )

    if katex_module is None:
        print("Note: Node 'katex' module not found; structural KaTeX audit passed (JS parser check skipped).")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
