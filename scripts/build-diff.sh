#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
  printf 'usage: %s BASELINE [OUTPUT_NAME]\n' "$0" >&2
  exit 2
fi

baseline="$1"
output_name="${2:-main-diff}"

if [[ ! "$output_name" =~ ^[A-Za-z0-9._-]+$ ]]; then
  printf 'invalid output name: %s\n' "$output_name" >&2
  exit 2
fi

if [[ "$(uname -s)" != "Linux" ]]; then
  printf '%s\n' 'error: run this diff build in Linux or WSL2' >&2
  exit 1
fi

missing_tools=()
for tool in latexpand latexdiff latexmk; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    missing_tools+=("$tool")
  fi
done
if (( ${#missing_tools[@]} > 0 )); then
  printf 'error: missing required tool(s) for diff PDF generation: %s\n' "${missing_tools[*]}" >&2
  printf 'hint: install latexdiff/latexpand (e.g., sudo apt-get install latexdiff texlive-extra-utils) in Linux/WSL;\n' >&2
  printf '      meanwhile build-manuscript, count-prl-words, and sync-review remain usable.\n' >&2
  exit 127
fi

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"

mkdir -p .build pdf
exec 9> .build/.build.lock
if command -v flock >/dev/null 2>&1; then
  flock -w 300 9 || {
    printf '%s\n' 'error: timed out waiting for .build/.build.lock (another TeX build is active)' >&2
    exit 1
  }
fi

git rev-parse --verify "${baseline}^{commit}" >/dev/null
rm -rf .build/diff-work
rm -f ".build/${output_name}."*
mkdir -p .build/diff-work/old .build/diff-work/new pdf

git show "${baseline}:main.tex" > .build/diff-work/old/main.tex
if git cat-file -e "${baseline}:SM.tex" 2>/dev/null; then
  git show "${baseline}:SM.tex" > .build/diff-work/old/SM.tex
fi
if git cat-file -e "${baseline}:references.bib" 2>/dev/null; then
  git show "${baseline}:references.bib" > .build/diff-work/old/references.bib
fi
cp main.tex .build/diff-work/new/
[[ -f SM.tex ]] && cp SM.tex .build/diff-work/new/
[[ -f references.bib ]] && cp references.bib .build/diff-work/new/

(cd .build/diff-work/old && latexpand main.tex > ../old.tex)
(cd .build/diff-work/new && latexpand main.tex > ../new.tex)
latexdiff --math-markup=0 --exclude-textcmd="section,subsection,subsubsection" .build/diff-work/old.tex .build/diff-work/new.tex \
  > ".build/diff-work/${output_name}.tex"
latexmk ".build/diff-work/${output_name}.tex"
