#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"

if [[ "$(uname -s)" != "Linux" ]]; then
  printf '%s\n' 'error: run this build in Linux or WSL2' >&2
  exit 1
fi

for _tlbin in "$HOME"/texlive/*/bin/x86_64-linux /usr/local/texlive/*/bin/x86_64-linux; do
  if [[ -d "$_tlbin" ]]; then
    export PATH="$_tlbin:$PATH"
  fi
done

if ! command -v latexmk >/dev/null 2>&1; then
  printf '%s\n' 'error: latexmk is not available in the Linux/WSL environment' >&2
  exit 127
fi

mkdir -p .build pdf
exec 9> .build/.build.lock
if command -v flock >/dev/null 2>&1; then
  flock -w 300 9 || {
    printf '%s\n' 'error: timed out waiting for .build/.build.lock (another TeX build is active)' >&2
    exit 1
  }
fi

latexmk main.tex
