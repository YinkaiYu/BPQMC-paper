#!/usr/bin/env bash
set -euo pipefail

if [[ $# -gt 2 ]]; then
  printf 'usage: %s [ROUND_BASELINE] [CUMULATIVE_BASELINE]\n' "$0" >&2
  exit 2
fi

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"

if [[ -n "${1:-}" ]]; then
  round_baseline="$1"
elif ! git diff --quiet HEAD -- main.tex SM.tex references.bib; then
  round_baseline="HEAD"
else
  round_baseline="$(git log -n 2 --format=%H -- main.tex SM.tex references.bib | tail -n 1)"
  if [[ -z "$round_baseline" ]]; then
    round_baseline="HEAD"
  fi
fi

current_branch="$(git rev-parse --abbrev-ref HEAD)"
if [[ -n "${2:-}" ]]; then
  cum_baseline="$2"
  if [[ "$cum_baseline" == "main" ]]; then
    cum_name="main-diff-main"
  elif [[ "$cum_baseline" == "arxiv-v1" ]]; then
    cum_name="main-diff-arxiv"
  else
    cum_name="main-diff-${cum_baseline//\//-}"
  fi
elif [[ "$current_branch" != "main" ]] && git rev-parse --verify "main^{commit}" >/dev/null 2>&1; then
  cum_baseline="main"
  cum_name="main-diff-main"
elif git rev-parse --verify "arxiv-v1^{commit}" >/dev/null 2>&1; then
  cum_baseline="arxiv-v1"
  cum_name="main-diff-arxiv"
else
  cum_baseline=""
  cum_name=""
fi

bash ./scripts/build-diff.sh "$round_baseline" main-diff-round
round_summary="$(git log -1 --format='%h %s' "$round_baseline")"

if [[ -n "$cum_baseline" ]]; then
  bash ./scripts/build-diff.sh "$cum_baseline" "$cum_name"
  cum_summary="$(git log -1 --format='%h %s' "$cum_baseline")"
fi

printf '\nDiff summary:\n'
printf '  pdf/main-diff-round.pdf  <- %s (%s)\n' "$round_baseline" "$round_summary"
if [[ -n "$cum_baseline" ]]; then
  printf '  pdf/%s.pdf   <- %s (%s)\n' "$cum_name" "$cum_baseline" "$cum_summary"
fi
