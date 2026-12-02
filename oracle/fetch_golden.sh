#!/usr/bin/env bash
# Fetch the large oracle golden files (T2, T4) from the GitHub release named in
# oracle/golden/release.sha256 and check them against it.
#
# usage: oracle/fetch_golden.sh [PATTERN...]    e.g. oracle/fetch_golden.sh 't2_*'
#   Files go to data/golden/ (not in git). The release is public: plain curl, no
#   login. Without a pattern, fetches every listed file.
set -euo pipefail
cd "$(dirname "$0")/.."
list=oracle/golden/release.sha256
tag=$(sed -n 's/^# tag: //p' "$list")
repo=$(sed -n 's/^# repo: //p' "$list")
out=data/golden
mkdir -p "$out"
patterns=("$@")
[ ${#patterns[@]} -eq 0 ] && patterns=('*')
grep -v '^#' "$list" | while read -r sum name; do
  for p in "${patterns[@]}"; do
    # shellcheck disable=SC2053
    if [[ $name == $p ]]; then
      curl -fsSL -o "$out/$name" "https://github.com/$repo/releases/download/$tag/$name"
      echo "$sum  $out/$name"
      break
    fi
  done
done | shasum -a 256 -c -
