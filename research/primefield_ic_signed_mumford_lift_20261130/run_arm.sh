#!/usr/bin/env bash
set -uo pipefail

if [[ $# -ne 6 ]]; then
  echo "usage: $0 OUT P N ARM CHART KIND" >&2
  exit 2
fi

out=$1
p=$2
n=$3
arm=$4
chart=$5
kind=$6
here=$(cd -- "$(dirname -- "$0")" && pwd)
mkdir -p "$out"
stem="$out/p$p-n$n-$arm-$chart-$kind"

(
  ulimit -v 4194304
  timeout --signal=TERM --kill-after=30s 900s \
    python3 -B "$here/signed_mumford.py" \
      --p "$p" --n "$n" --arm "$arm" --chart "$chart" --kind "$kind"
) >"$stem.json.tmp" 2>"$stem.stderr"
status=$?
printf '%s\n' "$status" >"$stem.exit"
if [[ $status -eq 0 ]]; then
  mv "$stem.json.tmp" "$stem.json"
else
  mv "$stem.json.tmp" "$stem.partial"
fi
exit "$status"
