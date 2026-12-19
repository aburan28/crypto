#!/usr/bin/env bash
# Replay Booker and Browning's published program, not a second implementation.
set -euo pipefail
if [[ $# -ne 1 ]]; then
    printf 'Usage: %s /path/to/dhr.c\n' "$0" >&2
    exit 2
fi
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp/dhr.c" "$tmp/dhr" "$tmp/result"; rmdir -- "$tmp"' EXIT
cp -- "$1" "$tmp/dhr.c"
cd "$tmp"
printf '%s  dhr.c\n' 8d3203f215c94d7b3835178c5f18119adc2c4c0624fe10bca1d963bbbf0c7a76 | sha256sum -c -
pkg-config --modversion flint
cc -std=gnu11 -include stdlib.h -include fmpq.h -include fmpq_poly.h -I/usr/include/flint -O2 dhr.c -o dhr -lflint -lmpfr -lgmp -lm
./dhr 2 > result
test "$(wc -l < result)" = 51
grep -E '^h=8, .*r=11$' result
