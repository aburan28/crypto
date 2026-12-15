#!/usr/bin/env bash
# Thin orchestration for research/koblitz_msolve_chain_m4_n13_l5_20261214
# (protocol in PROTOCOL.md): one msolve run on one committed input.
#
#   exp compute -- run.sh <outdir> [limit_s]
#
# <outdir>/chain_m4_n13_l5.msolve_t1.out   the basis msolve prints with -o
# <outdir>/chain_m4_n13_l5.msolve_t1.log   stdout and stderr (-v 2: degree steps)
# <outdir>/status.tsv, <outdir>/versions.txt, <outdir>/input.sha256
# `exp` resets the environment, so variables for the job are set with `env`.
set -uo pipefail
OUT=${1:?out dir}
LIMIT=${2:-7200}
HERE=$(cd "$(dirname "$0")" && pwd)
IN=$HERE/inputs/chain_m4_n13_l5.ms
mkdir -p "$OUT"
cp "$IN" "$OUT/chain_m4_n13_l5.ms"
(cd "$OUT" && sha256sum chain_m4_n13_l5.ms) > "$OUT/input.sha256"
sha256sum /usr/bin/msolve | sed 's#/usr/bin/msolve#msolve-binary#' > "$OUT/msolve_binary.sha256"
{
  dpkg-query -W -f='msolve ${Version} ${Architecture}\n' msolve
  echo "host $(lscpu | sed -n 's/^Model name: *//p') nproc $(nproc)"
  echo "kernel $(uname -r) limit_s $LIMIT"
} > "$OUT/versions.txt"
a=$(date +%s)
env RAYON_NUM_THREADS=1 timeout "$LIMIT" msolve -f "$OUT/chain_m4_n13_l5.ms" \
  -o "$OUT/chain_m4_n13_l5.msolve_t1.out" -v 2 -t 1 > "$OUT/chain_m4_n13_l5.msolve_t1.log" 2>&1
st=$?
b=$(date +%s)
printf 'chain_m4_n13_l5\texit\t%s\twall_s\t%s\tstarted_epoch\t%s\tended_epoch\t%s\n' "$st" "$((b - a))" "$a" "$b" | tee "$OUT/status.tsv"
