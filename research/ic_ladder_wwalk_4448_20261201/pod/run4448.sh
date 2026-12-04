#!/bin/bash
# run4448.sh <tree> [work=/work]: the parent ladder study's P44 and P48 test cells only, with its frozen params
# (results/params), one CPU lane each, then verify (P44 replay-all, P48 --replay 60) and SHA256SUMS.
set -u
TREE=$(cd "${1:?tree}" && pwd); WORK=${2:-/work}; BIN=$WORK/bin/ecbench; OUT=$WORK/out
P=$TREE/research/ic_ladder_wwalk_ksum_20261115
mkdir -p "$OUT"/{test,logs}; cp -r "$P/results/params" "$P/params"
export RAYON_NUM_THREADS=1
cd "$P" && SIZES="44 48" node make_specs.mjs test > "$OUT/logs/make_specs.txt" 2>&1 || { echo "make_specs failed"; exit 1; }
cp -r "$P/specs/test" "$OUT/specs-test"
ALLOWED=($(awk '/Cpus_allowed_list/{print $2}' /proc/self/status | tr ',' '\n' | while IFS=- read -r a b; do seq "$a" "${b:-$a}"; done))
pin() { local i=$1; shift; local c=${ALLOWED[$i]:-}; if [ -n "$c" ] && command -v taskset >/dev/null; then taskset -c "$c" "$@"; else "$@"; fi; }
{ date -u +%FT%TZ; nproc; awk '/MemTotal/{print $2}' /proc/meminfo; sha256sum "$BIN"; lscpu | head -20; } > "$OUT/host.txt" 2>&1
cell() { local cpu=$1 b=$2 s e rc; s=$(date +%s)
  pin "$cpu" "$BIN" run --spec "$P/specs/test/P$b.json" --out "$OUT/test/P$b" --cpus inherit --allow-busy --allow-legacy-spec \
     --lock "/tmp/crypto-bench-4448-cpu$cpu.lock" --wait > "$OUT/test/P$b.log" 2>&1; rc=$?; e=$(date +%s)
  printf 'P%s\trc=%s\t%ss\n' "$b" "$rc" $((e - s)) >> "$OUT/runlog.tsv"
  if [ "$b" -ge 48 ]; then pin "$cpu" "$BIN" verify --dir "$OUT/test/P$b" --replay 60 --exit-code --out "$OUT/test/P$b.verify.json" > "$OUT/test/P$b.verify.log" 2>&1
  else pin "$cpu" "$BIN" verify --dir "$OUT/test/P$b" --replay-all --exit-code --out "$OUT/test/P$b.verify.json" > "$OUT/test/P$b.verify.log" 2>&1; fi
  echo "P$b verify rc=$?" >> "$OUT/verify.txt"; }
cell 0 48 & cell 1 44 & wait
(cd "$OUT" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS)
echo "done $(date -u +%FT%TZ)" >> "$OUT/runlog.tsv"
