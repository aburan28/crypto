#!/usr/bin/env bash
# Byte-identity comparison of two full-census runs (primary and rerun).
# Usage: ./compare_rerun.sh DIR_A DIR_B > rerun_compare.txt
# Compared: every run_p*.jsonl, ka47_builder.jsonl, kacount.txt, selftest.txt, summary.txt, and for the degenerate
# arm every kernel's exit code, run row file, and stderr with the timing progress lines removed (timings differ).
# Not compared: wall.txt, provenance.txt, stdout of `run` (wall time), run_stderr.log (timings), timings.txt.
set -uo pipefail
A="${1:?dir A}"; B="${2:?dir B}"
same=0; diff=0
cmp_files() {
  for f in "$@"; do
    a=$(sha256sum "$A/$f" 2>/dev/null | cut -d' ' -f1); b=$(sha256sum "$B/$f" 2>/dev/null | cut -d' ' -f1)
    if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "IDENTICAL $f $a"; same=$((same+1)); else echo "DIFFERENT $f A=$a B=$b"; diff=$((diff+1)); fi
  done
}
cmp_files run_p53.jsonl run_p59.jsonl run_p61.jsonl run_p67.jsonl run_p71.jsonl run_p73.jsonl run_p79.jsonl run_p83.jsonl run_p89.jsonl run_p97.jsonl ka47_builder.jsonl kacount.txt selftest.txt summary.txt
if [ -d "$A/degenerate" ] && [ -d "$B/degenerate" ]; then
  for i in $(seq -f '%02g' 0 26); do
    ea=$(cat "$A/degenerate/k$i/exit_code.txt" 2>/dev/null); eb=$(cat "$B/degenerate/k$i/exit_code.txt" 2>/dev/null)
    ra=$(cat "$A"/degenerate/k$i/run_p*.jsonl 2>/dev/null | sha256sum | cut -d' ' -f1); rb=$(cat "$B"/degenerate/k$i/run_p*.jsonl 2>/dev/null | sha256sum | cut -d' ' -f1)
    sa=$(grep -v '^\[ *[0-9.]*s\]' "$A/degenerate/k$i/stderr.txt" 2>/dev/null | sha256sum | cut -d' ' -f1); sb=$(grep -v '^\[ *[0-9.]*s\]' "$B/degenerate/k$i/stderr.txt" 2>/dev/null | sha256sum | cut -d' ' -f1)
    if [ "$ea" = "$eb" ] && [ "$ra" = "$rb" ] && [ "$sa" = "$sb" ] && [ -n "$ea" ]; then echo "IDENTICAL degenerate/k$i exit=$ea row=$ra stderr_untimed=$sa"; same=$((same+1)); else echo "DIFFERENT degenerate/k$i exit $ea/$eb row $ra/$rb stderr $sa/$sb"; diff=$((diff+1)); fi
  done
fi
echo "SUMMARY identical $same different $diff"
[ "$diff" -eq 0 ]
