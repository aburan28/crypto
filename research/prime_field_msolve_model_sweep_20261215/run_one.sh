#!/usr/bin/env bash
# Run msolve on one input under the protocol of ../PROTOCOL.md.
#
#   run_one.sh <input.ms> <outdir> [limit_s] [suffix]
#
# Writes <outdir>/<name>.<suffix>.out (msolve's -o file) and
# <outdir>/<name>.<suffix>.log (stdout and stderr); the suffix defaults to
# msolve_t1. Appends one line "<name> <exit status> <wall seconds>" to
# <outdir>/status.tsv. The exit status is 124 when the time limit was reached.
# Nothing is overwritten, so a rerun needs another suffix.
#
# Note: through the `exp` wrapper only PATH and TMPDIR reach the job; set any
# other variable inside the command (`exp compute -- env VAR=... run_one.sh`).
set -uo pipefail

input=$(realpath "$1")
outdir=$(realpath "$2")
limit=${3:-1800}
suffix=${4:-msolve_t1}
name=$(basename "$input" .ms)
log="$outdir/$name.$suffix.log"
out="$outdir/$name.$suffix.out"

if [ ! -f "$input" ]; then
  echo "run_one.sh: input $input does not exist" >&2
  exit 2
fi

if [ -e "$log" ] || [ -e "$out" ]; then
  echo "run_one.sh: refusing to overwrite $name in $outdir" >&2
  exit 2
fi

start=$(date +%s.%N)
timeout "$limit" msolve -f "$input" -o "$out" -v 2 -t 1 > "$log" 2>&1
status=$?
end=$(date +%s.%N)

printf '%s\t%s\t%.1f\n' "$name" "$status" "$(echo "$end - $start" | bc)" >> "$outdir/status.tsv"
echo "$name exit $status"
exit "$status"
