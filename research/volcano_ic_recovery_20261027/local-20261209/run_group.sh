#!/usr/bin/env bash
# Thin native build/run transport. Every exit is retained; no retries.
set -uo pipefail
umask 0077
[[ $# == 7 ]] || { echo 'usage: run_group.sh BATCH CHECKER GROUP CONFIG SEED PARENT NAME' >&2; exit 1; }
batch=$1; checker=$2; group=$3; config=$4; seed=$5; parent=$6; name=$7
[[ "$name" =~ ^[A-Za-z0-9_-]+$ ]] || exit 1
destination=$parent/$name
mkdir -m 700 -- "$destination" || exit 1
cp -- "$group" "$destination/group-input.json"
cp -- "$config" "$destination/config.json"
sha256sum "$batch" "$checker" "$group" "$config" "$seed" > "$destination/pre-call.sha256"
date -u +%Y-%m-%dT%H:%M:%SZ > "$destination/started.utc"
{ time -p timeout --signal=TERM --kill-after=30s 3720s prlimit --as=15032385536 -- "$batch" "$group" "$config" "$seed" "$destination/native" --private-output --explicit > "$destination/collector.stdout" 2> "$destination/collector.stderr"; } 2> "$destination/outer-time.txt"
collector_status=$?
printf '%s\n' "$collector_status" > "$destination/collector.exit"
checked=0; replay_failures=0
shopt -s nullglob
for journal in "$destination"/native/K*/records.private.jsonl; do
  case_dir=${journal%/records.private.jsonl}
  "$checker" "$case_dir/input.json" "$case_dir/config.json" "$journal" > "$case_dir/independent-replay.stdout" 2> "$case_dir/independent-replay.stderr"
  replay_status=$?
  printf '%s\n' "$replay_status" > "$case_dir/independent-replay.exit"
  checked=$((checked+1))
  if [[ "$replay_status" != 0 ]]; then replay_failures=$((replay_failures+1)); fi
done
date -u +%Y-%m-%dT%H:%M:%SZ > "$destination/finished.utc"
printf 'collector_exit=%s\njournals_checked=%s\nreplay_failures=%s\n' "$collector_status" "$checked" "$replay_failures" > "$destination/verification.txt"
(cd "$destination" && rg --files --hidden | LC_ALL=C sort | while IFS= read -r file; do sha256sum -- "$file"; done) > "$parent/.$name.hashes.tmp"
mv -- "$parent/.$name.hashes.tmp" "$destination/FILES.sha256"
(cd "$destination" && sha256sum -c FILES.sha256) > "$parent/$name.archive-check.stdout" 2> "$parent/$name.archive-check.stderr"
file_check=$?
tar -czf "$parent/$name.private.tar.gz" -C "$parent" "$name"
archive_status=$?
tar -dzf "$parent/$name.private.tar.gz" -C "$parent"
archive_compare=$?
sha256sum "$parent/$name.private.tar.gz" > "$parent/$name.private.tar.gz.sha256"
printf '%s: collector=%s journals=%s replay_failures=%s file_check=%s archive=%s compare=%s\n' "$name" "$collector_status" "$checked" "$replay_failures" "$file_check" "$archive_status" "$archive_compare"
[[ "$collector_status" == 0 && "$checked" -gt 0 && "$replay_failures" == 0 && "$file_check" == 0 && "$archive_status" == 0 && "$archive_compare" == 0 ]] || exit 2
