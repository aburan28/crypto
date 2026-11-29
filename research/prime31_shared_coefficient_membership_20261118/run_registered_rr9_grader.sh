#!/usr/bin/env bash
# Run the isolated common-support signed-multiset truth grader.
set -euo pipefail

if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
  echo "usage: $0 <4|8> <artifact-dir> [wall-seconds]" >&2
  exit 2
fi

base_size="$1"
artifact_dir="$2"
wall_seconds="${3:-900}"
memory_limit_kib=16777216

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
study=research/prime31_shared_coefficient_membership_20261118
custody_mode="${PRIME31_RR9_CUSTODY:-s3}"
custody_preflight=null
if [ "$custody_mode" = git_only_owner_override_20261129 ]; then
  time_binary="${PRIME31_TIME_BINARY:-}"
  custody_preflight="$("$study/rr9_git_custody_gate.sh")"
  receipt="$repo/$study/toolchain/rr9-git-custody-receipt-20261129.json"
else
  time_binary=/usr/bin/time
  scripts/checkpoint.sh gate
  receipt="$repo/$study/toolchain/build-receipt.json"
fi

case "$base_size" in 4|8) ;; *) echo "base size must be 4 or 8" >&2; exit 2 ;; esac
case "$artifact_dir" in
  ""|/|.|"$repo") echo "refusing unsafe artifact directory: $artifact_dir" >&2; exit 2 ;;
esac
case "$wall_seconds" in *[!0-9]*|"") echo "wall-seconds must be a positive integer" >&2; exit 2;; esac
[ "$wall_seconds" -gt 0 ] || { echo "wall-seconds must be positive" >&2; exit 2; }
[ -x "$time_binary" ] || { echo "executable GNU time is required: $time_binary" >&2; exit 2; }
time_binary_sha256="$(sha256sum "$time_binary" | cut -d' ' -f1)"

grader="$repo/$study/native/target/release/prime31_rr9_grader"
[ -x "$grader" ] || { echo "missing executable: $grader" >&2; exit 2; }
if [ "$custody_mode" = git_only_owner_override_20261129 ]; then
  expected_hash="$(jq -er '.binaries.rr9_grader_binary_sha256' "$receipt")"
else
  expected_hash="$(jq -er '.rr9_grader_binary_sha256' "$receipt")"
fi
actual_hash="$(sha256sum "$grader" | cut -d' ' -f1)"
[ "$actual_hash" = "$expected_hash" ] || {
  echo "RR9 grader binary hash mismatch: $actual_hash != $expected_hash" >&2
  exit 2
}

mkdir -p "$artifact_dir"
stem="$artifact_dir/prime31-rr9-b$base_size"
grader_record="$stem.grader.json"
grader_pending="$stem.grader.pending"
grader_raw="$stem.grader.raw"
grader_stderr="$stem.grader.stderr"
resource_record="$stem.grader.resource.json"
command_record="$stem.grader.command"
summary="$stem.grader.summary.json"
for output in "$grader_record" "$grader_pending" "$grader_raw" "$resource_record" \
  "$command_record" "$summary"; do
  [ ! -e "$output" ] || {
    echo "refusing to overwrite existing artifact: $output" >&2
    exit 2
  }
done

grader_command=(timeout --signal=TERM --kill-after=5s "${wall_seconds}s" "$grader" "$base_size")
printf '%q ' "${grader_command[@]}" >"$command_record"
printf '\n' >>"$command_record"
set +e
(
  ulimit -v "$memory_limit_kib"
  exec "$time_binary" --quiet \
    -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$resource_record" "${grader_command[@]}"
) >"$grader_pending" 2>"$grader_stderr"
grader_exit=$?
set -e

if ! jq -e . "$resource_record" >/dev/null 2>&1; then
  jq -n --arg status missing_resource_record \
    '{status:$status,pcc:"unverified"}' >"$resource_record"
fi
if [ "$grader_exit" -eq 124 ]; then
  status=timeout
elif [ "$grader_exit" -eq 137 ]; then
  elapsed_seconds="$(jq -r '.elapsed_seconds // -1' "$resource_record")"
  if awk -v elapsed="$elapsed_seconds" -v cap="$wall_seconds" \
    'BEGIN { exit !(elapsed >= cap) }'; then status=timeout; else status=sigkill_unknown; fi
elif grep -Eiq 'bad_alloc|out of memory|cannot allocate memory|memory allocation' "$grader_stderr"; then
  status=oom
elif [ "$grader_exit" -ne 0 ]; then
  status=process_error
elif jq -e --argjson base_size "$base_size" \
  '.schema == "prime31.rr9-isolated-grader/v1" and .base_size == $base_size' \
  "$grader_pending" >/dev/null 2>&1; then
  status=complete
else
  status=malformed_grader_record
fi

panel=null
grader_record_sha256=""
if [ "$status" = complete ]; then
  mv "$grader_pending" "$grader_record"
  grader_record_sha256="$(sha256sum "$grader_record" | cut -d' ' -f1)"
  panel="$(jq -c '{total_signed_multisets,affine_signed_multisets,
    distinct_affine_residuals,natural_positives,natural_negatives,
    known_chart_multiplicity:(.known_chart.multiplicity // null),
    group_additions_during_enumeration}' "$grader_record")"
else
  mv "$grader_pending" "$grader_raw"
fi

command_sha256="$(sha256sum "$command_record" | cut -d' ' -f1)"
jq -n --arg status "$status" --argjson base_size "$base_size" \
  --arg custody_mode "$custody_mode" --argjson custody_preflight "$custody_preflight" \
  --argjson grader_exit "$grader_exit" --argjson wall_cap_seconds "$wall_seconds" \
  --argjson memory_cap_bytes "$((memory_limit_kib * 1024))" \
  --arg grader_binary_sha256 "$actual_hash" --arg command_sha256 "$command_sha256" \
  --arg time_binary_path "$time_binary" --arg time_binary_sha256 "$time_binary_sha256" \
  --arg grader_record_sha256 "$grader_record_sha256" --argjson panel "$panel" \
  --slurpfile resource "$resource_record" \
  '{schema:"prime31.rr9-grader-summary/v1",base_size:$base_size,status:$status,
    grader_exit:$grader_exit,wall_cap_seconds:$wall_cap_seconds,
    memory_cap_bytes:$memory_cap_bytes,grader_binary_sha256:$grader_binary_sha256,
    command_sha256:$command_sha256,time_binary_path:$time_binary_path,
    time_binary_sha256:$time_binary_sha256,
    grader_record_sha256:(if $grader_record_sha256 == "" then null else $grader_record_sha256 end),
    panel:$panel,process_resources:$resource[0],candidate_data_consumed:false,
    custody_mode:$custody_mode,registered:($custody_mode == "s3"),
    checkpoint_s3_admitted:($custody_mode == "s3"),
    custody_preflight:$custody_preflight,evidence_class:"isolated_truth_only",
    pcc:"unverified"}' >"$summary"

printf '%s\n' "$summary"
