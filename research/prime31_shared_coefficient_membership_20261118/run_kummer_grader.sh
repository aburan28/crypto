#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "usage: $0 <B:2|3|4> <artifact-dir>" >&2
  exit 2
fi
base_size="$1"
artifact_dir="$2"
case "$base_size" in 2|3|4) ;; *) echo "B must be 2, 3, or 4" >&2; exit 2;; esac

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
case "$artifact_dir" in ""|/|.|"$repo") echo "unsafe artifact directory" >&2; exit 2;; esac
custody_preflight="$(research/prime31_shared_coefficient_membership_20261118/kummer_git_custody_gate.sh)"
time_binary="${PRIME31_TIME_BINARY:?PRIME31_TIME_BINARY is required}"
grader="$repo/research/prime31_shared_coefficient_membership_20261118/native/target/release/prime31_selector_grader"
wall_seconds=180
memory_limit_kib=8388608

mkdir -p "$artifact_dir"
record="$artifact_dir/prime31-w8-b${base_size}.grader.json"
resource="$artifact_dir/prime31-w8-b${base_size}.grader.resource.json"
stderr="$artifact_dir/prime31-w8-b${base_size}.grader.stderr"
command="$artifact_dir/prime31-w8-b${base_size}.grader.command"
summary="$artifact_dir/prime31-w8-b${base_size}.grader.summary.json"
for output in "$record" "$resource" "$command" "$summary"; do
  [ ! -e "$output" ] || { echo "refusing to overwrite $output" >&2; exit 2; }
done

grader_command=(timeout --signal=TERM --kill-after=10s "${wall_seconds}s" "$grader" "$base_size")
printf '%q ' "${grader_command[@]}" >"$command"
printf '\n' >>"$command"
set +e
(
  ulimit -v "$memory_limit_kib"
  exec "$time_binary" --quiet \
    -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$resource" "${grader_command[@]}"
) >"$record" 2>"$stderr"
exit_code=$?
set -e
status=complete
if [ "$exit_code" -eq 124 ] || [ "$exit_code" -eq 137 ]; then status=timeout
elif grep -Eiq 'bad_alloc|out of memory|cannot allocate memory|memory allocation' "$stderr"; then status=oom
elif [ "$exit_code" -ne 0 ]; then status=process_error
elif ! jq -e '.schema == "prime31.selector-isolated-grader/v1"' "$record" >/dev/null; then status=malformed
fi

natural_positives=null
natural_negatives=null
lowest_negative=""
if [ "$status" = complete ]; then
  natural_positives="$(jq -er '.natural_positives' "$record")"
  natural_negatives="$(jq -er '.natural_negatives' "$record")"
  lowest_negative="$(jq -r '[.natural[] | select(.multiplicity == 0) | .case_id] | first // ""' "$record")"
fi
jq -n \
  --arg status "$status" --argjson exit_code "$exit_code" --argjson base_size "$base_size" \
  --argjson natural_positives "$natural_positives" --argjson natural_negatives "$natural_negatives" \
  --arg lowest_negative "$lowest_negative" --argjson custody_preflight "$custody_preflight" \
  --arg record_sha256 "$(sha256sum "$record" | cut -d' ' -f1)" \
  --arg grader_binary_sha256 "$(sha256sum "$grader" | cut -d' ' -f1)" \
  --slurpfile process_resources "$resource" \
  '{schema:"prime31.kummer-isolated-grader-summary/v1",status:$status,exit_code:$exit_code,
    base_size:$base_size,natural_positives:$natural_positives,natural_negatives:$natural_negatives,
    lowest_negative_case_id:(if $lowest_negative == "" then null else $lowest_negative end),record_sha256:$record_sha256,
    grader_binary_sha256:$grader_binary_sha256,wall_cap_seconds:180,
    memory_cap_bytes:8589934592,process_resources:$process_resources[0],
    candidate_data_transfer:"case_id_public_relation_and_final_label_only",
    custody_preflight:$custody_preflight,registered:false,checkpoint_s3_admitted:false,
    pcc:"unverified"}' >"$summary"
printf '%s\n' "$summary"
