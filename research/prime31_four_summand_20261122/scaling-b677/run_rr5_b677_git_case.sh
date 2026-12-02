#!/usr/bin/env bash
# Run one owner-authorized, nonregistered RR5/B677 Git-custody row.
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "usage: $0 <positive|h0|w0> <structured|cofactor>" >&2
  exit 2
fi

case_name="$1"
presentation="$2"
memory_limit_kib=2097152
wall_seconds=180

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
study=research/prime31_four_summand_20261122/scaling-b677
result_root="$study/results/git-only-20261129"
artifact_dir="$result_root/$case_name-$presentation"
receipt="$study/toolchain/rr5-git-custody-receipt-20261129.json"
binary="${PRIME31_RR5_BINARY:-}"
source_manifest="${PRIME31_RR5_SOURCE_MANIFEST:-}"
time_binary="${PRIME31_TIME_BINARY:-}"

case "$case_name/$presentation" in
  positive/structured|positive/cofactor|h0/structured|w0/structured) ;;
  *) echo "row is not authorized by the RR5 Git-only amendment: $case_name/$presentation" >&2; exit 2 ;;
esac

[ ! -e "$artifact_dir" ] || {
  echo "refusing to overwrite an existing RR5 artifact directory: $artifact_dir" >&2
  exit 2
}

structured_summary="$result_root/positive-structured/SUMMARY.json"
h0_summary="$result_root/h0-structured/SUMMARY.json"
if [ "$presentation" = cofactor ]; then
  jq -e '.case == "positive" and .presentation == "structured"' \
    "$structured_summary" >/dev/null 2>&1 || {
      echo "positive/cofactor requires the preserved positive/structured result" >&2
      exit 2
    }
fi
if [ "$case_name" = h0 ] || [ "$case_name" = w0 ]; then
  jq -e '
    .disposition == "complete_gate_passed" and
    .result.complete_gate_passed == true and
    .result.candidate.status == "Complete" and
    .result.expected_control_row_present == true and
    (.result.independent_row_replays | length > 0) and
    (.result.independent_row_replays | all(.valid == true))
  ' "$structured_summary" >/dev/null 2>&1 || {
    echo "$case_name requires a completed and independently replayed structured positive" >&2
    exit 2
  }
fi
if [ "$case_name" = w0 ]; then
  jq -e '.case == "h0" and .presentation == "structured"' \
    "$h0_summary" >/dev/null 2>&1 || {
      echo "w0 requires the preserved h0/structured result" >&2
      exit 2
    }
fi

custody_preflight="$("$study/rr5_git_custody_gate.sh")"
mkdir -p "$artifact_dir"

preflight_record="$artifact_dir/PRECALL_CUSTODY.json"
command_record="$artifact_dir/command.txt"
stdout_record="$artifact_dir/stdout.txt"
stderr_record="$artifact_dir/stderr.txt"
resource_record="$artifact_dir/resource.json"
exit_record="$artifact_dir/exit-status.txt"
start_record="$artifact_dir/started-at-utc.txt"
end_record="$artifact_dir/ended-at-utc.txt"
input_record="$artifact_dir/B677_INPUT.json"
result_record="$artifact_dir/B677_RESULT.json"
error_record="$artifact_dir/B677_ERROR.json"
summary_record="$artifact_dir/SUMMARY.json"

printf '%s\n' "$custody_preflight" >"$preflight_record"
cp -- "$source_manifest" "$artifact_dir/source-manifest.json"
cp -- "$receipt" "$artifact_dir/custody-receipt.json"

run_command=(env RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
  timeout --signal=TERM --kill-after=5s "${wall_seconds}s"
  "$binary" --case "$case_name" --presentation "$presentation")
{
  printf '%q' "${run_command[0]}"
  printf ' %q' "${run_command[@]:1}"
  printf '\n'
} >"$command_record"
date -u +%Y-%m-%dT%H:%M:%SZ >"$start_record"

set +e
(
  ulimit -v "$memory_limit_kib"
  exec "$time_binary" --quiet \
    -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$resource_record" "${run_command[@]}"
) >"$stdout_record" 2>"$stderr_record"
process_exit=$?
set -e

date -u +%Y-%m-%dT%H:%M:%SZ >"$end_record"
printf '%s\n' "$process_exit" >"$exit_record"
if ! jq -e . "$resource_record" >/dev/null 2>&1; then
  jq -n --arg status missing_or_malformed_resource_record \
    '{status:$status,pcc:"unverified"}' >"$resource_record"
fi

sed -n 's/^B677_INPUT //p' "$stdout_record" >"$input_record"
sed -n 's/^B677_RESULT //p' "$stdout_record" >"$result_record"
sed -n 's/^B677_ERROR //p' "$stdout_record" >"$error_record"
for parsed in "$input_record" "$result_record" "$error_record"; do
  if [ ! -s "$parsed" ]; then
    printf 'null\n' >"$parsed"
  elif [ "$(wc -l <"$parsed")" -ne 1 ] || ! jq -e . "$parsed" >/dev/null 2>&1; then
    printf '{"parse_error":true,"pcc":"unverified"}\n' >"$parsed"
  fi
done

candidate_status="$(jq -r '.candidate.status // "missing"' "$result_record")"
gate_passed="$(jq -r '.complete_gate_passed // false' "$result_record")"
if [ "$process_exit" -eq 0 ] && [ "$gate_passed" = true ]; then
  disposition=complete_gate_passed
elif [ "$process_exit" -eq 124 ]; then
  disposition=timeout_unknown
elif [ "$process_exit" -eq 137 ]; then
  disposition=sigkill_or_address_space_stop_unknown
elif jq -e 'type == "object" and has("candidate")' "$result_record" >/dev/null; then
  case "$candidate_status" in
    ConsumerStopped|BuildLimit|Inconclusive|Deadline|OutputLimit|ResourceLimit)
      disposition="incomplete_${candidate_status}"
      ;;
    *) disposition="gate_failure_${candidate_status}" ;;
  esac
elif [ "$process_exit" -eq 2 ]; then
  disposition=driver_error
else
  disposition=process_error_unknown
fi

head="$(git rev-parse HEAD)"
binary_sha256="$(sha256sum "$binary" | cut -d' ' -f1)"
manifest_sha256="$(sha256sum "$source_manifest" | cut -d' ' -f1)"
command_sha256="$(sha256sum "$command_record" | cut -d' ' -f1)"

jq -n \
  --arg case "$case_name" --arg presentation "$presentation" \
  --arg disposition "$disposition" --arg candidate_status "$candidate_status" \
  --arg source_head "$head" --arg binary_sha256 "$binary_sha256" \
  --arg source_manifest_sha256 "$manifest_sha256" --arg command_sha256 "$command_sha256" \
  --argjson process_exit "$process_exit" --argjson memory_limit_kib "$memory_limit_kib" \
  --argjson wall_seconds "$wall_seconds" \
  --slurpfile preflight "$preflight_record" --slurpfile input "$input_record" \
  --slurpfile result "$result_record" --slurpfile error "$error_record" \
  --slurpfile resources "$resource_record" \
  '{schema:"prime31.rr5-b677-git-case-summary/v1",case:$case,
    presentation:$presentation,disposition:$disposition,
    candidate_status:$candidate_status,process_exit:$process_exit,
    wall_limit_seconds:$wall_seconds,memory_limit_kib:$memory_limit_kib,
    rayon_workers:1,source_head:$source_head,binary_sha256:$binary_sha256,
    source_manifest_sha256:$source_manifest_sha256,command_sha256:$command_sha256,
    custody_mode:"git_only_owner_override_20261129",registered:false,
    checkpoint_s3_admitted:false,custody_preflight:$preflight[0],
    input:$input[0],result:$result[0],error:$error[0],resources:$resources[0],
    candidate_received_expected_row:false,candidate_received_target_scalar:false,
    candidate_received_factor_base_logs:false,test_oracle_tuple_evaluations:0,
    scientific_admission:false,accounting_complete:false,
    interpretation:"bounded exact-implementation result; no speedup, scaling, or lower-bound claim",
    pcc:"unverified"}' >"$summary_record"

(
  cd "$artifact_dir"
  sha256sum B677_ERROR.json B677_INPUT.json B677_RESULT.json PRECALL_CUSTODY.json \
    command.txt custody-receipt.json ended-at-utc.txt exit-status.txt \
    resource.json source-manifest.json started-at-utc.txt stderr.txt stdout.txt \
    SUMMARY.json >SHA256SUMS
)

printf '%s\n' "$summary_record"
