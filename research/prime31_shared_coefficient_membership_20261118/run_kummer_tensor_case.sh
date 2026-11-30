#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 4 ]; then
  echo "usage: $0 <search|tensor|dd|dd-run|generic> <relation.json> <topology.json|-> <new-artifact-dir>" >&2
  exit 2
fi

mode="$1"
relation="$2"
topology="$3"
artifact_dir="$4"
repo="$(git rev-parse --show-toplevel)"
root="$repo/research/prime31_shared_coefficient_membership_20261118"
candidate="$root/native/target/release/prime31-selector-sat"
gate="$root/kummer_tensor_git_custody_gate.sh"
time_binary="${PRIME31_TIME_BINARY:-}"
wall_seconds=600
memory_limit_kib=8388608

case "$mode" in
  search) command_name="kummer-tensor-search" ;;
  tensor) command_name="kummer-tensor-run" ;;
  dd) command_name="kummer-dd-search" ;;
  dd-run) command_name="kummer-dd-run" ;;
  generic) command_name="kummer-generic-control" ;;
  *) echo "unknown mode: $mode" >&2; exit 2 ;;
esac

[ -f "$relation" ] || { echo "missing relation: $relation" >&2; exit 2; }
if [ "$mode" = search ]; then
  [ "$topology" = - ] || { echo "search mode requires topology '-'" >&2; exit 2; }
else
  [ -f "$topology" ] || { echo "missing topology: $topology" >&2; exit 2; }
fi
[ ! -e "$artifact_dir" ] || { echo "artifact directory already exists: $artifact_dir" >&2; exit 2; }

temporary="$(mktemp -d)"
trap 'rm -rf -- "$temporary"' EXIT
PRIME31_KUMMER_TENSOR_CUSTODY=git_only_owner_override_20261129 \
  PRIME31_TIME_BINARY="$time_binary" "$gate" >"$temporary/preflight.json"

mkdir -p "$artifact_dir"
case_id="$(jq -er '.case_id' "$relation")"
stem="$artifact_dir/$case_id.$mode"
result="$stem.json"
resource="$stem.resource.json"
stderr="$stem.stderr"
command_record="$stem.command.json"
summary="$stem.summary.json"
preflight="$stem.preflight.json"
mv "$temporary/preflight.json" "$preflight"

command=("$candidate" "$command_name" "$relation")
if [ "$mode" != search ]; then
  command+=("$topology")
fi

jq -n \
  --arg schema "prime31.kummer-tensor-command/v1" \
  --arg mode "$mode" --arg case_id "$case_id" \
  --arg relation "$relation" --arg topology "$topology" \
  --arg candidate "$candidate" --argjson wall_seconds "$wall_seconds" \
  --argjson virtual_memory_bytes "$((memory_limit_kib * 1024))" \
  --arg command "${command[*]}" \
  '{schema:$schema,mode:$mode,case_id:$case_id,relation:$relation,topology:$topology,
    candidate:$candidate,wall_seconds:$wall_seconds,
    virtual_memory_bytes:$virtual_memory_bytes,threads:1,retries:0,command:$command,
    custody:"git_only_owner_override_20261129",pcc:"unverified"}' >"$command_record"

set +e
(
  ulimit -v "$memory_limit_kib"
  "$time_binary" -f \
    '{"elapsed_seconds":%e,"user_seconds":%U,"system_seconds":%S,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$resource" timeout --signal=TERM --kill-after=10s "${wall_seconds}s" \
    "${command[@]}" >"$result" 2>"$stderr"
)
exit_status="$?"
set -e

if ! jq -e . "$resource" >/dev/null 2>&1; then
  jq -n --arg status missing_resource_record --argjson exit_status "$exit_status" \
    '{status:$status,exit_status:$exit_status,pcc:"unverified"}' >"$resource"
fi
if [ "$exit_status" -eq 0 ]; then
  jq -e . "$result" >/dev/null
fi

jq -n \
  --arg schema "prime31.kummer-tensor-row-summary/v1" \
  --arg mode "$mode" --arg case_id "$case_id" \
  --argjson exit_status "$exit_status" \
  --arg status "$([ "$exit_status" -eq 0 ] && echo completed || echo stopped)" \
  --arg relation_sha256 "$(sha256sum "$relation" | cut -d' ' -f1)" \
  --arg topology_sha256 "$([ "$topology" = - ] && echo null || sha256sum "$topology" | cut -d' ' -f1)" \
  --arg result_sha256 "$(sha256sum "$result" | cut -d' ' -f1)" \
  --arg resource_sha256 "$(sha256sum "$resource" | cut -d' ' -f1)" \
  --arg preflight_sha256 "$(sha256sum "$preflight" | cut -d' ' -f1)" \
  --arg command_sha256 "$(sha256sum "$command_record" | cut -d' ' -f1)" \
  --arg stderr_sha256 "$(sha256sum "$stderr" | cut -d' ' -f1)" \
  --slurpfile resources "$resource" --slurpfile custody "$preflight" \
  '{schema:$schema,mode:$mode,case_id:$case_id,status:$status,exit_status:$exit_status,
    relation_sha256:$relation_sha256,topology_sha256:($topology_sha256 | if .=="null" then null else . end),
    result_sha256:$result_sha256,resource_sha256:$resource_sha256,
    preflight_sha256:$preflight_sha256,command_sha256:$command_sha256,
    stderr_sha256:$stderr_sha256,resources:$resources[0],custody:$custody[0],
    registered:false,checkpoint_s3_admitted:false,pcc:"unverified"}' >"$summary"

exit "$exit_status"
