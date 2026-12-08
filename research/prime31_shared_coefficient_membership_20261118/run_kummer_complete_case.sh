#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 4 ]; then
  echo "usage: $0 <candidate|bsgs> <topology.json|m> <targets> <new-artifact-dir>" >&2
  exit 2
fi

mode="$1"
parameter="$2"
targets="$3"
artifact_dir="$4"
repo="$(git rev-parse --show-toplevel)"
root="$repo/research/prime31_shared_coefficient_membership_20261118"
candidate="$root/native/target/release/prime31-selector-sat"
gate="$root/kummer_complete_git_custody_gate.sh"
time_binary="${PRIME31_TIME_BINARY:-}"
wall_seconds=600
memory_limit_kib=8388608

case "$mode" in
  candidate)
    command_name="kummer-complete-candidate"
    [ -f "$parameter" ] || { echo "missing topology: $parameter" >&2; exit 2; }
    parameter_label="topology"
    ;;
  bsgs)
    command_name="kummer-complete-bsgs"
    [[ "$parameter" =~ ^[0-9]+$ ]] || { echo "invalid BSGS m: $parameter" >&2; exit 2; }
    parameter_label="m$parameter"
    ;;
  *) echo "unknown mode: $mode" >&2; exit 2 ;;
esac
[[ "$targets" =~ ^[0-9]+$ ]] || { echo "invalid target count: $targets" >&2; exit 2; }
[ ! -e "$artifact_dir" ] || { echo "artifact directory already exists: $artifact_dir" >&2; exit 2; }

temporary="$(mktemp -d)"
trap 'rm -rf -- "$temporary"' EXIT
PRIME31_KUMMER_COMPLETE_CUSTODY=git_only_owner_override_20261130 \
  PRIME31_TIME_BINARY="$time_binary" "$gate" >"$temporary/preflight.json"

mkdir -p "$artifact_dir"
stem="$artifact_dir/prime31-kummer-complete-$mode-$parameter_label-t$targets"
result="$stem.json"
resource="$stem.resource.json"
stderr="$stem.stderr"
command_record="$stem.command.json"
summary="$stem.summary.json"
preflight="$stem.preflight.json"
mv "$temporary/preflight.json" "$preflight"

command=("$candidate" "$command_name" "$parameter" "$targets")
jq -n \
  --arg schema "prime31.kummer-complete-command/v1" \
  --arg mode "$mode" --arg parameter "$parameter" \
  --argjson targets "$targets" --arg candidate "$candidate" \
  --argjson wall_seconds "$wall_seconds" \
  --argjson virtual_memory_bytes "$((memory_limit_kib * 1024))" \
  --arg command "${command[*]}" \
  '{schema:$schema,mode:$mode,parameter:$parameter,targets:$targets,
    candidate:$candidate,wall_seconds:$wall_seconds,
    virtual_memory_bytes:$virtual_memory_bytes,threads:1,retries:0,command:$command,
    custody:"git_only_owner_override_20261130",pcc:"unverified"}' >"$command_record"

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
  --arg schema "prime31.kummer-complete-row-summary/v1" \
  --arg mode "$mode" --arg parameter "$parameter" \
  --argjson targets "$targets" --argjson exit_status "$exit_status" \
  --arg status "$([ "$exit_status" -eq 0 ] && echo completed || echo stopped)" \
  --arg parameter_sha256 "$([ "$mode" = candidate ] && sha256sum "$parameter" | cut -d' ' -f1 || echo null)" \
  --arg result_sha256 "$(sha256sum "$result" | cut -d' ' -f1)" \
  --arg resource_sha256 "$(sha256sum "$resource" | cut -d' ' -f1)" \
  --arg preflight_sha256 "$(sha256sum "$preflight" | cut -d' ' -f1)" \
  --arg command_sha256 "$(sha256sum "$command_record" | cut -d' ' -f1)" \
  --arg stderr_sha256 "$(sha256sum "$stderr" | cut -d' ' -f1)" \
  --slurpfile resources "$resource" --slurpfile custody "$preflight" \
  '{schema:$schema,mode:$mode,parameter:$parameter,targets:$targets,status:$status,
    exit_status:$exit_status,parameter_sha256:($parameter_sha256 | if .=="null" then null else . end),
    result_sha256:$result_sha256,resource_sha256:$resource_sha256,
    preflight_sha256:$preflight_sha256,command_sha256:$command_sha256,
    stderr_sha256:$stderr_sha256,resources:$resources[0],custody:$custody[0],
    registered:false,checkpoint_s3_admitted:false,pcc:"unverified"}' >"$summary"

exit "$exit_status"
