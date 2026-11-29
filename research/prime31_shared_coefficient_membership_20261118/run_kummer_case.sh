#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 3 ]; then
  echo "usage: $0 <cms-xnf|cms-cnf|cadical-cnf> <relation.json> <artifact-dir>" >&2
  exit 2
fi
arm="$1"
relation="$2"
artifact_dir="$3"
case "$arm" in cms-xnf|cms-cnf|cadical-cnf) ;; *) echo "unknown arm $arm" >&2; exit 2;; esac

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
case "$artifact_dir" in ""|/|.|"$repo") echo "unsafe artifact directory" >&2; exit 2;; esac
[ -f "$relation" ] || { echo "missing relation $relation" >&2; exit 2; }
custody_preflight="$(research/prime31_shared_coefficient_membership_20261118/kummer_git_custody_gate.sh)"
time_binary="${PRIME31_TIME_BINARY:?PRIME31_TIME_BINARY is required}"
root="$repo/research/prime31_shared_coefficient_membership_20261118"
candidate="$root/native/target/release/prime31-selector-sat"
external="$repo/tools/b0-ext-solvers/target/release/b0-ext-solvers"
wall_seconds=180
memory_limit_kib=8388608
conflict_budget=100000000

case_id="$(jq -er '.case_id' "$relation")"
if [[ "$case_id" =~ ^prime31-w8-b(2|3|4)-(natural|planted)-([0-9]{2})$ ]]; then
  base_size="${BASH_REMATCH[1]}"
  case_class="${BASH_REMATCH[2]}"
  panel_index="${BASH_REMATCH[3]}"
else
  echo "relation is not a frozen B2/B3/B4 case: $case_id" >&2
  exit 2
fi
panel_check="$(mktemp "${TMPDIR:-/tmp}/prime31-kummer-panel.XXXXXX")"
trap 'rm -f -- "$panel_check"' EXIT
"$candidate" generate "$base_size" "$case_class" "$panel_index" "$panel_check"
[ "$(jq -S -c . "$relation" | sha256sum | cut -d' ' -f1)" = \
  "$(jq -S -c . "$panel_check" | sha256sum | cut -d' ' -f1)" ] || {
  echo "relation does not match deterministic panel" >&2
  exit 2
}

case "$arm" in cms-xnf) rendering=xnf; solver=cms;; cms-cnf) rendering=cnf; solver=cms;; cadical-cnf) rendering=cnf; solver=cadical;; esac
mkdir -p "$artifact_dir"
prefix="$artifact_dir/$case_id.$arm"
formula="$prefix.$rendering"
formula_gz="$formula.gz"
manifest="$prefix.encoding.json"
generation_resource="$prefix.generation.resource.json"
generation_stderr="$prefix.generation.stderr"
solver_record="$prefix.solver.json"
solver_stderr="$prefix.solver.stderr"
solver_resource="$prefix.solver.resource.json"
replay="$prefix.replay.json"
replay_stderr="$prefix.replay.stderr"
command="$prefix.command"
summary="$prefix.summary.json"
for output in "$formula" "$formula_gz" "$manifest" "$generation_resource" "$solver_record" \
  "$solver_resource" "$replay" "$command" "$summary"; do
  [ ! -e "$output" ] || { echo "refusing to overwrite $output" >&2; exit 2; }
done

set +e
(
  ulimit -v "$memory_limit_kib"
  exec "$time_binary" --quiet \
    -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$generation_resource" timeout --signal=TERM --kill-after=10s "${wall_seconds}s" \
    "$candidate" kummer-encode "$relation" "$rendering" "$formula" "$manifest"
) 2>"$generation_stderr"
generation_exit=$?
set -e
[ "$generation_exit" -eq 0 ] || { echo "formula generation failed with $generation_exit" >&2; exit "$generation_exit"; }
semantic_bits="$(jq -er '.statistics.semantic_input_bits' "$manifest")"
jq -e '.statistics.forbidden | [.[]] | all(. == 0)' "$manifest" >/dev/null

solver_command=(timeout --signal=TERM --kill-after=10s "${wall_seconds}s" "$external" \
  --solver "$solver" --file "$formula" --budget "$conflict_budget" --model-vars "$semantic_bits")
printf '%q ' "${solver_command[@]}" >"$command"
printf '\n' >>"$command"
set +e
(
  ulimit -v "$memory_limit_kib"
  exec "$time_binary" --quiet \
    -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
    -o "$solver_resource" "${solver_command[@]}"
) >"$solver_record" 2>"$solver_stderr"
solver_exit=$?
set -e

if [ "$solver_exit" -eq 124 ] || [ "$solver_exit" -eq 137 ]; then
  status=timeout
elif grep -Eiq 'bad_alloc|out of memory|cannot allocate memory|memory allocation' "$solver_stderr"; then
  status=oom
elif [ "$solver_exit" -ne 0 ] || ! jq -e '.status | type == "string"' "$solver_record" >/dev/null 2>&1; then
  status=process_error
else
  status="$(jq -er '.status' "$solver_record")"
fi
if ! jq -e '.status | type == "string"' "$solver_record" >/dev/null 2>&1; then
  [ ! -s "$solver_record" ] || mv "$solver_record" "$solver_record.raw"
  jq -n --arg status "$status" --argjson exit_code "$solver_exit" \
    '{schema:"prime31.kummer-synthetic-solver-record/v1",status:$status,exit_code:$exit_code,pcc:"unverified"}' \
    >"$solver_record"
fi

replay_ok=false
replay_exit=null
sign_vectors_tested=null
if [ "$status" = sat ]; then
  set +e
  "$candidate" kummer-verify-prefix "$relation" "$solver_record" >"$replay" 2>"$replay_stderr"
  replay_exit=$?
  set -e
  if [ "$replay_exit" -eq 0 ]; then
    replay_ok=true
    sign_vectors_tested="$(jq -er '.sign_vectors_tested' "$replay")"
  fi
fi
if [ "$status" = sat ] && [ "$replay_ok" = true ]; then disposition=verified_sat
elif [ "$status" = sat ]; then disposition=implementation_failure_invalid_sat_model
elif [ "$status" = unsat ] && [ "$case_class" = planted ]; then disposition=implementation_failure_missed_planted
elif [ "$status" = unsat ]; then disposition=solver_unsat_pending_isolated_label
elif [ "$status" = timeout ]; then disposition=timeout_unknown
elif [ "$status" = oom ]; then disposition=oom_unknown
else disposition="${status}_unknown"
fi

formula_sha256="$(sha256sum "$formula" | cut -d' ' -f1)"
formula_bytes="$(wc -c <"$formula")"
gzip -n -9 "$formula"
compressed_bytes="$(wc -c <"$formula_gz")"
[ "$compressed_bytes" -le 94371840 ] || {
  echo "compressed formula exceeds Git artifact limit and needs deterministic splitting" >&2
  exit 2
}

jq -n \
  --arg case_id "$case_id" --arg arm "$arm" --arg status "$status" \
  --arg disposition "$disposition" --arg case_class "$case_class" \
  --argjson base_size "$base_size" --argjson solver_exit "$solver_exit" \
  --argjson replay_ok "$replay_ok" --argjson replay_exit "$replay_exit" \
  --argjson sign_vectors_tested "$sign_vectors_tested" \
  --arg formula_sha256 "$formula_sha256" --argjson formula_bytes "$formula_bytes" \
  --arg formula_gzip_sha256 "$(sha256sum "$formula_gz" | cut -d' ' -f1)" \
  --argjson formula_gzip_bytes "$compressed_bytes" \
  --arg relation_sha256 "$(sha256sum "$relation" | cut -d' ' -f1)" \
  --arg manifest_sha256 "$(sha256sum "$manifest" | cut -d' ' -f1)" \
  --arg candidate_binary_sha256 "$(sha256sum "$candidate" | cut -d' ' -f1)" \
  --arg solver_binary_sha256 "$(sha256sum "$external" | cut -d' ' -f1)" \
  --argjson custody_preflight "$custody_preflight" \
  --slurpfile encoding "$manifest" --slurpfile generation_resources "$generation_resource" \
  --slurpfile solver_resources "$solver_resource" --slurpfile solver_data "$solver_record" \
  '{schema:"prime31.kummer-case-summary/v1",case_id:$case_id,base_size:$base_size,
    case_class:$case_class,arm:$arm,status:$status,disposition:$disposition,
    solver_exit:$solver_exit,replay_ok:$replay_ok,replay_exit:$replay_exit,
    sign_vectors_tested:$sign_vectors_tested,wall_cap_seconds:180,memory_cap_bytes:8589934592,
    conflict_budget:100000000,formula_sha256:$formula_sha256,formula_bytes:$formula_bytes,
    formula_gzip_sha256:$formula_gzip_sha256,formula_gzip_bytes:$formula_gzip_bytes,
    relation_sha256:$relation_sha256,manifest_sha256:$manifest_sha256,
    candidate_binary_sha256:$candidate_binary_sha256,solver_binary_sha256:$solver_binary_sha256,
    encoding:$encoding[0].statistics,generation_resources:$generation_resources[0],
    solver_resources:$solver_resources[0],solver_record:$solver_data[0],
    expected_label_consumed_by_solver:false,forbidden_counters_all_zero:true,
    custody_preflight:$custody_preflight,registered:false,checkpoint_s3_admitted:false,
    pcc:"unverified"}' >"$summary"
printf '%s\n' "$summary"
