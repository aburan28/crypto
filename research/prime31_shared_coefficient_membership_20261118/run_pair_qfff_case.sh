#!/usr/bin/env bash
# Execute one frozen pair-domain QF_FF row with immutable, Git-ready evidence.
set -euo pipefail

fail() {
  printf 'pair-qfff runner: %s\n' "$*" >&2
  exit 2
}

usage() {
  printf '%s\n' \
    "usage: $0 preflight <artifact-dir>" \
    "       $0 run <B> <product-gb|product-split|disjunction-split> <planted|natural> <index> <preflight.json> <artifact-dir>" >&2
  exit 2
}

require_file() {
  [ -f "$1" ] || fail "missing file: $1"
}

require_executable() {
  [ -x "$1" ] || fail "missing executable: $1"
}

sha256_file() {
  sha256sum "$1" | awk '{print $1}'
}

blake3_file() {
  "$b3sum_binary" "$1" | awk '{print $1}'
}

bytes_file() {
  wc -c <"$1" | tr -d '[:space:]'
}

write_command() {
  local output="$1" argument separator=""
  shift
  [ ! -e "$output" ] || fail "refusing to overwrite command record: $output"
  : >"$output"
  for argument in "$@"; do
    printf '%s%q' "$separator" "$argument" >>"$output"
    separator=" "
  done
  printf '\n' >>"$output"
}

safe_new_artifact_dir() {
  local requested="$1" resolved
  resolved="$(realpath -m -- "$requested")"
  case "$resolved" in
    "$repo"/*) ;;
    *) fail "artifact directory must be inside the repository: $resolved" ;;
  esac
  case "$resolved" in
    "$repo"|/|.) fail "unsafe artifact directory: $resolved" ;;
  esac
  [ ! -e "$resolved" ] || fail "refusing existing artifact path: $resolved"
  mkdir -p -- "$resolved"
  printf '%s\n' "$resolved"
}

normalise_resource_record() {
  local path="$1" phase="$2" exit_code="$3"
  if jq -e 'type == "object"' "$path" >/dev/null 2>&1; then
    return
  fi
  if [ -s "$path" ]; then
    mv -- "$path" "$path.raw"
  fi
  jq -n --arg phase "$phase" --argjson exit_code "$exit_code" \
    '{measurement:"unavailable",phase:$phase,exit_status:$exit_code,
      reason:"GNU time did not emit a complete JSON resource record",pcc:"unverified"}' \
    >"$path"
}

run_capped() {
  local resource_record="$1" memory_kib="$2"
  shift 2
  (
    ulimit -v "$memory_kib"
    export OMP_NUM_THREADS=1
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export RAYON_NUM_THREADS=1
    exec "$time_binary" --quiet \
      -f '{"user_seconds":%U,"system_seconds":%S,"elapsed_seconds":%e,"max_rss_kib":%M,"exit_status":%x}' \
      -o "$resource_record" "$@"
  )
}

validate_tracked_tree() {
  git diff --quiet --ignore-submodules -- || fail "tracked worktree changes must be committed before preflight/run"
  git diff --cached --quiet --ignore-submodules -- || fail "staged changes must be committed before preflight/run"
}

validate_tools() {
  require_file "$tool_receipt"
  require_file "$protocol_contract"
  require_file "$seed_contract"
  require_file "$cvc5_archive"
  require_executable "$cvc5_binary"
  require_executable "$b3sum_binary"
  require_executable "$time_binary"
  require_executable "$timeout_binary"
  require_executable "$candidate_binary"
  require_executable "$verifier_binary"

  local expected actual
  expected="$(jq -er '.release.archive_bytes' "$tool_receipt")"
  actual="$(bytes_file "$cvc5_archive")"
  [ "$actual" = "$expected" ] || fail "cvc5 archive byte mismatch: $actual != $expected"
  expected="$(jq -er '.release.archive_sha256' "$tool_receipt")"
  actual="$(sha256_file "$cvc5_archive")"
  [ "$actual" = "$expected" ] || fail "cvc5 archive SHA-256 mismatch: $actual != $expected"
  expected="$(jq -er '.release.archive_blake3' "$tool_receipt")"
  actual="$(blake3_file "$cvc5_archive")"
  [ "$actual" = "$expected" ] || fail "cvc5 archive BLAKE3 mismatch: $actual != $expected"

  expected="$(jq -er '.binary.bytes' "$tool_receipt")"
  actual="$(bytes_file "$cvc5_binary")"
  [ "$actual" = "$expected" ] || fail "cvc5 executable byte mismatch: $actual != $expected"
  expected="$(jq -er '.binary.sha256' "$tool_receipt")"
  actual="$(sha256_file "$cvc5_binary")"
  [ "$actual" = "$expected" ] || fail "cvc5 executable SHA-256 mismatch: $actual != $expected"
  expected="$(jq -er '.binary.blake3' "$tool_receipt")"
  actual="$(blake3_file "$cvc5_binary")"
  [ "$actual" = "$expected" ] || fail "cvc5 executable BLAKE3 mismatch: $actual != $expected"
  expected="$(jq -er '.binary.elf_build_id_sha1' "$tool_receipt")"
  actual="$(readelf -n "$cvc5_binary" | awk '/Build ID:/ {print $3; exit}')"
  [ "$actual" = "$expected" ] || fail "cvc5 Build ID mismatch: $actual != $expected"
  expected="$(jq -er '.binary.version' "$tool_receipt")"
  actual="$("$cvc5_binary" --version | sed -n '1p')"
  [ "$actual" = "$expected" ] || fail "cvc5 version mismatch: $actual != $expected"

  expected="$(jq -er '.checksum_tool.sha256' "$tool_receipt")"
  actual="$(sha256_file "$b3sum_binary")"
  [ "$actual" = "$expected" ] || fail "b3sum SHA-256 mismatch: $actual != $expected"
  expected="$(jq -er '.checksum_tool.blake3' "$tool_receipt")"
  actual="$(blake3_file "$b3sum_binary")"
  [ "$actual" = "$expected" ] || fail "b3sum BLAKE3 mismatch: $actual != $expected"
  expected="$(jq -er '.checksum_tool.version' "$tool_receipt")"
  actual="$("$b3sum_binary" --version | awk 'NR == 1 {print $2}')"
  [ "$actual" = "$expected" ] || fail "b3sum version mismatch: $actual != $expected"
}

write_failure_summary() {
  local output="$1" phase="$2" exit_code="$3" preflight="$4"
  local generation_resource="$artifact_dir/generation.resource.json"
  local repeat_resource="$artifact_dir/generation-repeat.resource.json"
  [ -f "$generation_resource" ] || jq -n '{measurement:"not_started"}' >"$generation_resource"
  [ -f "$repeat_resource" ] || jq -n '{measurement:"not_started"}' >"$repeat_resource"
  jq -n \
    --arg phase "$phase" --arg source_commit "$source_commit" \
    --arg execution_commit "$head_commit" \
    --arg preflight_sha256 "$(sha256_file "$preflight")" \
    --argjson exit_code "$exit_code" --argjson base_size "$base_size" \
    --arg arm "$arm" --arg target_kind "$target_kind" \
    --argjson target_index "$target_index" \
    --slurpfile generation "$generation_resource" \
    --slurpfile repeat "$repeat_resource" \
    '{schema:"prime31.kummer-pair-qfff-execution/v1",source_commit:$source_commit,
      execution_commit:$execution_commit,
      base_size:$base_size,arm:$arm,target_kind:$target_kind,target_index:$target_index,
      phase:$phase,status:"implementation_failure",disposition:($phase + "_failure"),
      phase_exit:$exit_code,preflight_sha256:$preflight_sha256,
      formula_setup_resources:$generation[0],determinism_repeat_resources:$repeat[0],
      solver_started:false,custody:"git-only",checkpoint_s3_admitted:false,
      expected_label_consumed_by_solver:false,pcc:"unverified"}' >"$output"
}

extract_solver_statistics() {
  local stderr_path="$1" output="$2"
  jq -Rn '
    [inputs
      | (try capture("^\\s*(?<key>[^=]+?)\\s*=\\s*(?<value>.*)$") catch empty)]
    | reduce .[] as $entry ({}; .[$entry.key] = $entry.value)
  ' <"$stderr_path" >"$output"
}

counter_availability() {
  local stats_path="$1" output="$2"
  jq '
    . as $stats
    | def matches($pattern):
        [$stats | to_entries[] | select(.key | test($pattern; "i"))]
        | if length == 0 then
            {status:"unavailable",value:null,
             reason:("no cvc5 1.4.2 statistic key matched /" + $pattern + "/; raw stderr is retained")}
          else {status:"available",matches:.} end;
      {
        resource_steps:matches("resource.*(step|unit)|resourceUnitsUsed"),
        decisions:matches("decision"),
        conflicts:matches("conflict"),
        lemmas:matches("lemma"),
        gb_calls:matches("(finite.?field|theory::ff|ff::).*(gb|groebner)|gb.*call"),
        reductions:matches("(finite.?field|theory::ff|ff::|gb).*reduc"),
        splits:matches("(finite.?field|theory::ff|ff::).*split|split"),
        basis_or_monomial_maxima:matches("(basis|monomial).*(max|size)|max.*(basis|monomial)"),
        memory:matches("memory|resident|rss")
      }
  ' "$stats_path" >"$output"
}

repo="$(git rev-parse --show-toplevel)"
cd "$repo"
root="$repo/research/prime31_shared_coefficient_membership_20261118"
tool_receipt="$root/toolchain/pair-qfff-cvc5-receipt-20261130.json"
protocol_contract="$root/protocol-kummer-pair-qfff-v1.json"
seed_contract="$root/kummer-pair-qfff-seeds-v1.json"
candidate_binary="$root/native/target/release/prime31_pair_qfff"
verifier_binary="$root/native/target/release/prime31_pair_qfff_verify"

cvc5_archive="${PRIME31_CVC5_ARCHIVE:?PRIME31_CVC5_ARCHIVE is required}"
cvc5_binary="${PRIME31_CVC5_BINARY:?PRIME31_CVC5_BINARY is required}"
b3sum_binary="${PRIME31_B3SUM_BINARY:?PRIME31_B3SUM_BINARY is required}"
time_binary="${PRIME31_TIME_BINARY:?PRIME31_TIME_BINARY is required}"
timeout_binary="$(command -v timeout)"
head_commit="$(git rev-parse HEAD)"
source_commit="$head_commit"
address_space_bytes="$(jq -er '.solver.address_space_bytes' "$protocol_contract")"
formula_timeout_ms="$(jq -er '.formula_setup.timeout_ms' "$protocol_contract")"
solver_outer_timeout_ms="$(jq -er '.solver.outer_timeout_ms' "$protocol_contract")"
[ "$((address_space_bytes % 1024))" -eq 0 ] || fail "address-space limit is not KiB aligned"
[ "$((formula_timeout_ms % 1000))" -eq 0 ] || fail "formula timeout is not whole seconds"
[ "$((solver_outer_timeout_ms % 1000))" -eq 0 ] || fail "solver outer timeout is not whole seconds"
memory_limit_kib="$((address_space_bytes / 1024))"
formula_timeout_seconds="$((formula_timeout_ms / 1000))"
solver_outer_timeout_seconds="$((solver_outer_timeout_ms / 1000))"

[ "$#" -ge 1 ] || usage
command_name="$1"
shift

case "$command_name" in
  preflight)
    [ "$#" -eq 1 ] || usage
    validate_tracked_tree
    validate_tools
    artifact_dir="$(safe_new_artifact_dir "$1")"
    output="$artifact_dir/preflight.json"
    cvc5_version="$("$cvc5_binary" --version)"
    b3sum_version="$("$b3sum_binary" --version | sed -n '1p')"
    time_version="$("$time_binary" --version | sed -n '1p')"
    jq -n \
      --arg source_commit "$source_commit" \
      --arg protocol_sha256 "$(sha256_file "$protocol_contract")" \
      --arg seeds_sha256 "$(sha256_file "$seed_contract")" \
      --arg tool_receipt_sha256 "$(sha256_file "$tool_receipt")" \
      --arg cvc5_archive_path "$cvc5_archive" \
      --arg cvc5_archive_sha256 "$(sha256_file "$cvc5_archive")" \
      --arg cvc5_archive_blake3 "$(blake3_file "$cvc5_archive")" \
      --arg cvc5_binary_path "$cvc5_binary" \
      --arg cvc5_binary_sha256 "$(sha256_file "$cvc5_binary")" \
      --arg cvc5_binary_blake3 "$(blake3_file "$cvc5_binary")" \
      --arg cvc5_version "$cvc5_version" \
      --arg cvc5_build_id "$(readelf -n "$cvc5_binary" | awk '/Build ID:/ {print $3; exit}')" \
      --arg b3sum_binary_path "$b3sum_binary" \
      --arg b3sum_binary_sha256 "$(sha256_file "$b3sum_binary")" \
      --arg b3sum_binary_blake3 "$(blake3_file "$b3sum_binary")" \
      --arg b3sum_version "$b3sum_version" \
      --arg time_binary_path "$time_binary" \
      --arg time_binary_sha256 "$(sha256_file "$time_binary")" \
      --arg time_binary_blake3 "$(blake3_file "$time_binary")" \
      --arg time_version "$time_version" \
      --arg timeout_binary_path "$timeout_binary" \
      --arg timeout_binary_sha256 "$(sha256_file "$timeout_binary")" \
      --arg candidate_binary_sha256 "$(sha256_file "$candidate_binary")" \
      --arg candidate_binary_blake3 "$(blake3_file "$candidate_binary")" \
      --arg verifier_binary_sha256 "$(sha256_file "$verifier_binary")" \
      --arg verifier_binary_blake3 "$(blake3_file "$verifier_binary")" \
      --arg uname "$(uname -a)" \
      --slurpfile tool "$tool_receipt" \
      --slurpfile protocol "$protocol_contract" \
      --slurpfile seeds "$seed_contract" \
      '{schema:"prime31.kummer-pair-qfff-preflight/v1",source_commit:$source_commit,
        protocol_sha256:$protocol_sha256,seeds_sha256:$seeds_sha256,
        tool_receipt_sha256:$tool_receipt_sha256,
        frozen_arguments:$tool[0].frozen_arguments,limits:$tool[0].limits,
        development_b:$protocol[0].development_b,heldout_b:$protocol[0].heldout_b,
        arm_order:$seeds[0].arm_order,retry_count:$seeds[0].retry_count,
        tools:{
          cvc5_archive:{path:$cvc5_archive_path,sha256:$cvc5_archive_sha256,blake3:$cvc5_archive_blake3},
          cvc5:{path:$cvc5_binary_path,sha256:$cvc5_binary_sha256,blake3:$cvc5_binary_blake3,
            elf_build_id_sha1:$cvc5_build_id,version:$cvc5_version},
          b3sum:{path:$b3sum_binary_path,sha256:$b3sum_binary_sha256,blake3:$b3sum_binary_blake3,
            version:$b3sum_version},
          gnu_time:{path:$time_binary_path,sha256:$time_binary_sha256,blake3:$time_binary_blake3,
            version:$time_version},
          timeout:{path:$timeout_binary_path,sha256:$timeout_binary_sha256},
          candidate:{sha256:$candidate_binary_sha256,blake3:$candidate_binary_blake3},
          independent_verifier:{sha256:$verifier_binary_sha256,blake3:$verifier_binary_blake3}},
        environment:{uname:$uname,solver_threads:1,OMP_NUM_THREADS:1,OPENBLAS_NUM_THREADS:1,
          MKL_NUM_THREADS:1,RAYON_NUM_THREADS:1},
        custody:"git-only",checkpoint_s3_admitted:false,pcc:"unverified"}' >"$output"
    printf '%s\n' "$output"
    ;;

  run)
    [ "$#" -eq 6 ] || usage
    base_size="$1"
    arm="$2"
    target_kind="$3"
    target_index="$4"
    preflight="$5"
    requested_artifact_dir="$6"
    case "$base_size" in 2|3|4|6|8) ;; *) fail "run admits only frozen development sizes B2/B3/B4/B6/B8" ;; esac
    case "$arm" in product-gb|product-split|disjunction-split) ;; *) fail "unregistered arm: $arm" ;; esac
    case "$target_kind" in planted|natural) ;; *) fail "target kind must be planted or natural" ;; esac
    case "$target_index" in ''|*[!0-9]*) fail "target index must be a nonnegative integer" ;; esac
    require_file "$preflight"
    jq -e '.schema == "prime31.kummer-pair-qfff-preflight/v1"' "$preflight" >/dev/null || fail "invalid preflight schema"
    validate_tracked_tree
    source_commit="$(jq -er '.source_commit' "$preflight")"
    git merge-base --is-ancestor "$source_commit" "$head_commit" || fail "preflight source commit is not an ancestor of HEAD"
    critical_paths=(
      "research/prime31_shared_coefficient_membership_20261118/run_pair_qfff_case.sh"
      "research/prime31_shared_coefficient_membership_20261118/native/src"
      "research/prime31_shared_coefficient_membership_20261118/native/Cargo.toml"
      "research/prime31_shared_coefficient_membership_20261118/native/Cargo.lock"
      "research/prime31_shared_coefficient_membership_20261118/PROTOCOL_KUMMER_PAIR_QFFF_20261130.md"
      "research/prime31_shared_coefficient_membership_20261118/protocol-kummer-pair-qfff-v1.json"
      "research/prime31_shared_coefficient_membership_20261118/kummer-pair-qfff-seeds-v1.json"
      "research/prime31_shared_coefficient_membership_20261118/toolchain/pair-qfff-cvc5-receipt-20261130.json"
    )
    git diff --quiet "$source_commit..$head_commit" -- "${critical_paths[@]}" || \
      fail "execution-critical files changed after the preflight source commit"
    validate_tools
    [ "$(jq -er '.tools.cvc5.sha256' "$preflight")" = "$(sha256_file "$cvc5_binary")" ] || fail "preflight cvc5 no longer matches"
    [ "$(jq -er '.tools.cvc5_archive.sha256' "$preflight")" = "$(sha256_file "$cvc5_archive")" ] || fail "preflight cvc5 archive no longer matches"
    [ "$(jq -er '.tools.b3sum.sha256' "$preflight")" = "$(sha256_file "$b3sum_binary")" ] || fail "preflight b3sum no longer matches"
    [ "$(jq -er '.tools.gnu_time.sha256' "$preflight")" = "$(sha256_file "$time_binary")" ] || fail "preflight GNU time no longer matches"
    [ "$(jq -er '.tools.timeout.sha256' "$preflight")" = "$(sha256_file "$timeout_binary")" ] || fail "preflight timeout no longer matches"
    [ "$(jq -er '.tools.candidate.sha256' "$preflight")" = "$(sha256_file "$candidate_binary")" ] || fail "preflight candidate no longer matches"
    [ "$(jq -er '.tools.independent_verifier.sha256' "$preflight")" = "$(sha256_file "$verifier_binary")" ] || fail "preflight verifier no longer matches"
    artifact_dir="$(safe_new_artifact_dir "$requested_artifact_dir")"

    formula="$artifact_dir/query.smt2"
    query_receipt="$artifact_dir/query-receipt.json"
    generation_command_record="$artifact_dir/generation.command"
    generation_stdout="$artifact_dir/generation.stdout"
    generation_stderr="$artifact_dir/generation.stderr"
    generation_resource="$artifact_dir/generation.resource.json"
    repeat_formula="$artifact_dir/query-repeat.smt2"
    repeat_receipt="$artifact_dir/query-repeat-receipt.json"
    repeat_command_record="$artifact_dir/generation-repeat.command"
    repeat_stdout="$artifact_dir/generation-repeat.stdout"
    repeat_stderr="$artifact_dir/generation-repeat.stderr"
    repeat_resource="$artifact_dir/generation-repeat.resource.json"
    solver_command_record="$artifact_dir/solver.command"
    solver_stdout="$artifact_dir/solver.stdout"
    solver_stderr="$artifact_dir/solver.stderr"
    solver_resource="$artifact_dir/solver.resource.json"
    solver_statistics="$artifact_dir/solver.statistics.json"
    counter_status="$artifact_dir/solver.counter-availability.json"
    candidate_run="$artifact_dir/candidate-run.json"
    recorder_command_record="$artifact_dir/recorder.command"
    recorder_stdout="$artifact_dir/recorder.stdout"
    recorder_stderr="$artifact_dir/recorder.stderr"
    recorder_resource="$artifact_dir/recorder.resource.json"
    verification="$artifact_dir/verification.json"
    verifier_command_record="$artifact_dir/verifier.command"
    verifier_stdout="$artifact_dir/verifier.stdout"
    verifier_stderr="$artifact_dir/verifier.stderr"
    verifier_resource="$artifact_dir/verifier.resource.json"
    summary="$artifact_dir/execution.json"

    generation_command=("$timeout_binary" --signal=KILL "${formula_timeout_seconds}s" "$candidate_binary" emit
      "$base_size" "$arm" "$target_kind" "$target_index" "$formula" "$query_receipt" "$source_commit")
    write_command "$generation_command_record" "${generation_command[@]}"
    set +e
    run_capped "$generation_resource" "$memory_limit_kib" "${generation_command[@]}" \
      >"$generation_stdout" 2>"$generation_stderr"
    generation_exit=$?
    set -e
    normalise_resource_record "$generation_resource" generation "$generation_exit"
    if [ "$generation_exit" -ne 0 ] || [ ! -f "$formula" ] || [ ! -f "$query_receipt" ]; then
      write_failure_summary "$summary" generation "$generation_exit" "$preflight"
      printf '%s\n' "$summary"
      exit 1
    fi
    jq -e '.statistics.forbidden | [.[]] | all(. == 0)' "$query_receipt" >/dev/null || fail "query receipt has a nonzero forbidden counter"

    repeat_command=("$timeout_binary" --signal=KILL "${formula_timeout_seconds}s" "$candidate_binary" emit
      "$base_size" "$arm" "$target_kind" "$target_index" "$repeat_formula" "$repeat_receipt" "$source_commit")
    write_command "$repeat_command_record" "${repeat_command[@]}"
    set +e
    run_capped "$repeat_resource" "$memory_limit_kib" "${repeat_command[@]}" \
      >"$repeat_stdout" 2>"$repeat_stderr"
    repeat_exit=$?
    set -e
    normalise_resource_record "$repeat_resource" generation-repeat "$repeat_exit"
    if [ "$repeat_exit" -ne 0 ] || ! cmp -s "$formula" "$repeat_formula" || ! cmp -s "$query_receipt" "$repeat_receipt"; then
      write_failure_summary "$summary" determinism "$repeat_exit" "$preflight"
      printf '%s\n' "$summary"
      exit 1
    fi

    mapfile -t common_arguments < <(jq -er '.frozen_arguments.common[]' "$tool_receipt")
    case "$arm" in
      product-gb) mapfile -t arm_arguments < <(jq -er '.frozen_arguments["product-gb"][]' "$tool_receipt") ;;
      product-split) mapfile -t arm_arguments < <(jq -er '.frozen_arguments["product-split"][]' "$tool_receipt") ;;
      disjunction-split) mapfile -t arm_arguments < <(jq -er '.frozen_arguments["disjunction-split"][]' "$tool_receipt") ;;
    esac
    solver_command=("$timeout_binary" --signal=KILL "${solver_outer_timeout_seconds}s" "$cvc5_binary"
      "${common_arguments[@]}" "${arm_arguments[@]}" "$formula")
    write_command "$solver_command_record" "${solver_command[@]}"
    set +e
    run_capped "$solver_resource" "$memory_limit_kib" "${solver_command[@]}" \
      >"$solver_stdout" 2>"$solver_stderr"
    solver_exit=$?
    set -e
    normalise_resource_record "$solver_resource" solver "$solver_exit"
    extract_solver_statistics "$solver_stderr" "$solver_statistics"
    counter_availability "$solver_statistics" "$counter_status"

    recorder_command=("$timeout_binary" --signal=KILL "${formula_timeout_seconds}s" "$candidate_binary" record
      "$base_size" "$arm" "$target_kind" "$target_index" "$formula" "$query_receipt"
      "$solver_stdout" "$candidate_run" "$source_commit")
    write_command "$recorder_command_record" "${recorder_command[@]}"
    set +e
    run_capped "$recorder_resource" "$memory_limit_kib" "${recorder_command[@]}" \
      >"$recorder_stdout" 2>"$recorder_stderr"
    recorder_exit=$?
    set -e
    normalise_resource_record "$recorder_resource" recorder "$recorder_exit"

    verifier_exit=null
    if [ -f "$candidate_run" ] && jq -e 'type == "object"' "$candidate_run" >/dev/null 2>&1; then
      verifier_command=("$timeout_binary" --signal=KILL "${formula_timeout_seconds}s" "$verifier_binary"
        "$formula" "$query_receipt" "$solver_stdout" "$candidate_run" "$verification" "$source_commit")
      write_command "$verifier_command_record" "${verifier_command[@]}"
      set +e
      run_capped "$verifier_resource" "$memory_limit_kib" "${verifier_command[@]}" \
        >"$verifier_stdout" 2>"$verifier_stderr"
      verifier_exit=$?
      set -e
      normalise_resource_record "$verifier_resource" verifier "$verifier_exit"
    else
      jq -n '{measurement:"not_started",reason:"candidate recorder did not produce a parseable run"}' >"$verifier_resource"
    fi

    terminal_status=null
    if jq -e '.status | type == "string"' "$candidate_run" >/dev/null 2>&1; then
      terminal_status="$(jq -r '.status' "$candidate_run")"
    elif [ "$solver_exit" -eq 137 ] || [ "$solver_exit" -eq 124 ]; then
      terminal_status=outer_timeout
    elif grep -Eiq 'bad_alloc|out of memory|cannot allocate memory|memory allocation' "$solver_stderr"; then
      terminal_status=oom
    elif [ "$solver_exit" -ne 0 ]; then
      terminal_status=process_error
    else
      terminal_status=malformed_output
    fi

    verification_consistent=false
    solver_answer_verified=false
    if jq -e '.evidence_consistent == true' "$verification" >/dev/null 2>&1; then
      verification_consistent=true
    fi
    if jq -e '.solver_answer_verified == true' "$verification" >/dev/null 2>&1; then
      solver_answer_verified=true
    fi
    case "$terminal_status" in
      sat)
        if [ "$solver_answer_verified" = true ]; then disposition=verified_sat
        else disposition=implementation_failure_rejected_sat
        fi
        ;;
      unsat)
        if [ "$verification_consistent" = true ]; then disposition=independently_checked_unsat
        else disposition=unchecked_unsat_unknown
        fi
        ;;
      unknown) disposition=solver_unknown ;;
      outer_timeout) disposition=outer_timeout_unknown ;;
      oom) disposition=oom_unknown ;;
      process_error) disposition=process_error_unknown ;;
      *) disposition=malformed_output_unknown ;;
    esac

    run_json=null
    verification_json=null
    if jq -e 'type == "object"' "$candidate_run" >/dev/null 2>&1; then
      run_json="$(jq -c . "$candidate_run")"
    fi
    if jq -e 'type == "object"' "$verification" >/dev/null 2>&1; then
      verification_json="$(jq -c . "$verification")"
    fi

    jq -n \
      --arg source_commit "$source_commit" --arg execution_commit "$head_commit" \
      --argjson base_size "$base_size" \
      --arg arm "$arm" --arg target_kind "$target_kind" --argjson target_index "$target_index" \
      --arg status "$terminal_status" --arg disposition "$disposition" \
      --arg preflight_sha256 "$(sha256_file "$preflight")" \
      --arg formula_sha256 "$(sha256_file "$formula")" \
      --arg formula_blake3 "$(blake3_file "$formula")" \
      --argjson formula_bytes "$(bytes_file "$formula")" \
      --arg query_receipt_sha256 "$(sha256_file "$query_receipt")" \
      --arg solver_stdout_sha256 "$(sha256_file "$solver_stdout")" \
      --arg solver_stderr_sha256 "$(sha256_file "$solver_stderr")" \
      --arg solver_statistics_sha256 "$(sha256_file "$solver_statistics")" \
      --arg solver_command_sha256 "$(sha256_file "$solver_command_record")" \
      --arg candidate_binary_sha256 "$(sha256_file "$candidate_binary")" \
      --arg verifier_binary_sha256 "$(sha256_file "$verifier_binary")" \
      --arg cvc5_binary_sha256 "$(sha256_file "$cvc5_binary")" \
      --arg time_binary_sha256 "$(sha256_file "$time_binary")" \
      --argjson solver_exit "$solver_exit" --argjson recorder_exit "$recorder_exit" \
      --argjson verifier_exit "$verifier_exit" \
      --argjson run "$run_json" --argjson verification "$verification_json" \
      --argjson verification_consistent "$verification_consistent" \
      --argjson solver_answer_verified "$solver_answer_verified" \
      --argjson formula_timeout_seconds "$formula_timeout_seconds" \
      --argjson solver_outer_timeout_seconds "$solver_outer_timeout_seconds" \
      --argjson address_space_bytes "$address_space_bytes" \
      --slurpfile receipt "$query_receipt" \
      --slurpfile generation "$generation_resource" \
      --slurpfile repeat "$repeat_resource" \
      --slurpfile solver_resources "$solver_resource" \
      --slurpfile recorder_resources "$recorder_resource" \
      --slurpfile verifier_resources "$verifier_resource" \
      --slurpfile counters "$counter_status" \
      '{schema:"prime31.kummer-pair-qfff-execution/v1",source_commit:$source_commit,
        execution_commit:$execution_commit,
        base_size:$base_size,arm:$arm,target_kind:$target_kind,target_index:$target_index,
        status:$status,disposition:$disposition,preflight_sha256:$preflight_sha256,
        formula:{sha256:$formula_sha256,blake3:$formula_blake3,bytes:$formula_bytes,
          deterministic_repeat_equal:true,receipt_sha256:$query_receipt_sha256},
        setup:$receipt[0].statistics,formula_setup_resources:$generation[0],
        determinism_repeat_resources:$repeat[0],
        solver:{exit_status:$solver_exit,command_sha256:$solver_command_sha256,
          stdout_sha256:$solver_stdout_sha256,stderr_sha256:$solver_stderr_sha256,
          statistics_sha256:$solver_statistics_sha256,resources:$solver_resources[0],
          counter_availability:$counters[0]},
        recorder:{exit_status:$recorder_exit,resources:$recorder_resources[0]},
        independent_verifier:{exit_status:$verifier_exit,resources:$verifier_resources[0],
          evidence_consistent:$verification_consistent,solver_answer_verified:$solver_answer_verified},
        candidate_run:$run,verification:$verification,
        binaries:{candidate_sha256:$candidate_binary_sha256,verifier_sha256:$verifier_binary_sha256,
          cvc5_sha256:$cvc5_binary_sha256,gnu_time_sha256:$time_binary_sha256},
        limits:{formula_wall_seconds:$formula_timeout_seconds,solver_internal_milliseconds:60000,
          solver_outer_wall_seconds:$solver_outer_timeout_seconds,address_space_bytes:$address_space_bytes,
          resource_step_cap:100000000,threads:1,retries:0},
        expected_label_consumed_by_solver:false,
        forbidden_counters_all_zero:($receipt[0].statistics.forbidden | [.[]] | all(. == 0)),
        custody:"git-only",checkpoint_s3_admitted:false,pcc:"unverified"}' >"$summary"
    printf '%s\n' "$summary"
    ;;
  *) usage ;;
esac
