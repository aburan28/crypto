#!/usr/bin/env bash
set -uo pipefail
umask 0077
[[ $# == 8 ]] || { echo 'usage: run_queue.sh BATCH CHECKER INPUT_DIR CONFIG SEED NEW_OUTPUT LIMIT_SECONDS GROUP_WRAPPER' >&2; exit 1; }
batch=$1; checker=$2; inputs=$3; config=$4; seed=$5; output=$6; limit=$7; wrapper=$8
[[ "$limit" =~ ^[0-9]+$ && "$limit" -ge 3750 ]] || exit 1
mkdir -m 700 -- "$output" || exit 1
declare -A input_hashes
while read -r digest filename; do
  [[ "$digest" =~ ^[0-9a-f]{64}$ && "$filename" =~ ^C[0-9]+-G[0-9]+\.json$ ]] || exit 3
  input_hashes["$filename"]=$digest
done < "$inputs/FILES.sha256"
[[ ${#input_hashes[@]} == 460 ]] || exit 3
runtime=${batch%/*}
(cd "$runtime" && sha256sum -c BINARIES.sha256) > "$output/runtime-start-check.stdout" 2> "$output/runtime-start-check.stderr" || exit 3
queue_started=$(date +%s)
printf 'utc\tgroup\twrapper_exit\n' > "$output/queue-events.tsv"
planned=460; attempted=0; completed_groups=0; unsuccessful_groups=0
for ((curve=0;curve<46;curve++)); do
  for ((generator=0;generator<10;generator++)); do
    now=$(date +%s)
    if (( now-queue_started > limit-3750 )); then
      printf 'planned=%s\nattempted=%s\ncompleted_groups=%s\nunsuccessful_groups=%s\nstatus=total_budget_censored\n' "$planned" "$attempted" "$completed_groups" "$unsuccessful_groups" > "$output/queue-summary.txt"
      exit 2
    fi
    name=C$curve-G$generator
    actual=$(sha256sum -- "$inputs/$name.json")
    [[ ${actual%% *} == "${input_hashes[$name.json]}" ]] || exit 3
    (cd "$runtime" && sha256sum -c BINARIES.sha256) > "$output/$name.runtime-check.stdout" 2> "$output/$name.runtime-check.stderr" || exit 3
    bash "$wrapper" "$batch" "$checker" "$inputs/$name.json" "$config" "$seed" "$output" "$name"
    status=$?
    attempted=$((attempted+1))
    if [[ "$status" == 0 ]]; then completed_groups=$((completed_groups+1)); else unsuccessful_groups=$((unsuccessful_groups+1)); fi
    printf '%s\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$name" "$status" >> "$output/queue-events.tsv"
  done
done
printf 'planned=%s\nattempted=%s\ncompleted_groups=%s\nunsuccessful_groups=%s\nstatus=queue_finished\n' "$planned" "$attempted" "$completed_groups" "$unsuccessful_groups" > "$output/queue-summary.txt"
[[ "$unsuccessful_groups" == 0 ]] || exit 2
