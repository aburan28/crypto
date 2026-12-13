#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
workflow=$(realpath "$here/../../../../.github/workflows/primefield-ic-kernel-incidence.yml")
bash -n "$here/build-bundle" "$here/publish-image" "$here/run" "$here/verify-artifacts"
grep -Fq 'rustup toolchain install 1.100.0 --profile minimal --component clippy' "$workflow"
grep -Fq '"$study/SOURCE_REFREEZE_19.json" "$study/SOURCE_REFREEZE_20.json" "$output/"' \
  "$here/build-bundle"
grep -Fq '"$bundle/SOURCE_REFREEZE_19.json" "$bundle/SOURCE_REFREEZE_20.json"' "$here/run"

upstream_ac_init='AC_INIT([msolve], [0.11.0], [ederc@example.invalid])'
parsed_msolve_version=$(printf '%s\n' "$upstream_ac_init" | sed -n \
  's/^AC_INIT(\[msolve\],[[:space:]]*\[\([^]]*\)\].*/\1/p')
[[ $parsed_msolve_version == 0.11.0 ]]
grep -Fq "'s/^AC_INIT(\[msolve\],[[:space:]]*\[\([^]]*\)\].*/\1/p' configure.ac" \
  "$here/build-bundle"

line_of() {
  local pattern=$1
  grep -n -m1 -F "$pattern" "$here/run" | cut -d: -f1
}
toy_a=$(line_of 'run_solver toy toy-A false')
toy_b=$(line_of 'run_solver toy toy-B false')
candidate_a=$(line_of 'run_solver candidate candidate-A true')
random_a=$(line_of 'run_solver random random-A true')
random_b=$(line_of 'run_solver random random-B true')
candidate_b=$(line_of 'run_solver candidate candidate-B true')
verifier_a=$(line_of 'run_census candidate verifier-A')
verifier_b=$(line_of 'run_census random verifier-B')
(( toy_a < toy_b && toy_b < candidate_a && candidate_a < random_a \
  && random_a < random_b && random_b < candidate_b \
  && candidate_b < verifier_a && verifier_a < verifier_b ))

grep -Fq 'timeout --signal=TERM --kill-after=15s 900 prlimit --as=4294967296' "$here/run"
grep -Fq '"$msolve" -t 1 -v 2' "$here/run"
grep -Fq 'kubernetes_requested_cpu:4' "$here/run"
grep -Fq 'kubernetes_requested_memory:"8Gi"' "$here/run"
grep -Fq 'job_seconds:7200,retries:0,solver_threads:1' "$here/run"
for mutation in protocol-id curve target-sign affine-coefficient random-support chart-entry \
  bilinear-coefficient field-equation parametrization-coordinate rank witness counter \
  predecessor-digest decision; do
  grep -Fq "$mutation" "$here/run"
  grep -Fq "$mutation" "$here/verify-artifacts"
done
grep -Fq 'mutation_rejections:14' "$here/verify-artifacts"
grep -Fq 'timing_claim:false,subexponential_claim:false' "$here/verify-artifacts"
grep -Fq -- '--status censored --summary "$summary"' "$workflow"
grep -Fq -- '--s3-uri "$uri"' "$workflow"
grep -Fq 'upload "$record" --all' "$workflow"
grep -Fq 'sha256/$raw_sha/protocol019-payload.tar.gz' "$workflow"
grep -Fq 'test -z "$(git status --porcelain --untracked-files=no)"' "$workflow"
grep -Fq 'protocol019-build.transport.sha256' "$workflow"
grep -Fq 'Retain failed build diagnostics' "$workflow"
grep -Fq 'protocol019-build-failure-${{ github.run_id }}-${{ github.run_attempt }}' "$workflow"
grep -Fq 'tail -n 200 "$log"' "$workflow"
grep -Fq 'test -L "$RUNNER_TEMP/protocol019-build/lib/libflint.so.24"' "$workflow"
grep -Fq 'Require a qualified off-worker verification' "$workflow"
grep -Fq 'submitted-identity.json' "$workflow"
grep -Fq '.job_name==$job and .job_uid==$uid' "$workflow"
grep -Fq 'if length==1 then .[0].uid else error("expected exactly one zero-exit pod") end' "$workflow"
grep -Fq 'poll_deadline=$(( $(date +%s) + 4800 ))' "$workflow"
grep -Fq 'fetch-depth: 0' "$workflow"
grep -Fq 'git merge-base --is-ancestor "$SOURCE_REVISION" origin/main' "$workflow"
grep -Fq 'and .source_revision==$revision and .job_name==$job and .pod_uid==$pod' "$here/verify-artifacts"
grep -Fq 'cmp "$directory/mutation-audit.json" "$replay"' "$here/verify-artifacts"
grep -Fq 'audit-custody "$directory/FROZEN_INPUTS.json" "$replay"' "$here/verify-artifacts"
grep -Fq '"$verifier" audit random' "$here/verify-artifacts"
grep -Fq '"$verifier" audit candidate' "$here/verify-artifacts"
grep -Fq 'cmp "$bundle/source.sha256" "$artifacts/source.sha256"' "$here/verify-artifacts"
grep -Fq 'for refreeze in 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20' "$here/verify-artifacts"
grep -Fq 'completed solver projection differs from independent exhaustive graph census' \
  "$here/../../../../research/primefield_ic_kernel_incidence_20261210/native/verifier/src/main.rs"
grep -Fq '.projected_triples==$census[0].graph_members' "$here/verify-artifacts"
grep -Fq 'solver_census_sets_verified:true' "$here/verify-artifacts"
grep -Fq '.solver_census_sets_verified==true' "$workflow"
grep -Fq 'independent exhaustive census invalidates the experiment' \
  "$here/../../../../research/primefield_ic_kernel_incidence_20261210/native/verifier/src/main.rs"
grep -Fq '.decision=="CENSUS_PASS" and .rank_below_target==[]' "$here/verify-artifacts"
grep -Fq 'successful_arm_processes_verified:true' "$here/verify-artifacts"
grep -Fq 'artifact_manifest_complete:true' "$here/verify-artifacts"
grep -Fq '.successful_arm_processes_verified==true' "$workflow"
grep -Fq '.artifact_manifest_complete==true' "$workflow"
grep -Fq 'Refresh AWS credentials for terminal custody' "$workflow"
grep -Fq 'protocol019-terminal-${{ github.run_id }}' "$workflow"
grep -Fq 'cmp control/.github/workflows/primefield-ic-kernel-incidence.yml' "$workflow"
grep -Fq 'verify-artifacts test-contract.sh Dockerfile RESUME.md' "$workflow"
grep -Fq 'job_name:$job,pod_uid:$pod' "$here/run"
fixture_uri=s3://isolab-results-104186811093-us-east-2/runs/gh-123-1-ic-kernel-019/aaaaaaaa-bbbb-4ccc-8ddd-eeeeeeeeeeee/
[[ "$fixture_uri" =~ ^s3://isolab-results-104186811093-us-east-2/runs/([a-z0-9]([-a-z0-9]*[a-z0-9])?)/([a-f0-9-]{36})/$ ]]
[[ ${BASH_REMATCH[1]} == gh-123-1-ic-kernel-019 ]]
[[ ${BASH_REMATCH[3]} == aaaaaaaa-bbbb-4ccc-8ddd-eeeeeeeeeeee ]]
publish_line=$(grep -n -m1 'publish-image \\' "$workflow" | cut -d: -f1)
record_line=$(grep -n -m1 'benchrec.py --root checkpoint-source run "$record"' "$workflow" | cut -d: -f1)
(( record_line < publish_line ))
if grep -Fq 'status=measured' "$workflow"; then
  echo 'symbolic custody workflow must not create a measured benchmark record' >&2
  exit 1
fi
echo 'Protocol 019 EKS custody contract OK'
