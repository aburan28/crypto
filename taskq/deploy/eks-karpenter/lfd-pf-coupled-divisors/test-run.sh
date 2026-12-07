#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bundle=$tmp/bundle
output=$tmp/output
mkdir -p "$bundle/bin" "$bundle/metadata" "$bundle/instrument"
printf 'rustc 1.99.1 (fixture)\n' > "$tmp/rustc-version.txt"
[[ $(LFD_RUSTC_VERSION_FILE="$tmp/rustc-version.txt" "$here/rustc-shim" --version --verbose) \
  == 'rustc 1.99.1 (fixture)' ]]
metadata=0123456789abcdef0123456789abcdef01234567
instrument=89abcdef0123456789abcdef0123456789abcdef
protocol_sha=$(printf 'b%.0s' {1..64})
cat > "$bundle/metadata/protocol.json" <<EOF
{
  "schema":"experiment.protocol/v1",
  "protocol_id":"lfd-pf-coupled-divisors-pilot-v1",
  "freeze":{"status":"frozen","commit":"$instrument","protocol_sha256":"$protocol_sha","filed_before_affected_data":true},
  "inputs":{"master_seed":5496155506819154993,"target_counts_per_curve":{"natural":8},"slice_retries":3,
    "attempt_budget":{"timeout_ms":250,"max_degree":8,"max_pairs":100000,
      "max_symbolic_monomials":250000,"max_matrix_entries":100000000}}
}
EOF
cp "$here/deployment-amendment.json" "$bundle/metadata/deployment-amendment.json"
cat > "$bundle/bin/lfd-pf-coupled-divisors" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
cmd=${1:-}
shift || true
case "$cmd" in
  inventory)
    printf '%s\n' '{"schema":"lfd-pf-coupled-inventory/v1","curves":[]}'
    ;;
  run)
    out= protocol=
    while (($#)); do
      case "$1" in
        --out) out=$2; shift 2 ;;
        --protocol) protocol=$2; shift 2 ;;
        *) shift ;;
      esac
    done
    binary=$(sha256sum "$0" | cut -d' ' -f1)
    source=$(jq -er .freeze.commit "$protocol")
    protocol_sha=$(jq -er .freeze.protocol_sha256 "$protocol")
    jq -cn --arg source "$source" --arg binary "$binary" --arg protocol "$protocol_sha" \
      '{schema:"lfd-pf-coupled-attempt/v1",provenance:{source_commit:$source,
        binary_sha256:$binary,protocol_sha256:$protocol}}' > "$out"
    [[ ${FAKE_RUN_FAIL:-0} == 0 ]] || exit 42
    ;;
  analyse)
    input= out= admission=
    while (($#)); do
      case "$1" in
        --input) input=$2; shift 2 ;;
        --out) out=$2; shift 2 ;;
        --l2-admission) admission=$2; shift 2 ;;
        *) shift ;;
      esac
    done
    raw=$(sha256sum "$input" | cut -d' ' -f1)
    native=false admission_sha=null
    if [[ -n "$admission" ]]; then
      native=true
      admission_sha=$(sha256sum "$admission" | cut -d' ' -f1)
    fi
    jq -n --arg raw "$raw" --argjson native "$native" --arg admission "$admission_sha" \
      '{schema:"lfd-pf-coupled-summary/v1",raw_sha256:$raw,native_l2_admission:$native,
        l2_admission_receipt_sha256:(if $native then $admission else null end),engineering_gate:"fail"}' > "$out"
    ;;
  verify-raw)
    if [[ ${1:-} == --help ]]; then
      echo 'Usage: verify-raw --input PATH --protocol PATH --out PATH [--l2-admission PATH]'
      exit 0
    fi
    out=
    while (($#)); do
      case "$1" in --out) out=$2; shift 2 ;; *) shift ;; esac
    done
    printf '%s\n' '{"schema":"future-independent-verification/v1","verified":true}' > "$out"
    ;;
  --help)
    printf 'Commands:\n  inventory\n  run\n  analyse\n'
    [[ ${FAKE_VERIFY_RAW:-0} == 0 ]] || printf '  verify-raw\n'
    ;;
  *) exit 2 ;;
esac
EOF
chmod +x "$bundle/bin/lfd-pf-coupled-divisors"
printf '%s\n' '{"schema":"lfd-pf-coupled-inventory/v1","curves":[]}' > "$bundle/inventory.json"
: > "$bundle/metadata-source.sha256"
: > "$bundle/instrument-source.sha256"
printf '%s\n' "$instrument" > "$bundle/instrument/source-commit.txt"
binary_sha=$(sha256sum "$bundle/bin/lfd-pf-coupled-divisors" | cut -d' ' -f1)
protocol_file_sha=$(sha256sum "$bundle/metadata/protocol.json" | cut -d' ' -f1)
amendment_sha=$(sha256sum "$bundle/metadata/deployment-amendment.json" | cut -d' ' -f1)
jq -n --arg metadata "$metadata" --arg instrument "$instrument" --arg protocol "$protocol_sha" \
  --arg protocol_file "$protocol_file_sha" --arg amendment "$amendment_sha" --arg binary "$binary_sha" \
  '{schema:"lfd-pf-coupled-divisors-build/v1",source_repository:"https://github.com/isogeny-labs/crypto",
    metadata_revision:$metadata,instrument_revision:$instrument,protocol_sha256:$protocol,
    protocol_file_sha256:$protocol_file,deployment_amendment_sha256:$amendment,
    binary_sha256:$binary,target:"x86_64-unknown-linux-musl",
    architecture:"linux/amd64",default_features:false,scientific_run_executed:false}' \
  > "$bundle/build-info.json"
(
  cd "$bundle"
  find . -type f ! -name bundle.sha256 -print0 | sort -z | xargs -0 sha256sum > bundle.sha256
)
mkdir "$tmp/fakebin"
cat > "$tmp/fakebin/aws" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
[[ "$1 $2" == 's3 cp' ]]
exit 0
EOF
chmod +x "$tmp/fakebin/aws"
cat > "$tmp/fakebin/time" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
[[ "$1" == -f && "$3" == -o ]]
cost=$4
shift 4
set +e
"$@"
status=$?
set -e
printf '{"wall_seconds":0.01,"user_seconds":0.01,"system_seconds":0,"max_rss_kib":1,"exit_code":%s}\n' \
  "$status" > "$cost"
exit "$status"
EOF
chmod +x "$tmp/fakebin/time"
build_sha=$(sha256sum "$bundle/build-info.json" | cut -d' ' -f1)
PATH="$tmp/fakebin:$PATH" LFD_PF_COUPLED_BUNDLE_DIR="$bundle" LFD_PF_COUPLED_OUTPUT_DIR="$output" \
  LFD_GNU_TIME="$tmp/fakebin/time" \
  ISOLAB_JOB_NAME=contract-test \
  ISOLAB_RESULTS_URI=s3://isolab-results-104186811093-us-east-2/runs/test/pod/ \
  "$here/run" "$metadata" "$build_sha" > "$tmp/run.stdout"
grep -q 'raw_sha256=' "$tmp/run.stdout"
jq -e '.raw_panel_completed==true and .preliminary_analysis_completed==true and .retries==0' \
  "$output/job-exit.json" >/dev/null
jq -e '.selected_scientific_cpu>=0 and .kubernetes_requested_cpu==4
  and .kubernetes_requested_memory=="16Gi" and .kubernetes_instance_type=="m8a.2xlarge"
  and .kubernetes_isolation_profile=="l2" and .job_seconds==1800' "$output/run.json" >/dev/null
jq -e '.measurement_class=="native-l2" and .targets_per_kind==8 and .slice_retries==3' \
  "$output/frozen-run-arguments.json" >/dev/null
(cd "$output" && sha256sum -c SHA256SUMS >/dev/null)

raw_sha=$(sha256sum "$output/panel.raw.jsonl" | cut -d' ' -f1)
admission=$tmp/l2-admission.json
jq -n --arg source "$instrument" --arg protocol "$protocol_sha" --arg binary "$binary_sha" \
  --arg raw "$raw_sha" --arg image "registry.invalid/isolab@sha256:$(printf 'a%.0s' {1..64})" \
  --arg request "$(printf 'c%.0s' {1..64})" --arg manifest "$(printf 'd%.0s' {1..64})" \
  '{schema:"lfd-pf-coupled-l2-admission/v1",admitted:true,isolation_profile:"l2",
    node_pool:"cpu-l2-spot",cpu_isolation:"v6",measurement_toleration:"l2",
    instance_type:"m8a.2xlarge",memory:"16Gi",
    resource_requests_equal_limits:true,cpu:4,retries:0,pod_exit_code:0,
    source_commit:$source,protocol_sha256:$protocol,binary_sha256:$binary,raw_sha256:$raw,
    image_digest:$image,request_sha256:$request,manifest_sha256:$manifest,
    job_uid:"11111111-2222-4333-8444-555555555555",
    pod_uid:"aaaaaaaa-bbbb-4ccc-8ddd-eeeeeeeeeeee"}' > "$admission"
LFD_GNU_TIME="$tmp/fakebin/time" \
  "$here/verify-artifacts" "$bundle" "$output" "$metadata" "$admission" "$tmp/verification"
jq -e '.payload_hashes_verified==true and .raw_provenance_verified==true
  and .l2_admission_verified==true and .verify_raw_hook=="absent"' \
  "$tmp/verification/verification.json" >/dev/null
jq '.cpu=2' "$admission" > "$tmp/tampered-admission.json"
if LFD_GNU_TIME="$tmp/fakebin/time" \
  "$here/verify-artifacts" "$bundle" "$output" "$metadata" "$tmp/tampered-admission.json" \
  "$tmp/rejected-verification" >/dev/null 2>&1; then
  echo 'accepted a tampered two-CPU L2 admission receipt' >&2
  exit 1
fi
jq '.memory="8Gi"' "$admission" > "$tmp/tampered-memory-admission.json"
if LFD_GNU_TIME="$tmp/fakebin/time" \
  "$here/verify-artifacts" "$bundle" "$output" "$metadata" \
  "$tmp/tampered-memory-admission.json" "$tmp/rejected-memory-verification" \
  >/dev/null 2>&1; then
  echo 'accepted a tampered L2 memory admission receipt' >&2
  exit 1
fi
jq '.instance_type="c8a.2xlarge"' "$admission" > "$tmp/tampered-instance-admission.json"
if LFD_GNU_TIME="$tmp/fakebin/time" \
  "$here/verify-artifacts" "$bundle" "$output" "$metadata" \
  "$tmp/tampered-instance-admission.json" "$tmp/rejected-instance-verification" \
  >/dev/null 2>&1; then
  echo 'accepted a tampered L2 instance-type admission receipt' >&2
  exit 1
fi
FAKE_VERIFY_RAW=1 LFD_GNU_TIME="$tmp/fakebin/time" \
  "$here/verify-artifacts" "$bundle" "$output" "$metadata" "$admission" \
  "$tmp/verification-with-hook"
jq -e '.verify_raw_hook=="executed"' "$tmp/verification-with-hook/verification.json" >/dev/null

failed=$tmp/failed-output
set +e
PATH="$tmp/fakebin:$PATH" FAKE_RUN_FAIL=1 LFD_PF_COUPLED_BUNDLE_DIR="$bundle" \
  LFD_PF_COUPLED_OUTPUT_DIR="$failed" LFD_GNU_TIME="$tmp/fakebin/time" \
  ISOLAB_JOB_NAME=contract-failure \
  ISOLAB_RESULTS_URI=s3://isolab-results-104186811093-us-east-2/runs/test/failure/ \
  "$here/run" "$metadata" "$build_sha" > "$tmp/failure.stdout" 2> "$tmp/failure.stderr"
failure_status=$?
set -e
[[ "$failure_status" == 42 ]]
jq -e '.exit_status==42 and .raw_panel_completed==false and .preliminary_analysis_completed==false' \
  "$failed/job-exit.json" >/dev/null
[[ -s "$failed/panel.raw.jsonl" ]]
(cd "$failed" && sha256sum -c SHA256SUMS >/dev/null)
echo 'LFD prime-field coupled-divisor fixed-run contract OK'
