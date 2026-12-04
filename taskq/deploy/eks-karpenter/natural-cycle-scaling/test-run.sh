#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT
bundle="$root/bundle"
output="$root/output"
failure_output="$root/failure-output"
bin="$root/bin"
mkdir -p "$bundle" "$bin"

cat > "$bin/capture" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
[[ ${FAIL_SEED:-} != "$3" ]] || exit 42
printf '{"seed":"0x%s","configured_query_count":%s,"executed_query_count":%s}\n' "$3" "$1" "$1"
SH
cat > "$bin/verify" <<'SH'
#!/usr/bin/env bash
printf '{"schema":"ic-natural-cycle-capture-verification/v1","status":"pass","queries":3,"probe_ledgers_recomputed":3}\n'
SH
cat > "$bin/analyze" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
seed=$(jq -r .seed "$1")
jq -n --arg seed "$seed" '{schema:"ic-natural-cycle-scaling-trial/v1",input:{seed:$seed,configured_query_count:3,executed_query_count:3},k_results:{"42":{},"84":{},"126":{},"168":{}}}' > "$2"
SH
chmod +x "$bin"/*
printf 'protocol\n' > "$bundle/PROTOCOL.md"
jq -n '{schema:"ic-natural-cycle-scaling.seed-manifest/v1",query_count:3,k_values:[42,84,126,168],replicates:[{id:0,seed_hex:"0000000000000001"},{id:1,seed_hex:"0000000000000002"}]}' > "$bundle/seed-manifest.json"
revision=0123456789abcdef0123456789abcdef01234567
protocol=$(sha256sum "$bundle/PROTOCOL.md" | cut -d' ' -f1)
seeds=$(sha256sum "$bundle/seed-manifest.json" | cut -d' ' -f1)
jq -n --arg revision "$revision" --arg protocol "$protocol" --arg seeds "$seeds" \
  --arg capture "$(sha256sum "$bin/capture"|cut -d' ' -f1)" \
  --arg analyze "$(sha256sum "$bin/analyze"|cut -d' ' -f1)" \
  --arg verify "$(sha256sum "$bin/verify"|cut -d' ' -f1)" \
  '{schema:"ic-natural-cycle-scaling-build/v1",source_revision:$revision,
    protocol_sha256:$protocol,seed_manifest_sha256:$seeds,capture_sha256:$capture,
    analyzer_sha256:$analyze,verifier_sha256:$verify}' > "$bundle/build-info.json"
build=$(sha256sum "$bundle/build-info.json" | cut -d' ' -f1)
NATURAL_CYCLE_BUNDLE_DIR="$bundle" ISOLAB_RESULTS_DIR="$output" \
NATURAL_CYCLE_CAPTURE="$bin/capture" NATURAL_CYCLE_ANALYZE="$bin/analyze" NATURAL_CYCLE_VERIFY="$bin/verify" \
  "$here/run" "$revision" "$build" "$protocol" "$seeds" 2 3
test "$(find "$output/captures" -type f | wc -l)" = 2
test "$(find "$output/analyses" -type f | wc -l)" = 2
test "$(find "$output/verifications" -type f | wc -l)" = 2
(cd "$output" && sha256sum -c SHA256SUMS)
jq -e '.replicates==2 and .queries_per_replicate==3 and .retries==0
  and .per_replicate_vcpu==1 and .per_replicate_memory_gib==2
  and .per_replicate_deadline_seconds==1800 and .failed_replicates==[]
  and .captures_complete==true and .independent_replays_complete==true' \
  "$output/run.json" >/dev/null

set +e
FAIL_SEED=0000000000000001 NATURAL_CYCLE_BUNDLE_DIR="$bundle" \
ISOLAB_RESULTS_DIR="$failure_output" NATURAL_CYCLE_CAPTURE="$bin/capture" \
NATURAL_CYCLE_ANALYZE="$bin/analyze" NATURAL_CYCLE_VERIFY="$bin/verify" \
  "$here/run" "$revision" "$build" "$protocol" "$seeds" 2 3
failure_status=$?
set -e
test "$failure_status" = 1
test -f "$failure_output/failure.json"
test -f "$failure_output/analyses/01.json"
jq -e '.failed_replicates==["00"] and .captures_complete==false
  and .independent_replays_complete==false and .analyses_complete==false' \
  "$failure_output/run.json" >/dev/null
(cd "$failure_output" && sha256sum -c SHA256SUMS)
