#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bundle=$tmp/bundle output=$tmp/output
mkdir -p "$bundle/bin" "$bundle/input/evidence"
printf '{}\n' > "$bundle/PROTOCOL.md"
printf '{}\n' > "$bundle/CAPACITY.md"
printf '{}\n' > "$bundle/source.sha256"
for name in backmap.json accepted-result.json conic-result.json; do printf '{}\n' > "$bundle/input/$name"; done
printf '{}\n' > "$bundle/input/evidence/p192-d7-kernel3-plane-quartic.json"
cat > "$bundle/bin/producer" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
out=${!#}
printf '%s\n' '{"source_points":1536,"degree_drop_or_infinity":0,"ordinary_split":760,"ordinary_irreducible":768,"ordinary_double":0,"flex_linear":8,"hyperflex":0,"admitted_relations":768,"distinct_degree2_places":768,"actual_KM_checks":768,"transported_P192_checks":768,"rank_gain":0,"efficiency_gate":false,"stage_count":6,"controls":10}' > "$out"
clock=1
[[ "$out" == *result-replay.json ]] && clock=2
printf 'STAGES {"stages":[{"name":"inputs_map_and_prefix_validation","wall_us":%d,"cpu_us":%d},{"name":"complete_classification_and_place_construction","wall_us":%d,"cpu_us":%d},{"name":"actual_KM_degree2_checks","wall_us":%d,"cpu_us":%d},{"name":"extension_map_trace_and_P192_checks","wall_us":%d,"cpu_us":%d},{"name":"place_target_and_combined_elimination","wall_us":%d,"cpu_us":%d},{"name":"mutation_and_exception_controls","wall_us":%d,"cpu_us":%d}]}\n' \
  "$clock" "$clock" "$clock" "$clock" "$clock" "$clock" \
  "$clock" "$clock" "$clock" "$clock" "$clock" "$clock" >&2
EOF
cat > "$bundle/bin/checker" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' '{"source_checks":1536,"degree2_relation_checks":768,"conjugate_map_checks":1536,"producer_KM_checks_bound":768,"rank_gain":0,"corruption_controls":6}'
EOF
cat > "$bundle/bin/timed-exec" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
cost=$1 limit=$2; shift 2
set +e
"$@"
status=$?
set -e
printf '{"command":[],"wall_seconds":0.1,"user_seconds":0.1,"system_seconds":0,"max_rss_kib":1,"selected_cpu":0,"limit_seconds":%s,"timed_out":false,"signal":0,"exit_code":%s}\n' "$limit" "$status" > "$cost"
exit "$status"
EOF
chmod +x "$bundle/bin/"*
revision=0123456789abcdef0123456789abcdef01234567
jq -n --arg revision "$revision" \
  --arg producer "$(sha256sum "$bundle/bin/producer" | cut -d' ' -f1)" \
  --arg checker "$(sha256sum "$bundle/bin/checker" | cut -d' ' -f1)" \
  --arg timer "$(sha256sum "$bundle/bin/timed-exec" | cut -d' ' -f1)" \
  '{schema:"p192.degree2-closed-places-build/v1",source_revision:$revision,scientific_run_executed:false,
    binary_sha256:{producer:$producer,checker:$checker,"timed-exec":$timer}}' > "$bundle/build-info.json"
(
  cd "$bundle"
  # shellcheck disable=SC2094 # The redirection target is explicitly excluded.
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
build_sha=$(sha256sum "$bundle/build-info.json" | cut -d' ' -f1)
PATH="$tmp/fakebin:$PATH" P192_DEGREE2_BUNDLE_DIR="$bundle" P192_DEGREE2_OUTPUT_DIR="$output" \
  ISOLAB_RESULTS_URI=s3://isolab-results-104186811093-us-east-2/runs/test/pod/ \
  "$here/run" "$revision" "$build_sha" > "$tmp/run.stdout"
grep -q 'accepted=false' "$tmp/run.stdout"
jq -e '.accepted==false' "$output/acceptance.json" >/dev/null
jq -e '.scientific_run_completed==true and .positive_gate_accepted==false' "$output/job-exit.json" >/dev/null
jq -e '.stages[0].wall_us==1' "$output/producer-stages.json" >/dev/null
jq -e '.stages[0].wall_us==2' "$output/deterministic-replay-stages.json" >/dev/null
(cd "$output" && sha256sum -c SHA256SUMS >/dev/null)
"$here/verify-artifacts" "$bundle" "$output" "$revision" "$tmp/verification"
jq -e '.positive_gate_accepted==false and .payload_hashes_verified==true
  and .independent_checker_byte_identical==true' "$tmp/verification/verification.json" >/dev/null
echo 'P-192 degree-two closed-place fixed-run contract OK'
