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
printf '%s\n' '{"source_points":1536,"admitted_relations":7,"actual_KM_checks":7,"transported_P192_checks":7,"rank_gain":0,"new_projected_columns":14,"efficiency_gate":false,"controls":16}' > "$out"
printf '%s\n' 'STAGES {"stages":[1,2,3,4,5,6]}' >&2
EOF
cat > "$bundle/bin/checker" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' '{"tangent_source_checks":1536,"tangent_relation_checks":7,"producer_KM_checks_bound":7,"rank_gain":0,"new_projected_columns":14,"public_composition_checks":4,"corruption_controls":15}'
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
  '{schema:"p192.tangent-relations-build/v1",source_revision:$revision,scientific_run_executed:false,
    binary_sha256:{producer:$producer,checker:$checker,"timed-exec":$timer}}' > "$bundle/build-info.json"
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
build_sha=$(sha256sum "$bundle/build-info.json" | cut -d' ' -f1)
PATH="$tmp/fakebin:$PATH" P192_TANGENT_BUNDLE_DIR="$bundle" P192_TANGENT_OUTPUT_DIR="$output" \
  ISOLAB_RESULTS_URI=s3://isolab-results-104186811093-us-east-2/runs/test/pod/ \
  "$here/run" "$revision" "$build_sha" > "$tmp/run.stdout"
grep -q 'accepted=false' "$tmp/run.stdout"
jq -e '.accepted==false' "$output/acceptance.json" >/dev/null
jq -e '.scientific_run_completed==true and .positive_gate_accepted==false' "$output/job-exit.json" >/dev/null
(cd "$output" && sha256sum -c SHA256SUMS >/dev/null)
"$here/verify-artifacts" "$bundle" "$output" "$revision" "$tmp/verification"
jq -e '.positive_gate_accepted==false and .payload_hashes_verified==true
  and .independent_checker_byte_identical==true' "$tmp/verification/verification.json" >/dev/null
echo 'P-192 tangent fixed-run contract OK'
