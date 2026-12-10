#!/bin/sh
# Execute one frozen non-timing prime-lead command payload and upload its records.
set -eu
if [ "$#" -ne 3 ]; then
  echo 'usage: run.sh SOURCE_REVISION PROTOCOL_SHA256 CONFIG_SHA256' >&2
  exit 2
fi
source_revision=$1
protocol_sha256=$2
config_sha256=$3
output=${ISOLAB_OUTPUT_DIR:?}
results_uri=${ISOLAB_RESULTS_URI:?}
export LD_LIBRARY_PATH="/opt/isolab/prime-lead/msolve-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p "$output"
finish() {
  status=$?
  trap - EXIT
  (
    cd "$output"
    rm -f SHA256SUMS
    find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
  )
  if ! aws s3 cp "$output/" "$results_uri" --recursive --only-show-errors; then
    [ "$status" -ne 0 ] && exit "$status"
    exit 91
  fi
  exit "$status"
}
trap finish EXIT
trap 'exit 143' TERM
trap 'exit 130' INT

cp /opt/isolab/prime-lead/build-info.json "$output/build-info.json"
cp /opt/isolab/prime-lead/PROTOCOL.md "$output/PROTOCOL.md"
cp /opt/isolab/prime-lead/config.json "$output/config.json"
cp /opt/isolab/prime-lead/seed-manifest.json "$output/seed-manifest.json"
cp /opt/isolab/prime-lead/derived-seeds.jsonl "$output/derived-seeds.jsonl"
[ "$(sha256sum "$output/PROTOCOL.md" | cut -d' ' -f1)" = "$protocol_sha256" ]
[ "$(sha256sum "$output/config.json" | cut -d' ' -f1)" = "$config_sha256" ]
sgsecant_sha=$(sha256sum /usr/local/bin/sgsecant | cut -d' ' -f1)
lead_sha=$(sha256sum /usr/local/bin/prime-field-new-leads-execution | cut -d' ' -f1)
gag_sha=$(sha256sum /usr/local/bin/prime_lead_gag | cut -d' ' -f1)
section_sha=$(sha256sum /usr/local/bin/prime_lead_section | cut -d' ' -f1)
pkm_sha=$(sha256sum /usr/local/bin/prime_lead_pkm | cut -d' ' -f1)
transport_sha=$(sha256sum /usr/local/bin/prime_lead_transport | cut -d' ' -f1)
msolve_sha=$(sha256sum /usr/local/bin/msolve | cut -d' ' -f1)
jq -e --arg revision "$source_revision" --arg protocol "$protocol_sha256" \
  --arg config "$config_sha256" --arg sgsecant "$sgsecant_sha" --arg lead "$lead_sha" \
  --arg gag "$gag_sha" --arg section "$section_sha" --arg pkm "$pkm_sha" \
  --arg transport "$transport_sha" --arg msolve "$msolve_sha" \
  '.source_revision==$revision and .protocol_sha256==$protocol
    and .config_sha256==$config and .sgsecant_sha256==$sgsecant
    and .lead_binary_sha256==$lead and .gag_sha256==$gag
    and .section_sha256==$section and .pkm_sha256==$pkm
    and .transport_sha256==$transport and .msolve_sha256==$msolve' \
  "$output/build-info.json" >/dev/null
: > "$output/binaries.sha256"
for binary in sgsecant prime-field-new-leads-execution prime_lead_gag prime_lead_section prime_lead_pkm prime_lead_transport msolve; do
  sha256sum "/usr/local/bin/$binary" >> "$output/binaries.sha256"
done
/usr/local/bin/msolve --version > "$output/msolve-version.txt" 2>&1
ldd /usr/local/bin/msolve > "$output/msolve-ldd.txt" 2>&1
lane=$(jq -er .lane "$output/config.json")
case "$lane" in
  split-graph-e3)
    seed=$(jq -er .seed "$output/config.json")
    cells=$(jq -er '.cells | map(join(":")) | join(",")' "$output/config.json")
    instances=$(jq -er .instances "$output/config.json")
    runs=$(jq -er .runs "$output/config.json")
    threads=$(jq -er .threads "$output/config.json")
    /usr/local/bin/sgsecant panel --out "$output/split-panel" --seed "$seed" \
      --cells "$cells" --instances "$instances" --runs "$runs" --threads "$threads" \
      > "$output/split-producer.stdout" 2> "$output/split-producer.stderr"
    jq -e '.integrity_ok == true and .controls_ok == true and .decision.cs3 != null' \
      "$output/split-panel/summary.json" >/dev/null
    ;;
  gag-prime-field)
    /usr/local/bin/prime_lead_gag selftest "$output/gag-selftest" \
      > "$output/gag-selftest.stdout" 2> "$output/gag-selftest.stderr"
    /usr/local/bin/prime_lead_gag run "$output/gag-panel" "$output/derived-seeds.jsonl" \
      > "$output/gag-producer.stdout" 2> "$output/gag-producer.stderr"
    jq -e 'length >= 128 and ([.[] | select(.m == 3)] | length) == 128
      and all(.[]; .cohort != null)' "$output/gag-panel/run-reports.json" >/dev/null
    ;;
  transport-controls)
    /usr/local/bin/prime_lead_transport "$output/transport-report.json" \
      > "$output/transport-producer.stdout" 2> "$output/transport-producer.stderr"
    jq -e '.exact_scalar_transport and .exact_relation_rows and .codomain_holds
      and .kernel_rejected and .noninjective_control_rejected and .wrong_map_rejected' \
      "$output/transport-report.json" >/dev/null
    ;;
  special-j-pkm)
    /usr/local/bin/prime_lead_pkm "$output/pkm-report.json" \
      > "$output/pkm-producer.stdout" 2> "$output/pkm-producer.stderr"
    jq -e '.status == "guards_passed"' "$output/pkm-report.json" >/dev/null
    ;;
  selected-section-s59)
    /usr/local/bin/prime_lead_section "$output/section-small-report.json" \
      > "$output/section-small.stdout" 2> "$output/section-small.stderr"
    /usr/local/bin/prime_lead_section --s59 "$output/derived-seeds.jsonl" \
      "$output/section-s59-report.json" > "$output/section-s59.stdout" 2> "$output/section-s59.stderr"
    jq -e '.fixtures | length == 2 and all(.[]; .guards_passed
      and (.arms["development/selected"].attempts == 64)
      and (.arms["holdout/selected"].attempts == 32))' \
      "$output/section-s59-report.json" >/dev/null
    ;;
  *)
    echo "unsupported frozen lane: $lane" >&2
    exit 2
    ;;
esac
