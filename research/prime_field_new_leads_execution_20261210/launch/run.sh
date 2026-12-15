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
jq -e --arg revision "$source_revision" --arg protocol "$protocol_sha256" \
  --arg config "$config_sha256" --arg sgsecant "$sgsecant_sha" --arg lead "$lead_sha" \
  '.source_revision==$revision and .protocol_sha256==$protocol
    and .config_sha256==$config and .sgsecant_sha256==$sgsecant
    and .lead_binary_sha256==$lead' "$output/build-info.json" >/dev/null
printf '%s  /usr/local/bin/sgsecant\n%s  /usr/local/bin/prime-field-new-leads-execution\n' \
  "$sgsecant_sha" "$lead_sha" > "$output/binaries.sha256"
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
  *)
    echo "unsupported frozen lane: $lane" >&2
    exit 2
    ;;
esac
