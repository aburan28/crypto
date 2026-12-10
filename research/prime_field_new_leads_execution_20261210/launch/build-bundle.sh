#!/usr/bin/env bash
# Build the exact prime-lead experiment payload without AWS credentials.
set -euo pipefail
[[ $# == 3 ]] || { echo 'Usage: build-bundle.sh SOURCE_DIR COMMIT OUTPUT_DIR' >&2; exit 2; }
source_dir=$(realpath "$1")
revision=$2
[[ "$revision" =~ ^[a-f0-9]{40}$ ]]
mkdir -p "$3"
output=$(realpath "$3")
[[ $(git -C "$source_dir" rev-parse HEAD) == "$revision" ]]
[[ -z $(git -C "$source_dir" status --porcelain --untracked-files=no) ]]
study=research/prime_field_new_leads_execution_20261210
export CARGO_BUILD_JOBS=2
export CARGO_TARGET_DIR="$source_dir/target-prime-lead-execution"
export RUSTFLAGS='-C target-cpu=x86-64'
cargo +1.99.1 build --locked --release \
  --manifest-path "$source_dir/$study/native/Cargo.toml" \
  --target x86_64-unknown-linux-musl --bins
install -m755 "$CARGO_TARGET_DIR/x86_64-unknown-linux-musl/release/sgsecant" "$output/sgsecant"
install -m755 "$CARGO_TARGET_DIR/x86_64-unknown-linux-musl/release/prime-field-new-leads-execution" "$output/prime-field-new-leads-execution"
cargo +1.99.1 build --locked --release --no-default-features \
  --manifest-path "$source_dir/Cargo.toml" \
  --target x86_64-unknown-linux-musl \
  --example prime_lead_gag --example prime_lead_section \
  --example prime_lead_pkm --example prime_lead_transport
for example in prime_lead_gag prime_lead_section prime_lead_pkm prime_lead_transport; do
  install -m755 "$CARGO_TARGET_DIR/x86_64-unknown-linux-musl/release/examples/$example" "$output/$example"
done
"$source_dir/$study/launch/build-msolve.sh" "$output/msolve-build" 3672113ee2c696a2ac9c637636e0f7214f500ba1
install -m755 "$output/msolve-build/msolve" "$output/msolve"
mkdir -p "$output/msolve-runtime"
install -m755 "$output/msolve-build/runtime/"* "$output/msolve-runtime/"
for binary in sgsecant prime-field-new-leads-execution prime_lead_gag prime_lead_section prime_lead_pkm prime_lead_transport; do
  readelf -h "$output/$binary" | grep -q 'Advanced Micro Devices X86-64'
  if readelf -l "$output/$binary" | grep -q INTERP; then
    echo "$binary must be statically linked" >&2
    exit 2
  fi
done
readelf -h "$output/msolve" | grep -q 'Advanced Micro Devices X86-64'
LD_LIBRARY_PATH="$output/msolve-runtime" ldd "$output/msolve" > "$output/msolve-ldd.txt"
if grep -q 'not found' "$output/msolve-ldd.txt"; then
  echo "msolve runtime dependency is missing" >&2
  exit 2
fi
lane=${PRIME_LEAD_LANE:-split-graph-e3}
case "$lane" in
  split-graph-e3) config_source="$source_dir/$study/launch/config.json" ;;
  gag-prime-field) config_source="$source_dir/$study/launch/config-gag.json" ;;
  transport-controls) config_source="$source_dir/$study/launch/config-transport.json" ;;
  special-j-pkm) config_source="$source_dir/$study/launch/config-pkm.json" ;;
  selected-section-s59) config_source="$source_dir/$study/launch/config-section.json" ;;
  *) echo "unsupported PRIME_LEAD_LANE: $lane" >&2; exit 2 ;;
esac
install -m644 "$config_source" "$output/config.json"
install -m644 "$source_dir/$study/launch/run.sh" "$output/prime-lead-run"
install -m644 "$source_dir/$study/PROTOCOL.md" "$output/PROTOCOL.md"
install -m644 "$source_dir/$study/seed-manifest.json" "$output/seed-manifest.json"
install -m644 "$source_dir/$study/derived-seeds.jsonl" "$output/derived-seeds.jsonl"
sgsecant_sha=$(sha256sum "$output/sgsecant" | cut -d' ' -f1)
lead_sha=$(sha256sum "$output/prime-field-new-leads-execution" | cut -d' ' -f1)
gag_sha=$(sha256sum "$output/prime_lead_gag" | cut -d' ' -f1)
section_sha=$(sha256sum "$output/prime_lead_section" | cut -d' ' -f1)
pkm_sha=$(sha256sum "$output/prime_lead_pkm" | cut -d' ' -f1)
transport_sha=$(sha256sum "$output/prime_lead_transport" | cut -d' ' -f1)
msolve_sha=$(sha256sum "$output/msolve" | cut -d' ' -f1)
protocol_sha=$(sha256sum "$output/PROTOCOL.md" | cut -d' ' -f1)
config_sha=$(sha256sum "$output/config.json" | cut -d' ' -f1)
jq -n --arg revision "$revision" --arg sgsecant "$sgsecant_sha" --arg lead "$lead_sha" \
  --arg gag "$gag_sha" --arg section "$section_sha" --arg pkm "$pkm_sha" \
  --arg transport "$transport_sha" --arg msolve "$msolve_sha" \
  --arg protocol "$protocol_sha" --arg config "$config_sha" \
  --arg built "$(date -u +%FT%TZ)" --arg rustc "$(rustc +1.99.1 -Vv)" \
  '{source_revision:$revision,sgsecant_sha256:$sgsecant,lead_binary_sha256:$lead,
    gag_sha256:$gag,section_sha256:$section,pkm_sha256:$pkm,transport_sha256:$transport,
    msolve_sha256:$msolve,msolve_source_revision:"3672113ee2c696a2ac9c637636e0f7214f500ba1",
    protocol_sha256:$protocol,config_sha256:$config,built_at:$built,
    architecture:"linux/amd64",target:"x86_64-unknown-linux-musl",default_features:false,
    rustflags:"-C target-cpu=x86-64",rustc:$rustc}' > "$output/build-info.json"
