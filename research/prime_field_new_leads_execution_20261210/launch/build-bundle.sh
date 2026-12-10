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
for binary in sgsecant prime-field-new-leads-execution; do
  readelf -h "$output/$binary" | grep -q 'Advanced Micro Devices X86-64'
  if readelf -l "$output/$binary" | grep -q INTERP; then
    echo "$binary must be statically linked" >&2
    exit 2
  fi
done
install -m644 "$source_dir/$study/launch/config.json" "$output/config.json"
install -m644 "$source_dir/$study/launch/run.sh" "$output/prime-lead-run"
install -m644 "$source_dir/$study/PROTOCOL.md" "$output/PROTOCOL.md"
install -m644 "$source_dir/$study/seed-manifest.json" "$output/seed-manifest.json"
install -m644 "$source_dir/$study/derived-seeds.jsonl" "$output/derived-seeds.jsonl"
sgsecant_sha=$(sha256sum "$output/sgsecant" | cut -d' ' -f1)
lead_sha=$(sha256sum "$output/prime-field-new-leads-execution" | cut -d' ' -f1)
protocol_sha=$(sha256sum "$output/PROTOCOL.md" | cut -d' ' -f1)
config_sha=$(sha256sum "$output/config.json" | cut -d' ' -f1)
jq -n --arg revision "$revision" --arg sgsecant "$sgsecant_sha" --arg lead "$lead_sha" \
  --arg protocol "$protocol_sha" --arg config "$config_sha" \
  --arg built "$(date -u +%FT%TZ)" --arg rustc "$(rustc +1.99.1 -Vv)" \
  '{source_revision:$revision,sgsecant_sha256:$sgsecant,lead_binary_sha256:$lead,
    protocol_sha256:$protocol,config_sha256:$config,built_at:$built,
    architecture:"linux/amd64",target:"x86_64-unknown-linux-musl",
    rustflags:"-C target-cpu=x86-64",rustc:$rustc}' > "$output/build-info.json"
