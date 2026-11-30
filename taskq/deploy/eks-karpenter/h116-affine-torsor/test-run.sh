#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bundle" "$tmp/output"

printf 'protocol\n' > "$tmp/bundle/protocol.md"
printf 'source\n' > "$tmp/bundle/h116_affine_torsor_conjugacy.rs"
printf '{}\n' > "$tmp/bundle/launch.json"
printf 'gate\n' > "$tmp/bundle/source-gate.md"
cat > "$tmp/mock-binary" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
if [[ "$1" == --selftest ]]; then echo 'selftest pass'; exit 0; fi
[[ "$1" == --run && $# == 2 ]]
printf '%s\n' '{"schema":"h116-affine-torsor-conjugacy-result/v1","protocol_id":"H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001","modulus":4,"invertible_matrices":96,"affine_elements":1536,"class_size_checksum":1536,"collided_signatures":1}' > "$2"
echo 'census pass' >&2
EOF
chmod +x "$tmp/mock-binary"
revision=84a34d439f752977d376a0f5bade906f7254b552
binary_sha=$(sha256sum "$tmp/mock-binary" | cut -d' ' -f1)
protocol_sha=$(sha256sum "$tmp/bundle/protocol.md" | cut -d' ' -f1)
source_sha=$(sha256sum "$tmp/bundle/h116_affine_torsor_conjugacy.rs" | cut -d' ' -f1)
jq -n --arg revision "$revision" --arg binary "$binary_sha" \
  '{schema:"h116.affine-torsor-build/v1",source_revision:$revision,binary_sha256:$binary}' \
  > "$tmp/bundle/build-info.json"

H116_BINARY="$tmp/mock-binary" H116_BUNDLE_DIR="$tmp/bundle" H116_OUTPUT_DIR="$tmp/output" \
  "$here/run" "$revision" "$protocol_sha" "$source_sha" "$binary_sha" > "$tmp/run.stdout"
grep -qx 'verdict=SUCCESSOR_SURVIVES' "$tmp/run.stdout"
cmp "$tmp/output/result.json" "$tmp/output/result-replay.json"
(cd "$tmp/output" && sha256sum -c SHA256SUMS >/dev/null)
jq -e '.replay_byte_identical and .verdict=="SUCCESSOR_SURVIVES"' "$tmp/output/run.json" >/dev/null
echo 'H116 affine-torsor run contract OK'
