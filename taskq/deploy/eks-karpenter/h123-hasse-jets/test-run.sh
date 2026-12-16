#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bundle" "$tmp/output"

printf 'protocol\n' > "$tmp/bundle/protocol.md"
printf 'registration\n' > "$tmp/bundle/registration.md"
printf '{}\n' > "$tmp/bundle/source-manifest.json"
printf '{}\n' > "$tmp/bundle/panel.json"
printf '{}\n' > "$tmp/bundle/seeds.json"
printf '{}\n' > "$tmp/bundle/build-info.json"
cat > "$tmp/producer" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
out=$3; mkdir -p "$out"
printf '{"verdict":"SYNTHETIC"}\n' > "$out/result.json"
for f in ledger.tsv calibration.tsv seed-streams.tsv costs.tsv; do printf '%s\n' "$f" > "$out/$f"; done
EOF
cat > "$tmp/verifier" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
[[ ! -f "$3/MUTATED" ]]
echo 'synthetic verifier pass'
EOF
cat > "$tmp/mutator" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
mkdir -p "$3"; cp -R "$1"/. "$3"/; touch "$3/MUTATED"
EOF
chmod +x "$tmp/producer" "$tmp/verifier" "$tmp/mutator"
(cd "$tmp/bundle" && find . -type f ! -name SHA256SUMS -printf '%P\0' | sort -z | xargs -0 sha256sum > SHA256SUMS)
revision=0123456789012345678901234567890123456789
protocol=$(sha256sum "$tmp/bundle/protocol.md" | cut -d' ' -f1)
manifest=$(sha256sum "$tmp/bundle/source-manifest.json" | cut -d' ' -f1)
producer=$(sha256sum "$tmp/producer" | cut -d' ' -f1)
verifier=$(sha256sum "$tmp/verifier" | cut -d' ' -f1)
H123_BUNDLE_DIR="$tmp/bundle" H123_OUTPUT_DIR="$tmp/output" \
  H123_PRODUCER="$tmp/producer" H123_VERIFIER="$tmp/verifier" H123_MUTATOR="$tmp/mutator" \
  "$here/run" "$revision" "$protocol" "$manifest" "$producer" "$verifier" > "$tmp/run.stdout"
grep -qx 'verdict=SYNTHETIC' "$tmp/run.stdout"
jq -e '.replay_byte_identical and .all_mutations_refused and .producer_executions==2 and .verifier_executions==2' \
  "$tmp/output/run.json" >/dev/null
(cd "$tmp/output" && sha256sum -c SHA256SUMS >/dev/null)
echo 'H123 Hasse-jets run contract OK'
