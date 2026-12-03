#!/usr/bin/env bash
# Amendment 2: stage the pod bundle from run 1's scratch S (read-only), verifying every shipped
# file against run 1's RAW.sha256 and every binary against runs/build.log.
# Usage: S=<run-1 scratch> OUT=<bundle.tar.gz> bash package.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); runs="$here/../runs"
: "${S:?}" "${OUT:?}"
st=$(mktemp -d); trap 'rm -rf "$st"' EXIT
mkdir -p "$st/work/bin" "$st/work/out" "$st/work/targets/p1009"
for b in l1c1_cost_frozen fresh-scaling-gen l1c1_analyze; do
  h=$(sha256sum < "$S/bin/$b" | cut -c1-64); grep -q "$h .*/$b\$" "$runs/build.log" || { echo "binary $b not in build.log"; exit 3; }
  cp "$S/bin/$b" "$st/work/bin/"; echo "$h  bin/$b" >> "$st/work/bin.sha256"
done
cat "$runs"/RAW.sha256.part* > "$st/raw.sha256"
(cd "$S" && grep -E '  (out/t[0-9]{4}/|targets/p1009/public-[0-9]{4}/public\.json$)' "$st/raw.sha256" | sha256sum -c --quiet) || { echo "run-1 scratch differs from RAW.sha256"; exit 4; }
while read -r i; do
  id=$(printf %04d "$i")
  cp -r "$S/out/t$id" "$st/work/out/"; mkdir -p "$st/work/targets/p1009/public-$id"; cp "$S/targets/p1009/public-$id/public.json" "$st/work/targets/p1009/public-$id/"
  grep -E "  (out/t$id/|targets/p1009/public-$id/public\.json$)" "$st/raw.sha256" >> "$st/work/inputs.sha256"
done < "$S/out/measured.txt"
cp "$S/out/measured.txt" "$runs/nonce.txt" "$runs/aa.tsv" "$st/work/"
cp "$runs/controls.kv" "$st/work/controls.run1.kv"; cp "$here/pod-wall.sh" "$st/work/"
tar -C "$st" -czf "$OUT" work
sha256sum "$OUT"
