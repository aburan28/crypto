#!/usr/bin/env bash
# Run the unchanged builder on each of the 27 census kernels with label "degenerate" (val = 0), one process per
# kernel so that a crash of one cannot hide another; stdout, stderr and the exit code are kept verbatim.
# Usage: ./degenerate_arm.sh OUTDIR     (writes OUTDIR/degenerate/k{NN}/ ; independent of the main run's files)
set -uo pipefail
cd "$(dirname "$0")"
OUT="${1:?usage: degenerate_arm.sh OUTDIR}"
REPO="${REPO:-/home/user/crypto}"
BIN="$PWD/target/release/quartic-codomain"
EXPECT_BIN=33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1
got="$(sha256sum "$BIN" | cut -d' ' -f1)"
if [ "$got" != "$EXPECT_BIN" ]; then echo "binary sha256 $got != frozen $EXPECT_BIN; aborting"; exit 3; fi
D="$OUT/degenerate"
mkdir -p "$D"
python3 -I - sample_full/degenerate.json "$D" <<'PY'
import json, sys
m = json.load(open(sys.argv[1]))
ks = m["kernels"]
assert len(ks) == 27 and m["n"] == 27
for i, k in enumerate(ks):
    body = '{"seed":20261272,"kernels":[\n{"p":%d,"label":"%s","census_row":%d,"curve":%d,"L":%d}\n]}\n' % (k["p"], k["label"], k["census_row"], k["curve"], k["L"])
    open("%s/m%02d.json" % (sys.argv[2], i), "w").write(body)
print("wrote", len(ks), "single-kernel manifests")
PY
run_one() {
  i="$1"; D="$2"; BIN="$3"; REPO="$4"
  d="$D/k$i"; mkdir -p "$d"
  "$BIN" run --repo "$REPO" --sample "$D/m$i.json" --outdir "$d" --threads 1 > "$d/stdout.txt" 2> "$d/stderr.txt"
  echo "$?" > "$d/exit_code.txt"
}
export -f run_one
seq -f '%02g' 0 26 | xargs -P 4 -I{} bash -c 'run_one "$@"' _ {} "$D" "$BIN" "$REPO"
echo "degenerate arm finished $(date -u +%FT%TZ)" > "$D/DONE"
ls "$D" | head -40
