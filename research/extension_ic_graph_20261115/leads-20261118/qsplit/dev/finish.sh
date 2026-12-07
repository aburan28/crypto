#!/usr/bin/env bash
# qsplit write-up staging (dev, not frozen). Reads the finished qsplit run scratch READ-ONLY and writes the
# qsplit/runs/ file set (same layout as fqkara/runs/) into a staging dir, never into the repo.
# Usage: [QS=<qs-run>] [STAGE=<empty or absent dir>] [PARTIAL=1] bash finish.sh
# PARTIAL=1 allows an unfinished run (no analysis.json/controls.kv): output is labelled PARTIAL, for testing only.
set -euo pipefail
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
QS=${QS:-$SP/qs-run}; OUTD=${OUTD:-$SP/wf-qsplit}; STAGE=${STAGE:-$OUTD/runs-staged}; PARTIAL=${PARTIAL:-0}
mkdir -p "$OUTD"; case "$STAGE$OUTD" in /home/user/crypto*) echo "refusing to write into the repo" >&2; exit 2;; esac
L=/home/user/crypto/research/extension_ic_graph_20261115/leads-20261118
die() { echo "FINISH-STOP: $*" >&2; exit 1; }
[ -e "$STAGE" ] && [ -n "$(ls -A "$STAGE")" ] && die "STAGE $STAGE not empty"
mkdir -p "$STAGE"
[ -e "$QS/log/stop.txt" ] && die "runner stopped: $(cat "$QS/log/stop.txt")"
prog=$(cut -d' ' -f1 "$QS/log/progress.txt")
NR=$(grep -c . "$QS/out/results.tsv")
if [ "$PARTIAL" != 1 ]; then
  [ "$prog" = 128 ] && [ "$NR" = 128 ] || die "run not finished (progress $prog, rows $NR)"
  for f in analysis.json controls.kv; do [ -s "$QS/out/$f" ] || die "missing out/$f"; done
  pgrep -f "qsplit_prepare|fqkara_prepare" >/dev/null && die "a prepare process is still running"
  [ "$(cat "$QS/out/controls.kv")" = $'pc0=pass\npc1=pass\nidentity=pass\nrank=pass' ] || die "controls.kv not all pass"
else
  echo "PARTIAL test: progress $prog, rows $NR" | tee "$STAGE/PARTIAL-DO-NOT-USE"
fi
# 1. copied files (byte copies)
cp "$QS/out/results.tsv" "$STAGE/results.tsv"
[ "$PARTIAL" = 1 ] || cp "$QS/out/analysis.json" "$QS/out/controls.kv" "$STAGE/"
cp "$QS/log/build.out" "$QS/log/sources.check" "$STAGE/"
grep -vq ': OK$' "$STAGE/sources.check" && die "sources.check has a non-OK line"
[ "$(grep -c ': OK$' "$STAGE/sources.check")" = "$(grep -c . "$L/qsplit/SOURCES.sha256")" ] || die "sources.check count != SOURCES.sha256 lines"
# 2. run-1 input list digest (must equal the fqkara/quadtab/divlead runs' value)
(cd "$QS/log" && sha256sum raw1.sha256) > "$STAGE/raw1.sha256.sha256"
cmp -s "$STAGE/raw1.sha256.sha256" "$L/fqkara/runs/raw1.sha256.sha256" || die "raw1.sha256 digest differs from fqkara's"
# 3. RAW list: every file under out/ and log/ except the copied run-1 list, C-sorted, split at 60000 bytes
(cd "$QS" && find out log -type f ! -path log/raw1.sha256 -print0 | LC_ALL=C sort -z | xargs -0 sha256sum) > "$STAGE/RAW.sha256"
(cd "$STAGE" && split -b 60000 -d -a 2 RAW.sha256 RAW.sha256.part && sha256sum RAW.sha256 > RAW.sha256.sha256)
[ "$(cd "$STAGE" && cat RAW.sha256.part* | sha256sum | cut -c1-64)" = "$(cut -c1-64 "$STAGE/RAW.sha256.sha256")" ] || die "parts do not reassemble"
rm "$STAGE/RAW.sha256"
# 4. structural rechecks on results.tsv (the runner already enforced these; recheck independently)
python3 -I - "$STAGE/results.tsv" "$L/fqkara/runs/results.tsv" "$QS/measured.txt" "$PARTIAL" <<'PY'
import sys
res, fk, meas, partial = sys.argv[1:]
R = [l.rstrip("\n").split("\t") for l in open(res) if l.strip()]
F = {r[0]: r for r in (l.rstrip("\n").split("\t") for l in open(fk) if l.strip())}
M = [l.strip() for l in open(meas) if l.strip()]
assert [r[0] for r in R] == M[:len(R)], "results order != measured.txt"
for r in R:
    assert len(r) == 14, r[0]
    assert r[1:4] == F[r[0]][6:9], f"arm A != fqkara arm B on {r[0]}"
    assert r[11] == F[r[0]][11], f"public sha differs on {r[0]}"
    assert r[12] == r[13], f"linear algebra differs on {r[0]}"
    assert r[3] != "" and int(r[6]) > 0
print(f"results.tsv recheck ok: {len(R)} rows, arm A == fqkara arm B (rel/front/descent), LA_A == LA_B on every row")
PY
# 5. re-run the frozen analyze.py on the staged results and compare to the runner's analysis.json
if [ "$PARTIAL" != 1 ]; then
  python3 -I "$L/qsplit/analyze.py" "$STAGE/results.tsv" "$L/l1c1-cost/runs/targets.tsv" "$L/relroots/runs/results.tsv" "$OUTD/analysis.recheck.json"
  cmp -s "$OUTD/analysis.recheck.json" "$STAGE/analysis.json" && echo "analysis.json reproduced byte-identically" || die "analysis.json not reproduced"
fi
# 6. post hoc end-to-end composition (kept OUTSIDE the staged runs/ set; numbers go into README)
python3 -I "$HERE/compose_e2e.py" "$STAGE/results.tsv" "$L/e2e-l1c1/compose.per-target.json" "$OUTD/compose.qsplit.json" $([ "$PARTIAL" = 1 ] && echo --allow-partial)
# 7. size guard (< 64 KiB per file) and listing
for f in "$STAGE"/*; do [ "$(stat -c %s "$f")" -lt 65536 ] || die "$f >= 64 KiB"; done
ls -la "$STAGE"
[ "$PARTIAL" = 1 ] || python3 -I "$HERE/fill_readme.py" "$HERE/README.draft.md" "$STAGE/analysis.json" "$OUTD/compose.qsplit.json" "$STAGE/build.out" "$OUTD/README.filled.md"
echo "done: staged in $STAGE"
