#!/usr/bin/env bash
set -euo pipefail

repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/rootfind_50x_20261204
runner=research/ic_gpu_measure_20261112/rp_gpu.sh
pod=rootfind50-p31
bundle=$(mktemp -d)
protocol="$study/protocol-v2.json"

cleanup() {
  bash "$runner" delete "$pod" >/dev/null 2>&1 || true
  rm -rf "$bundle"
}
trap cleanup EXIT

mkdir -p "$bundle/rootfind50"
instrument=$(python3 - "$protocol" <<'PY'
import json, sys
p = json.load(open(sys.argv[1]))
commits = {arm["instrument"]["commit"] for arm in p["arms"]}
if len(commits) != 1 or None in commits:
    raise SystemExit("protocol does not pin exactly one instrument commit")
print(commits.pop())
PY
)
git cat-file -e "$instrument^{commit}"
printf '%s\n' "$instrument" > "$bundle/rootfind50/REV"
git archive "$instrument" | gzip -n > "$bundle/rootfind50/source.tgz"
cp "$study/job.sh" "$bundle/rootfind50/"
tar -C "$bundle" -czf "$bundle/rootfind50.tgz" rootfind50

RP_CUDA='' timeout 300 bash "$runner" create "$pod" 'NVIDIA A100 80GB PCIe' \
  nvidia/cuda:12.8.1-devel-ubuntu24.04 50
timeout 900 bash "$runner" wait "$pod"
sleep 30
timeout 900 bash "$runner" put "$pod" "$bundle/rootfind50.tgz" rootfind50.tgz

exec_id=$(bash "$runner" exec "$pod" \
  'cd /work && tar xzf rootfind50.tgz && nohup bash rootfind50/job.sh > /work/job.out 2>&1 &' \
  | python3 -c 'import json,sys; print(json.load(sys.stdin)["id"])')
printf 'remote_exec_id=%s\n' "$exec_id"
for _ in $(seq 1 180); do
  progress=$(bash "$runner" exec "$pod" \
    'cat /work/out_rootfind50/progress.log 2>/dev/null || true' \
    | python3 -c 'import json,sys; print(json.load(sys.stdin)["id"])')
  sleep 3
  bash "$runner" log "$pod" "$progress" | tee "$bundle/progress.log"
  grep -q '\] done\|ABORT' "$bundle/progress.log" && break
  sleep 27
done
grep -q '\] done' "$bundle/progress.log"
mkdir -p "$study/raw"
timeout 900 bash "$runner" get "$pod" out_rootfind50.tgz "$study/raw/out_rootfind50.tgz"
timeout 60 bash "$runner" get "$pod" out_rootfind50.tgz.sha256 \
  "$study/raw/out_rootfind50.tgz.sha256"
test "$(sha256sum "$study/raw/out_rootfind50.tgz" | cut -d' ' -f1)" = \
  "$(cut -d' ' -f1 "$study/raw/out_rootfind50.tgz.sha256")"
