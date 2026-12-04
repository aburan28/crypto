#!/usr/bin/env bash
set -euo pipefail

work=/work/rootfind50
out=/work/out_rootfind50
mkdir -p "$out"

log() {
  printf '[%s] %s\n' "$(date -u +%H:%M:%S)" "$*" | tee -a "$out/progress.log"
}

pack() {
  tar -C /work -czf /work/out_rootfind50.tgz out_rootfind50
  sha256sum /work/out_rootfind50.tgz > /work/out_rootfind50.tgz.sha256
}

trap 'pack' EXIT
cp "$work/REV" "$out/REV"
sha256sum "$work/source.tgz" > "$out/source.sha256"
nvidia-smi -q > "$out/nvidia-smi-q.txt"
nvcc --version > "$out/nvcc.txt"
lscpu > "$out/lscpu.txt"
nproc > "$out/nproc.txt"
{
  cat /sys/fs/cgroup/cpu.max 2>/dev/null || true
  cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us 2>/dev/null || true
  cat /sys/fs/cgroup/cpu/cpu.cfs_period_us 2>/dev/null || true
} > "$out/cgroup-cpu.txt"

log "unpack exact pushed source"
mkdir -p "$work/src"
tar -C "$work/src" -xzf "$work/source.tgz"
cd "$work/src"
test "$(git rev-parse HEAD 2>/dev/null || cat "$work/REV")" = "$(cat "$work/REV")" || true

if ! command -v cargo >/dev/null; then
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs \
    | sh -s -- -y --profile minimal --default-toolchain 1.98.0
fi
export PATH="$HOME/.cargo/bin:$PATH"
rustc --version --verbose > "$out/rustc.txt"
cargo --version > "$out/cargo.txt"

log "build ecbench and CUDA worker"
cargo build --locked --release --bin ecbench > "$out/build-ecbench.log" 2>&1
compute_cap=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -1 | tr -d .)
arch="sm_${compute_cap}"
make -C gpu/rootfind clean > /dev/null 2>&1 || true
make -C gpu/rootfind test > "$out/test-worker.log" 2>&1
make -C gpu/rootfind -j4 serve-cuda ARCH="$arch" > "$out/build-worker.log" 2>&1
cp gpu/rootfind/rootfind_serve_cuda target/release/
sha256sum target/release/ecbench target/release/rootfind_serve_cuda \
  > "$out/binaries.sha256"

socket="$work/rootfind_serve.sock"
rm -f "$socket"
start_ns=$(date +%s%N)
RF_SERVE_TIMING=1 target/release/rootfind_serve_cuda --daemon "$socket" \
  2> "$out/daemon.log" &
daemon_pid=$!
for _ in $(seq 1 3000); do
  grep -q listening "$out/daemon.log" 2>/dev/null && break
  kill -0 "$daemon_pid" 2>/dev/null || {
    log "ABORT: CUDA daemon exited before readiness"
    exit 1
  }
  sleep 0.01
done
end_ns=$(date +%s%N)
printf '{"daemon_start_ns":%s}\n' "$((end_ns - start_ns))" > "$out/daemon-start.json"
grep -q 'cuda: ' "$out/daemon.log" || {
  log "ABORT: daemon did not select CUDA"
  exit 1
}
export ICX_ROOTFIND_SOCKET="$socket"

spec=research/rootfind_50x_20261204/p31-gpu-50x.json
target/release/ecbench plan --spec "$spec" --json > "$out/plan.json"
log "run frozen p31 panel"
target/release/ecbench run --spec "$spec" --out "$out/session" --cpus none --allow-busy \
  > "$out/run.log" 2>&1
target/release/ecbench verify --dir "$out/session" --replay-all --exit-code \
  --out "$out/audit.json" > "$out/audit.log" 2>&1
target/release/ecbench table --dir "$out/session" > "$out/table.md"
target/release/ecbench compare --dir "$out/session" --a legacy-mitm --b gpu-batch-v1 \
  > "$out/compare-primary.txt"
target/release/ecbench compare --dir "$out/session" --a legacy-mitm --b legacy-mitm-aa \
  > "$out/compare-legacy-aa.txt"
target/release/ecbench compare --dir "$out/session" --a gpu-batch-v1 --b gpu-batch-v1-aa \
  > "$out/compare-gpu-aa.txt"
kill "$daemon_pid"
wait "$daemon_pid" 2>/dev/null || true
log "done"
