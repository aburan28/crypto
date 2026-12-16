#!/usr/bin/env bash
# Runs every (instance, method) of PROTOCOL.md as one process, one thread,
# 20-minute wall limit, through `exp compute`. Raw JSON lines go to runs/.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
binary=${1:?usage: run.sh PINNED_BINARY [INSTANCE...]}
# With no instance list the sweep is sequential; with one instance it runs that
# instance's methods, so several single-thread processes can run side by side.
out=$root/research/prime_field_tensor_decomposition_oracle_20261214/runs
mkdir -p "$out"
export RAYON_NUM_THREADS=1
TC=/home/adamburan/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin
cpu=${TENSOR_CPU:-8}   # inside the experiments CPU pool (4-31,36-63), never 0-3/32-35
cpu=${cpu%%[-,]*}
[[ -s "$out/binary.sha256" ]] || sha256sum "$binary" > "$out/binary.sha256"
[[ -s "$out/HOST.txt" ]] || { uname -r; grep -m1 'model name' /proc/cpuinfo; nproc; } > "$out/HOST.txt"
shift
instances=("$@")
[[ ${#instances[@]} -gt 0 ]] || instances=(F2 L4 L4o L8 L8o L16 L16o M3L4 M3L4o M3L8 M3L8o)
run() { # run NAME METHOD [extra args...]
  local name=$1 method=$2
  shift 2
  if [[ -e "$out/$name.json" ]]; then return 0; fi
  exp compute --name "tensor-decomp-$name" -- timeout -s TERM -k 5s 1200s taskset -c "$cpu" "$binary" --instance "$instance" --method "$method" "$@" > "$out/$name.json" 2> "$out/$name.stderr" || echo "$name exit $?" >> "$out/exits.txt"
}
[[ -s "$out/selftest.json" ]] || exp compute --name tensor-decomp-selftest -- taskset -c "$cpu" "$binary" --selftest > "$out/selftest.json" 2> "$out/selftest.stderr"
[[ -s "$out/inputs.jsonl" ]] || exp compute --name tensor-decomp-list -- taskset -c "$cpu" "$binary" --list > "$out/inputs.jsonl" 2> "$out/inputs.stderr"
for instance in "${instances[@]}"; do
  run "$instance.brute" brute
  run "$instance.gb" gb
  run "$instance.w2" w2
  if [[ $instance != M3* ]]; then
    run "$instance.t1" t1
    run "$instance.w1" w1
  fi
  for rank in 16 20; do
    [[ $rank == 20 && $instance != F2 && $instance != L4 ]] && continue
    if [[ $instance != M3* ]]; then
      run "$instance.w1r$rank" w1 --rank "$rank"
    fi
    run "$instance.w2r$rank" w2 --rank "$rank"
  done
  run "$instance.t2" t2
done
