#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
stage=${1:?completed endpoint stage};label=${2:?fresh analysis label}
[[ "$stage" =~ ^[a-zA-Z0-9_-]+$ && "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
source_out="/workspace/recovery-tools/compact-endpoint-runs/$stage"
test "$(cat "$source_out/exit")" = 0
out="/workspace/recovery-tools/compact-endpoint-runs/analysis-$label";test ! -e "$out"
test -z "$(git status --porcelain)"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench )' >/dev/null;then echo 'Numerical job active' >&2;exit 2;fi
sha256sum -c "$study/analysis-source.sha256"
sha256sum -c "$study/analysis-runner.sha256"
branch=$(git branch --show-current);head=$(git rev-parse HEAD);remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1);test "$head" = "$remote"
mkdir "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
printf 'source=%s\nremote=%s\nbranch=%s\ninput_stage=%s\n' "$head" "$remote" "$branch" "$stage" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
sha256sum "$source_out/native/records.jsonl" "$source_out/native/completed.json" "$source_out/endpoint-check.stdout" "$source_out/compact-check.stdout" > "$out/input.sha256"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH CARGO_HOME=/workspace/recovery-tools/cargo-home CARGO_TARGET_DIR="/workspace/recovery-tools/compact-endpoint-analysis-target-$label"
test ! -e "$CARGO_TARGET_DIR"
rustc --version > "$out/rustc-version.txt";cargo --version > "$out/cargo-version.txt"
ulimit -v 4194304
run_stage(){ local name=$1 seconds=$2;shift 2;printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command";set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e;printf '%s\n' "$status" > "$out/$name.exit";test "$status" = 0; }
run_stage build 120 cargo build --release --locked --offline --manifest-path "$study/analysis/Cargo.toml"
sha256sum "$CARGO_TARGET_DIR/release/conductor-compact-endpoint-analysis" > "$out/binary.sha256"
run_stage analyze 120 "$CARGO_TARGET_DIR/release/conductor-compact-endpoint-analysis" "$source_out" "$out/data"
test ! -s "$out/analyze.stderr"
