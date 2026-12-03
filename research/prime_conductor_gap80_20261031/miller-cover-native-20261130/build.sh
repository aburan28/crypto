#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-cover-native-20261130
label=${1:?fresh build label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/miller-cover-runs/build-$label"
target="/workspace/recovery-tools/miller-cover-target-$label"
test ! -e "$out" && test ! -e "$target"
test -z "$(git status --porcelain)"
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype )' >/dev/null; then
  echo 'A numerical experiment is active; build remains pending.' >&2
  exit 2
fi
mkdir -p "$out"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
sha256sum -c "$study/source.sha256" > "$out/source-check.txt"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
rustc -vV > "$out/rustc.txt"
cargo --version > "$out/cargo.txt"
uname -a > "$out/host.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
ulimit -v 4194304
cmd=(timeout --kill-after=5s 300s cargo build --locked --offline --release --manifest-path "$repo/$study/Cargo.toml" --target-dir "$target")
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" = 0
sha256sum "$target/release/conductor-miller-cover-prototype" > "$out/binary.sha256"
