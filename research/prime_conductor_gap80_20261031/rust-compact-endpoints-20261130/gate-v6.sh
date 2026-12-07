#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
out=${1:?fresh output};test ! -e "$out";test -z "$(git status --porcelain)"
branch=$(git branch --show-current);head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1);test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype |conductor-wide-target-[^/]+/release/conductor-wide-endpoint-bench |compact-point-target-[^/]+/release/conductor-compact-point-bench |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench )' >/dev/null;then echo 'Numerical job active' >&2;exit 2;fi
sha256sum -c "$study/source.sha256"
sha256sum -c "$study/source-v2.sha256"
sha256sum -c "$study/source-v3.sha256"
sha256sum -c "$study/source-v4.sha256"
sha256sum -c "$study/source-v5.sha256"
sha256sum -c "$study/source-v6.sha256"
sha256sum -c research/prime_conductor_gap80_20261031/rust-compact-point-20261130/qualified-point-v2.sha256
sha256sum -c research/prime_conductor_gap80_20261031/rust-wide-endpoint-20261130/qualified-wide.sha256
mkdir -p "$out"
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt";lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
