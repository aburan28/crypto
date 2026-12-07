#!/usr/bin/env bash
# Source custody only: no scientific command is executed here.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
version=${1:-v2}
case "$version" in v2) ;; *) printf "unsupported freeze version\n" >&2; exit 2;; esac
manifest=$study/FROZEN_INPUTS.$version.sha256
archive=$study/publication/frozen-executables.$version.tar.gz
test ! -e "$manifest"
test ! -e "$archive"
for name in driver-$version bridge extractor timed_exec; do test -x "$study/build/frozen-$name";done
mkdir -p "$study/publication"
{
 for name in endpoint.cpp timed_exec.cpp build.sh freeze.sh run-local.sh qualify.sh PROTOCOL.md SOURCE.typ SOURCE.pdf flow.dot flow.svg;do printf '%s\n' "$study/$name";done
 for name in driver-$version bridge extractor timed_exec;do printf '%s\n' "$study/build/frozen-$name";done
 printf "%s\n" "$study/build/frozen-extractor.inc"
 printf '%s\n' \
  research/p192_degree311_quadratic_bridge_20261130/bridge.cpp \
  research/p192_degree311_quadratic_bridge_20261130/build.sh \
  research/p192_round72_tail_multipoint_20261130/extractor.cpp \
  research/p192_round72_tail_multipoint_20261130/row_evaluator.inc \
  research/p192_round72_tail_multipoint_20261130/experiments.inc \
  research/p192_round72_tail_multipoint_20261130/build.sh \
  research/p192_fp5_velu_20261129/replay/replay.cpp \
  research/p192_fp5_velu_20261129/runs/local-20261129T1954Z/result.json \
  research/p192_fp5_velu_20261129/basefield/local-20261129-a/result.json \
  research/cm-isogeny-attack-20261107/round54-p192/P192-shift.json \
  /workspace/.p192-replay-deps/nlohmann/json.hpp
 find /workspace/.p192-flint-deps/root/usr/include -type f
 for name in driver-$version bridge extractor timed_exec; do ldd "$study/build/frozen-$name" | awk '/=> \/|^[[:space:]]*\// {for(i=1;i<=NF;i++)if($i ~ /^\//) print $i}';done
} | sort -u > "$study/publication/frozen-paths.$version.txt"
xargs -d '\n' sha256sum < "$study/publication/frozen-paths.$version.txt" > "$manifest"
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -czf "$archive" \
 "$study/build/frozen-driver-$version" "$study/build/frozen-bridge" "$study/build/frozen-extractor" "$study/build/frozen-timed_exec"
sha256sum "$archive" > "$study/publication/ARCHIVE.$version.sha256"
sha256sum -c "$manifest"
