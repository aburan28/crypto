#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 OUTPUT_DIRECTORY" >&2
  exit 2
fi

output_directory=$1
build_directory=$(mktemp -d /tmp/btms-toolchain-rebuild.XXXXXX)
trap 'rm -rf "$build_directory"' EXIT

git clone --quiet https://github.com/arminbiere/cadical.git "$build_directory/cadical"
git -C "$build_directory/cadical" checkout --quiet 6b3d70b9ce00ecbce3f829bab76d185f0e92618c
(
  cd "$build_directory/cadical"
  ./configure -O3
  make -j4 cadical
)

git clone --quiet https://github.com/marijnheule/drat-trim.git "$build_directory/drat-trim"
git -C "$build_directory/drat-trim" checkout --quiet 2e3b2dc0ecf938addbd779d42877b6ed69d9a985
gcc -D_GNU_SOURCE "$build_directory/drat-trim/drat-trim.c" -std=c99 -O2 \
  -o "$build_directory/drat-trim/drat-trim"

mkdir -p "$output_directory"
install -m 0755 "$build_directory/cadical/build/cadical" "$output_directory/cadical"
install -m 0755 "$build_directory/drat-trim/drat-trim" "$output_directory/drat-trim"
sha256sum "$output_directory/cadical" "$output_directory/drat-trim"
