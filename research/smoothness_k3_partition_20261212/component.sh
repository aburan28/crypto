#!/usr/bin/env bash
# Use the complete support table and four signed witnesses from replay.sh.
set -euo pipefail
export LC_ALL=C
here=$PWD
base=$(cd "${1:?pass a replay export directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$base" && sha256sum --quiet -c "$here/EXPORTS.sha256" && sha256sum --quiet -c "$here/records/signed.sha256")
(cd "$base/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test component.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" component.rs -o "$tmp/component"
(cd "$base" && "$tmp/component") | tee "$tmp/log"
cmp "$tmp/log" records/component.txt
