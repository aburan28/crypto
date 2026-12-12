#!/usr/bin/env bash
# Check only the arithmetic on the previous proof ledger.
set -euo pipefail
here=$PWD
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
ln -s "$(cd "${1:?pass a folded export}" && pwd)" "$d/base"
(cd "$d/base" && sha256sum --quiet -c "$here/../smoothness_k3_folded_20261212/EXPORTS.sha256")
rustc --edition 2021 -O -C overflow-checks=yes compare.rs -o "$d/compare"
(cd "$d" && ./compare --prior)
