#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test ! -e "$s/raw/final-guards.exit"
for name in ENTRY_SOURCE CALLER_WORKERS PRECALL_INPUTS PRECALL_WORKERS; do
  sha256sum -c "$s/$name.sha256" > "$s/raw/final-$name.stdout"
done
printf '0\n' > "$s/raw/final-guards.exit"
