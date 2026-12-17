#!/usr/bin/env bash
# Run from the repository root. The optional mode needs the pinned Git object.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -f "$tmp/check" "$tmp/check.rs" "$tmp/subject.rs"; rmdir "$tmp"' EXIT
cp docs/genus2-theta-audit/check.rs "$tmp/check.rs"
flags=()
case "${1:-}" in
    "") ;;
    --pinned)
        ref=73986fd421dc1842bd47dc67cf3a747c3ae3dd8b
        git show "$ref:src/cryptanalysis/genus2_theta_obstruction.rs" > "$tmp/subject.rs"
        test "$(git hash-object "$tmp/subject.rs")" = eac82c9d59acd1d00bbc91c2f93f85874801f08e
        flags+=(--cfg pinned)
        ;;
    *) echo "Usage: bash check.sh [--pinned]" >&2; exit 2 ;;
esac
rustc --edition=2021 --test "${flags[@]}" "$tmp/check.rs" -o "$tmp/check"
"$tmp/check" --nocapture
