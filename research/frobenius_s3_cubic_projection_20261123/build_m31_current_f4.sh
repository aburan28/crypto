#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_root=$(cd "$study_dir/../.." && pwd)
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
target_dir=${CARGO_TARGET_DIR:-$repo_root/target}
mkdir -p "$target_dir"
field_path=$target_dir/m31-field.rs

git -C "$repo_root" cat-file blob 88b86018a694340bdc36be007a37b6a3b3debf50 > "$build_dir/upstream.rs"
python3 - "$build_dir/upstream.rs" "$field_path" <<'PY'
from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text()
field_start = source.index('/// `F_p` arithmetic')
field_end = source.index('    /// `S₃(u, v, X)` as coefficients', field_start)
resultant_start = source.index('/// Sylvester resultant of')
resultant_end = source.index('/// A dense polynomial in', resultant_start)
Path(sys.argv[2]).write_text(
    source[field_start:field_end] + '}\n' + source[resultant_start:resultant_end]
)
PY

S3_PRIME_FIELD="$field_path" "${CARGO:-cargo}" build --release --locked \
    --manifest-path "$study_dir/native-current-f4-bench/Cargo.toml"

if [[ ${S3_BUILD_ONLY:-0} != 1 ]]; then
    "$target_dir/release/m31-current-f4-matched" "$@"
fi
