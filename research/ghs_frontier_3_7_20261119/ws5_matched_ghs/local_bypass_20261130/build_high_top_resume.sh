#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
revision="1132a0eb649ad49894eb2390a7cfc063af84004b"
evidence="$root/research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130"
crate="$root/research/ghs_frontier_3_7_20261119/ws5_matched_ghs"
rustc_bin="$HOME/.cargo/bin/rustc"
cargo_bin="$HOME/.cargo/bin/cargo"

test -x "$rustc_bin"
test -x "$cargo_bin"
test "$($rustc_bin +1.100.1 --version)" = "rustc 1.100.1 (20ddd0171 2026-11-25)"

build_dir="$(mktemp -d /tmp/ghs-high-top-resume.XXXXXX)"
for path in \
  research/quartic_ghs_strong_rho_20261114/main.rs \
  research/quartic_ghs_strong_rho_20261114/strong_rho.rs \
  research/quartic_n4_20261019/common.rs \
  research/quartic_n4_20261019/ghs.rs \
  research/quartic_n4v2_20261020/rho2.rs \
  src/cryptanalysis/plane_quartic_pic.rs; do
  mkdir -p "$build_dir/$(dirname "$path")"
  git show "$revision:$path" > "$build_dir/$path"
done

test "$(sha256sum "$build_dir/research/quartic_ghs_strong_rho_20261114/main.rs" | awk '{print $1}')" = \
  "26a035b3c4cb6aa7b614bd966fbb9548b1cadc1e6f2cbcaceb12a91225ead134"
test "$(sha256sum "$build_dir/research/quartic_ghs_strong_rho_20261114/strong_rho.rs" | awk '{print $1}')" = \
  "702fdda18367f733f4a9ddc49a2ca1eb83ba15052c688b7f527048f9432934d9"

(
  cd "$build_dir"
  export GHS_SOURCE_REVISION="$revision"
  python3 "$root/tools/isolated_bench.py" busy -- "$rustc_bin" +1.100.1 \
    --edition 2021 -O research/quartic_ghs_strong_rho_20261114/main.rs \
    -o ghs-strong-rho
)
test "$(sha256sum "$build_dir/ghs-strong-rho" | awk '{print $1}')" = \
  "8d22ab667eb76d55bd6e7133ecb969319d61c72a2e2f1acbf64bedf4fd5e4e57"
install -m 755 "$build_dir/ghs-strong-rho" "$evidence/ghs-strong-rho"
"$evidence/ghs-strong-rho" selftest

build_messages="$build_dir/cargo-build.jsonl"
python3 "$root/tools/isolated_bench.py" busy -- "$cargo_bin" +1.100.1 build \
  --release --manifest-path "$crate/Cargo.toml" --bin ghs-local-cell-check \
  --message-format=json-render-diagnostics > "$build_messages"
checker_build="$(jq -r 'select(.reason == "compiler-artifact" and .target.name == "ghs-local-cell-check" and .executable != null) | .executable' "$build_messages" | tail -1)"
test -x "$checker_build"
install -m 755 "$checker_build" "$evidence/ghs-local-cell-check"
test "$(sha256sum "$evidence/ghs-local-cell-check" | awk '{print $1}')" = \
  "578956df21e8738ac3687325eff267851343e400a905d672747518c1a3490e86"
