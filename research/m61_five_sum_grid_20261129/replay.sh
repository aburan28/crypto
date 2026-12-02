#!/usr/bin/env bash
set -euo pipefail

replay_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
replay_tmp=$(mktemp -d)
trap 'rm -rf "$replay_tmp"' EXIT

if [[ -x /workspace/.cargo/bin/rustc ]]; then
    export RUSTUP_HOME=/workspace/.rustup
    export CARGO_HOME=/workspace/.cargo
    rustc_bin=/workspace/.cargo/bin/rustc
else
    rustc_bin=rustc
fi

for stem in \
    additive_difference_quartic_toy \
    additive_difference_support_m61 \
    m61_interval_full_fx_batch \
    interval_full_fx_five_support \
    m61_interval_leaveout_sparse_shift \
    m61_static_grid_witness_toy \
    m61_selected_shift_grid_20 \
    m61_orbit_gap_locator \
    m61_orbit_quartic_half \
    mersenne_carry_free_ordinate_gate
do
    python3 "$replay_dir/$stem.py" | diff -u "$replay_dir/$stem.out" -
done

"$rustc_bin" --edition=2021 -C opt-level=3 -C debug-assertions=on \
    "$replay_dir/additive_difference_quartic_toy.rs" -o "$replay_tmp/pair_toy"
"$replay_tmp/pair_toy" | diff -u "$replay_dir/additive_difference_quartic_toy_rs.out" -

"$rustc_bin" --edition=2021 -C opt-level=3 -C debug-assertions=on \
    "$replay_dir/m61_orbit_rows.rs" -o "$replay_tmp/orbit_rows"
"$replay_tmp/orbit_rows" | diff -u "$replay_dir/m61_orbit_rows.out" -

echo 'M61 five-sum grid controls: replay passed'
