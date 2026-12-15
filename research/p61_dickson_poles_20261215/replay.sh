#!/usr/bin/env bash
# Fixed public field weights and tiny abstract cyclic examples. No query input.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cat <<'GOLD' | sha256sum -c -
925fb43ca9b2f905c14eda697d5a9afe27a7c767bc43e4bbbbfc2af945558314  ../p61_dickson_m7_20261127/p61_audit.rs
f4ae59167a49fa8840f97d700fcc64ae81762d68806a8462a9553aedf0fba9c0  ../p61_dickson_multiplicity_20261215/quadratic.cpp
d034e3493e0121b20de76eb09e1053aa865a0fc6fb0696c746ba9f4ebedb2b3c  ../p61_dickson_multiplicity_20261215/bounds.csv
375664b7874b98d5d40cd9312da06ec1eecd7fe155009e987b38fddcbd0583a2  ../p61_dickson_buckets_20261215/toy.csv
GOLD
sed '/^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$work/torus.rs"
cat weights.rs >> "$work/torus.rs"
sed '/^U tangent(/,/^std::string digest(/{ /^std::string digest(/!d; }; /^void summarize(/,$d' ../p61_dickson_multiplicity_20261215/quadratic.cpp > "$work/roots.cpp"
cat weights.cpp >> "$work/roots.cpp"
for mode in optimized checked; do
    rust=(--edition=2021 -D warnings -C overflow-checks=yes)
    cpp=(-std=c++20 -O2 -Wall -Wextra -Werror)
    if [[ "$mode" == optimized ]]; then
        rust+=(-O)
    else
        rust+=(-C opt-level=1 -C debug-assertions=yes)
        cpp+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${rust[@]}" -A dead-code "$work/torus.rs" -o "$work/torus"
    g++ "${cpp[@]}" "$work/roots.cpp" -lcrypto -o "$work/roots"
    rustc "${rust[@]}" toy.rs -o "$work/toy"
    rustc "${rust[@]}" ledger.rs -o "$work/ledger"
    g++ "${cpp[@]}" audit.cpp -lgmpxx -lgmp -o "$work/audit"
    for unit in torus roots toy ledger audit; do
        args=()
        dest=$unit
        if [[ "$unit" == ledger ]]; then args=("$work/charge.csv"); fi
        if [[ "$unit" == torus || "$unit" == roots ]]; then dest=weights; fi
        (ulimit -v 2097152; timeout 180 "$work/$unit" "${args[@]}") > "$work/$unit.csv"
        cmp "$work/$unit.csv" "$dest.csv"
        if [[ "$unit" == ledger ]]; then cmp "$work/charge.csv" charge.csv; fi
        echo "$mode $unit matched"
    done
done
