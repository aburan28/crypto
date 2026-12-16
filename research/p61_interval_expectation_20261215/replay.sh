#!/usr/bin/env bash
# No point inputs or sampling. Run inside the extracted source tree.
set -euo pipefail
cd "$(dirname "$0")"
fresh=()
case "$#:${1-}" in
    0:) ;;
    1:--fresh) fresh=(--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum -c sources.sha256
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
cp Interval.lean lean-toolchain "$d"
(
    cd "$d"
    export LEAN_PATH="$d"
    lean -j1 -DwarningAsError=true -o Interval.olean Interval.lean >axioms.log
    cmp axioms.log "$src/axioms.log"
    cat >Assembly.lean <<'PROBE'
import Interval
#check Nat.log2_lt
#check Nat.mul_div_le
#check Rat.add_le_add_right
#check Rat.mul_le_mul_of_nonneg_left
#check List.sum_cons
example (k c j : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ b : Cold.Book, ∀ r : Rat, Cold.Inputs b h r c j (((L+1 : Nat) : Rat)^k) →
      ∃ upper : Nat, Cold.work b ≤ (upper : Rat) ∧ upper^3 ≤ K*p :=
  Cold.uniform k c j
example (k c j : Nat) :
    ∃ K : Nat, ∀ b : Cold.Book,
      Cold.Inputs b 420 2305843010027268529 c j ((62:Rat)^k) →
      ∃ upper : Nat, Cold.work b ≤ (upper : Rat) ∧ upper^3 ≤ K*(2^61-1) := by
  obtain ⟨K,w⟩ := Cold.uniform k c j
  exact ⟨K, fun b => w 420 (2^61-1) 61 (by decide) IntervalLength.p61.1
    (by decide) b 2305843010027268529⟩
PROBE
    lean -j1 -DwarningAsError=true Assembly.lean
    lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Interval >all.log
    sed -n '/^ok    /,$p' all.log >audit.log
    cmp audit.log "$src/audit.log"
    tail -1 audit.log
    leanchecker -v "${fresh[@]}" Interval
)
for mode in optimized checked; do
    flags=(-O3)
    if [[ $mode == checked ]]; then
        flags=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    g++ -std=c++20 -Wall -Wextra -Werror "${flags[@]}" ledger.cpp \
        -lgmpxx -lgmp -o "$d/ledger"
    cp "$d/ledger" "$d/run"
    chmod 500 "$d/run"
    sha256sum "$d/run" >"$d/before"
    (ulimit -c 0; ulimit -v 524288; timeout 60 "$d/run") >"$d/charges.csv"
    sha256sum --quiet -c "$d/before"
    cmp "$d/ledger" "$d/run"
    cmp charges.csv "$d/charges.csv"
    rm "$d/run"
    echo "$mode ledger matched"
done
