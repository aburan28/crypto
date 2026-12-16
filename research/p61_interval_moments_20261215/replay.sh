#!/usr/bin/env bash
# Only rational bounds and proof checking. Run from a source checkout or export.
set -euo pipefail
cd "$(dirname "$0")"
fresh=()
case "$#:${1-}" in
    0:) ;;
    1:--fresh) fresh=(--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum -c sources.sha256
prev=../p61_interval_expectation_20261215
cmp lean-toolchain "$prev/lean-toolchain"
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp "$prev"/Interval.lean Moments.lean lean-toolchain "$d"
(
    cd "$d"
    export LEAN_PATH="$d"
    lean -j1 -DwarningAsError=true -o Interval.olean Interval.lean >base.log
    cmp base.log "$src/$prev/axioms.log"
    cat >Probe.lean <<'PROBE'
import Interval

#check Rat.mul_le_mul_of_nonneg_right
#check Rat.le_of_mul_le_mul_left
#check Rat.div_mul_cancel
#check Rat.natCast_add
#check IntervalEnergy.addBounds
#check Cold.energyScale
#check Cold.Match.cons
#check IntervalClip.clipping
#check Rat.pow_succ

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
open Cold
#check total
#check Rat.le_of_mul_le_mul_right
#check Rat.div_mul_cancel
#check IntervalEnergy.addBounds
example {u v z : Rat} (vp : 0 < v) (h : u ≤ z * v) : u/v ≤ z := by
  apply Rat.le_of_mul_le_mul_right _ vp
  rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp vp).2.symm]
  exact h
example : total [(-1:Rat)] id / total [(-1:Rat)] (fun _ => 1) ≤ (-1:Rat) :=
  by decide +kernel
PROBE
    lean -j1 -DwarningAsError=true Probe.lean >probe.log
    lean -j1 -DwarningAsError=true -o Moments.olean Moments.lean >axioms.log
    cmp axioms.log "$src/axioms.log"
    lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Moments >all.log
    sed -n '/^ok    /,$p' all.log >audit.log
    cmp audit.log "$src/audit.log"
    tail -1 audit.log
    leanchecker -v "${fresh[@]}" Moments
)
for name in moments ratios; do
    for mode in optimized checked; do
        flags=(-O3)
        if [[ $mode == checked ]]; then
            flags=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
        fi
        g++ -std=c++20 -Wall -Wextra -Werror "${flags[@]}" "$name.cpp" \
            -lgmpxx -lgmp -o "$d/$name"
        cp "$d/$name" "$d/run"
        chmod 500 "$d/run"
        sha256sum "$d/run" >"$d/before"
        (ulimit -c 0; ulimit -v 524288; timeout 60 "$d/run") >"$d/$name.csv"
        sha256sum --quiet -c "$d/before"
        cmp "$d/$name" "$d/run"
        cmp "$name.csv" "$d/$name.csv"
        rm "$d/run"
        echo "$name $mode matched"
    done
done

# String comparisons keep fractions exact. Each program computes its own weights.
awk -F, '
    NF != 2 || $2 == "" || seen[FILENAME,$1]++ { exit 1 }
    NR == FNR { m[$1]="=" $2; next }
    { r[$1]="=" $2 }
    END {
        if (!("acceptance_lower" in r) ||
            m["legendre_B"] != r["chi_B"] ||
            m["legendre_sum_1_to_420"] != r["L"] ||
            m["mean_lower_from_trace"] != r["m"] ||
            m["second_moment_upper"] != r["V"] ||
            m["mean_error_upper"] != r["e"] ||
            m["extremal_trace_weight_minus16"] != r["accept_mass_f404"] ||
            m["extremal_trace_weight_26"] != r["accept_mass_f446"] ||
            m["extremal_trace_weight_28"] != r["accept_mass_f448"] ||
            m["minimum_noncontact_gap"] != r["accept_min_strict_gap"] ||
            m["acceptance_lower_trace"] != r["acceptance_lower"] ||
            m["lift_tests_upper_refined"] != r["lift_tests_upper"] ||
            m["retry_multiplier_pinned"] != r["retry"]) exit 1
    }
' "$d/moments.csv" "$d/ratios.csv"
echo "Twelve exact comparisons between the two ledgers passed."
