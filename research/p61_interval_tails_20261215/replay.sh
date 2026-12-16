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
cp "$prev"/Interval.lean Tails.lean lean-toolchain "$d"
(
    cd "$d"
    export LEAN_PATH="$d"
    lean -j1 -DwarningAsError=true -o Interval.olean Interval.lean >base.log
    cmp base.log "$src/$prev/axioms.log"
    cat >Probe.lean <<'PROBE'
import Interval
#check Cold.uniform
#check Cold.fromInputs
#check Cold.phases
#check IntervalGrowth.growth
#check Rat.natCast_le_natCast
#check Rat.natCast_nonneg
#check Rat.add_le_add_right
#check List.sum_append
#check List.filter_append
#check Rat.natCast_add
#check Rat.natCast_pow
#check Rat.pow_succ
#check Rat.mul_le_mul_of_nonneg_right
#check Rat.le_of_mul_le_mul_left
#check Rat.inv_pos
#check IntervalEnergy.addBounds

example (k c j : Nat) :
    ∃ K : Nat, ∀ b : Cold.Book,
      Cold.Inputs b 420 2305843010027268529 c j ((62:Rat)^k) →
      ∃ upper : Nat, Cold.work b ≤ (upper : Rat) ∧ upper^3 ≤ K*(2^61-1) := by
  obtain ⟨K,w⟩ := Cold.uniform k c j
  exact ⟨K, fun b => w 420 (2^61-1) 61 (by decide) IntervalLength.p61.1
    (by decide) b 2305843010027268529⟩

example (k c j h L : Nat) (b : Cold.Book) (r : Rat)
    (s : Cold.Inputs b h r c j (((L+1:Nat):Rat)^k)) :
    Cold.work b ≤ ((12*(c*(j+1))*(h+1)^2*(L+1)^k : Nat):Rat) := by
  have a := Cold.phases (Cold.fromInputs s)
  simp only [Rat.natCast_mul, Rat.natCast_add, Rat.natCast_ofNat, Rat.natCast_pow] at *
  rw [Rat.mul_assoc 12, Rat.mul_assoc 12]
  exact a
PROBE
    lean -j1 -DwarningAsError=true Probe.lean >probe.log
    lean -j1 -DwarningAsError=true -o Tails.olean Tails.lean >axioms.log
    cmp axioms.log "$src/axioms.log"
    lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Tails >all.log
    sed -n '/^ok    /,$p' all.log >audit.log
    cmp audit.log "$src/audit.log"
    tail -1 audit.log
    leanchecker -v "${fresh[@]}" Tails
    cat >Positive.lean <<'POS'
import Tails

open Retry Retry.Control
example : mass (coin.ticks 3) = 7/4 := (by decide +kernel : mass (coin.ticks 3) = 7/4)
example : mass (coin.ticks 3) ≠ 3/2 := by decide +kernel
example : mass (stall.ticks 3) = 3/2 := by decide +kernel
example : stall.paid 3 = 0 := by decide +kernel
example : Limit coin 2 := limit coinMean
example : Limit coin (cap 1 1 0 4 5040) := limit (mean (evidence coinLocal))
POS
    lean -j1 -DwarningAsError=true Positive.lean
    sed 's/(coin.ticks 3) = 7\/4/(coin.ticks 3) = 3\/2/' Positive.lean >Negative.lean
    if lean -j1 -DwarningAsError=true Negative.lean >negative.log 2>&1; then
        echo 'the changed cutoff amount was incorrectly accepted' >&2
        exit 1
    fi
    grep -Fq 'Negative.lean:4:' negative.log
    grep -Fq 'Type mismatch' negative.log
    echo 'The altered third-step cost was rejected as expected.'
)
