#!/usr/bin/env bash
# Recheck the local projection and controls without a network connection.
set -euo pipefail
cd "$(dirname "$0")"
fresh=()
case "$#:${1-}" in
    0:) ;;
    1:--fresh) fresh=(--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum --quiet -c sources.sha256
src=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp Unary.lean lean-toolchain "$work"
cp Probe.lean.in "$work/Probe.lean"
cd "$work"
export LEAN_PATH="$work"
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
lean -j1 -DwarningAsError=true Probe.lean
lean -j1 -DwarningAsError=true -o Unary.olean Unary.lean >axioms.log
cmp axioms.log "$src/axioms.log"
lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Unary >all.log
sed -n '/^ok    /,$p' all.log >audit.log
cmp audit.log "$src/audit.log"
tail -1 audit.log
leanchecker -v "${fresh[@]}" Unary

# Bind the four rational components to the earlier unrounded estimates.
read_metric() {
  awk -F, -v key="$2" '$1==key {print $2; ++n} END {if(n!=1) exit 1}' "$1"
}
prior="$src/../p61_interval_cost_20261215/dispatch.csv"
bounds="$src/../p61_interval_moments_20261215/ratios.csv"
threshold=$(read_metric "$prior" dispatch_threshold)
length=$(read_metric "$prior" edge_length_upper)
q=$(read_metric "$bounds" prefix_signed_all_lower)
r=$(read_metric "$bounds" rows_all_upper)
[[ $threshold =~ ^[0-9]+$ && $length == 376 ]]
[[ $q =~ ^[0-9]+/[0-9]+$ && $r =~ ^[0-9]+/[0-9]+$ ]]
cat >Bind.lean <<EOF
import Unary
open Unary
example : threshold = $threshold := rfl
example : qNum = ${q%/*} ∧ qDen = ${q#*/} := by decide
example : rNum = ${r%/*} ∧ rDen = ${r#*/} := by decide
example {l n : Nat} (h : l ≤ $length) (v : Call $threshold l n) : minimum ≤ n := p61 h v
EOF
# Check every reported integer as a kernel-reduced example.
mapfile -t values < <(tail -n +2 "$src/ledger.csv" | cut -d, -f2)
[[ ${#values[@]} == 9 ]]
for value in "${values[@]}"; do [[ $value =~ ^[0-9]+$ ]]; done
cat >>Bind.lean <<EOF
example : threshold = ${values[0]} := rfl
example : threshold*(threshold+3) = ${values[1]} := by decide
example : minimum = ${values[2]} := rfl
example : 7*(threshold-1)+11 = ${values[3]} := by decide
example : (minimum+127)/128 = ${values[4]} := by decide
example : qNum/qDen = ${values[5]} := by decide
example : (qNum*rDen-71*rNum*qDen)/(qDen*rDen) = ${values[6]} := by decide
example : ${values[5]}*minimum = ${values[7]} := by decide
example : ${values[6]}*minimum = ${values[8]} := by decide
EOF
lean -j1 -DwarningAsError=true Bind.lean
cat >Wrong.lean <<'EOF'
import Unary
example : Unary.Call 4 2 47 := Unary.controls.2.1
EOF
if lean -j1 Wrong.lean >bad.log 2>&1; then
    echo "Missing reads went undetected" >&2
    exit 1
fi
grep -Fq 'Wrong.lean:2:' bad.log
grep -Fq 'Type mismatch' bad.log
echo 'The proof for 56 events cannot be reused after dropping nine empty reads.'

rustc --version
flags=(--edition=2021 -Dwarnings -Coverflow-checks=yes)
rustc "${flags[@]}" --test "$src/controls.rs" -o tests
./tests --test-threads=1
for level in 0 3; do
  rustc "${flags[@]}" -Copt-level="$level" "$src/controls.rs" -o check
  ./check >controls.csv
  cmp controls.csv "$src/controls.csv"
  awk -F, 'NR>1 {s+=$2} END {if (s!=528) exit 1}' controls.csv
  echo "All 528 paths matched at optimization level $level."
done
