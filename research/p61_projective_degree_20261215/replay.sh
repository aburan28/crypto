#!/usr/bin/env bash
# Repeat the exact polynomial checks and formal proof without network access.
set -euo pipefail
cd "$(dirname "$0")"
case "$#:${1-}" in
    0:|1:--fresh) ;;
    *) echo "usage: ./replay.sh [--fresh]" >&2; exit 2 ;;
esac
sha256sum --quiet -c sources.sha256
src=$PWD
prior=$src/../p61_excluded_fibers_20261215
cmp lean-toolchain "$prior/lean-toolchain"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp *.lean lean-toolchain "$prior/Fibers.lean" "$work"
cd "$work"
export LEAN_PATH="$work"
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
for name in Fibers Probe Quadratic Orders Ceiling; do
  lean -j1 -DwarningAsError=true -o "$name.olean" "$name.lean" >"$name.out"
done
cmp Fibers.out "$prior/axioms.log"
cat Quadratic.out Orders.out Ceiling.out >axioms.log
cmp axioms.log "$src/axioms.log"
lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Ceiling Orders Probe Quadratic >all.log
sed -n '/^ok    /,$p' all.log > audit.log
cmp audit.log "$src/audit.log"
tail -1 audit.log
if [[ "${1-}" == --fresh ]]; then
  printf '%s\n' 'import Probe' 'import Quadratic' 'import Ceiling' >Study.lean
  lean -j1 -DwarningAsError=true -o Study.olean Study.lean
  leanchecker -v --fresh Study
else
  leanchecker -v Ceiling Orders Probe Quadratic
fi

# Verify that the exact five totals and bound agree with the inherited theorem.
IFS=, read -r h m f g c b e raw inf zero tangent n < <(tail -1 "$prior/fibers.csv")
[[ $h == 420 && $m == 7 ]]
for value in "$f" "$g" "$c" "$b" "$e" "$n"; do
  [[ $value =~ ^[0-9]+$ ]]
  grep -qF "$value" Ceiling.lean
done
cat >Totals.lean <<PROOF
import Fibers
example {x : Nat} (t : 2*x+$f^2+2*$b+2*$e ≤ 2*$f*$g+5*$c) :
    x ≤ $n := FiberBound.p61 t
PROOF
lean -j1 -DwarningAsError=true Totals.lean
cat >Wrong.lean <<'PROOF'
import Ceiling
example : 2*24+16+2*6+2*4 ≤ 64+5*0 := Projective.controls.1
PROOF
if lean -j1 Wrong.lean >bad.log 2>&1; then
  echo "Missing constant correction went undetected" >&2
  exit 1
fi
grep -Fq 'Wrong.lean:2:' bad.log
grep -Fq 'Type mismatch' bad.log
echo "The mixed inequality without the constant term was rejected."

rustc --version
flags=(--edition=2021 -Dwarnings -Coverflow-checks=yes)
rustc "${flags[@]}" --test "$src/controls.rs" -o tests
./tests --test-threads=1
for level in 0 3; do
  rustc "${flags[@]}" -Copt-level="$level" "$src/controls.rs" -o check
  ./check >controls.csv
  cmp "$src/controls.csv" controls.csv
  # Align the case, characteristic, constant sheets and exterior degree.
  awk -F, 'NR>1 {print $1,$2,2*$3,$7}' controls.csv >computed
  awk -F, 'NR>1 {print $1,$2,$3,$9}' "$prior/geometry.csv" >reference
  cmp computed reference
  echo "Polynomial forms matched at optimization level $level."
done
