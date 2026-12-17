#!/usr/bin/env bash
# Check the population, the event proof and both families of controls offline.
set -euo pipefail
cd "$(dirname "$0")"
case "$#:${1-}" in
    0:|1:--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum -c sources.sha256
base=../p61_interval_expectation_20261215
retry=../p61_interval_tails_20261215
mom=../p61_interval_moments_20261215
flow=../p61_interval_flow_20261215
for src in "$base" "$retry" "$mom" "$flow"; do
    cmp lean-toolchain "$src/lean-toolchain"
done
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
src=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp "$base/Interval.lean" "$retry/Tails.lean" "$mom/Moments.lean" \
    "$flow"/{Flow,Adaptive,Checks,Forward}.lean ./*.lean lean-toolchain "$work"
cd "$work"
export LEAN_PATH="$work"
for name in Interval Tails Moments Flow Adaptive Checks Forward Probe Population Charges Controls; do
    lean -j1 -DwarningAsError=true -o "$name.olean" "$name.lean" > "$name.out"
done
cmp Interval.out "$src/$base/axioms.log"
cmp Tails.out "$src/$retry/axioms.log"
cmp Moments.out "$src/$mom/axioms.log"
cat Flow.out Adaptive.out Checks.out Forward.out >flow-axioms.log
cmp flow-axioms.log "$src/$flow/axioms.log"
cat Population.out Charges.out Controls.out >axioms.log
cmp axioms.log "$src/axioms.log"
lean --run "$src/../../tools/lean/AuditAxioms.lean" -- \
    Charges Controls Population Probe >all.log
sed -n '/^ok    /,$p' all.log >audit.log
cmp audit.log "$src/audit.log"
tail -1 audit.log
if [[ "${1-}" == --fresh ]]; then
    printf '%s\n' 'import Controls' 'import Checks' 'import Forward' 'import Probe' >Study.lean
    lean -j1 -DwarningAsError=true -o Study.olean Study.lean >study.log
    leanchecker -v --fresh Study
else
    leanchecker -v Population Charges Controls Probe
fi
cat >Wrong.lean <<'WRONG'
import Controls
open ExamplePopulation
example : fees.once + fees.event.reserve a .setup = 582 := amounts.2.2.2.2.2.2
WRONG
if lean -j1 Wrong.lean >negative.log 2>&1; then
    echo 'The incorrect setup denominator was accepted.' >&2
    exit 1
fi
grep -Fq 'Wrong.lean:3:' negative.log
grep -Fq 'Type mismatch' negative.log
grep -Fq '585' negative.log
echo 'The altered total of 582 was rejected for the 585-unit law.'
