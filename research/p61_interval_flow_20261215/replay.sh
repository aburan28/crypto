#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
flags=()
case "$#:${1-}" in
    0:) ;;
    1:--fresh) flags=(--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum -c sources.sha256
base=../p61_interval_expectation_20261215
retry=../p61_interval_tails_20261215
cmp lean-toolchain "$base/lean-toolchain"
cmp lean-toolchain "$retry/lean-toolchain"
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
src=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp "$base/Interval.lean" "$retry/Tails.lean" ./*.lean lean-toolchain "$work"
cd "$work"
export LEAN_PATH="$work"
for name in Interval Tails Probe Flow Adaptive Checks Forward; do
    lean -j1 -DwarningAsError=true -o "$name.olean" "$name.lean" > "$name.out"
done
cmp Interval.out "$src/$base/axioms.log"
cmp Tails.out "$src/$retry/axioms.log"
cat Flow.out Adaptive.out Checks.out Forward.out >axioms.log
cmp axioms.log "$src/axioms.log"
lean --run "$src/../../tools/lean/AuditAxioms.lean" -- \
    Adaptive Checks Flow Forward Probe >all.log
sed -n '/^ok    /,$p' all.log >audit.log
cmp audit.log "$src/audit.log"
tail -1 audit.log
if ((${#flags[@]})); then
    # A single fresh import closure checks the shared standard library once.
    printf '%s\n' 'import Checks' 'import Forward' 'import Probe' >Study.lean
    lean -j1 -DwarningAsError=true -o Study.olean Study.lean >study.log
    leanchecker -v --fresh Study
else
    leanchecker -v Flow Adaptive Checks Forward Probe
fi

# Evaluate the recurrences in separate import environments.
cat >Back.lean <<'BACK'
import Checks
#eval (List.range 10).map Fixture.sample
BACK
cat >Occupancy.lean <<'FRONT'
import Forward
#eval Forward.rows false
FRONT
lean -j1 Back.lean >back.log
lean -j1 Occupancy.lean >occupancy.log
cmp back.log occupancy.log
cmp back.log "$src/cutoffs.log"
echo 'Both computations agree on six columns at horizons 0 through 9.'

# A redrawn model changes the online charge at horizon five. Check the
# diagnostic so an unrelated error cannot count as a rejected equality.
cat >Wrong.lean <<'WRONG'
import Checks
open Flow Fixture
example : cut toy price 5 .setup = 84553/3888 := Fixture.fifth.2.1
WRONG
if lean -j1 Wrong.lean >negative.log 2>&1; then
    echo 'An incorrect fifth-event price was accepted.' >&2
    exit 1
fi
grep -Fq 'Wrong.lean:3:' negative.log
grep -Fq 'Type mismatch' negative.log
echo 'The free-redraw value was rejected for the retained-model process.'
