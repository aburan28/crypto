#!/usr/bin/env bash
# With the pinned dependencies installed, replay without external storage.
set -euo pipefail
cd "$(dirname "$0")"
case "$#:${1-}" in
  0:|1:--fresh) ;;
  *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum --quiet -c SHA256SUMS
sha256sum --quiet -c sources.sha256
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
prefix=$(lean --print-prefix)
export PATH="$prefix/bin:$PATH"
unset LEAN_PATH
export LEAN_NUM_THREADS=${LEAN_NUM_THREADS:-2}
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
src=$PWD
up=.lake/packages/ECDLP
if [[ ! -d "$up" ]]; then
  echo "First run the one-time Lake preparation in REPORT.md" >&2
  exit 1
fi
(cd "$up";sha256sum --quiet -c "$src/upstream.sha256")
cmp "$up/NOTICE" NOTICE
cmp "$up/LICENSE" LICENSE
# Both small definitions are compared directly with the published source.
sed -n '15,27p' "$up/lean/ECDLP/L71_Shift.lean" |
  sed '1s/^def _root_.Factoring.Aux.Copied.PLib.Cmd.shift /def shift /' >"$work/shift"
sed -n '/^def shift /,/^$/p' Result.lean |sed '$d' | cmp - "$work/shift"
sed -n '40,42p' "$up/lean/ECDLP/L92_Tree.lean" >"$work/dispatch"
sed -n '/^def dispatch /,/^$/p' Result.lean |sed '$d' | cmp - "$work/dispatch"

lake build >"$work/build.log" 2>&1 || { tail -40 "$work/build.log"; exit 1; }
tail -1 "$work/build.log"
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
mods=(Charge Atomic Less Simulation Source Selector Clock Recoding Result Controls Frames)
for m in "${mods[@]}"; do
  lean -j1 -DwarningAsError=true "$m.lean"
done >"$work/axioms"
cmp "$work/axioms" axioms.log
lean --run ../../tools/lean/AuditAxioms.lean -- "${mods[@]}" >"$work/all"
sed -n '/^ok    /,$p' "$work/all" >"$work/audit"
cmp "$work/audit" audit.log
tail -1 audit.log
if [[ ${1-} == --fresh ]]; then
  leanchecker -v --fresh Result
  leanchecker -v Frames Controls
else
  leanchecker -v "${mods[@]}"
fi

# Recompile the previous projection separately. It is not a theorem dependency.
prior=../p61_tm2_cost_20261215
t=$(awk -F, '$1=="threshold" {print $2}' "$prior/ledger.csv")
n=$(awk -F, '$1=="per_count_minimum_events" {print $2}' "$prior/ledger.csv")
[[ $t =~ ^[0-9]+$ && $n =~ ^[0-9]+$ ]]
cp "$prior/Unary.lean" "$work"
sed "s/__MINIMUM__/$n/g;s/__THRESHOLD__/$t/g" Probe.lean.in >"$work/Probe.lean"
export LEAN_PATH="$work:$LEAN_PATH"
cd "$work"
lean -j1 -DwarningAsError=true -o Unary.olean Unary.lean >previous.log
lean -j1 -DwarningAsError=true Probe.lean
cat >Wrong.lean <<'NEG'
import Controls
example : CostBridge.check 1 0 2 = 74 := CostBridge.gates.2.1
NEG
if lean -j1 Wrong.lean >error.log 2>&1; then
  echo "Rejection was charged as an accepted path" >&2
  exit 1
fi
grep -Fq 'Wrong.lean:2:' error.log
grep -Fq 'Type mismatch' error.log
echo "Both syntax checks and the old ledger matched. Rejection cannot be charged as acceptance."
