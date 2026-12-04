#!/usr/bin/env bash
# Negative controls for lean/NistCMIdentities.lean: two corrupted copies must fail to build.
#  (1) P-224 `def t` changed in its last digit: the trace, Frobenius-discriminant and twist
#      theorems over the definitions must fail.
#  (2) P-224 trace changed inside the literal statement `pinned_identities`: that theorem must fail.
# Usage: native/lean_negative_control.sh SCRATCH_DIR   (writes outputs/lean_negative_control.txt)
set -uo pipefail
cd "$(dirname "$0")/.."
scratch=${1:?scratch dir}
mkdir -p "$scratch"
cp lean/lean-toolchain "$scratch/"
T=4733100108545601916421827343930821
BAD=4733100108545601916421827343930823
{
  echo "# Lean negative controls ($(cd "$scratch" && lean --version | head -1))"
  echo "## (1) def t corrupted: ${T} -> ${BAD} in 'def t' of namespace P224"
  sed "s/^def t : Nat := ${T}\$/def t : Nat := ${BAD}/" lean/NistCMIdentities.lean > "$scratch/Neg1.lean"
  (cd "$scratch" && lean Neg1.lean 2>&1 | grep -A1 'error'); echo "exit status: $(cd "$scratch" && lean Neg1.lean >/dev/null 2>&1; echo $?)"
  echo "## (2) literal trace corrupted inside P224.pinned_identities"
  awk -v t="$T" -v bad="$BAD" '/^namespace P224/{ns=1} /^end P224/{ns=0} { if (ns && /^    \(/ && index($0, t)) { sub(t, bad) } print }' \
    lean/NistCMIdentities.lean > "$scratch/Neg2.lean"
  echo "lines changed: $(diff lean/NistCMIdentities.lean "$scratch/Neg2.lean" | grep -c '^>')"
  (cd "$scratch" && lean Neg2.lean 2>&1 | grep -A1 'error'); echo "exit status: $(cd "$scratch" && lean Neg2.lean >/dev/null 2>&1; echo $?)"
} > outputs/lean_negative_control.txt
cat outputs/lean_negative_control.txt
