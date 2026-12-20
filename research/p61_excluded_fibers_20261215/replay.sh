#!/usr/bin/env bash
# No network or point inputs. Use --fresh for a full kernel replay.
set -euo pipefail
cd "$(dirname "$0")"
fresh=()
case "$#:${1-}" in
    0:) ;;
    1:--fresh) fresh=(--fresh) ;;
    *) echo 'usage: ./replay.sh [--fresh]' >&2; exit 2 ;;
esac
sha256sum -c sources.sha256
cmp lean-toolchain ../p61_interval_moments_20261215/lean-toolchain
lean --version | grep -F 'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc'
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp Fibers.lean lean-toolchain "$d"
(
    cd "$d"
    export LEAN_PATH="$d"
    lean -j1 -DwarningAsError=true -o Fibers.olean Fibers.lean >axioms.log
    cmp axioms.log "$src/axioms.log"
    cat >Probe.lean <<'PROBE'
import Fibers
#check List.mem_append
#check List.mem_singleton
#check List.sum_cons
#check Nat.mul_add
#check Nat.add_le_add
example {d a b s q : Nat} (u : d = a + s) (v : d = b + s) (h : a+b = 2*q) : d = q+s := by omega
example {X : Type} (xs ys : List X) (P : X → Prop) (all : ∀ x ∈ xs ++ ys, P x) :
    ∀ x ∈ xs, P x := fun x hx => all x (List.mem_append.mpr (.inl hx))
example : 24 + 6 + 2 + 0 ≤ 32 := by decide
PROBE
    # Specialize the published endpoint with the exact five CSV totals
    # and the claimed remainder. Admit decimal integers only.
    IFS=, read -r h m f g c b e raw inf zero tangent n < <(tail -1 "$src/fibers.csv")
    for value in "$f" "$g" "$c" "$b" "$e" "$n"; do [[ $value =~ ^[0-9]+$ ]]; done
    [[ $h == 420 && $m == 7 ]]
    cat >>Probe.lean <<PROBE
example {x : Nat} (h : 2*x+$f^2+2*$b+2*$e ≤ 2*$f*$g+5*$c) :
    x ≤ $n := FiberBound.p61 h
PROBE
    lean -j1 -DwarningAsError=true Probe.lean >probe.log
    lean --run "$src/../../tools/lean/AuditAxioms.lean" -- Fibers >all.log
    sed -n '/^ok    /,$p' all.log >audit.log
    cmp audit.log "$src/audit.log"
    tail -1 audit.log
    leanchecker -v "${fresh[@]}" Fibers
)
for mode in optimized checked; do
    flags=(-O3)
    if [[ $mode == checked ]]; then
        flags=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    for name in fibers controls geometry prices; do
        g++ -std=c++20 -Wall -Wextra -Werror "${flags[@]}" "$name.cpp" \
            -lgmpxx -lgmp -o "$d/$name"
        cp "$d/$name" "$d/run"
        chmod 500 "$d/run"
        sha256sum "$d/run" >"$d/before"
        (ulimit -c 0; ulimit -v 1048576; timeout 90 "$d/run") >"$d/$name.csv"
        sha256sum --quiet -c "$d/before"
        cmp "$d/$name" "$d/run"
        cmp "$name.csv" "$d/$name.csv"
        rm "$d/run"
        echo "$name $mode matched"
    done
done
# Alter one digit of the last signed-sum tie count in a temporary copy.
mkdir "$d/bad"
sed '$s/^\(\([^,]*,\)\{6\}\)1/\12/' fibers.csv >"$d/bad/fibers.csv"
if cmp -s "$d/bad/fibers.csv" fibers.csv; then exit 1; fi
if (cd "$d/bad"; ulimit -c 0; ulimit -v 1048576; timeout 90 "$d/controls") >"$d/test" 2>&1; then
    echo "accepted altered tie count" >&2
    exit 1
fi
grep -F 'independent moment DP mismatch at h=420,m=7' "$d/test"
echo "Altered tie count rejected as expected."
