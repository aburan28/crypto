#!/usr/bin/env bash
# Offline arithmetic on fixed small inputs. No P-61 matrix is allocated.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
sha256sum -c sources.sha256
# This prefix supplies the #8388 binary form recurrence and division only.
sed '/^fn emit(/,$d' ../p61_dickson_implicit_20261215/forms.rs > "$d/serial.rs"
cat serial.rs >> "$d/serial.rs"
for study in p61_dickson_coefficients_20261215 p61_dickson_implicit_20261215; do
    mkdir "$d/$study"
    cp "../$study/"*.csv "$d/$study/"
done

run_check() {
    local name=$1
    cp "$bin/$name" "$bin/$name.run"
    chmod 500 "$bin/$name.run"
    cmp "$bin/$name" "$bin/$name.run"
    sha256sum "$bin/$name.run" > "$bin/$name.before"
    (ulimit -v 4194304; timeout 600 "$bin/$name.run") > "$name.csv"
    sha256sum --quiet -c "$bin/$name.before"
    cmp "$bin/$name" "$bin/$name.run"
}

for mode in optimized checked; do
    bin="$d/$mode"
    mkdir "$bin" "$bin/split-work"
    rs=(--edition 2021 -D warnings -O -C overflow-checks=yes)
    cpp=(-std=c++20 -Wall -Wextra -Werror -O3)
    if [[ $mode == checked ]]; then
        rs+=(-C debug-assertions=yes)
        cpp+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${rs[@]}" "$d/serial.rs" -o "$bin/serial"
    for prog in ledger gate; do rustc "${rs[@]}" "$prog.rs" -o "$bin/$prog"; done
    for prog in split stream; do g++ "${cpp[@]}" "$prog.cpp" -o "$bin/$prog"; done
    (
        cd "$bin"
        run_check serial
        (cd split-work && run_check split)
        for log in grams.csv ranks.csv wide.csv; do cmp "$log" "split-work/$log"; done
        sha256sum -c "$src/large.sha256"
        run_check ledger
        run_check stream
        run_check gate
        for log in ledger curves exceptions stream gate; do
            file=$log
            if [[ $log == ledger ]]; then file=cost; fi
            cmp "$log.csv" "$src/$file.csv"
            echo "$mode $file matched"
        done
    )
done
