#!/bin/sh
# Rust archive-format build fixture only; no cryptographic instance or timing.
set -eu
export RUST_BACKTRACE=0
cd "$(dirname "$0")/../../.."
s=research/relation_native_filebacked_20261209/partial-link-fixture
rustc=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
test ! -e "$s/reference/library.rlib"
test ! -e "$s/fixture-complete"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$rustc" --edition=2021 --crate-name archive_fixture --crate-type rlib --emit=metadata,link -C save-temps=yes -C opt-level=0 -C lto=off -C codegen-units=4 -C debuginfo=0 --out-dir "$s/reference" "$s/library.rs"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=1073741824 -- ld -r -o "$s/candidate/combined.o" "$s"/reference/archive_fixture.*.rcgu.o
cp "$s/reference/libarchive_fixture.rmeta" "$s/candidate/lib.rmeta"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- ar crsD "$s/candidate/libarchive_fixture.rlib" "$s/candidate/lib.rmeta" "$s/candidate/combined.o"
for lane in reference candidate; do
  taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$rustc" --edition=2021 -C opt-level=0 -C lto=off -C codegen-units=16 -C debuginfo=0 "$s/consumer.rs" --extern "archive_fixture=$s/$lane/libarchive_fixture.rlib" -o "$s/$lane/consumer"
  taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$s/$lane/consumer" > "$s/$lane/stdout"
done
cmp "$s/reference/stdout" "$s/candidate/stdout"
printf 'passed\n' > "$s/fixture-complete"
