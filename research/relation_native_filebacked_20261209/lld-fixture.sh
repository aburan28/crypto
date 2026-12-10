#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
f="$s/partial-link-fixture"
o=/workspace/relation-lld-fixture-20261209
rustc=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
lld=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/lib/rustlib/x86_64-unknown-linux-gnu/bin/rust-lld
test "$(cat "$f/fixture-complete")" = passed
test ! -e "$o"
mkdir "$o"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=1073741824 -- "$lld" -flavor gnu -r --threads=1 -o "$o/combined.rcgu.o" "$f"/reference/archive_fixture.*.rcgu.o
cp "$f/reference/libarchive_fixture.rmeta" "$o/lib.rmeta"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=1073741824 -- ar crsD "$o/libarchive_fixture.rlib" "$o/lib.rmeta" "$o/combined.rcgu.o"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$rustc" --edition=2021 -C opt-level=0 -C lto=off -C codegen-units=16 -C debuginfo=0 "$f/consumer.rs" --extern "archive_fixture=$o/libarchive_fixture.rlib" -o "$o/consumer"
RUST_BACKTRACE=0 taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$o/consumer" > "$o/stdout"
cmp "$f/reference/stdout" "$o/stdout"
printf 'passed\n' > "$s/LLD_FIXTURE_PASS"
