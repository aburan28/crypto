#!/bin/sh
# Test metadata-only Rust interface plus exact native sidecar objects.
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
o=/workspace/relation-split-fixture-20261209
test ! -e "$o"
mkdir "$o"
python3 "$s/prepare-split.py" fixture
rustc=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=1073741824 -- ar crsD "$o/libarchive_fixture.rlib" "$o/lib.rmeta"
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$rustc" --edition=2021 -C opt-level=0 -C lto=off -C codegen-units=16 -C debuginfo=0 -C "linker=$o/link.sh" -C linker-flavor=gcc "$s/partial-link-fixture/consumer.rs" --extern "archive_fixture=$o/libarchive_fixture.rlib" -o "$o/consumer"
RUST_BACKTRACE=0 taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- "$o/consumer" > "$o/stdout"
cmp "$s/partial-link-fixture/reference/stdout" "$o/stdout"
printf 'passed\n' > "$s/SPLIT_FIXTURE_PASS"
