#!/usr/bin/env bash
# build.sh OUTNAME : counted dev build of the nagao-nof4 tree (DEV, not frozen)
set -euo pipefail
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad; D=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/nagao-nof4
avail=$(df --output=avail -BM / | tail -1 | tr -dc 0-9); [ "$avail" -lt 600 ] && { echo "refusing: ${avail}M free"; exit 3; }
export RUSTUP_TOOLCHAIN=1.98 CARGO_TARGET_DIR=$D/target CARGO_INCREMENTAL=0
cd $D/build/mini23
flock $SP/heavy.lock cargo build --offline --locked --release -j 2 --bins --features counted 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -40
cp $D/target/release/l1c1_cost $D/$1
