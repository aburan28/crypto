#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
pari_deps=${P192_PARI_DEPS:-/workspace/.p192-pari-deps}
json_deps=${P192_REPLAY_DEPS:-/workspace/.p192-replay-deps}
export RUSTUP_HOME=${P192_RUSTUP_HOME:-/workspace/.rustup-degree311}
export CARGO_HOME=${P192_CARGO_HOME:-/workspace/.cargo-degree311}
mkdir -p external/build
external_build=$(realpath external/build)
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -fPIC -shared -I "$pari_deps/install/include" -I "$json_deps" external/bridge.cpp -L "$pari_deps/install/lib" -Wl,-rpath,"$pari_deps/install/lib" -lpari -lgmpxx -lgmp -lcrypto -o external/build/libp192_external.so
export RUSTFLAGS="-L native=$external_build -C link-arg=-Wl,-rpath,$external_build"
"$CARGO_HOME/bin/cargo" test --manifest-path native/Cargo.toml --release --locked --lib --bins
"$CARGO_HOME/bin/cargo" build --manifest-path native/Cargo.toml --release --locked --bin external_timing
