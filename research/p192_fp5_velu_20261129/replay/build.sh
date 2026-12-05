#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
replay_deps=${P192_REPLAY_DEPS:-/workspace/.p192-replay-deps}
expected=9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6
actual=$(sha256sum "$replay_deps/nlohmann/json.hpp" | cut -d' ' -f1)
test "$actual" = "$expected"
mkdir -p build
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -I "$replay_deps" replay.cpp \
    -lgmpxx -lgmp -lcrypto -o build/replay
./build/replay --self-test
