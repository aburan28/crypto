#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
pari_deps=${P192_PARI_DEPS:-/workspace/.p192-pari-deps}
json_deps=${P192_REPLAY_DEPS:-/workspace/.p192-replay-deps}
printf '%s  %s\n' '419553b11ff8c3ecb8e9031b7d91d7cee003a5d721e685fcb499565c96fe2943' "$pari_deps/pari-2.19.1.tar.gz" | sha256sum -c -
printf '%s  %s\n' '9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6' "$json_deps/nlohmann/json.hpp" | sha256sum -c -
mkdir -p build
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -I "$pari_deps/install/include" -I "$json_deps" qualify.cpp -L "$pari_deps/install/lib" -Wl,-rpath,"$pari_deps/install/lib" -lpari -lcrypto -o build/qualify
./build/qualify --self-test
