#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
flint_deps=${P192_FLINT_DEPS:-/workspace/.p192-flint-deps/root}
pari_deps=${P192_PARI_DEPS:-/workspace/.p192-pari-deps}
json_deps=${P192_REPLAY_DEPS:-/workspace/.p192-replay-deps}
mkdir -p resultant/build
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic \
  -isystem "$flint_deps/usr/include" -isystem "$pari_deps/install/include" -I "$json_deps" \
  resultant/runner.cpp -L "$flint_deps/usr/lib/x86_64-linux-gnu" \
  -Wl,-rpath,"$flint_deps/usr/lib/x86_64-linux-gnu" \
  -L "$pari_deps/install/lib" -Wl,-rpath,"$pari_deps/install/lib" \
  -lflint -lpari -lgmpxx -lgmp -lcrypto -o resultant/build/runner
