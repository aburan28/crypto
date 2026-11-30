#!/bin/bash
set -euo pipefail
study=research/prime_conductor_gap80_20261031/rust-local-20261130
native=/workspace/recovery-tools/native/usr
cmd=(gcc -std=c11 -O3 -Wall -Wextra -Werror -fPIC -shared -isystem "$native/include" "$study/parallel-bridge.c" -L "$native/lib/x86_64-linux-gnu" -Wl,-rpath,"$native/lib/x86_64-linux-gnu" -lflint -lgmp -o /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so)
printf '%q ' "${cmd[@]}" > "$study/parallel-build-b-command.txt"
printf '\n' >> "$study/parallel-build-b-command.txt"
"${cmd[@]}" > "$study/parallel-build-b.stdout" 2> "$study/parallel-build-b.stderr"
gcc -std=c11 -O3 -Wall -Wextra -Werror -DCONDUCTOR_THREAD_REPORT -isystem "$native/include" "$study/parallel-bridge.c" -L "$native/lib/x86_64-linux-gnu" -Wl,-rpath,"$native/lib/x86_64-linux-gnu" -lflint -lgmp -o /workspace/recovery-tools/flint-four-thread-report > "$study/parallel-report-build.stdout" 2> "$study/parallel-report-build.stderr"
export LD_LIBRARY_PATH="$native/lib/x86_64-linux-gnu"
/workspace/recovery-tools/flint-four-thread-report > "$study/parallel-thread-report.txt"
ldd -r /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so > "$study/parallel-link-check.txt" 2>&1
sha256sum /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so /workspace/recovery-tools/flint-four-thread-report > "$study/parallel-built.sha256"
if rg -q 'undefined symbol|not found' "$study/parallel-link-check.txt"; then exit 2; fi
