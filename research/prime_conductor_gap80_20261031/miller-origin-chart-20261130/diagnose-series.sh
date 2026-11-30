#!/bin/bash
# Instrument the first failed predicate; deliberately returns GP2, no coverage claim.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
s=research/prime_conductor_gap80_20261031/miller-origin-chart-20261130
out=/workspace/recovery-tools/miller-cover-runs/origin-diagnose-a
test ! -e "$out" && test -z "$(git status --porcelain)"
branch=$(git branch --show-current);head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
mkdir "$out"
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
sha256sum "$s/diagnose-series.gp" "$s/diagnose-series.sh" /workspace/recovery-tools/miller-cover-runs/origin-a/cases.gpvec /workspace/recovery-tools/native/usr/bin/gp > "$out/pre-call.sha256"
uname -a > "$out/host.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu ORIGIN_CASES=/workspace/recovery-tools/miller-cover-runs/origin-a/cases.gpvec ORIGIN_RECEIPT="$out/unexpected-receipt.gpvec"
ulimit -v 2097152
cmd=(timeout --kill-after=5s 30s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$s/diagnose-series.gp")
printf '%q ' "${cmd[@]}" > "$out/command.txt";printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" = 2 && test ! -s "$out/stderr"
rg -q '^DIAGNOSTIC root_difference ' "$out/stdout"
