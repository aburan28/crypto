#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_signed_extension_jet_20261130
original=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out/build"
cp "$study/FROZEN_INPUTS.sha256" "$out/pre-call.sha256"
date -u +%FT%TZ > "$out/start-utc.txt"
run() {
 local label=$1;shift
 printf '%q ' "$@" >> "$out/commands.sh";printf '\n' >> "$out/commands.sh"
 set +e
 (ulimit -v 2097152; "$study/build/frozen-timed_exec" "$out/$label.resource.json" timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$@") > "$out/$label.stdout" 2> "$out/$label.stderr"
 local rc=$?
 set -e
 printf '%s\n' "$rc" > "$out/$label.exit"
 return "$rc"
}
run build bash "$study/build.sh" "$out/build/dispatch" -O2
chmod a-w "$out/build/dispatch"
sha256sum "$out/build/dispatch" > "$out/build/executable.sha256"
for mode in toy p192 carrier; do
 run "$mode" "$out/build/dispatch" "--$mode" "$out/$mode.json"
 run "$mode-compare" "$study/build/frozen-dispatch" --compare "$original/$mode.json" "$out/$mode.json" "$out/$mode-compare.json"
done
for kind in y cost check removed; do
 run "$kind-make" "$study/build/frozen-dispatch" --mutate "$kind" "$original/toy.json" "$out/mutant-$kind.json"
 if run "$kind-reject" "$study/build/frozen-dispatch" --compare "$out/mutant-$kind.json" "$out/toy.json" "$out/$kind-reject.json"; then
  printf 'Mutation accepted: %s\n' "$kind" >&2;exit 1
 else
  rc=$?;test "$rc" -eq 1
 fi
done
# Common-mode corruption must also fail; equality alone is insufficient.
for kind in omitted-check omitted-hash duplicate missing-ledger; do
 run "$kind-make" "$study/build/frozen-dispatch" --mutate "$kind" "$original/toy.json" "$out/mutant-$kind.json"
 if run "$kind-reject" "$study/build/frozen-dispatch" --compare "$out/mutant-$kind.json" "$out/mutant-$kind.json" "$out/$kind-reject.json"; then
  printf 'Incomplete common-mode artifact accepted: %s\n' "$kind" >&2;exit 1
 else
  rc=$?;test "$rc" -eq 1
 fi
done
for kind in extension-cost missing-extension-ledger; do
 run "$kind-make" "$study/build/frozen-dispatch" --mutate "$kind" "$original/p192.json" "$out/mutant-$kind.json"
 comparison="$out/p192.json"
 if test "$kind" = missing-extension-ledger; then comparison="$out/mutant-$kind.json"; fi
 if run "$kind-reject" "$study/build/frozen-dispatch" --compare "$out/mutant-$kind.json" "$comparison" "$out/$kind-reject.json"; then
  printf 'Extension artifact corruption accepted: %s\n' "$kind" >&2;exit 1
 else
  rc=$?;test "$rc" -eq 1
 fi
done
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-call-check.txt"
sha256sum -c "$out/build/executable.sha256" > "$out/build/post-call-check.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
