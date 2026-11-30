#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact120-20261130
prior=research/prime_conductor_gap80_20261031/miller-cover80-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact120-runs/qualification-$label"
test ! -e "$out"
test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench |compact120-search-target-[^/]+/release/conductor-compact120-search )' >/dev/null; then
 echo 'Existing numerical experiment active.' >&2;exit 2
fi
sha256sum -c "$study/source.sha256"
mkdir -p "$out/source"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
cat > "$out/backend.sha256" <<'PIN'
96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp
1a92838dc4f09d584b8b99f11b1318f1171fb00154259ff2094d4ebe84d0ed05  /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype
PIN
sha256sum -c "$out/backend.sha256" > "$out/backend-check.txt"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/compact120-search-target-a
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
rustc -Vv > "$out/compiler.txt"
ulimit -v 4194304
run_stage() {
 local name=$1 seconds=$2
 shift 2
 printf '%q ' "$@" > "$out/$name.command"
 printf '\n' >> "$out/$name.command"
 date -u +%FT%TZ > "$out/$name.start-utc.txt"
 set +e
 timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
 local status=$?
 set -e
 printf '%s\n' "$status" > "$out/$name.exit"
 date -u +%FT%TZ > "$out/$name.end-utc.txt"
 test "$status" = 0
 if [[ "$name" != build ]]; then test ! -s "$out/$name.stderr";fi
}
run_stage build 180 cargo build --release --locked --offline --manifest-path "$repo/$study/Cargo.toml"
sha256sum "$CARGO_TARGET_DIR/release/conductor-compact120-search" > "$out/search-binary.sha256"
run_stage filter-controls 30 "$CARGO_TARGET_DIR/release/conductor-compact120-search" --self-test
run_stage search 120 "$CARGO_TARGET_DIR/release/conductor-compact120-search" --out "$out/search"
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
export SEARCH_CANDIDATE="$out/search/candidate.gpvec" CANDIDATE_OUT="$out/source"
run_stage generate 300 "${gp[@]}" "$repo/$study/generate.gp"
rg -q '^PASS120 exact primes' "$out/generate.stdout"
export CANDIDATE_AUDIT_INPUT="$out/source/candidate-audit.gpvec" FIELD_J_INPUT="$out/source/j.gpvec" MILLER80_OUT="$out"
export SOURCE_UID=cm19-120-source COVER_UID=cm19-120-compact-cover
printf 'SEARCH_CANDIDATE=%s\nCANDIDATE_AUDIT_INPUT=%s\nCANDIDATE_OUT=%s\nFIELD_J_INPUT=%s\nMILLER80_OUT=%s\nSOURCE_UID=%s\nCOVER_UID=%s\n' "$SEARCH_CANDIDATE" "$CANDIDATE_AUDIT_INPUT" "$CANDIDATE_OUT" "$FIELD_J_INPUT" "$MILLER80_OUT" "$SOURCE_UID" "$COVER_UID" > "$out/environment.txt"
run_stage source-check 300 "${gp[@]}" "$repo/$study/check-source.gp"
rg -q '^PASS120 source' "$out/source-check.stdout"
sha256sum "$out/source/native-input.json" "$out/source/source-certificate.gpvec" "$out/source/panel.gpvec" > "$out/native-inputs.sha256"
run_stage native 300 /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype --input "$out/source/native-input.json" --out "$out/native-result.json"
run_stage audit-copy 30 python3 "$repo/$prior/prepare-audit.py" "$out/native-result.json" "$out/native-audit.gpvec"
sha256sum "$out/native-result.json" "$out/native-audit.gpvec" > "$out/replay-inputs.sha256"
run_stage replay 120 "${gp[@]}" "$repo/$study/check-native.gp"
rg -q '^PASS120 native' "$out/replay.stdout"
test -s "$out/function-circuit-certificate.gpvec"
printf 'PASS120 parameter/circuit/32-image qualification; independent global review, conventional target model and endpoint measurements remain open.\n'
