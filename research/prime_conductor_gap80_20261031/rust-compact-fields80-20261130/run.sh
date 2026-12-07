#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130
prior=research/prime_conductor_gap80_20261031/miller-cover80-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/fields80-runs/qualification-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench )' >/dev/null; then
 echo 'Existing numerical experiment active.' >&2;exit 2
fi
sha256sum -c "$study/source.sha256"
sha256sum -c "$study/runner.sha256"
mkdir -p "$out/generation/field1" "$out/generation/field2" "$out/field1/source" "$out/field2/source"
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
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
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
 test "$status" = 0 && test ! -s "$out/$name.stderr"
}
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
export FIELDS_OUT="$out/generation"
run_stage generate 300 "${gp[@]}" "$repo/$study/generate.gp"
rg -q '^PASS two additional' "$out/generate.stdout"
for field in 1 2; do
 f="$out/field$field"
 cp "$out/generation/field$field/"*.gpvec "$f/source/"
 export CANDIDATE_AUDIT_INPUT="$f/source/candidate-audit.gpvec" CANDIDATE_OUT="$f/source" FIELD_J_INPUT="$f/source/j.gpvec" MILLER80_OUT="$f"
 export SOURCE_UID="cm19-80-additional-field$field-source" COVER_UID="cm19-80-additional-field$field-compact-cover"
 printf 'CANDIDATE_AUDIT_INPUT=%s\nCANDIDATE_OUT=%s\nFIELD_J_INPUT=%s\nMILLER80_OUT=%s\nSOURCE_UID=%s\nCOVER_UID=%s\n' "$CANDIDATE_AUDIT_INPUT" "$CANDIDATE_OUT" "$FIELD_J_INPUT" "$MILLER80_OUT" "$SOURCE_UID" "$COVER_UID" > "$f/environment.txt"
 run_stage "field$field/source-check" 300 "${gp[@]}" "$repo/$study/check-source.gp"
 rg -q '^PASS80 additional source' "$f/source-check.stdout"
 sha256sum "$f/source/native-input.json" "$f/source/source-certificate.gpvec" "$f/source/panel.gpvec" > "$f/native-inputs.sha256"
 run_stage "field$field/native" 300 /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype --input "$f/source/native-input.json" --out "$f/native-result.json"
 run_stage "field$field/audit-copy" 30 python3 "$repo/$prior/prepare-audit.py" "$f/native-result.json" "$f/native-audit.gpvec"
 sha256sum "$f/native-result.json" "$f/native-audit.gpvec" > "$f/replay-inputs.sha256"
 run_stage "field$field/replay" 120 "${gp[@]}" "$repo/$prior/check-native.gp"
 rg -q '^PASS80 native' "$f/replay.stdout"
 test -s "$f/function-circuit-certificate.gpvec"
done
printf 'PASS two-field fixed80 coordinate qualification; endpoint measurements and global certification separate.\n'
