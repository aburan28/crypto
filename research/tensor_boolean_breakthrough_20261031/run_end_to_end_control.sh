#!/usr/bin/env bash
# Deterministic correctness control only; no timing/benchmark claims.
set -euo pipefail
if [[ $# != 1 ]]; then
  echo "usage: $0 NEW_OUTPUT_DIRECTORY" >&2
  exit 2
fi
study_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
output_dir=$(realpath -m -- "$1")
if [[ -e "$output_dir" ]]; then
  echo "refusing to overwrite existing evidence: $output_dir" >&2
  exit 2
fi
for tool in rustc lake sha256sum git; do command -v "$tool" >/dev/null; done
mkdir -p -- "$output_dir/native"
{
  date -u +'%Y-%m-%dT%H:%M:%SZ'
  git -C "$study_dir" rev-parse HEAD
  rustc --version
  echo 'scope: deterministic finite correctness control; partial source-operation costs'
} > "$output_dir/environment.txt"
# Hash local study sources before execution and check them again on completion.
for source in "$study_dir"/*.rs "$study_dir"/lean/*.lean \
    "$study_dir/lean/lake-manifest.json" "$study_dir/lean/lean-toolchain" \
    "$study_dir/run_end_to_end_control.sh"; do
  sha256sum "$source"
done > "$output_dir/source.sha256"
cp -- "$study_dir/end_to_end_control.rs" "$study_dir/decomposition_control.rs" "$output_dir/native/"
rustc --edition=2021 --test "$output_dir/native/end_to_end_control.rs" -o "$output_dir/native-tests"
"$output_dir/native-tests" > "$output_dir/native-tests.log" 2>&1
rustc --edition=2021 "$output_dir/native/end_to_end_control.rs" -o "$output_dir/producer"
chmod a-w "$output_dir/producer"
sha256sum "$output_dir/producer" > "$output_dir/producer-before.sha256"
"$output_dir/producer" --transcripts > "$output_dir/transcript.txt"
"$output_dir/producer" --decomposition > "$output_dir/howell-fixtures.txt" 2> "$output_dir/partial-costs.txt"
(
  cd -- "$study_dir/lean"
  lake env lean --version >> "$output_dir/environment.txt"
  cp -- lean-toolchain lake-manifest.json "$output_dir/"
  # Retain dependency overlays rather than silently claiming a pristine pin.
  mkdir -- "$output_dir/dependencies"
  for package in .lake/packages/*; do
    [[ -d "$package" ]] || continue
    if git -C "$package" rev-parse --git-dir >/dev/null 2>&1; then
      name=$(basename -- "$package")
      git -C "$package" rev-parse HEAD > "$output_dir/dependencies/$name.commit"
      git -C "$package" status --porcelain > "$output_dir/dependencies/$name.status"
      git -C "$package" diff HEAD --binary > "$output_dir/dependencies/$name.patch"
    fi
  done
  lake build MachineCollectorReplay > "$output_dir/lean-build.log" 2>&1
  cat > "$output_dir/Axioms.lean" <<'LEAN'
import MachineCollectorReplay
#print axioms checkTranscriptScalars_sound
#print axioms replayStep
#print axioms TensorBoundaryBounds.ToyCurve.group_torsion
#print axioms TensorBoundaryBounds.MatrixCertificate.recoveryCheck_sound
LEAN
  lake env lean "$output_dir/Axioms.lean" > "$output_dir/axioms.log" 2>&1
  lake env lean --run MachineCollectorReplay.lean "$output_dir/transcript.txt" > "$output_dir/lean-replay.log" 2>&1
  for package in .lake/packages/*; do
    [[ -d "$package" ]] || continue
    name=$(basename -- "$package")
    if [[ -f "$output_dir/dependencies/$name.commit" ]]; then
      git -C "$package" rev-parse HEAD | cmp - "$output_dir/dependencies/$name.commit"
      git -C "$package" status --porcelain | cmp - "$output_dir/dependencies/$name.status"
      git -C "$package" diff HEAD --binary | cmp - "$output_dir/dependencies/$name.patch"
    fi
  done
)
sha256sum -c "$output_dir/producer-before.sha256" > "$output_dir/producer-check.log"
sha256sum -c "$output_dir/source.sha256" > "$output_dir/source-check.log"
sha256sum "$output_dir/transcript.txt" "$output_dir/howell-fixtures.txt" \
  "$output_dir/partial-costs.txt" "$output_dir/native-tests.log" \
  "$output_dir/lean-replay.log" "$output_dir/axioms.log" > "$output_dir/evidence.sha256"
printf 'Completed finite control. Evidence: %s\n' "$output_dir"
cat "$output_dir/lean-replay.log"
printf '%s\n' 'Review axioms.log and dependency overlays; costs remain partial and no scaling bound follows.'
