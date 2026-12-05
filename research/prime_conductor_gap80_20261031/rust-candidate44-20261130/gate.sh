#!/bin/bash
set -euo pipefail
out=${1:?fresh stage directory}
repo=$(git rev-parse --show-toplevel)
cd "$repo"
test ! -e "$out"
test -z "$(git status --porcelain)" || { echo 'publish source/input checkpoint first' >&2; exit 2; }
revision=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$revision" = "$remote"
# Refuse overlapping native experiment jobs. Qualifying evidence is reused unchanged.
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench)' > /dev/null; then
  echo 'a numerical experiment is already active' >&2; exit 2
fi
mkdir -p "$out"
printf 'owner-authorized Git checkpoint\nbranch=%s\ncommit=%s\nremote=%s\n' "$branch" "$revision" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
study=research/prime_conductor_gap80_20261031/rust-candidate44-20261130
compiled_source=bf8c54f3bad6e06bbdd564ba9de522d4713cbfc5
printf 'compiled_source=%s\n' "$compiled_source" > "$out/compiled-source.txt"
while read -r expected file; do
  case "$file" in
    src/*|research/prime_conductor_gap80_20261031/rust-runtime-20261129/focused/*)
      actual=$(git show "$compiled_source:$file" | sha256sum | cut -d' ' -f1)
      test "$actual" = "$expected" || { echo "compiled source mismatch: $file" >&2; exit 2; }
      printf '%s@%s: OK\n' "$file" "$compiled_source" >> "$out/source-check.txt" ;;
    *) printf '%s  %s\n' "$expected" "$file" | sha256sum -c - >> "$out/source-check.txt" ;;
  esac
done < "$study/run-manifest.sha256"
sha256sum -c "$study/prerequisites.sha256" > "$out/prerequisite-check.txt"
sha256sum -c research/prime_conductor_gap80_20261031/rust-runtime-20261129/reference-fixtures.sha256 > "$out/reference-check.txt"
sha256sum -c research/prime_conductor_gap80_20261031/rust-runtime-20261129/pari-data.sha256 > "$out/pari-data-check.txt"
sha256sum "$study/README.md" "$study/gate.sh" "$study/run.sh" "$study/maps.sh" > "$out/pre-call.sha256"
