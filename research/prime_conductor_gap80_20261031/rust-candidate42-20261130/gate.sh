#!/bin/bash
set -euo pipefail
out=${1:?fresh raw output directory}
repo=$(git rev-parse --show-toplevel)
cd "$repo"
test ! -e "$out"
test -z "$(git status --porcelain)" || { echo 'publish changes before numerical execution' >&2; exit 2; }
branch=$(git branch --show-current)
revision=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$revision" = "$remote"
mkdir -p "$out"
printf 'owner-authorized Git checkpoint\nbranch=%s\ncommit=%s\nremote=%s\n' "$branch" "$revision" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
study=research/prime_conductor_gap80_20261031
# The executed e33 binary is frozen. Bind its build inputs to their recorded
# committed bytes, independently of later unused working-tree implementations.
# Runtime binaries, fixtures and actually executed checkers still hash in place.
compiled_source=9c16eb67568b22af94a95d02b2eed86ac8c3e958
printf 'compiled_source=%s\n' "$compiled_source" > "$out/compiled-source.txt"
while read -r expected file; do
  case "$file" in
    src/*|research/prime_conductor_gap80_20261031/rust-runtime-20261129/focused/*)
      actual=$(git show "$compiled_source:$file" | sha256sum | cut -d' ' -f1)
      test "$actual" = "$expected" || { echo "frozen compiled source mismatch: $file" >&2; exit 2; }
      printf '%s@%s: OK\n' "$file" "$compiled_source" >> "$out/source-check.txt"
      ;;
    *) printf '%s  %s\n' "$expected" "$file" | sha256sum -c - >> "$out/source-check.txt" ;;
  esac
done < "$study/rust-candidate42-20261130/run-manifest.sha256"
sha256sum -c "$study/rust-runtime-20261129/reference-fixtures.sha256" > "$out/reference-check.txt"
sha256sum -c "$study/rust-runtime-20261129/pari-data.sha256" > "$out/pari-data-check.txt"
sha256sum "$study/rust-candidate42-20261130/README.md" "$study/rust-candidate42-20261130/gate.sh" "$study/rust-candidate42-20261130/run.sh" "$study/rust-candidate42-20261130/check-source.gp" > "$out/pre-call.sha256"
