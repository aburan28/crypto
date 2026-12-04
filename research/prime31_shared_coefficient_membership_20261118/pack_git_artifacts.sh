#!/usr/bin/env bash
# Convert raw files above GitHub's single-file limit into deterministic gzip
# chunks, verifying reconstruction before removing the uncompressed source.
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "usage: $0 <artifact-dir> <archive-dir>" >&2
  exit 2
fi

artifact_dir="$1"
archive_dir="$2"
chunk_bytes=94371840

[ -d "$artifact_dir" ] || { echo "missing artifact directory: $artifact_dir" >&2; exit 2; }
[ ! -e "$archive_dir" ] || { echo "refusing existing archive directory: $archive_dir" >&2; exit 2; }
mkdir -p "$archive_dir"

manifest="$archive_dir/RAW_ARTIFACT_MANIFEST.tsv"
printf 'original_path\toriginal_bytes\toriginal_sha256\tstorage\tstored_path\tstored_bytes\tstored_sha256\n' >"$manifest"

while IFS= read -r -d '' file; do
  rel="$(realpath --relative-to=. "$file")"
  rel_inside="$(realpath --relative-to="$artifact_dir" "$file")"
  bytes="$(stat -c %s "$file")"
  original_sha="$(sha256sum "$file" | cut -d' ' -f1)"
  if [ "$bytes" -le "$chunk_bytes" ]; then
    printf '%s\t%s\t%s\traw\t%s\t%s\t%s\n' \
      "$rel" "$bytes" "$original_sha" "$rel" "$bytes" "$original_sha" >>"$manifest"
    continue
  fi

  archive_abs="$archive_dir/$rel_inside.gz"
  mkdir -p "$(dirname "$archive_abs")"
  gzip -n -9 -c "$file" >"$archive_abs"
  split -b "$chunk_bytes" -d -a 4 "$archive_abs" "$archive_abs.part-"
  rm -f -- "$archive_abs"

  reconstructed_sha="$(cat "$archive_abs".part-* | gzip -dc | sha256sum | cut -d' ' -f1)"
  [ "$reconstructed_sha" = "$original_sha" ] || {
    echo "reconstruction hash mismatch for $file" >&2
    exit 2
  }
  for part in "$archive_abs".part-*; do
    part_rel="$(realpath --relative-to=. "$part")"
    part_bytes="$(stat -c %s "$part")"
    part_sha="$(sha256sum "$part" | cut -d' ' -f1)"
    printf '%s\t%s\t%s\tgzip-split\t%s\t%s\t%s\n' \
      "$rel" "$bytes" "$original_sha" "$part_rel" "$part_bytes" "$part_sha" >>"$manifest"
  done
  rm -f -- "$file"
done < <(find "$artifact_dir" -type f -print0 | sort -z)

sha256sum "$manifest"
