#!/usr/bin/env bash
# Build a portable check of both bounds from an already verified export.
set -euo pipefail
test "$#" = 2 || { echo 'Usage: bash bundle.sh EXPORT_DIR ARCHIVE.tar.zst'; exit 2; }
d=$(cd "$1" && pwd)
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
root=$tmp/fixture8
mkdir -p "$root/study/input/top/free/triples/two"
cp -r project.rs upper.rs verify.rs PROOF.sha256 EXPORTS.sha256 records "$root/study/"
for f in smoothness_k3_two_20261211/geometry.rs smoothness_k3_dictionary_20261211/records/atoms.tsv; do
    install -D -m644 "../$f" "$root/$f"
done
input=$root/study/input
cp "$d"/part-* "$input/"
cp "$d"/top/{cases,catalog,support,pool}-8.tsv "$input/top/"
cp "$d/top/free/triples/two/catalog-8.tsv" "$input/top/free/triples/two/"
grep -E '  (cases|catalog|support|pool)-8.tsv$' ../smoothness_k3_top_20261212/EXPORTS.sha256 > "$input/top/SHA256SUMS"
grep '  catalog-8.tsv$' ../smoothness_k3_two_20261211/EXPORTS.sha256 > "$input/top/free/triples/two/SHA256SUMS"
(cd "$input" && sha256sum --quiet -c "$here/PROOF.sha256")
cat > "$root/check.sh" <<'CHECK'
#!/usr/bin/env bash
# Conditional on the supplied support and model exports.
set -euo pipefail
cd "$(dirname "$0")/study"
(cd input/top && sha256sum --quiet -c SHA256SUMS)
(cd input/top/free/triples/two && sha256sum --quiet -c SHA256SUMS)
(cd input && sha256sum --quiet -c ../PROOF.sha256)
for name in project upper verify; do
    rustc --edition=2021 -O -C overflow-checks=yes "$name.rs" -o "$name"
done
./project input --discovery
./project input
./upper input
cmp records/selected.tsv input/selected.tsv
cmp records/impact.tsv input/impact.tsv
(cd input && sha256sum --quiet -c ../EXPORTS.sha256)
./verify input > checked.txt
cmp records/verified.txt checked.txt
tail -1 checked.txt
CHECK
tar --sort=name --mode='u=rwX,go=rX' --mtime='2026-12-12 00:00Z' --owner=0 --group=0 -C "$tmp" -cf - fixture8 | zstd -q -5 -T1 -c > "$2"
sha256sum "$2"
