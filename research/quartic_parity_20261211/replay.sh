set -eu
sha256sum -c FROZEN.sha256
sha256sum -c NATIVE.sha256
for n in branch witness extra check
do
  rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$n.rs" -o "$n"
  "./$n" > "$n.replay"
  diff -u "$n.txt" "$n.replay"
done
