# Exactly 13 height-16 classes on K3 fixture 8

[Three-page report and chart](REPORT.pdf) · [TeX](REPORT.tex) · [Dictionary](records/witness) · [Signed answers](records/selected.tsv) · [Integer checker](verify.rs) · [Proof transcript](records/verified.txt) [pcc:unverified]

**Thirteen classes are necessary and sufficient** on [fixture 8](../smoothness_k3_20261206/fixtures.tsv) over the field of 8,191 elements. Use the same dictionary on every fibre. Keep all 272 original signed factors and the [5,504 genuine triples through height 14](../smoothness_k3_pairfree_20261212/records/grid.tsv) up to sign. Allow no genuine pair additions. Count each new height-16 triple once up to sign. Each reachable point must still have a word of at most two letters at its original minimum section height. [pcc:unverified]

The [old interval](../smoothness_k3_top_20261212/) was 9 to 14. The new dictionary covers all 67,113,011 reachable points, including infinity. The remaining 48,958 smooth-fibre points are outside the specialization image. Parameters 908 and 1547 are singular. The four resolved surfaces now need between 28 and 50 top classes in total, with separate dictionaries. The gap lies on fixture 4. Fixtures 1, 2, 3 and 6 stay unresolved. This is a finite result with no general smoothness or speed claim. [pcc:unverified]

## Construction

Only 390 negation orbits on 32 finite fibres fail at triple cap 14. They contain 386 ordinary pairs and four fixed points. Of the 776 signed targets, 284 have old length three and 492 have old length four. The [earlier trace replay](../smoothness_k3_top_20261212/replay.sh) retains all 486 tied labels, generates 214,726 unordered signed words and checks 426,020 signed specializations. It includes both signs, repetitions and two distinct top classes. It finds no repetition of a top class in these rows. [pcc:unverified]

A restricted binary cover using singleton supports found the candidate. This discovery run used HiGHS 1.10.0 on `single.lp` with parallelism off, 390 rows, 3,015 undominated columns and 76,100 incidences. The run took 4,607 nodes and 802,398 LP iterations. The [upper checker](upper.rs) scans all words, including those using two top classes, and finds 774 admissible words on the representatives. It selects one with one top occurrence per row, verifies the labels and their heights and evaluates the signed primitive polynomials on the [original model](../smoothness_k3_two_20261211/geometry.rs) for all 776 targets. [pcc:unverified]

The [impact table](records/impact.tsv) counts assignments and losses on deletion after retrying every admissible word. For example, slot 24046 serves 134 targets but only 32 depend on it in this dictionary. The last column gives the first lost one-based orbit. These losses test necessity within the witness. Global minimality follows separately. [pcc:unverified]

## Exclusion of 12

For a word, take the set of its absolute height-16 slots. Every discarded superset contains an actual smaller support of the same row. It therefore suffices to satisfy one minimal support per row. The [previous checker](../smoothness_k3_top_20261212/check.rs) reconstructs all words and minimal supports. [pcc:unverified]

1. [Project](project.rs) each singleton to its column and credit each two-element support to at least one endpoint. Replace a column by a containing one, including equal columns and empties. The scores only guide this relaxation. They came from the singleton LP row duals rounded after multiplication by ten million, with 150,000 added per row. The script takes the saved integers directly. It orders edges by decreasing score then decreasing smaller initial endpoint load, skips already credited edges and assigns the rest to the lighter endpoint. [pcc:unverified]
2. [Check](verify.rs) a total map from the 16,288 slots to 9,188 projected columns. For each of the 113,002 singleton and 92,734 joint supports, at least one mapped endpoint covers its row. This implication includes every feasible original solution. Its image can only shrink in cardinality. Of the original slots, 920 never occur in a minimal support and 930 have empty projected columns. No inverse implication is used. [pcc:unverified]
3. [Generate](generate.rs) an exhaustive binary tree on projected columns. Read each file in preorder. `B j` has two children, inclusion first. `P n` substitutes part n under the current decisions. `L i w ...` lists sparse positive integer weights on zero-based rows. Each split is fresh on its path. Every referenced subtree is checked once in the full run. The root file is `part-0`. [pcc:unverified]
4. With `a` columns selected, zero all weights on rows they cover. Let `W` be the remaining sum and `M` the largest weight sum in a free column, or zero if there is none. Every completion needs `W ≤ (12 − a) M`. Every leaf has `W` strictly larger. The checker parses each weight as an unsigned 32-bit integer, rejects duplicates, uses checked subtraction and sums in 64 bits. Even 12 times 390 times the largest allowed weight fits in 45 bits. It checks complete file consumption and both branches. Solver statuses and numerical tolerances have no role in acceptance. [pcc:unverified]

The [projection](records/projection.txt) used 53,649,759 containment tests. The clean generator made 105,401 LP calls. The tree has 52,700 branches, 52,701 leaves and depth 77. The independent scan read 4,224,780 weights and checked 482,880,792 free column loads. The least strict surplus was 118. The per-part transcript columns are part number, splits, leaves, greatest total depth, nonzero weights, free column loads and minimum surplus. The [78 files](PROOF.sha256) total 51,008,600 bytes and are regenerated outside Git. Digests identify the reference proof. They cannot establish exclusion by themselves. [pcc:unverified]

## Replay

Use recent stable Rust and Cargo, Bash and GNU coreutils. Include the earlier `research/smoothness_k3_*` directories and `research/smoothness_fp_20261205` in a sparse checkout. Allow about 7 GB for a full run. Work from this directory and use fresh output directories. [pcc:unverified]

Only generation requires a numerical library. The reference used the native Debian amd64 build of HiGHS with 32-bit indices. These commands unpack the pinned library locally.

```sh
libroot=$(mktemp -d)
pkg=libhighs1_1.10.0+ds-1_amd64.deb
curl -fsSL "https://deb.debian.org/debian/pool/main/h/highs/$pkg" -o "$libroot/$pkg"
echo "760c6c172f3895a71e0be69d119b27f56d51e1fb14227ae7ea97d13c9490ce9c  $libroot/$pkg" | sha256sum -c -
dpkg-deb -x "$libroot/$pkg" "$libroot"
lib="$libroot/usr/lib/x86_64-linux-gnu"
ln -s libhighs.so.1 "$lib/libhighs.so"
d=$(mktemp -d)
HIGHS_LIB="$lib" EXPORT_DIR="$d" bash replay.sh
"$d/read" "$d" 655 67 3136
"$d/read" "$d" 655 67 5055
"$d/read" "$d" 627 5737 0
"$d/read" "$d" 8191 O O
```

The [reader](read.rs) is for fixture 8 only. Supply the directory, parameter, x and y. Use 8191 for infinity and `O O` for the identity. The output gives signed slots and primitive coefficients in ascending order. Nonresidual queries go to the earlier reader at pair cap zero and triple cap 14. [pcc:unverified]

To reuse a clean [prior export](../smoothness_k3_top_20261212/replay.sh), set `PRIOR_DIR` to that study's output directory. To check an existing proof without HiGHS, set `PROOF_DIR` to the directory containing the part files. These options are independent. Keep both inputs in place because the script creates symlinks. Numerical versions may change the search tree. The verifier checks the integer certificate before the script compares reference hashes. Passing any part numbers after the directory to the verifier performs a partial diagnostic only.

For example, after the full run, reproduce the check and package a smaller solver-free replay with GNU tar and zstd.

```sh
PRIOR_DIR="$d/top" PROOF_DIR="$d" bash replay.sh
bash bundle.sh "$d" fixture8-check.tar.zst
tar --zstd -xf fixture8-check.tar.zst
bash fixture8/check.sh
```

The [portable bundle](bundle.sh) checks both bounds from supplied cases, supports and polynomial catalogs. It assumes their completeness. The full replay regenerates them from traces and exercises the fallback reader. The [session log](../../docs/session-logs/2026-12-12.md) records the clean runs. Research-kb MCP and Lean were unavailable. All proof checks here are executable Rust. Rebuild the report with two runs of `pdflatex -halt-on-error REPORT.tex`.
