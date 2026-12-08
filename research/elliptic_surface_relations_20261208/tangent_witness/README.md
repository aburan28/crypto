# Tangent-cone witness predicate

This C++17 prototype tests whether a supplied section class vanishes on the
marked Weierstrass fiber. It uses a homogeneous interpolation system on the
nine base points of a cubic pencil. The origin is [0:1:0], six affine marks
are fixed, and the remaining two are the target and its residual.

The degree-m part at the origin is the tangent cone, where m is the
multiplicity at the origin. The source Weierstrass cubic has tangent
direction (1:0) in local (X,Z) coordinates. The predicate is therefore
whether the coefficient of X^m in the cone vanishes.

## Replay

Run from this directory.

```sh
set -e
build_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror tangent_witness.cpp -o "$build_dir/tangent_witness"
sha256sum -c SHA256SUMS
for mode in full cached determinant; do
  cat fixtures-20261205.tsv fixtures-20261206.tsv |
    "$build_dir/tangent_witness" "$mode" > "$build_dir/$mode.out"
  cmp "$build_dir/$mode.out" "$mode.expected"
done
```

A fixture row records the prime, section degree, nine multiplicities, eight
affine point pairs, and expected predicate bit. The two panels are derived
from the seeds of [PR #6960](https://github.com/isogeny-labs/crypto/pull/6960).
For each of its eight curves, keep the first six archived marks. At each
height 4, 6 and 8 select the first 16 classes in enumeration order with
nonzero target coefficient and an admissible positive target. Pair each with
the first admissible negative target in scalar order. The fixture builder
used exhaustive toy scalar labels to choose the panel. Direct point sums
checked its expected bits. The classifier reads coordinates and classes,
with the expected bit used only to check the result.

The full mode eliminates all interpolation rows together. The cached mode
computes a basis for the fixed-row nullspace, projects the moving rows into
that basis, and lifts the solution back to the original monomials. It reuses
the fixed basis whenever field, degree, origin multiplicity, fixed marks and
fixed multiplicities agree.

Counters describe assembled Taylor cells and modular multiply-add or
multiply-subtract updates. They exclude pivot scaling, Taylor entry
arithmetic, field inverse tables and input overhead. The zero target-width
fields in full mode mean no reduced system was built. These are operation
counts for checking supplied classes.

## Reduced determinant

The determinant mode intersects the fixed-row nullspace with the
hyperplane where the source-direction coefficient is zero. It builds
that basis once per fixed configuration. Restricting the moving Taylor
rows to this basis gives a square matrix. For the admitted fixtures the
full interpolation kernel is one-dimensional, so singularity of this
matrix is equivalent to vanishing of the coefficient on the section.
This mode tests the coefficient without reconstructing the section or
checking the rest of the tangent cone. The full and cached modes retain
those checks.

All three modes reproduce every predicate on the same panel. The
determinant mode builds moving systems of widths 1–9. Its counted
fixed elimination, projection and online elimination updates sum to
372,756, compared with 478,903 for the cached reconstruction mode.
These counters do not price total runtime or witness selection.
