# Ulmer trace and Frobenius toy replay

The fixture programs use C++17 field and curve arithmetic on small
Legendre curves. Markings use seed 20261208 and the direct control uses
seed 20261209. Run from this directory.

```sh
set -e
build_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror ulmer_trace.cpp -o "$build_dir/ulmer_trace"
sha256sum -c SHA256SUMS
"$build_dir/ulmer_trace" lift > "$build_dir/lift.out"
cmp "$build_dir/lift.out" lift.expected
for mode in active inactive compare; do
  "$build_dir/ulmer_trace" "$mode" < compatible.tsv > "$build_dir/$mode.out"
  cmp "$build_dir/$mode.out" "$mode.expected"
done
```

The lift mode enumerates toy targets and their group orders for validation.
It uses only point coordinates, the odd group order and a sampled
calibration to build an Ulmer marking for each query. Its columns are
prime, smooth fibers, odd-primary points, nonidentity points, calibration
trials, maximum trials on a fiber, negative signs, and largest odd part.

The torsion modes read prime, square root of the parameter, parameter,
prime subgroup order, and curve order. Each row gives four seeded marking
samples for the specified Frobenius branch. Output columns are prime,
parameter, subgroup order, zero-based sample index, and whether the
projected torsion was the identity. These are algebraic validations on
toy inputs.

The compare mode replays the inactive samples and adds one independent
uniform point of E(F_(p⁴)) per sample. Its last column indicates whether
the direct Frobenius projection gives the identity. The summary also
reports the separate counts of marking draws, direct point proposals,
and quartic nonresidue proposals. Each type of proposal has different
arithmetic costs.
