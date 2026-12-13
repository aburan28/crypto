# Height-four counterexamples on the original elliptic K3

The [first frozen pencil](../smoothness_k3_20261206/fixtures.tsv) has points with smaller rational lifts than the rank-nine subgroup in [#7004](https://github.com/isogeny-labs/crypto/pull/7004) predicts. The [report](REPORT.pdf) gives the section coordinates on page 1, the lattice argument on pages 2 and 4, and the Frobenius computation on page 3. Computations are producer-replayed on one toy fixture and remain `[pcc:unverified]`.

## What the certificates settle

Fix seed 20261205, field order 1021 and fibre parameter zero. A point is smooth at cap H if some section over the rational function field specializes to it with Shioda height at most H. The new section through (0,370) reduces the planted minimum from eight to four. A second height-four section through (201,359) gives a point absent from the planted ball through eight. Both have denominator one. These two comparisons can be checked using the Rust geometry and planted enumeration alone. `[pcc:unverified]`

| Cap | Planted points | Full rational points | Additional points |
| ---: | ---: | ---: | ---: |
| 4 | 257 | 287 | 30 |
| 6 | 397 | 629 | 232 |
| 8 | 1,025 | 1,061 | 36 |

The proof uses the Tate theorem and Artin–Tate formula to obtain rank eleven and a determinant constraint. The orthogonal projection away from the ten explicit directions has squared length at least 39 for every section outside their span. This supplies completeness through eight. At cap eight the only misses among the 1,063 points were (173,74) and (173,947). `[pcc:unverified]`

The earlier bounded polynomial trials in [#7803](https://github.com/isogeny-labs/crypto/pull/7803) timed out. Here the extra section comes from a bisection. On the rational model on page 2, use the trace point with ascending numerator and denominator coefficients

```text
X = [543,832,101,270,330]
Y = [565,417,940,456,402,906,246]
Z = [302,1]
```

Writing x = X/Z² and y = Y/Z³, choose a slope u = (977 Z² − c)/Z, where c is the remainder of Y/X modulo Z². The line through (x,−y) cuts out two other points with abscissa discriminant u⁴ − 6xu² − 8yu − 3x² − 4a = 650 Z² D. It splits on the double cover. The two branches give S and its conjugate. Subtract S from the pullback of the rational section with coefficients [987,968,114] and [305,231,581,290] to get the priority witness W. The verifier accepts the section coefficients as certificate data and tests them directly on the original model. `[pcc:unverified]`

## Reproduce from the repository root

The [Rust test](../smoothness_fp_20261205/native/surface-sections/src/intrinsic/higher/original/full.rs) uses the original cubic-pencil conversion and curve arithmetic. It checks the section identities, the intersection and deck calculations, and the minimum through eight for every fibre point by exhaustive labels and a two-factor lookup. This part needs only the standalone Rust crate.

```sh
cargo test --release --manifest-path research/smoothness_fp_20261205/native/surface-sections/Cargo.toml full_height_certificates -- --nocapture
```

The two lines in [coverage.txt](coverage.txt) list cumulative classes, cumulative points and six cost counters in order. These count stored labels, distinct keys, setup group additions including doublings and identity calls, direct probes, translated probes with one group addition each, and pair heights evaluated. The lookup uses the same public fibre, order of enumeration and stopping rule for the two bases. Its setup begins with supplied generators. Discovery, independent verification and query work have distinct costs. The earlier exits depend on label order and coverage. No runtime comparison is inferred. `[pcc:unverified]`

The second check needs a 64-bit host, Rust, C++17 and the FLINT development package. Tested with Rust 1.100.1, GCC 14.2 and FLINT 3.1.3. From this study directory run the following in Bash.

```bash
set -euo pipefail
build=$(mktemp -d)
g++ -std=c++17 -O3 -Wall -Wextra traces.cpp -lflint -o "$build/traces"
rustc --edition=2021 -O -C overflow-checks=yes certify.rs -o "$build/certify"
"$build/traces" | "$build/certify" | diff -u frobenius.txt -
sha256sum -c SHA256SUMS
```

The FLINT kernel regenerates all 36 entries of [traces.json](traces.json). This archived reference came from the earlier standalone Python and python-flint calculation. The Rust checker compares every entry, checks the first character sum by direct counting, reconstructs the reciprocal polynomial and tests the determinant arithmetic. See [frobenius.txt](frobenius.txt) for the native result. The geometric implications of these checks are written proofs. `[pcc:unverified]`

Build [REPORT.tex](REPORT.tex) twice with pdflatex. The figure uses the same counts as coverage.txt.
