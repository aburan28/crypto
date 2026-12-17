# Lattice Gaussian sums for the elliptic-net `L[1/2]` ECDLP algorithms

A native Rust kernel for the two lattice routines that both `L[1/2]`
preprints rest on:

- Zhang, *Elliptic Curve Discrete Logarithms in `L[1/2]` Time*, 16 December
  2026 (hexagon `2612.02490v1`; TeX imported by #8444): Appendix A.
- Kiltz, *Elliptic Curve Discrete Logarithms in `L[1/2, 2]` Time*, 16 December
  2026 (hexagon `2612.03048v1`): Appendices F, G and H. Its Theorem G.1 is
  Zhang's Theorem A.1; its Lemma F.1 is Zhang's linear-phase routine with
  different constants.

This is layer G of the acceleration map in #8507
(`research/elliptic_net_lhalf_fast_20261216/README.md`). It does not use that
pull request's code. Every statement below is an unverified assertion
`[pcc:unverified]`: nothing here has a `PCC-*` record.

## What is implemented

| Module | Content |
|:--|:--|
| `rat.rs` | Exact rationals on 128-bit numerator and denominator; an operation that does not fit panics with its name. |
| `linalg.rs` | Exact rational matrices: product, quadratic form, determinant, inverse, block composition, positive definiteness (Sylvester). |
| `closest.rs` | Exact minimum and **every** minimizer of a rational coset. [`closest`]: a certified box from `det / tr^(r-1)`. [`closest_blocks`]: the cosets produced by Poisson summation, enumerated block by block. |
| `linear.rs` | `T(G, F, c, xi) = sum_{x in F Z^r + c} exp(-pi \|\|x\|^2_G) e(xi^t x)` by half-translate doubling from `tau = 2^J` to `tau = 1`, with the papers' constants `R, u, v, J, p0` under either paper's definitions (`Scheme`). |
| `quad.rs` | `sum_z exp(-pi \|\|z - a\|^2_A) e(Q(z))`: the stopping rule, the Gram entries by Poisson summation, the single-child recursion, the parent sum from one Gram column. |
| `sections.rs` | The two finite checks of Sections 8 and 9 that the upstream `check_gaussian.py` labels `reciprocals` and `filters`. |

```sh
cargo test                                   # 11 unit and 7 integration tests
cargo test --test kernel -- --ignored --nocapture   # the counted work (ledger)
cargo test --test diagnose -- --ignored --nocapture # the diagnostics below
```

Local run: all pass, rustc 1.99.1, Apple M4 Pro, macOS 27.2, shared machine,
7.8 s for the integration suite. `cargo clippy --all-targets` and
`cargo fmt --check` are clean.

## What is exact and what is `f64`

Exact: cosets, minima, ties, `R, u, v, J, p0`, the Poisson data, the recursion
structure, the stopping rule. Approximate: the tables and the sums, in `f64`.

The papers specify dyadic fixed-point arithmetic with `p0` fractional bits.
That is not implemented, so no `2^{-t}` guarantee is made. Section "Error
growth" says what `f64` does give.

## How it is checked

Three oracles: brute-force truncated sums; the identities of the upstream
`experiments/ec-dlog-sqrt12/check_gaussian.py` (fetched 2026-12-17 from
`github.com/kzoacn/math`, path `experiments/ec-dlog-sqrt12`, SHA-256
`6c315426f89d872078c12e8c622e2b6936b69067fbaf6b84e295b73eb11e3155`); and the
closed forms the papers state.

| Test | What it checks | Result |
|:--|:--|:--|
| `half_translate_doubling_identity` | The 24 pairs of `doubling()`: `M_tau^2 = sum_b w_b M_2tau M_2tau` and `M_tau Z_tau = sum_b w_b Z_2tau Z_2tau`, exact `d_{h,a}`, including a tie and a vanishing complex sum. | residual below `1e-9` on every pair (upstream: `1e-65`) |
| `lattice_sum_matches_direct_sums` | `T` against brute force on the two upstream instances (rank 1) and on general data of ranks 2, 3 and 0; both schemes. | below `1e-9` |
| `poisson_form_coset_matches_direct_sum` | `T` on the Poisson coset of the upstream quadratic instance; a dense coset `B = 2 * 4^12 * 5/7` where the generic box refuses and the block routine returns the hand-computed minimum in under 100 candidates. | below `1e-9`; minimum exact |
| `gram_after_poisson_and_parent_from_one_column` | The upstream `gram()` instance (`A = 5/7`, `a = 1/3`): all four Gram entries `S_eps conj(S_eta)`; then the parent sum from one column, for `p = 12` and `p = 20`, both schemes. | Gram entries `1.9e-15` or better; parent `9.0e-10` (`p = 12`), `2.9e-9` (`p = 20`) |
| `two_variables` | The same in `s = 2`: sixteen Gram entries, then the parent sum. | below `1e-7` (see "Error growth") |
| `result_does_not_depend_on_the_inner_levels` | The inner sums' `J` moved over six orders of magnitude in `t`. | spread `0.0` |
| `limits_are_reported_not_misreported` | A center with a nine-digit prime denominator. | an error naming the 128-bit limit, never a number |
| `sections::identities_hold_in_f64` | 64 odd-frequency reciprocal identities; two damped interval filters. | below `1e-12`; `(75, 20)` and rounded `75` as upstream |
| unit tests | Rational and matrix arithmetic; ties; the hand-computed `u, v, J` of an instance; the papers' truncation inequality `U exp(-pi (2^J - 1) / R) < 2^{-p0} / 16` for both schemes at `t = 10, 40, 200`. | pass |

Two ports needed care.

- `filters()` forms `exp(pi * 34 * j / 3)` for `j < 48`, which is `e^1674`.
  The length-`N` inversion of a length-`r` table followed by that damping is
  the table followed by zeros, because `sum_b e(b (j' - j) / N)` is `N` when
  `N` divides `j' - j` and zero otherwise. The port uses that closed form; the
  intermediate is not representable in `f64`.
- `closest_blocks` exists because the generic certified box is useless on the
  Poisson cosets. Their metric is `diag(B, B^-1)`. The bound
  `det / tr^(r-1)` is then smaller than the true least eigenvalue by a factor
  near `B^2`, and the box has of order `(B/4)^(2s)` points, `B = 2 * 4^k A0`
  at depth `k`. Enumerating the primal block first and the dual block with
  the budget that is left, after an exact coordinate descent to a near-optimal
  point, keeps both boxes small: 3060 candidates for 480 cosets in the run
  below. A box above four million points is refused with its size.

## Counted work

Unit: one elementary evaluation (`exp` or a phase), or one doubling step (a
weight, two products, a square root or a division), or one candidate in a
closest-point enumeration. Not wall clock, which is not reported for a shared
machine.

The upstream quadratic instance, `p = 12`:

| quantity | Zhang | Kiltz |
|:--|--:|--:|
| `u`, `v`, `J`, `p0` of the inner sums (depth 0) | 22, 79, 40, 3595 | 22, 83, 40, 3775 |
| recursion depth reached (`h = 1`) | 10 | 10 |
| levels that returned zero | 0 | 0 |
| linear-phase calls (cosets of 8) | 480 | 480 |
| closest-point candidates | 3060 | 3060 |
| doubling steps | 45 120 | 45 120 |
| `exp` evaluations | 180 480 | 180 480 |
| phase evaluations | 660 | 660 |
| result | `0.8909807641665097 + 0.6451312167877217 i` | the same digits |
| residual against the direct sum over `[-18, 18]` (37 terms) | `9.0e-10` | `9.0e-10` |

The two schemes give identical digits here because `J` coincides; they differ
in `v` and therefore in `p0`, which `f64` does not use.

**On these toy instances the doubling costs more than brute force.** The
rank-one sum needs 160 doubling steps and 320 exponentials where the direct
sum needs 25 terms. That is expected: `J` is chosen so that the omitted mass
is `2^{-p0}/16` whatever the rank, and its value, 40, is far above what a
well-conditioned rank-one lattice needs. The routine is for the rank-`2s`
cosets of the recursion, where direct summation would need a box of
`(c * sqrt(B))^2s` terms growing with the depth. No speed-up is claimed and
no comparison with an external tool has been run. [pcc:unverified]

## Error growth

The doubling identity is quadratic in the complex table,
`Z_tau M_tau = sum_b w_b Z_2tau Z_2tau`, so a relative perturbation of `Z`
doubles at every level at which the tables change. `B` grows by `4` per level
of depth, which adds two such doubling levels per depth. Measured on the
upstream instance (`tests/diagnose.rs`):

| depth | worst Gram residual | relative error of the linear-phase sum |
|---:|---:|---:|
| 0 | `1.9e-15` | `3.7e-15` |
| 2 | `3.8e-14` | `6.2e-14` |
| 4 | `6.1e-13` | `1.0e-12` |
| 6 | `9.7e-12` | `1.6e-11` |
| 10 | `2.5e-9` | reference box too small |
| 11 | `1.0e-8` | |

A factor `4` per level of depth. On the pure lattice coset the real table is
exact to the last digit (`76.494630997401188 = sqrt(40960/7)`) while the
complex table, which equals it when the phase is zero, is off by the same
relative `1.6e-11`. This is the growth both papers pay for with
`p0 = P + (J + 5) v` fractional bits. With 53 fraction bits `f64` reaches
about `1e-9` at depth ten and about `1e-8` at depth eleven; deeper recursion
needs wider arithmetic. Two-float (double-double) tables would add 53 bits;
the papers' dyadic arithmetic with `p0` bits gives the `2^{-t}` bound.

## Limits

- `f64` tables: no `2^{-t}` guarantee. See above.
- Exact rationals have 128-bit numerator and denominator. For a center whose
  denominator has nine digits the kernel returns an error that names that
  range (`limits_are_reported...`); the depth at which it happens was not
  recorded. The papers use unbounded integers and the scaled integer metric
  of Appendix H.
- Closest points come from certified enumeration, exponential in the rank in
  the worst case, with a refusal above four million candidates. The
  Voronoi-cell preprocessing of Appendix A.2 and Appendix H, `2^{O(r)}`
  queries with polynomial bit length, is not implemented.
- A center far from every integer along the chosen path would make a child sum
  underflow `f64`. The recursion is written to return a named error then, but
  no test reaches that branch: the two nine-digit centers tested leave the
  128-bit range first. The recursion is exact there in the papers' arithmetic.
- Not present: the interval-constraint filters beyond the two identities
  ported in `sections.rs`, the common-weight tables, and any connection to
  the elliptic-net sphere sums. Nothing here supports the `L[1/2]` time bound.

## What the second preprint changes for this layer

Kiltz's Appendices F to H keep Zhang's linear-phase routine and quadratic
recursion. The constants differ: `u = ceil(log2 U)` against the least power of
two above `U`, `v = r + 3u + 16` against `r + 3u + 12`, and `h` is defined by
the largest absolute row sum of `A0^{-1}`. `Scheme` carries both; the unit
test `params_match_hand_computation` fixes both against a hand computation,
and `truncation_bound_of_the_papers_holds` checks the papers' inequality for
each. Everything above the lattice routines differs between the two papers:
Kiltz replaces Zhang's Tate-series, signed-cone and lifting layers (layers A
to F of the map in #8507) with the fourfold theta summation of his Sections 4
to 15. That part is not read beyond the statements and is not implemented.

## Sources checked

- Primary, read in full: `gaussian.tex` of Zhang (upstream tag
  `ec-dlog-sqrt12-v1`, in `research/elliptic_net_lhalf_20261216/upstream/`);
  Appendices F, G, H and Sections 1 and 23 of Kiltz, from the text supplied by
  the owner on 2026-12-17 (identifier `hexagon:2612.03048v1` as printed in
  that text; a web search on 2026-12-17 did not find the record, so the
  listing and any later version were not consulted).
- Upstream code: `experiments/ec-dlog-sqrt12/check_gaussian.py`,
  `finite-tests.txt`, `README.md`, fetched 2026-12-17.
- This repository: #8444 (import and Sections 3 to 4 toy), #8507 (fast exact
  kernels and the acceleration map), `research/elliptic_net_lhalf_20261216/`.
- Sources checked (KB): unavailable in this runtime. The `research-kb` MCP
  server is not loaded and the catalog was last refreshed 2026-11-20, before
  both preprints; the paper TeX and the upstream repository were used.
