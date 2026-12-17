# Fast exact kernels for the elliptic-net L[1/2] ECDLP port

Exact finite checks on toy and small instances. Nothing here implements the
theta and lattice-Gaussian-sum evaluation of Sections 5-10 and Appendix A, so
nothing here supports the `L[1/2]` time bound or any practical-crossover
statement. [pcc:unverified]

Builds on #8444, whose `src/cryptanalysis/elliptic_net_lhalf.rs` is the exact,
unaccelerated Sections 3-4 toy over prime fields. PR #8507 adds the kernels
below as submodules of that file, declared with explicit `#[path]`, so
`src/cryptanalysis/mod.rs`, `Cargo.toml` and `Cargo.lock` are untouched (the
open #8446, #8447 and #8448 each edit `mod.rs` and refresh the pinned transfer
digests). Conductor task T-14005.

## What was added

| File | Content |
|:--|:--|
| `elliptic_net_lhalf/field.rs` | `Field` trait; `Fp` (`p < 2^32`, inverse by Euclid, Tonelli–Shanks); `Fq` = `F_{p^m}` in the power basis, `m <= 8`, with a deterministic search for the least irreducible modulus (Rabin's test); `Counted`, a wrapper that tallies multiplications and inversions. Characteristics 2 and 3 take no special case. |
| `elliptic_net_lhalf/curve.rs` | Long Weierstrass curve over any field: discriminant, group law valid in every characteristic (a point with `Z = 2y + L(x) = 0` is its own negative and doubles to `O`), and `#E(F_q)` by enumerating abscissae (quadratic character in odd characteristic, absolute trace of `N/L^2` in characteristic two). |
| `elliptic_net_lhalf/net.rs` | Generic rank-1 and rank-2 net: confluent determinant (3.2) for L1 norm at most 4, Ward halving above it, memoized. `Net::line(w, a, m0, m1)` evaluates `W_{m w + a}` along an affine family at a bounded number of field operations per point, from (3.7) on `(m w + a, w, 2 w)`; a zero denominator falls back to the recursion for that point. |
| `elliptic_net_lhalf/search.rs` | Parameters (4.1); `Gate::omega`, the weight `Omega(v)` through the telescoped product of Proposition 3.2 (zero off the zero set of `W_v`, closed form on it); `Gate::omega_range`, one line evaluation per range with the closed form at the hits; sphere sums assembled from the nonzero terms; `recover_order`, `search_log` (Section 4.2) and `solve` (Section 4.1: point count in, 2- and p-blocks by digit recovery, odd block by the sphere search, CRT), returning the least `x` with `[x]P = Q` or absence, and `ord(P)` in both cases. |
| `elliptic_net_lhalf/fast_tests.rs` | The tests, with the fixed seeds in `SEEDS`. |

One defect in the merged module is fixed in the same change: `Curve::new`
subtracted the `9 b2 b4 b6` term of the discriminant, so it rejected smooth
curves with `b2 b4 b6 != 0`, for example `y^2 + xy = x^3 + x + 1` over `F_71`
(`Delta = -424 = 2`). Test `fast_reference_discriminant_regression`.

## How it is checked

The module is `std`-only and builds on its own:

```sh
rustc --edition 2021 --test src/cryptanalysis/elliptic_net_lhalf.rs -o /tmp/enl_test
/tmp/enl_test                                   # 17 passed, 0 failed, 2 ignored
/tmp/enl_test --ignored --nocapture             # the two opt-in ledger tests
```

Local run of the first two lines: 17 passed, 0 failed, 2 ignored in 17.9 s,
unoptimized build, Apple M4 Pro, macOS 27.2, rustc 1.93.1. The counted
operations below are identical in the unoptimized and in the `-C opt-level=3`
build. The full `cargo test --release --lib` was not run in this worktree; see
"Open items".

Three independent oracles are used:

1. the merged prime-field implementation (`FastNet`, `WeightOracle`,
   `sphere_sum`, `extract_witness`);
2. brute force by repeated point addition;
3. for the new paths, the recursive evaluator and the defining sum (3.9) of
   this module.

| Test | What it checks |
|:--|:--|
| `fast_field_axioms_all_characteristics` | Field axioms on 200 samples per field over `F_2, F_4, F_8, F_{2^5}, F_{2^8}, F_3, F_{3^4}, F_{3^6}, F_{5^2}, F_{5^4}, F_{7^3}, F_{13^2}, F_{101}`; index round trip on every element up to `2^16`; the modulus is irreducible; Tonelli–Shanks on `F_p`. |
| `fast_curve_group_law_and_point_count` | On three smooth curves per field over 14 prime and extension fields: associativity, inverses, scalar multiplication against repeated addition, `count_points` against the enumerated point list, Hasse, and rejection of one singular equation per characteristic. |
| `fast_net_matches_reference_prime_fields` | Net values equal the merged implementation on 80 random vectors per admissible base pair (rank 1 and 2) over `F_2, F_3, F_5, F_13, F_47`; `W_v = 0` exactly when `R_v = O`. |
| `fast_line_evaluator_matches_recursive` | `Net::line` equals the recursive evaluator at every point of 14 random lines per net over eight fields including characteristics 2 and 3, with more than 100 zeros crossed; the degenerate-step fallback. |
| `fast_line_evaluator_exact_zeros_rank2_f47` | On `y^2 = x^3 + x + 8` over `F_47`, `P = (0, 14)` of order 49, `Q = 2P`: `W_{(m,-1)} = 0` exactly at `m = 2, 51, 100, 149, 198` in `0..=200`. |
| `fast_gate_closed_form_matches_defining_sum` | Example 3.3 (`[10, 0, 0, 4]`); the closed form equals the merged weights and the sum (3.9) over `F_2, F_3, F_13, F_17`; on extension fields of characteristics 2, 3 and odd, rank 2 at every `i` in a full period around the solution. |
| `fast_sphere_sums_match_reference_f47` | Sphere sums equal the merged enumerating recursion sphere by sphere (`k0 = 1, 2`, both ranks). |
| `fast_order_and_log_search_match_reference_f47` | Orders 49 and 59 over `F_47`, both search modes, every logarithm `0..r`; the merged module's own sphere search gives 2. |
| `fast_solver_matches_brute_force_sweep` | End to end against brute force on three curves per field over 25 prime and extension fields (more than 1500 instances), both search modes, with small-order bases so that 2- and p-blocks run; the hand-picked instances of #8444 (non-member over `F_17`, noncyclic `F_7`, every logarithm of the order-49 point, a sub-block non-member). |
| `fast_paper_parameters_sphere_branch` | With the exact choices (4.1) at `n = 20` (`a = 5, B = 17, 8aB = 680, J_* = 320`) over the largest prime below `2^17`: an order above the direct bound is recovered through the sphere branch, and the solver returns it with the right logarithm. |
| `fast_toy_parameters_sphere_branch_sweep` | With toy parameters (`a = 2, B = 3`) on curves with an odd-block order in `(48, 148)`: both search modes against brute force, and the sphere branch is confirmed to have run. |

The order search stops at the first centre that contains a hit. That is exact:
centres are scanned by increasing `k0`, then `A`; consecutive centres are
`B^{k0}` apart and each covers the balanced window of half-width
`(B^{k0} - 1)/2`, so the windows abut; every centre scanned before the first
one whose window reaches `r` represents only integers below `r`. The
exhaustive mode (every centre, least witness over all nonzero sums) is kept
and the two are required to agree in the tests above.

## Cost ledger

Unit: multiplications and inversions in `F_p`, counted by `Counted`. The
"merged path" is the evaluation path of #8444 (defining sum (3.9) per probe,
every digit vector of every sphere visited, recursive extraction) re-run
generically so that it can be counted; "fast path" is this change. Outputs are
required equal before the counts are compared. Both counters are strictly
lower on the fast path in every row, so the order of the two paths does not
depend on the price put on an inversion; the last column is one reading of it.

Toy parameters (`a = 2, B = 3`), test `fast_ledger_f47`:

| instance | query | path | mul | inv | mul + 20 inv |
|:--|:--|:--|--:|--:|--:|
| F47 r=49 | order | merged path | 9272 | 1239 | 34052 |
| F47 r=49 | order | fast path | 1314 | 189 | 5094 |
| F47 r=49 | log 2 | merged path | 14200 | 1881 | 51820 |
| F47 r=49 | log 2 | fast path | 2184 | 307 | 8324 |
| F47 r=59 | order | merged path | 12245 | 1641 | 45065 |
| F47 r=59 | order | fast path | 1346 | 192 | 5186 |
| F47 r=59 | log 10 | merged path | 23353 | 3151 | 86373 |
| F47 r=59 | log 10 | fast path | 2410 | 339 | 9190 |

The paper's own parameters at `n = 16` (`a = 4, B = 17, 8aB = 544, J_* = 256`),
instances found by the seeded search, test `fast_ledger_p8191` (opt-in):

| instance | query | path | mul | inv | mul + 20 inv |
|:--|:--|:--|--:|--:|--:|
| F8191 r=4063 | order | merged path | 3086967 | 444264 | 11972247 |
| F8191 r=4063 | order | fast path | 59338 | 9453 | 248398 |
| F8191 r=4063 | log 3141 | merged path | 13097242 | 1876859 | 50634422 |
| F8191 r=4063 | log 3141 | fast path | 114663 | 18029 | 475243 |
| F12289 r=2435 | order | merged path | 3876415 | 524419 | 14364795 |
| F12289 r=2435 | order | fast path | 37998 | 6046 | 158918 |
| F12289 r=2435 | log 706 | merged path | 8645562 | 1195995 | 32565462 |
| F12289 r=2435 | log 706 | fast path | 55586 | 8698 | 229546 |

Class of the change: engineering. The algorithm and the outputs are those of
#8444; the counted cost of the same queries fell.

Not measured: wall clock under isolation (the opt-in `fast_ledger_wall_clock`
exists and runs; the local machine is shared, so its numbers are not
reported), memory, and the accelerated evaluation, which is not implemented.

## Limits

- The exact path is enumerative: it evaluates a line of net values across each
  centre's window, so its cost is exponential in `n`. The `L[1/2]` bound needs
  the evaluation of Sections 5-10 and Appendix A, which nobody has implemented
  (the upstream README says its seven checks "do not constitute a working
  implementation of the full algorithm").
- `solve` takes `#E(F_q)` as an argument, standing in for Schoof's count; the
  tests supply it by enumerating abscissae.
- Digits of a `p`-block with `p > 3` are found by baby-step giant-step against
  the `p` candidates, not by Semaev's logarithmic differential. Exact; cost
  `O(sqrt(p))` field group operations per digit.
- `Fq` represents extension degrees up to 8.
- The accelerated evaluation is not implemented; the next section maps it.

## The unimplemented layer (a plan; nothing here is built)

The `L[1/2]` bound comes from evaluating the sphere sums without enumerating
their terms. Reading of the preprint (Section 5, Appendix A in full; Sections
6, 7 and 9 in part; Section 8 by its headings) gives the layers below in
dependency order. The last column names the upstream finite check that can
serve as the oracle for each; none of them is an end-to-end check.

| Layer | Section | What it computes | Upstream check |
|:--|:--|:--|:--|
| G. Lattice Gaussian sums | Appendix A, 8-9 | `sum_{z in Z^s} exp(-pi ‖z - a‖^2_A) e(Q(z))` to error `2^{-P}` in time `2^{O(s)} (N + P)^{O(1)}`: linear-phase sums by the doubling identity after Voronoi-cell closest-vector preprocessing (LLL, then one shortest vector per class of `L_0 / 2 L_0`); quadratic phases by one recursive call per level, with the Gram entries from Poisson summation in rank `2s`; interval constraints by dyadic smoothing (Theorem 9.1). | `check_gaussian.py` |
| A. Common degeneration | 5.1 | One parameter `S` moves the curve and all points to the nodal curve `y^2 + xy = x^3`; the change of coordinates `(gamma, w, r, z, t)` as series in `S`; the parameters `U_j(S)` and the ordinate branches. | `check_tate.py` |
| B. Net on every branch | 5.2-5.3 | `W_v` and `C_{b,v}` on each of the `2^s` branches by the integral Tate formulas, with `Theta(Z, t) = sum_l (-1)^l t^{T_l} Z^l`, `Lambda(t) = prod_a (1 - t^a)^3` and `H_b = Theta(Z^b, t) / Theta(Z, t)`. | `check_tate.py` (900 comparisons modulo `t^8` over six fields, including characteristics 2 and 3) |
| C. Signed cones | 5.4, 6.2 | `Lambda H_b` as a triple sum carrying indicator differences, paired by reflection and split by slope. | `check_cones.py` |
| D. Common weights | 6.1 | Lemma 6.1: rational `c_j` with `sum_j c_j a_j(z) = 1` for every residue label, in `(B + h)^{O(1)}` bit operations; Example 6.2 (`A = 2`, `h = 2`: `c_0 = 1`, `c_2 = -15`, `c_66 = 1/3`). | `check_cones.py` |
| E. Lifting and interpolation | 7 | `R = (Z / M_0 Z)[t_0] / (f~)` with `M_0 = p^{e+1}`; one common lift of the units in `R[t] / (t^{K+1})`; cleared weights; interpolation at `N <= Y^2 D_*` nodes. | `check_lift.py` |
| F. Data at a node | 8, 10 | Integer reconstruction, damped congruences for several constraints at once, signed CRT; a node receives evaluated data only. | `check_locality.py` |

A first slice that can be checked on its own: layer G as a native numerical
kernel, against the four identities of `check_gaussian.py`; then layers A and
B over the `Field` and `Fq` types of this change, against `check_tate.py`. The
exact path of this change is the oracle for the first end-to-end comparison
on a toy instance once all layers exist.

## Sources checked

- Primary: the preprint's TeX (upstream tag `ec-dlog-sqrt12-v1`): abstract,
  introduction, `nets.tex` (Section 3) and `search.tex` (Section 4) read in
  full; `tate.tex` (Section 5) and `gaussian.tex` (Appendix A) read in full
  for the plan above; `shells.tex`, `lifting.tex` and `windows.tex` read in
  part and `arithmetic.tex` by its headings; the upstream root and
  experiments READMEs (table of the seven finite checks).
- This repository: #8444 (the baseline module and its toy notes), #8445
  (`docs/zhang-proof-replay.md`, on the limits of practical evidence for the
  result), the open #8446, #8447 and #8448 (cost frontier, genus-2
  obstruction, Lean bridge notes; none touches the module).
- Sources checked (KB): unavailable in this runtime. `scripts/research-kb`
  reports "no executable found" and the `research-kb` MCP server is not
  loaded; `git log origin/main` and the pull-request lookup above were used
  instead. The receipt of #8444 records that the catalog was last refreshed
  2026-11-20 and does not index these preprints.
