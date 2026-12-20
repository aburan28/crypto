# Elliptic-net mode for Semaev's summation polynomials

Question (owner, 2026-12-17): an elliptic-net mode for summation
polynomials. Delivered as `src/cryptanalysis/elliptic_net_lhalf/summation.rs`,
a submodule of the elliptic-net module merged in #8507, declared with an
explicit `#[path]` so the parent file still builds standalone. Every
statement is an unverified assertion `[pcc:unverified]`.

## The criterion

For abscissae `x_1, ..., x_m` with points `P_i` on the curve:

- an elliptic net value is `W(v) = 0` exactly when `sum_i v_i P_i = O`;
- `S_m(x_1, ..., x_m) = 0` exactly when some choice of signs gives
  `sum_i +-P_i = O`.

On the sign vectors the confluent determinant (3.2) of the preprint, written
in general rank, is

```text
W(v) = (+-1) prod_{i<j, v_i v_j>0} (x_j - x_i)^(-1)
       det[ 1, x_i, v_i y_i, x_i^2, v_i y_i x_i, ... ]_{i=1..m}
```

an `m x m` evaluation determinant: column `j` is the one monomial `x^a y^b`
(`b` in `{0,1}`) with pole order `2a + 3b = j` at `O`, so the columns are a
basis of `L(mO)`. It vanishes exactly when the signed points fail to impose
independent conditions on `L(mO)`, that is when their sum is `O`.

## What the module does

| Function | Content |
|:--|:--|
| `net_value` | `W(v)` in general rank for any integer coefficients, porting (3.2) with its derivative rows for `\|v_i\| >= 2`. `W(0) = 0`; `W(v) = 0` iff `sum v_i P_i = O`. |
| `relation` | Decides `S_m(x) = 0` and returns a sign witness. Positions with equal abscissae share a base point and their signs add to its coefficient. |
| `summation_value` | `prod_v W(v)` over the `2^(m-1)` sign vectors modulo overall sign: even in each ordinate, so a function of the abscissae, zero exactly when `S_m` is. |
| `lift` | A point of a given abscissa. |

Two corrections made along the way, both by the tests:

- **Equal abscissae do not make `S_m` vanish.** Two opposite points cancel,
  but the rest must still sum to `O`: `S_3(x, y, y)` is not identically zero.
  The determinant has equal rows for some sign patterns and vanishes for the
  wrong reason, so equal abscissae are merged into a coefficient instead.
- **`S_m = 0` speaks over the algebraic closure.** The points may exist only
  over an extension. Over the field of the curve the mode reports
  `NoLift(i)` for such tuples, undetermined, never a wrong verdict; over
  `F_{p^2}` the same tuples are decided (test below).

## How it is checked

`rustc --edition 2021 --test src/cryptanalysis/elliptic_net_lhalf.rs`; the
parent file is the crate root. 24 tests pass, 0 fail, 2 opt-in (rustc 1.99.1,
Apple M4 Pro, shared machine, 67 s). Short Weierstrass curves
`y^2 = x^3 + ax + b` over `F_47, F_61, F_71, F_101`, four curves each.

| Test | Oracle | Count |
|:--|:--|--:|
| `net_zero_locus_is_the_group_law` | `sum v_i P_i = O` by the group law; ranks 2 to 5, every `\|v_i\| <= 3`, `\|v\|_1 <= 8`, once up to sign | 4 077 072 values, 0 refused |
| `relation_matches_sign_sums_by_the_group_law` | sign sums by the group law, `m = 2..5`, every tuple from five lifting and two pointless abscissae | 62 400 decided (8 596 with a witness, each checked to sum to `O`), 251 200 undetermined |
| `s3_matches_an_independent_elimination_of_the_ordinates` | collinearity of the three points with the ordinates eliminated by squaring; valid for pairwise distinct abscissae | 1 709 976 triples, 17 042 vanishing |
| `undetermined_tuples_resolve_over_the_quadratic_extension` | tuples undetermined over `F_47` with vanishing `S_3`, decided over `F_47^2` with the witness checked | 3 |
| `rank_two_agrees_with_the_merged_net` | `Net::w` of #8507 | 768 values |
| `product_is_a_function_of_the_abscissae` | the product under the other lift of `x_1` | 1 200 |
| `s2_is_the_difference_of_abscissae_up_to_sign` | `prod W / (x_1 - x_2)` constant per curve | `-1` on all 16 |

## What this is not

- **Not a speed-up.** [pcc:unverified] The verdict costs `2^(m-1)` determinants of size `m`
  (up to `m` after merging equal abscissae, with derivative rows); the sign
  sums by the group law cost as many additions and fewer field operations.
  The tests use the group law as the oracle for that reason.
- **Not a novelty claim.** The determinant is (3.2) of the preprint, carried
  to general rank; the vanishing criterion is Riemann–Roch.
- **Undetermined, not decided, where no point lifts** over the field of the
  curve; characteristic two is not handled by `lift`.
- Not wired to an index-calculus relation collector. It is the decomposition
  predicate of the algebraic track in net form.

## Sources checked

- K. Zhang, *ECDLP in L[1/2] Time* (`hexagon:2612.02490v1`), Section 3: the
  net normalization and (3.2), through the merged module's port of it.
- K. Stange, *Elliptic nets and elliptic curves*, ANT 5 (2011): the zero
  criterion of a net value, as cited by the preprint; not re-read here.
- I. Semaev (2004), the summation polynomials: the characterization
  `S_m(x) = 0` iff points of those abscissae sum to `O`; from memory of the
  statement, not re-read. The tests use it only through the group law.
- This repository: #8507 (`Net`, `Curve`, `Field`), `research/elliptic_net_lhalf_20261216/`.
- Sources checked (KB): unavailable in this runtime (MCP server not loaded;
  catalog refreshed 2026-11-20).
