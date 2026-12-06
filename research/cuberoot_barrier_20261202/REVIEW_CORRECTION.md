# Review correction: the S4 gadget and the collinearity gadget

Date: 2026-12-04. Source: review comment on PR #6690 (aburan28), with a
deterministic M31 counterexample. Both findings are reproduced here; the
gadgets are relabeled and the affected claims corrected.

## 1. `s4_rel` was not the Semaev S4

The gadget asserted the closed form

    (e3 + a e1)^2 = 4 (e4 + b)(e2 + a).

**Counterexample (M31).** `p = 2147483647`, `a = 847514846`,
`b = 2087444724`, and

    P = (0, 1838103288),  Q = (1, 749117756),
    U = (2, 2095824861),  V = (431228545, 44974443).

All four are on the curve; `P + Q + U = (431228545, 2102509204) = -V`, so the
true S4 vanishes on `(x(P), x(Q), x(U), x(V))`. The elementary symmetric
values are `(e1,e2,e3,e4) = (431228548, 1293685637, 862457090, 0)`, and the
closed form gives `LHS - RHS = 942871435 != 0`. The true S4 is the resultant
of `S3(x1,x2,t)` and `S3(x3,x4,t)`; the chained construction zeros on the same
witness (`s3(x1,x2,t) = s3(x3,x4,t) = 0` with `t = x(P+Q)`).

The earlier `295/298` Sage check was not sufficient: the three misses were not
all coincident-abscissa degeneracies, and the formula is not the S4 for
general `(a,b)`.

**Fix.**
- The gadget is relabeled `rel-s4-e3formula-invalid` and the function is
  `s4_e3_formula`, with a comment pointing to the counterexample. It is kept
  only as a historical label. The control is the Rust binary
  `semantic-control`.
- The direct-S4 numbers `23/31` in `results/s4_direct.txt` are **retracted as
  S4 evidence**; they measure the e3-formula circuit, not the summation
  polynomial.
- The correct compact S4 is the chained S3 construction
  (`chained-s4-smallx`, lower `25` at b=8 and `34` at b=12). The door-1
  conclusion uses the chained measurements (`24/25/26 at b=8`,
  `33/34/35 at b=12`) and is unchanged.

## 2. `rel_collinear` is a partial predicate

The gadget asserted the determinant `det[[x_i,y_i,1]] = 0`, which is the
collinearity condition for three *distinct* points. Repeated points need
tangent/multiplicity handling.

**Counterexample.** With `P1 = P2 = G` and `P3 = -G` (G the M31 generator),
the determinant is zero but `P1 + P2 + P3 = G != O`. The with-curve-checks
variant passes the same counterexample.

**Fix.**
- The gadgets are relabeled `rel-collinear-partial` and
  `rel-collinear-partial-curve`, with a comment that they are partial
  predicates.
- The width numbers `20/26` (pure) and `24/33` (with curve checks) are graph
  measurements of the partial predicate, not certified S3 encodings. A
  complete relation needs the exceptional-case handling, which adds gates, so
  the "collinearity is not cheaper" conclusion is not weakened; the semantic
  equivalence is simply not certified.

## 3. What is unchanged

- The treewidth lower-bound arguments, the `b/4` cap, `NoGo.lean`, and the
  chained S3/S4/S5 measurements are unaffected.
- The compute-model `tw >= b/2` proof is a separate artifact (PR #6727) and
  does not use either gadget.
- The graph width measured for each circuit is still the width of that
  circuit; only the interpretation of the circuit as the stated relation is
  withdrawn.

## 4. Control

`cargo run --release --bin semantic-control` is the fixed public check
(the Rust-only pipeline): it evaluates the M31 witness, prints the e3-formula
residual (`942871435`), verifies the chained S3 zeros, and prints the
repeated-point collinearity counterexample (`det = 0`,
`P1+P2+P3 = G != O`). The output is in `semantic_control_rust.log`. Any future
relation gadget should pass an exact witness/truth-table check before its
width is compared.
