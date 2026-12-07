# Corrective note: the Frobenius–Stickelberger / Wronskian determinant for m-sums

Source-to-lead mapping: a session-log claim of a "genuinely new summation
object" (an m-point jet determinant for the point-decomposition condition)
→ this note. Related internal record: `ECDLP-IDEA-012`, focus experiment
`P1539` (crypto-autoresearcher, `ideas/artifacts/ECDLP-IDEA-012/`).
Conductor task T-13876.

Provenance. A Claude Code session reviewed the claim on 2026-12-04 from the
pasted log and an independent numerical check, and wrote the review. An
OpenCode session ran the mandatory knowledge-base check, repeated the
verification on a second curve, added an exact elimination certificate, and
filed the result on 2026-12-05.

## Claim under review

For m points of `E: y² = x³ + ax + b` over `F_p`, let
`v(P) = (1, x(P), 2y(P), ℘″(P), …, ℘^(m−2)(P))`. The log states

    P₁ + … + P_m = O  ⇔  det(v(P₁), …, v(P_m)) = 0,

calls this a genuinely new summation identity that moves the barrier from
polynomial degree to a sparse linear-algebra circuit, and poses as the open
question whether "the rational-normal-curve structure of the jets" makes the
circuit search polynomial.

## Assessment

**The identity is correct, and classical.** It is the Frobenius–Stickelberger
determinant relation (1877), the determinantal form of Abel's theorem: the
functions `1, ℘, ℘′, …, ℘^(m−2)` span `L(mO)`, and the evaluation matrix is
singular exactly when some section of `L(mO)` vanishes at all m points, that
is, when the points sum to `O`. For m = 3 it is the chord law. The novelty
claim does not survive this attribution. [pcc:unverified]

**The lab has already recorded this object.** `P1539` ("Abel-Jacobi
evaluation-minor gate") derives the same biconditional with target `R`
(`L_R = O_E((m−1)O + R)`; an m-tuple sums to `R` if and only if its `m × m`
evaluation minor is singular), identifies the row map as the elliptic
normal-curve embedding, and records the route disposition
"Frobenius-Stickelberger determinant: exact predicate factorization, no
locator". Its decision label ends `SUB_B1_25_ZERO_MINOR_LOCATOR_UNSUPPLIED`,
its claim labels are `heuristic`, `model-bound`, `novelty-unverified`, and its
text says the representation change "is not yet an algorithm". The log's
proposed object is therefore also internally prior art, with the locator
question already named there as the only surviving operation. [pcc:unverified]

**The rational-normal-curve premise is false.** The jets embed a curve of
genus one, the degree-m elliptic normal curve in `P^(m−1)`. A rational normal
curve in `P^(m−1)` has degree `m−1` and any m of its points are linearly
independent (the uniform matroid; its determinant is a Vandermonde), so that
structure cannot produce a determinant that vanishes on every sum-`O` tuple.
Dependencies among the jets are the hyperplane-section group law. There is no
shortcut from "RNC structure" because the premise does not hold. [pcc:unverified]

**Reformulation, not a speedup.** The identity swaps one group-law test for
one rank test, with the same number of candidate subsets. Used with
x-coordinates only, as a factor base on the x-line requires, the y's must be
eliminated, and that elimination recovers Semaev's summation polynomial with
its degree `2^(m−2)` per variable (exact certificate for m = 3 below). The
solving-degree obstacle of summation-polynomial index calculus is relocated
into the elimination step, not removed. No change to any attack-complexity
assessment follows. [pcc:unverified]

**What would constitute progress.** A zero-minor locator that is
asymptotically faster than both `B^(m−1)` enumeration and summation-polynomial
index calculus, with a certified complete decomposition on a stated instance.
Nothing of that kind is present in the log. [pcc:unverified]

## Verification record

Two independent numerical checks of the identity agree. The Claude Code
review reported, over `F_1000003`, `y² = x³ + 7`, 20 sum-`O` tuples with zero
determinant and 20 random tuples with nonzero determinant for each
m ∈ {3, 4, 5}. The OpenCode filing session repeated it on a second curve,
`F_1000003`, `y² = x³ − 3x + 17` (order 998259, cyclic), 200 tuples per cell,
seed 20261205, with the jets computed in the Weierstrass-derivative basis
`D = 2y·∂ₓ + (3x² + a)·∂ᵧ` reduced by the curve equation (`fs_check.sage`):

| m | sum-`O` tuples, det = 0 | random tuples, det ≠ 0 |
|---|---|---|
| 3 | 200 / 200 | 200 / 200 |
| 4 | 200 / 200 | 200 / 200 |
| 5 | 200 / 200 | 200 / 200 |

Controls in the same run (`FS_CHECK_RESULTS.json`):

- Uniform-matroid control: the `5 × 5` Vandermonde determinant of 500 tuples
  of distinct parameters is nonzero in 500 / 500 cases.
- Semaev `S₃` numerically: `S₃ = (x₁x₂ + x₂x₃ + x₃x₁ − a)² − 4(x₁ + x₂ +
  x₃)(x₁x₂x₃ + b)` is zero on 200 / 200 sum-`O` triples and nonzero on
  200 / 200 random triples.
- Exact elimination certificate (m = 3, over `Q[x₁, x₂, x₃, y₁, y₂, y₃, a, b]`):
  substituting the collinearity determinant's linear relation for `y₃` into
  `y₃² = f₃`, then taking resultants with `y₂² = f₂` and `y₁² = f₁`, gives
  `E₃ = S₃² · (x₁ − x₂)⁴ (x₂ − x₃)⁴ (x₃ − x₁)⁴` (unit 1, total degree 20).
  `S₃` has degree 2 in each variable, `2^(3−2)`.

Two implementation faults were caught by the frozen-output checks before
freezing and are recorded for replay: a derivative operator written as
`2y·∂ₓ` alone (correct on functions of `x` only) made the fourth and fifth
jets vanish, so the m = 4, 5 determinants were zero on every random tuple;
and the basis recursion did not advance its argument. Both were corrected and
the run above is from the corrected file.

Hashes (SHA-256):

    507e1952fb31482421ba739f999c08576c4c3c6ac22702441bc2ea8f260d5ac9  fs_check.sage
    103b56c85b4a66d2a83f9714811472ca240db0e4f6a48e356f818b9e09803911  FS_CHECK_RESULTS.json

Replay: `sage fs_check.sage` (about six seconds, deterministic).

## Evidence boundary

- The original session's script and output were not available to either
  reviewer; both checks are independent reproductions of the stated identity.
- `P1539` was read as plain text at commit `345110340e` of
  crypto-autoresearcher and through the knowledge base (record
  `sha256:9d38ccea30f8110578a8c1b950b5290b99b2407c5ae4fdb9382339970e8dc200`).
  The sibling artifacts in the same directory (`p1539_r1_independent_audit`,
  `p1553_determinant_value_channel_gate_v1`, `p1553_determinant_value_channel_audit_r1`)
  are vault-sealed in the checkout and were not read; their conclusions may
  add to, but are not needed for, this note.
- The Frobenius–Stickelberger attribution is taken from the review and the
  `P1539` reference list (journal crelle.1877.83.175); the 1876–77 papers
  were not opened here.
- The exact certificate covers m = 3 only; for m ≥ 4 the degree `2^(m−2)`
  statement is the standard summation-polynomial degree and was not
  re-derived.
- No attack implementation, no experiment, no measured performance, no
  `PCC-*` claim, and no result record in `docs/results/index.json`.

## Disposition

Corrective note. The novelty claim is withdrawn; the object is classical and
internally recorded; the rational-normal-curve premise is false; the
algorithmic content is equivalent to summation-polynomial index calculus. The
one question left open by this note is the zero-minor locator already named by
`P1539`, for which no algorithm is supplied there or here.
