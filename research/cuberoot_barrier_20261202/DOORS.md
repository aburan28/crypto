# DOORS — the three ways into a cube-root algorithm

Date: 2026-12-02. Cost model: relation-finding cost `T`, relations needed
`|FB| = r^{1/m}`, cube-root budget `T(m) ≤ r^{1/3-1/m}`.

## Door 1 — index calculus with m ≥ 12 at/near the b/4 floor

**Requirement.** `T(m) ≤ r^{1/3-1/m}`, while any network containing one b-bit
product has `T ≥ r^{1/4}` (machine-checked floor). Window: `m ≥ 12`, equality
of exponents at `m = 12`.

**Encodings.**
- *Direct polynomial* `S_{m+1}`: degree `2^{m-1}` in each coordinate, so even
  writing it down costs `(2^{m-1})^{m}` monomials — unbuildable for m = 12.
- *Chained* `S3`: `S3(x1,x2,t1) ∧ S3(t1,x3,t2) ∧ ...` with `m-1` blocks. Size
  `O(m b^2)`, coverage exactly the m-fold coverage. **Width: one block's width,
  ≈ 2b, independent of m** (the chain's max bag is a single block; the
  intermediate `t` buses are b-bit and sequential). Hence `T ≈ 2^{2b} = r^2`
  for every m.

**Verdict so far.** The chained encoding gives `r^2` against a budget of
`r^{1/3}`, a factor `r^{5/3}`; the direct polynomial is unbuildable. The only
way in is a fundamentally narrower m-fold relation — i.e. the blocked b/4-floor
problem. *Measured anchor:* the census `chained-s3-smallx` (m = 3) has lower
bound 24/28/32/37/41 at b = 8/12/16/20/24 (slope 2.1/bit), exactly the single
S3 slope — chaining does not lower the exponent.

**First experiment (done, from the census).** Chained m = 3 slope 2.1/bit;
extrapolate: `T(m) = 2^{2b}` for all m; door closed unless the block width
drops below b/3.

## Door 2 — an absolute anchor for the multi-target walk

**Requirement.** With `N = r^{1/3}` targets, a per-target walk `r^{1/3}`
without paying the `r^{2/3}` shared table.

**Obstructor (new, clean).** Constructed targets are affine shifts,
`Q_i = Q + [t_i]P`, so `dlog(Q_i) = k + t_i` and every target–target collision
gives `(k + t_i) - (k + t_j) = t_i - t_j` — *known by construction*. It carries
no information about `k`. The multi-target "r^{1/3} walk" is therefore vacuous
for a single DLP instance: the only informative collision is with a point of
*known* discrete log, which is exactly the table (cost `r^{2/3}`).

**Verdict.** Closed. Any revival must produce targets whose differences are
*not* known — i.e. independent instances — and then solving one does not solve
`Q`.

## Door 3 — third-order geometry (the curve is a cubic)

**Hope.** `P1+P2+P3 = O` is *collinearity*, `det[[x_i, y_i, 1]] = 0` — a
trilinear relation in the point coordinates, degree 1 in each point, much
lower degree than the x-only S3 (degree 2 after eliminating ordinates).

**Obstructor.** Each trilinear monomial is a product of three b-bit
coordinates: `(x1 x2) x3` requires one b-bit product and then another, so the
network contains b-bit × b-bit products; `T ≥ r^{1.25}` from the measured
gadget bounds (and `≥ r^{1/4}` from the floor). The trilinear *degree* does not
translate to low *width*; the products do.

**First experiment.** Build a collinearity relation network at toy size
(three free points, determinant = 0, curve check on each) and measure its
width against the x-only S3 network. Prediction: not better than ~2b.

## What remains

With doors 1–3 closed or reduced to the b/4 floor, a cube-root algorithm needs
a *new* structural idea. Candidate directions to generate next:
- relations whose degree in the *integer* sense is low but whose *bit-level*
  width is low too (is there a representation where the group law is bilinear
  and the products are of small blocks?);
- coverings where the *cover's* coordinates are smaller (the Prym work of the
  prior campaign was negative, but the cube-root budget is looser: `T` may be
  as large as `r^{1/3-1/m}`, e.g. `r^{1/4}` at m=12 — the prior negative was
  measured against `r^{1/2}`);
- non-algebraic anchors: p-adic/lifting methods that produce a known-dlog
  anchor without a table (door 2 revival).

## Advice accounting (the only surviving r^{1/3} regime)

Without advice, a stored set of S points must be *built*, costing Ω(S) time, so
walk-until-table-hit gives `total = S + r/S ≥ 2√r` — never r^{1/3}.

With **advice** — an explicit table of S points of known discrete log,
provided for free — walking from Q hits the table in expected `r/S` steps:

    advice S = r^{2/3}  ⟹  time T = r^{1/3}.

So `r^{1/3}` time is achievable *with `r^{2/3}` advice*, and only there. This
is the precise sense in which a cube-root algorithm exists trivially: it is a
time–advice tradeoff, not an algorithm. Any claim of an r^{1/3} *algorithm*
must beat `S + r/S`, i.e. must build the anchor faster than its size — the
same obstruction as door 2 (the absolute anchor).

**Consequence for the goal.** The advice-free target remains: beat `2√r`
without precomputation. Every door closed above fails exactly on this point:
door 1 needs a relation narrower than 2√r's 2b (measured 2.2b), door 2 needs
the anchor without the table, door 3 needs products without b-bit buses.

**Direct vs chained S_m** (schoolbook; lower / min-fill):

| b | S3 direct | e3-formula (not S4) | S4 chained (3 blocks) |
|---|---|---|---|
| 8 | 21 / 83 | 23 / 84 | 25 / 89 |
| 12 | 29 / 124 | 31 / 123 | 34 / 146 |

**Correction (2026-12-04, PR #6690 review).** The "S4 direct" column is the
closed form `(e3 + a e1)^2 - 4(e4 + b)(e2 + a)`, which is **not** the Semaev
S4. On the M31 witness `P+Q+U+V = O` it gives residual `942871435 != 0`,
while the chained S3 construction vanishes on the same witness (`cargo run --release --bin semantic-control`). The `23/31`
numbers are retracted as S4 evidence and kept only as the e3-formula circuit.
The correct compact S4 is the chained S3 (`25/34`), and the door-1 conclusion
uses the chained measurements. The true direct `S_m` has degree `2^{m-1}` per
variable, which is impractical for m ≥ 12; no m gives width ≤ b/3.
