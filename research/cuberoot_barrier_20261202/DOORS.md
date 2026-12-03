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

## Measurements (2026-12-02)

**Door 3, collinearity** (`rel-collinear`, schoolbook; lower / min-fill):

| b | pure `det = 0` | with 3 curve checks | x-only S3 | x-only identity |
|---|---|---|---|---|
| 8 | 20 / 69 | 24 / 78 | 21 / 83 | 18 / 66 |
| 12 | 26 / 131 | 33 / 146 | 29 / 124 | 25 / 112 |

The trilinear form is *not* cheaper: the two b-bit products dominate and the
width matches the x-only family. **Door 3 closed by measurement.**

**Door 1, chained S3 blocks** (`chained-s3/s4/s5-smallx`, schoolbook; lower):

| b | m=3 (2 blocks) | m=4 (3 blocks) | m=5 (4 blocks) |
|---|---|---|---|
| 8 | 24 | 25 | 26 |
| 12 | 33 | 34 | 35 |

The width grows by ~1 per block (the intermediate b-bit buses), slope ~2.25/bit
— `~2.2b + O(m)`, never `b/3`. For the cube-root budget `2^{b/3 - b/m}` this
fails by a factor `2^{1.87b}`. **Door 1 closed quantitatively.**
