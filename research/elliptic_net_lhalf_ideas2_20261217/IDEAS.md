# A second ranked idea list for the elliptic-net L[1/2] ECDLP line

Date: 2026-12-17. Companion to `research/elliptic_net_lhalf_ideas_20261216/IDEAS.md`
(ideas I1 to I7), which it does not repeat. Source: Zhang, *Elliptic Curve
Discrete Logarithms in L[1/2] Time*, Hexagon `2612.02490v1`, read in full from
the imported TeX (`research/elliptic_net_lhalf_20261216/upstream/`); sections
and equations are cited by their numbers there. Each idea states what it
tests, what the checks in this directory found, the prediction if the preprint
is right, the kill criterion and the cost. Ordered by information per unit
cost. None is an ECDLP claim.

Everything is `[pcc:unverified]`. Numbers from the `f64` diagnostic of
Appendix A are also `[SCRATCH-UNCERTIFIED]`. Arguments in this file that
nobody has checked are `[DERIVED-UNCERTIFIED]`.

## J1. Integrality of the common weights, and what it does to Section 7

- **What.** Section 7 exists because the weights of Lemma 6.1 are rational and
  their denominators may be divisible by the characteristic. If weights that
  are integers exist, `D_w = 1`, `e = 0`, `M_0 = p`, and the shared-lift and
  late-division machinery is empty for that instance.
- **Found here.** The exact least-degree weights of the sibling crate
  `lhalf_common_weight_truncation_20261217`, on eleven instances
  (`transcript.txt`, section 4): every weight is a signed unit for `h = 1`
  at `A = 2, 4, 6, 8, 10, 12, 14, 16` and for `h = 2` at `A = 2, 4`. At
  `(A, h) = (6, 2)` they are not: `H_min = 40`, nineteen weights, twelve of
  them with denominators, all powers of two, `D_w = 4`. The preprint's own
  weights for `(2, 2)`, `c_0 = 1, c_2 = -15, c_66 = 1/3`, have `D_w = 3`
  (Example 6.2; `transcript.txt`, section 3).
- **Reading.** `[DERIVED-UNCERTIFIED]` At every instance checked `D_w` divides
  12. For a prime field with `p > 3` the lifting layer is then empty: `e = 0`
  and the ring `R` of Section 7 is `Z/p`. The layer matters for
  characteristics 2 and 3 only.
- **Prediction if integral weights always exist.** An exact integer solve
  (Hermite or Smith normal form of the label rows) returns integer weights
  for every `(A, h)` at some degree at most `H_d`.
- **Kill.** An `(A, h)` at which the all-ones vector lies in no integer span
  of the rows `a_0, ..., a_H` for any `H <= H_d`. Then Section 7 is essential
  there, and `(6, 2)` with its `D_w = 4` is the first instance to test.
- **Cost.** The solve is small up to `(6, 2)` (1369 labels, 41 degrees); the
  sibling crate's 128-bit elimination is not an integer solver, so a new
  module is needed. One to two days in Rust.
- **Status.** Denominators measured at the least degree; the existence
  question is open.

## J2. The start level of the linear-phase routine from the least excess, not from the denominator

- **What.** Appendix A.1 starts the doubling at `tau = 2^J` and bounds what
  the start omits by `U exp(-pi (2^J - 1)/R)` (the display labelled `toperror`), because every
  squared norm lies in `R^{-1} Z`, so every excess over the minimum is at
  least `1/R`. On a coset the least excess can be far larger.
- **Found here.** `[SCRATCH-UNCERTIFIED]` On the Poisson cosets
  `B = 2 * 4^k * 5/7`, `D = 8/9`, of the kernel's own tests, at target
  `2^{-20}` (`transcript.txt`, section 6; Zhang's scheme, Kiltz's differs in
  `v` and `p0` only):

| depth `k` | `log2 R` | least excess | `J` | `J'` | `p0` | `p0'` |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 19.1 | `2^-0.84`, which is `2^19.95` times `1/R` | 60 | 22 | 12825 | 5339 |
| 4 | 27.1 | `2^-8.84`, `2^35.95` times `1/R` | 76 | 40 | 21809 | 12125 |
| 8 | 35.1 | `2^-16.84`, `2^51.95` times `1/R` | 92 | 56 | 33097 | 20821 |
| 12 | 43.1 | `2^-24.84`, `2^67.95` times `1/R` | 112 | 72 | 48692 | 32052 |

  `J'` is the paper's formula with `1/R` replaced by the reciprocal of the
  least excess and `u`, `v` unchanged; `p0' = t + (J' + 5) v`. The mass
  omitted by a start at `2^{J'}`, summed directly on a box of radius 6 and
  again on a box of radius 12 (the two logarithms agree to `1e-6`), is
  `2^-10645654`, `2^-10901149606`, `2^-2790694299236` and
  `2^-714417740604465`; the paper allows `2^{-p0 - 4}`.
- **Argument.** `[DERIVED-UNCERTIFIED]` The shell count of Appendix A.1 uses
  two facts: excesses lie in `R^{-1} Z`, and they are at least `1/R`. The
  first stays true and the second can be replaced by any lower bound on the
  least excess; the same `U` then bounds the mass after multiplication by
  `exp(-pi tau (lambda - 1/R))`.
- **Prediction if right.** Doubling steps fall by `J / J'`, which is 2.7, 1.9,
  1.6 and 1.6 in the table, and the fractional bits of the tables by
  `p0 / p0'`, 2.4, 1.8, 1.6 and 1.5, with the residual against the direct sum
  unchanged.
- **Kill.** A coset on the recursion path whose least excess is `1/R` (no
  slack). This is plausible when the centres have large denominators, and the
  path, not these four cosets, is where to look: the kernel's `diagnose` test
  already walks it to depth 11 at `s = 1`.
- **Cost.** A day to add the second minimum to `closest.rs` and to print the
  slack along the path; a proof of the shell bound with the new lower bound
  after that. The exponent `2^{O(s)}` is not touched; this is a constant of
  `D_*`.
- **Status.** Diagnostic only. No run of the routine with `J'` in place of
  `J` was made.

## J3. Digit recovery by weighted sums

- **What.** Section 4.2 recovers a witness by trying every value of the top
  digit and keeping a nonzero subsum, "at most `a (2 floor(sqrt J_*) + 1)`
  more queries". On a sphere with one nonzero term the digits also follow
  from sums weighted by the digit: `S_0 = sum Omega(i)`, `S_t = sum Omega(i) x_t`,
  digits `S_t / S_0`, the same pass over the sphere as `S_0`.
- **Found here.** On sixteen instances over `F_47`, `F_53`, `F_59`, `F_61`
  (four curves, orders 25 to 63, rank 1 and rank 2), 7920 cells of the toy
  search grid: 364 nonzero spheres, every one isolating; the digits from the
  weighted sums equal the port's witness on all 364 (`transcript.txt`,
  section 5). Gate evaluations on those spheres: 2038 by subsums, 1074 by
  weighted sums, 5.60 against 2.95 per hit. At the parameters (4.1) the
  worst case is `a (2 floor(sqrt J_*) + 1)` against `a`: 33 at `n = 16`, 157
  at `n = 32`, 725 at `n = 64`, 14189 at `n = 128`.
- **What it changes.** `[DERIVED-UNCERTIFIED]` A factor near `2 sqrt(J_*)`,
  that is `2^{O(sqrt n)}`, in the number of node calls of Lemma 10.1: inside
  `D_*`, no exponent.
- **Unpriced.** What a linearly weighted sum costs inside Theorem 9.1. A
  weight `z_i` is `n^{O(1)}` interval sums through
  `z_i = sum_k 1[z_i >= k] - sum_k 1[z_i <= -k]`, or one derivative with
  respect to a phase. Neither is measured.
- **Kill.** A weighted sum that costs more than `2 sqrt(J_*)` unweighted ones.
- **Cost.** The toy check is done. Pricing it in the model of PR #8519 is a
  day once a weighted interval sum exists.
- **Status.** Exact at toy scale; unpriced.

## J4. Toy end-to-end of Section 6 on the F_47 order-49 instance

- **What.** Idea I2 of the first list covers Section 5. Section 6 has two
  parts: the slope split of the signed cone (Section 6.2) and the redundant
  digits with common weights (Section 6.3). Neither has been run
  together with the Tate series.
- **Found here.** The two arithmetic claims of Section 6.3, in exact
  rational arithmetic (`transcript.txt`, sections 1 and 2):
  - the total weight of the representations of a target is exactly 1 for
    every target, summed directly over every digit tuple with no induction:
    `(A, h) = (2, 1)` up to 6 levels, `(2, 2)` up to 3, `(4, 1)` up to 4;
  - the bound on the top variable holds for every representation, every tuple
    inside the common ball represents a `y` within the bound that follows,
    and the ball keeps the target: ten cases, up to 506 388 267 tuples in
    one. `sqrt(2H)` was replaced by its ceiling, which makes the computed
    `V_*` at least the paper's.
- **Prediction if right.** One quotient factor of the F_47 query, expanded by
  (5.cone), split by slope, written with redundant digits and weighted,
  equals the direct Tate-series value of I2 modulo `t^{K+1}`.
- **Kill.** A mismatch. It would localize an error in (5.cone), in the slope
  split, or in the level bookkeeping, none of which this directory tests.
- **Cost.** A few days in Rust over `F_47[[t]]`, on top of the scripts of
  PR #8529 (which are Python and frozen evidence; the execution path has to
  be native before it is extended).
- **Status.** Open; the cheapest untested mechanism after Section 5.

## J5. The shared lift and the late division in characteristics 2 and 3

- **What.** Section 7 lifts every unit once, interpolates over
  `R = (Z/p^{e+1} Z)[t_0]/(f~)`, and divides by `p^e` only on the low
  coefficients. The example at the end of Section 7 says why: a node value need not be divisible by
  `p` although the interpolated polynomial is, and two independent lifts of
  one unit can change the answer.
- **Why now.** J1 makes this layer empty for `p > 3` at every instance
  checked, so the only prime fields where it acts are `p = 2` and `p = 3`.
  The preprint's weights give `D_w = 3` at `p = 3`; `(A, h) = (6, 2)` gives
  `D_w = 4` at `p = 2`.
- **Prediction if right.** On a tiny instance over `Z/9[[t]]` and over
  `Z/8[[t]]` with a signed difference and two levels, the recovered
  `H_can mod p` with shared lifts equals the canonical sum; with independent
  lifts it differs.
- **Kill.** A mismatch with shared lifts. That would be an error in Section 7,
  which no check in the lab has run.
- **Cost.** One to two days in Rust: truncated series over `Z/p^{e+1}`, a
  Lagrange interpolation, a brute-force oracle over the integers.
- **Status.** Not run.

## J6. Theorem A.1's `2^{O(s)}`, measured, with J2 in place

- **What.** This is idea I3 of the first list, unchanged in purpose, with the
  reductions of J2 to include. The number of lattice terms and the counted
  work per call at `s = 1, 2, 3, 4` (ranks 2 to 8), at 64 and 256 bits, decide
  whether `D_*` is `2^{kappa sqrt n}` with `kappa` near 1 or near 5. PR #8519
  names `D_*` the largest unknown in its concrete bound.
- **Prediction if right.** Counted work `2^{O(s)}` times a polynomial in the
  precision.
- **Kill.** Growth like `P^{Theta(s)}`. Then the per-tuple cost is
  `n^{Theta(sqrt n)}`: the exponent `1/2` survives and the constant
  `sqrt 12` does not.
- **Cost.** Moderate. The kernel handles rank 2; ranks 6 and 8 need the
  Voronoi-cell preprocessing of Appendix A.2, which is not implemented (the
  certified box is refused above four million candidates).
- **Status.** Not run. It stays the decisive test of the explicit constant.

## J7. The epsilon-extrapolation, reciprocal interpolation first

- **What.** Idea I4 of the first list. Section 9.2 uses two interpolations:
  in `epsilon`, from `l_0 = 1024 Lambda_0` nodes in `[2, 2 + 1/64]`, and in
  `t` for the reciprocals `1/(pi i r)`, from `l_1 = 8 (P + ceil(log2 B_2) + 32)`
  nodes (the displays that define `B_2`, `l_1`, `A_1` and `omega_j`). The second has the larger weights, `W_2 = [2 (A_1 + l_1)]^{l_1}`.
- **Prediction if right.** The achieved absolute error stays within the
  budget `P = 16 l_0` on a one- and a two-dimensional example.
- **Kill.** Loss of precision beyond the budget, which would force a larger
  `P` and feed back into J6.
- **Cost.** Small; numerics only, and it belongs in the same crate as J6.
- **Status.** Not run.

## Considered and not recommended

- **Multi-target amortization.** For a fixed curve and base point most of the
  long-array work is independent of the target, so it could be shared. The
  bound (10.clockfinal) is the sum `D_* (Y^10 + Y^6 n^{d/2})` and the node
  evaluations of the second term are target-dependent. `[DERIVED-UNCERTIFIED]`
  Sharing the first term changes neither the maximizing term nor `sqrt 12`.
  Kiltz's pipeline balances two terms of its own; whether its first term is
  target-independent was not read.
- **Replacing the average over `rho` in Appendix A.3 by one call.** The
  `2^s` average over `rho in {0,1}^s` is the Poisson image of the parity
  restriction `u = v (mod 2)`. `[DERIVED-UNCERTIFIED]` Imposing the
  restriction on the primal sum leaves the bilinear phase `e(u^t D v)`, which
  the linear-phase routine does not take; after Poisson summation the dual of
  an index-`2^s` sublattice has `2^s` cosets. The `2^{2s+1}` calls per level
  stand with this routine.

## Suggested order

J1's integer solve and J2's path measurement first (each about a day, both
exact or nearly so), then J4 and J5, then J6 with J7 in the same crate. Each
lands as its own draft PR with its transcript and its kill criterion stated
before the run. The order of the first list (I1 and I2 done; I3 to I6 open)
is unchanged.

## Sources checked (KB)

KB unavailable in this runtime: `scripts/research-kb status` prints
`research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on
PATH`, and the `research-kb` MCP server is not loaded. The catalog was last
refreshed 2026-11-20 and does not index either preprint (the receipt of PR
#8444). Used instead, all on `origin/main` at `8fe58978ce`:

- The imported TeX of the preprint, fifteen files, 1521 lines, read in full;
  `formal.tex` for the module counts (508 in the main build, 522 with the
  optional parameter results).
- `research/elliptic_net_lhalf_ideas_20261216/{ASSESSMENT,IDEAS}.md` (PR #8503),
  `research/elliptic_net_lhalf_fast_20261216/README.md` (PR #8507),
  `research/elliptic_net_lhalf_gaussian_20261216/README.md` (PR #8518),
  `research/lhalf_common_weight_truncation_20261217/README.md` (PR #8519),
  the body of PR #8529 (I1 and I2).
- The sources of `research/elliptic_net_lhalf_gaussian_20261216` and
  `research/lhalf_common_weight_truncation_20261217`, which this directory
  calls.
- Not read: Elkies and Kieffer (cited by the preprint for the `2^{O(s log^2 s)}`
  comparison), Micciancio and Voulgaris (the Voronoi-cell routine of
  Appendix A.2), and Kiltz's preprint beyond what the two READMEs report of
  its Appendices F to H. The comparisons that depend on them are the
  preprint's own statements.
