# Ranked follow-up ideas for the elliptic-net L[1/2] ECDLP line

Date: 2026-12-16. Companion to `ASSESSMENT.md`. Each idea states what it
tests, the prediction if the preprint is right, the kill criterion, and the
cost. Ordered by information per unit cost. None is an ECDLP claim.
[pcc:unverified]

## I1. Rebuild and audit the Lean proof of Theorem 1.1 (do first)

- **What.** `lake build` of `lean/ec-dlog-lean/certified` with the pinned
  toolchain `leanprover/lean4:v4.30.0-rc2` (installed under `~/.elan`) and
  Mathlib `5450b53e5ddc75d46418fabb605edbf36bd0beb6` (not cached locally;
  `lake exe cache get` needs network and ~6–8 GB of disk; the box has 32 GB
  free after today's cleanup). Then `#print axioms` on
  `ECSolve.elliptic_discrete_logarithm`, `order_and_logarithm`,
  `single_tape`, and a line-by-line read of `Specification.lean`,
  `PrimaryInput.lean` (`Rabin.Modulus`, field instance), and the `halts`
  semantics against Mathlib's `TM0`.
- **Prediction if right.** 522 modules build; only `propext, Classical.choice,
  Quot.sound`; the statement is the one quoted in `ASSESSMENT.md` §3.
- **Kill.** Build failure, `sorryAx`/custom axioms, or a specification that
  differs from the paper's problem (extra input promise usable by the
  machine, non-standard machine model, clock not uniform in `q`).
- **Cost.** One `exp build -- lake build` run (upstream reports 746 s with
  4 processes on their machine); human reading ~1 h. This is the only step
  that can settle the headline claim without redoing the mathematics.
- **Status.** Not run; the lab's #8448 compiled only the eight conditional
  supplement modules for Theorem 1.2.

## I2. Toy end-to-end of §5 (nodal degeneration) on the F_47 instance

- **What.** On `y^2 = x^3 + x + 8` over `F_47`, `P = (0,14)` of order 49
  (already in `src/cryptanalysis/elliptic_net_lhalf.rs`), take one sphere
  sum of the normal form (4.normal) with the toy parameters `a=2, B=3, g=1`.
  (a) Build the family `E_S` of eq. (5.family) with chosen `u_j`, evaluate
  the cleared sum `G(S)` directly at `K+1` points `S` (direct net
  evaluation, no theta), interpolate, and confirm `deg G <= K` and
  `G(1)/D(1)^{e_0}` equals the directly enumerated sphere sum. (b) On one
  branch `eps`, compute the net values from the Tate formulas
  (5.tatenet)/(5.tatequot) in `k[[S]]` to precision `K` and compare with the
  direct series of the same branch. (c) Assemble `G = sum_eps W_eps H_eps`
  and compare with (a).
- **Prediction if right.** Exact agreement in all three steps.
- **Kill.** Any mismatch localizes an error in §5 (degree bound, branch
  interpolation, Tate normalization, or the `(gamma Lambda)^{D_v-1}` factor).
- **Cost.** A few days of implementation over `F_47[[S]]` with the existing
  Rust net code; compute is trivial. This is the cheapest test of the one
  new mechanism.

## I3. Stress the Appendix A Gaussian-sum routine (constant-killer)

- **What.** Implement Theorem A.1's routine (doubling recursion on half
  translates, closest-vector preprocessing, single recursive child per level
  for quadratic phases) for `s = 4..12`, rational phases with denominators of
  the size the paper uses (`L_i' ~ 8h B^2`), and precision 64–256 bits.
  Compare with brute-force enumeration and record the number of lattice
  terms actually touched as a function of `s` and `P`.
- **Prediction if right.** Term count `2^{O(s)} * poly(P)`.
- **Kill.** Term count growing like `P^{Theta(s)}`; then the per-tuple cost is
  `n^{Theta(sqrt n)}` and the `sqrt 12` constant (and PR #8446's frontier
  built on it) is void, while the `L[1/2]` exponent may survive.
- **Cost.** Moderate (numerical code with rigorous error tracking); can be
  staged after I1/I2.

## I4. Exercise the ε-extrapolation of §9.2 in isolation

- **What.** The smoothed interval indicators are analytically continued and
  extrapolated to `ε = 0` by Lagrange interpolation from `l_0 = 1024 Λ_0`
  nodes in `[2, 2 + 1/64]`, with weights summing to `2^{10 l_0}`. Reproduce
  on a 1-D and 2-D example at the stated precision budget and measure the
  achieved absolute error.
- **Kill.** Loss of precision beyond the budget, which would force a larger
  `P` and feed back into I3.
- **Cost.** Small; pure numerics.

## I5. Lemma 6.1 tightening (done at toy scale, record and stop)

- The least working truncation is `O(B)`–`O(B^{1.3})` against the lemma's
  `H_h ~ h B^2 * 4/3`, and the label structure has only `O(B^{h/2})` distinct
  rows (`ASSESSMENT.md` §5). This affects only `2^{O(sqrt n)}` factors.
  Worth a footnote in any implementation; no further research value.

## I6. Credibility probe through the sibling preprints

- **What.** The same pipeline claims a deterministic `O~(n^14)` DLP in
  `F_{2^n}` (Dec 14) with worked `n = 128, 256` examples and a Lean proof.
  Those sizes are within reach of standard index calculus, so they are not
  decisive; the decisive probe is a Lean rebuild of `BinaryDLP.Fixed.*` (same
  toolchain family) or a run of the published `n = 256` pipeline against an
  independently generated instance.
- **Why.** If the pipeline's machine-checked claims survive on the binary
  field result, the prior on the ECDLP result moves materially; if the
  binary claim fails under rebuild, the ECDLP build log loses most of its
  weight.
- **Cost.** Comparable to I1; share the Mathlib cache.

## I7. Not recommended now

- **Genus-2 / hyperelliptic extension** (#8447): the theta-divisor
  obstruction already recorded there is correct in substance (hyperelliptic
  nets vanish on `Theta`, not at the identity); no gate of the §3 type exists
  without a new idea. Park. [pcc:unverified]
- **Constant frontier work** (#8446): all of it inherits the Appendix A
  claim; do not refine constants before I3. [pcc:unverified]
- **"Sum instead of solve" for point decomposition.** One could sum the
  §3 gate over a factor base to decide decompositions, but if §5–§9 are
  right the direct algorithm already solves the DLP in `L[1/2]` and index
  calculus adds nothing; if they are wrong the summation is unavailable. No
  independent value. See PR #8504 for the net/summation-polynomial relation.
  [pcc:unverified]

## Suggested order

I1 → I2 → (I6 in parallel on the same Mathlib cache) → I3/I4 only if I1 and
I2 pass. Each step lands as its own draft PR with transcript and kill
criterion stated up front.
