# The non-generic channel census

The bridge lead's question (LEAD-STR-class-group-ecdlp-bridge): an
explicit computable bridge from CM/class-group structure to a
sub-√N ECDLP on a prime-order instance, or a proof that none exists.
The machine-checked simulator bounds the counted-moves curve-aware
generic model end-to-end; THEORY.md's escape criterion says a bridge
must be a **non-linear interaction of D-carriers**. This census
enumerates the channels, each with status, evidence, and the
discriminating experiment. `[pcc:unverified]`

| # | Channel | Class (THEORY.md §4) | Status |
|---|---|---|---|
| C1 | richer move sets (ray-class levels, conductor-n, level structures) | 1 (linear) / 3 (escape branch) | **linear branch measured at toys** (this round, conductors 2 and 5) |
| C2 | bilinear pairings (Weil/Tate/Frey–Rück) | 2 | **measured dead** (this round, 5 instances) |
| C3 | point-to-class encodings | 3 | **decomposed; residual named**: a transparent non-homomorphic encoding of the challenge group into fiber data — homomorphic ⇒ C2-priced, structured ⇒ Lane-1-screened, unstructured ⇒ birthday-measured |
| C4 | self-pairing-type invariants | 3 | pairing reduction verified; ordinary-CM analogue unfound — residue open |
| C5 | vectorization oracle as a charged primitive | 1 | priced, inert without C3 |
| C6 | model-vs-reality cost gap | accounting | conservative direction, recorded |

## C1 — richer move sets

The machine-checked lemmas are stated over an abstract spec
(`SimulatorGame.Spec`): the proofs constrain only the LAWS (group
operations add labels; moves scale them by public scalars), not which
moves exist. A ray-class-level move, a conductor-n structure, or any new
move family stays inside the bound **iff its induced action on the
formal label pair `(a, b)` is linear** (scalar scaling), the shape every
layer of the proof consumes.

- *Discriminator*: compute the label action of a ray-class-level move at
  toy scale. Linear action ⇒ bounded, channel closed for that move type.
  A non-linear action (e.g. one mixing the label pairs of two handles)
  is an escape candidate and moves to class 3.
- *Evidence so far*: the simulator lane's real-class toys measured
  ordinary horizontal isogeny moves — all linear (per-edge scalars μ_e,
  invariant 600/600, `research/p192_cg_simulator_20261204/` §6).
- *Measured this round* (`ray_class_audit.sage`, frozen in
  RAY_CLASS_AUDIT_RESULTS.json): parallel edges between the same curve
  pair are different ideal representatives of the same crater class;
  their difference `A = φ̂₂∘φ₁` is the conductor-n level datum. At all
  6 parallel groups of the two toys that have them (p = 61 and p = 907,
  degrees 3/7, self-loop and cross-curve), at BOTH conductors n = 2 and
  n = 5 (12/12 measurements): A acts on `E_i[n]` by an **invertible
  matrix commuting with Frobenius** (a genuine unit of `(O/n)^×`), and
  on labels by the **scalar μ₁·μ̂₂** — verified exactly
  (`A(G_i) = [μ₁·μ̂₂]G_i`), with the K-chain validated against the F_p
  endomorphism on the generator. The ray-class refinement of the
  computable move set is scalar/matrix-linear: **the linear branch of
  C1 is confirmed at toy scale.** The escape branch (a move whose
  handle action is not label-linear) remains unexhibited; level
  matrices are challenge-independent by construction (computed from
  n-torsion only — D-free).
- *Honest scope*: the audit covers conductors n coprime to r and the
  isogeny degrees; P-dependent level structures (n | r) carry d only
  through the transported point — the same linear carrier — by the
  label algebra, not by a separate measurement.

## C2 — bilinear pairings (measured this round)

The canonical escape (THEORY.md §3): `e(P,Q) = e(G,G)^{v₁v₂}` multiplies
two D-linear forms into a D-quadratic one. All classical bilinear
channels transfer to `F_{p^k}^×`; the channel's price is the DLP in the
transfer field, which is cheaper than ρ on `r` only when `p^k` is small
relative to `r`. Measured (`pairing_price.sage`, frozen in
PAIRING_PRICE_RESULTS.json):

| instance | p | r | trace | k | bits(p^k) | ρ price (bits(r)/2) | verdict |
|---|---|---|---|---|---|---|---|
| toy1 class | 61 | 61 | **1 (anomalous)** | degenerate | — | 3.0 | Smart-trivial; pairings degenerate (r \| p) — toy measures the model, not security |
| toy2 class | 149 | 151 | −1 (special) | 30 | 216.6 | 3.95 | dead |
| toy3 class | 383 | 353 | 31 | 176 | 1510.3 | 4.2 | dead |
| toy4 class | 907 | 967 | −59 | 966 | 9490.9 | 4.98 | dead |
| generic61 | 2^61−1 | ~2^61 | 4.2·10^8 | **r−1 (maximal)** | 1.4·10^20 | 15.5 | dead |

- generic61 is a pinned, seeded, prime-order, generic-trace instance —
  a P-192-like instance in miniature — and its embedding degree is
  **exactly r−1**: the pairing transfer lands in a field of ~10^20 bits.
- Lab record at a real standard curve: the K-163 transfer audit
  (`research/transfer_audit_20261011/`) measured MOV + Frey–Rück at
  **+243.9 bits over matched rho**.
- Honest limit: this is not a proof for any specific unnamed curve; for
  prime-order random instances `k ~ r` generically, and the measurement
  + the K-163 record + the generic argument close the channel at every
  instance this lab has measured. **Status: measured dead.**

## C3 — point-to-class encodings (the main target)

A bridge in the true sense: a map that constructs, from the challenge
points `(G, [d]G)` and public class data, a **class-side instance**
(a curve with level data, a ray-class element, an ideal-class target)
whose vectorization solution reveals `d`. Framing: the challenge point
lives in a `Z/N`-torsor (scalar multiples of G); class-side data lives
in `Cl(O)`-torsors; an encoding that turns `d` into class data is an
**equivariant map** between them. Lane 1's machinery — the
descent-consistency obstruction that closed the F_21/P-192 selector
gate (`research/p192_ray_nongalois_20261203/`, REPORT.md) — is exactly
the screening tool for such maps on the selector side; the open
question is whether conductor-n / ray-class levels admit new
equivariant maps.

- *Discriminator*: any candidate encoding, run at toy scale against the
  equivariance and descent-consistency checks; a surviving candidate
  then needs its charged cost measured against √N.
- *Decomposed this round* (`C3_DICHOTOMY.md`, `c3_capacity.sage`,
  frozen in C3_CAPACITY_RESULTS.json): an encoding must WRITE d into a
  class-side alphabet of capacity >= N. The conductor splits it:
  (a) conductor r (the only divisor, prime) — r-level arithmetic
  lives in the r-division field, the C2 channel at its measured price
  (k = 30/176/966 at the toys, r-1 at generic61); (b) conductor
  coprime to r — the whole level/fiber alphabet is D-free public
  structure (round 2), so the writing map is a computable invariant
  of Q valued in public data — the Lane-1 selector world, closed
  non-exact on P-192. Measurements: M1 subgroup quotients are D-free
  (j(E/<[d]G>) = j(E_0) for all d — the quotient by the challenge
  subgroup is the endomorphism pi - [1] itself); M2 the capacity
  ladder (Frobenius-algebra units: inert n^2-1 / split (n-1)^2 /
  ramified n(n-1); hosting r values needs conductor ~ sqrt(r) —
  measured 11/17/19/37 vs sqrt(r) ~ 8/12/19/31); M3 the k-pricing
  refrozen. **Open core**: a non-equivariant computable invariant of
  Q valued in D-free class data, an alphabet outside the level/fiber
  family, or C4's residue. None exhibited.
- *Sharpened this round* (`SELECTION_AUDIT.md`, `selection_audit.sage`,
  frozen in SELECTION_AUDIT_RESULTS.json): a writing map is useless
  without a reading — the bridge is a PAIR (write W: ⟨G⟩ → fiber, read
  R: oracle-answer → d), i.e. a **transparent encoding** of the
  challenge group into an oracle-solvable alphabet. Three cases:
  homomorphic W is determined by w = W(G) of order N — computing
  W(Q) = w^d without d is a conductor-N torsion correspondence =
  branch (a), embedding-degree-priced; selector-structured W is Lane
  1's world (screened non-exact on P-192); unstructured W is
  birthday-limited — full enumeration at each toy: x mod n*
  (capacity conductor) saturates at exactly n* slots with 2.7–9.1% of
  d-pairs colliding, low-degree hashes 5.3–18.7%, Kummer 24–50%, and
  the only near-injective cheap map is x itself whose reading is the
  DLP; plus the representation floor — n-division field degrees at
  capacity conductors (40/136/360/36 at n = 11/17/19/37) are ~n to
  n², so capacity-conductor level data is an Ω(√N)-sized object.
- *Status*: **the residual is named — a transparent non-homomorphic
  encoding of ⟨G⟩ into ray-class fiber data; no candidate exists, and
  its existence for any DLP-hard group would be a transfer attack per
  se.**

## C4 — self-pairing-type invariants

Curves in a CM class may carry pairing-type invariants beyond the
F_{p^k}-valued ones (the lead records CHM-style self-pairings as a
candidate carrier). If such an invariant is computable for ordinary CM
classes and its value depends on the challenge points non-linearly, it
is a class-3 escape with a target group other than F_{p^k}^×.

- *Discriminator, in order*: (1) does an ordinary-CM analogue exist and
  compute at toy scale? (2) is its value D-dependent? (3) is the
  D-dependence linear (⇒ bounded) or not (⇒ escape candidate)?
- *Measured this round* (same script, same freeze): the dual-compatibility
  reduction `e(φU, φV) = e(U,V)^{deg φ}` is verified empirically at all
  four real-class toys — cross-curve pairing values reduce to
  same-curve ones via the dual isogeny, so they carry no more
  D-information than the C2-priced channel. No ordinary-CM self-pairing
  analogue was found computable in Sage at toy scale (no such
  construction is exposed; the supersingular CHM objects live in a
  different setting) — recorded as the open residue.
- *Status*: reduction verified (4/4); the residue — an ordinary-CM
  self-pairing-type invariant with non-linear D-dependence — remains
  unexhibited and is the channel's open question.

## C5 — the vectorization oracle, charged

Inside the model, a vectorization oracle's output is a crater position
(class data) — D-free by Lemma A's world. Charged at one call, it is
inert: it can only help an adversary through a C3 encoding that makes
its instance D-carrying. Price recorded; channel inert without C3.

## C6 — the model-vs-reality cost gap

The model charges one unit per class move; a real crater walk of length
L costs ~L isogeny computations (polylog each) plus the coordinate
work. The model **undercharges** the adversary, so the bound is
conservative: a real bridge, charged honestly, is weaker than the
modelled one. Also recorded here: the toy disclosure — the lane's
toy set includes an anomalous curve (p = 61, trace 1) and a
special-trace curve (p = 149, trace −1), flagged in this round's
frozen results; toys measure the model's label algebra, not instance
security.

[pcc:unverified]
