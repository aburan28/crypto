# The non-generic channel census

The bridge lead's question (LEAD-STR-class-group-ecdlp-bridge): an
explicit computable bridge from CM/class-group structure to a
sub-√N ECDLP on a prime-order instance, or a proof that none exists.
The machine-checked simulator bounds the counted-moves curve-aware
generic model end-to-end; THEORY.md's escape criterion says a bridge
must be a **non-linear interaction of D-carriers**. This census
enumerates the channels. Each carries its status and the experiment that
would change it. The numbers quoted are toy-scale observations of
2026-12-04; their computations are parameter-side and are not tracked
(`AGENTS.md`, "Research Gate", §1); provenance is in REPORT.md.
`[pcc:unverified]`

| # | Channel | Class (THEORY.md §4) | Status |
|---|---|---|---|
| C1 | richer move sets (ray-class levels, conductor-n, level structures) | 1 (linear) / 3 (escape branch) | linear branch checked; escape branch not exhibited |
| C2 | bilinear pairings (Weil/Tate/Frey–Rück) | 2 | priced out at every audited instance |
| C3 | point-to-class encodings | 3 | decomposed; residual named in C3_DICHOTOMY.md |
| C4 | self-pairing-type invariants | 3 | cross-curve reduction checked; ordinary-CM analogue not found computable |
| C5 | vectorization oracle as a charged primitive | 1 | priced; inert without C3 |
| C6 | model-versus-reality cost gap | accounting | conservative direction, recorded |

## C1 — richer move sets

The machine-checked lemmas are stated over an abstract spec
(`SimulatorGame.Spec`): the proofs constrain only the LAWS (group
operations add labels; moves scale them by public scalars), not which
moves exist. A ray-class-level move, a conductor-n structure, or any new
move family stays inside the bound **iff its induced action on the
formal label pair `(a, b)` is linear** — the shape every layer of the
proof consumes.

- *Observation (round 2).* Parallel edges between one pair of curves are
  different ideal representatives of the same crater class, and their
  difference `A = φ̂₂∘φ₁` is the conductor-n level datum. At all six
  parallel-edge groups of the two audited real classes (p = 61 and
  p = 907, degrees 3 and 7, self-loops and cross-curve), at conductors
  n = 2 and n = 5, `A` acted on n-torsion by an invertible matrix commuting
  with Frobenius and on labels by the scalar `μ₁·μ̂₂` — twelve of twelve
  checks, with the chain over the division field checked against the F_p
  endomorphism on the generator. The level matrices are built from torsion
  alone, so they are challenge-independent by construction.
- *Discriminator*: compute the label action of a ray-class-level move at
  toy scale. Linear action ⇒ bounded, the channel closes for that move
  type. A non-linear action (one mixing the label pairs of two handles)
  is an escape candidate and moves to class 3.
- *Honest scope*: conductors coprime to r and the isogeny degrees were
  audited. A P-dependent level structure (n dividing r) carries d only
  through the transported point — the same linear carrier — by the label
  algebra, not by a separate check.

## C2 — bilinear pairings

The canonical escape (THEORY.md §3): `e(P,Q) = e(G,G)^{v₁v₂}` multiplies
two D-linear forms into a D-quadratic one. Every classical bilinear
channel transfers the DLP to `F_{p^k}^×`, and the channel's price is the
DLP in the transfer field — cheaper than ρ on `r` only when `p^k` is
small relative to `r`.

- *Observation (round 1).* `k = ord_r(p)` was 30 at p = 149, 176 at
  p = 383 and 966 at p = 907 (transfer fields of 217, 1510 and 9491 bits
  against ρ prices of at most 5 bits), and k = r − 1 at a pinned generic
  61-bit prime-order instance (a transfer field of 1.4·10^20 bits). It is
  degenerate at the anomalous toy (p = 61, r = p). The lab's K-163
  transfer audit (`research/transfer_audit_20261011/`) records MOV and
  Frey–Rück at **+243.9 bits over matched ρ** at a standard curve.
- *Limit*: these are observations plus the generic law "k is about r for a
  random prime-order instance", not a proof for any particular curve.
  They close the channel at every instance this lab has audited.
- *Status*: priced out.

## C3 — point-to-class encodings

A bridge in the true sense: a map that constructs, from the challenge
points `(G, [d]G)` and public class data, a **class-side instance**
whose vectorization solution reveals `d`. The challenge point lives in a
`Z/N`-torsor; class-side data lives in `Cl(O)`-torsors; an encoding that
turns `d` into class data is an **equivariant map** between them — and
Lane 1's machinery (the coset criterion, the descent-consistency
obstruction that closed the F_21/P-192 selector gate) is the screening
tool for such maps on the selector side.

- *Decomposed (rounds 3 and 4)*: an encoding must WRITE `d` into a
  class-side alphabet of capacity at least N. Conductor r puts the level
  arithmetic in the r-division field — the C2 price. A conductor coprime
  to r gives a D-free alphabet, so the writing map is a computable
  invariant of Q valued in public data — the Lane-1 selector world. The
  argument, the capacity observation and the residual are written up in
  `C3_DICHOTOMY.md`.
- *Status*: **decomposed — the open core is a transparent non-homomorphic
  encoding of ⟨G⟩ into ray-class fiber data.**

## C4 — self-pairing-type invariants

Curves in a CM class may carry pairing-type invariants beyond the
`F_{p^k}`-valued ones (the lead records CHM-style self-pairings as a
candidate carrier). If such an invariant is computable for ordinary CM
classes and its value depends on the challenge points non-linearly, it
is a class-3 escape with a target group other than `F_{p^k}^×`.

- *Observation (round 2)*: the dual-compatibility reduction
  `e(φU, φV) = e(U,V)^{deg φ}` held at all four audited real classes —
  cross-curve pairing values reduce to same-curve ones, so they carry no
  more D-information than the C2-priced channel. No ordinary-CM
  self-pairing analogue was found computable in Sage at toy scale (the
  CHM objects live in the supersingular setting).
- *Discriminator, in order*: (1) does an ordinary-CM analogue exist and
  compute at toy scale? (2) is its value D-dependent? (3) is the
  D-dependence linear (⇒ bounded) or not (⇒ escape candidate)?
- *Status*: reduction checked (4/4); the residue — an ordinary-CM
  self-pairing-type invariant with non-linear D-dependence — remains
  unexhibited.

## C5 — the vectorization oracle, charged

Inside the model, a vectorization oracle's output is a crater position
(class data) — D-free by Lemma A's world. Charged at one call, it is
inert: it can only help an adversary through a C3 encoding that makes
its instance D-carrying. Price recorded; channel inert without C3.

## C6 — the model-versus-reality cost gap

The model charges one unit per class move; a real crater walk of length
L costs about L isogeny computations (polylog each) plus the coordinate
work. The model **undercharges** the adversary, so the bound is
conservative: a real bridge, charged honestly, is weaker than the
modelled one. Disclosure: the lane's toy set includes an anomalous curve
(p = 61, trace 1) and a special-trace curve (p = 149, trace −1); the toys
measure the model's label algebra, not instance security.
