# The C3 dichotomy: what a point-to-class encoding must do

Round 3 of the bridge lane (`research/cg_bridge_channels_20261204/`).
C3 — the main open channel — asks for a map that constructs, from the
challenge points `(G, [d]G)` and public class data, a **class-side
instance whose vectorization solution reveals `d`**. This document
decomposes what such an encoding must do, grounds each branch in the
round's measurements (`c3_capacity.sage`, frozen in
C3_CAPACITY_RESULTS.json), and states precisely what remains open.
`[pcc:unverified]`

## 1. The writing constraint

An encoding Φ consumes `(E_0, G, Q = [d]G)` and produces class-side
data X. For a vectorization oracle (C5, charged one call per query) to
reveal `d` from X, the `d`-dependence of X must be **injective on a
domain of size ~N**: X takes ~N distinct values as `d` ranges. So Φ
must *write* `d` into a class-side alphabet of capacity ≥ N. Two
questions follow: (i) which class-side alphabets have that capacity,
and at what conductor; (ii) through what computable operations can the
writing happen. The answers split C3 into a dichotomy.

## 2. The two branches

**Branch (a): the alphabet's conductor divides r (the challenge
order).** The r-level structure (`E[r]` data — the only torsion that
can host the challenge points) lives in the r-division field
`F_{p^k}`, `k = ord_r(p)`. All writing and reading of r-level data is
arithmetic in that field — **the C2 channel, priced by k** (measured
dead in round 1: k = 30/176/966 at the toys, k = r−1 at the generic
61-bit instance; the K-163 audit's MOV + Frey–Rück at +243.9 bits).
Since r is prime, this branch is exactly conductor-r arithmetic.

**Branch (b): the conductor n is coprime to r.** Then the n-level
data — the entire alphabet of ray-class fibers, edge characters,
level matrices — is **D-free public structure** (round 2: level
matrices are Frobenius-commuting units computed from torsion alone;
the crater and its labels are D-free by Lemma A's world). Writing `d`
into a D-free alphabet requires a **computable map
f: ⟨G⟩ ≅ Z/N → alphabet** — i.e. a computable invariant of Q valued in
public structure. This is precisely the world Lane 1's closure
machinery addresses on the selector side (the coset criterion, the
descent-consistency obstruction that closed the P-192 selector gate):
equivariant maps from the challenge torsor to public torsors are
characters/selector structures, and all cheap-and-total ones on P-192
are torus power maps or composites, screened non-exact. The residual
class is *non-equivariant* computable invariants — none exhibited
beyond the audited channels (C2 pairings, transported instances —
measured isomorphic, no gain; subgroup quotients — below).

## 3. The measurements (frozen)

**M1 — subgroup-level constructions are D-free.** ⟨[d]G⟩ = ⟨G⟩ for
gcd(d, r) = 1, so every subgroup-level construction is
d-independent. Measured: `j(E/⟨[d]G⟩)` is identical for all sampled d
at all four toys. The cleaner identification: at prime order, G
generates the full E(F_p), and π − [1] is an endomorphism of degree
r = #E with kernel exactly E(F_p) — so **E/⟨G⟩ = E/⟨[d]G⟩ = E_0
itself** (verified: the quotient j equals j(E_0) at every toy). The
"quotient by the challenge subgroup" construction writes nothing.

**M2 — the capacity ladder.** For conductor n coprime to r, the
level-structure alphabet is governed by the unit group of the
Frobenius algebra `A_n = F_n[π]/(π² − tπ + p)`:

| splitting of π² − tπ + p mod n | alphabet | order |
|---|---|---|
| inert | cyclic `F_{n²}^×` | n² − 1 |
| split | `(F_n^×)²` | (n − 1)² |
| ramified | `F_n^× × F_n` | n(n − 1) |

Measured over prime conductors 3–61 at all four toys (splitting types
as listed; the inert family dominates): **hosting r values needs
conductor ≈ √r** — measured capacity conductors 11/17/19/37 against
√r ≈ 8/12/19/31. The internal DLP in the alphabet costs
√(largest prime factor of the largest cyclic component) — irrelevant
when the vectorization oracle is charged per call (it solves the
fiber problem), but recorded: the binding constraint in branch (b) is
never the alphabet's internal hardness — it is the writing map.

**M3 — the branch-(a) price.** k = ord_r(p) recomputed and frozen with
this round's results (toy1 degenerate: r = p, anomalous — the
disclosed special case; toys 2/3/4: 30/176/966; generic61: r − 1).

## 4. The reduced state of C3

After this round, C3 is **decomposed, not closed**:

- branch (a) = the C2 channel at conductor r — priced, measured dead
  at every audited instance;
- branch (b)'s equivariant writing maps = the Lane-1 selector world —
  closed non-exact on P-192;
- the open core: a **non-equivariant computable invariant** of Q
  valued in D-free class data, or a class-side alphabet outside the
  level/fiber family, or (C4's residue) a self-pairing-type object
  with non-linear D-dependence. None exhibited. The lane's census
  now points at exactly this residual class.

## 5. Scope and limits

- The dichotomy's branch (b) reduction rests on an empirical stance —
  "computable invariants are the audited channels" — not a theorem;
  exhibiting a new computable invariant would reopen the branch.
- The capacity ladder measures the Frobenius-algebra units, the
  representative alphabet for the level-fiber family; exact ray-class
  kernels depend on the CM order (toys 1 and 4 sit in Q(√−3), whose
  extra units shift the fiber sizes by a constant factor — the ~n²
  growth and the √r capacity threshold are unaffected).
- Everything is at toy scale; the √r capacity law and the k-pricing
  are the scale-free statements.

[pcc:unverified]
