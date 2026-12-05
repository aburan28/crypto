# The C3 dichotomy: what a point-to-class encoding must do

Rounds 3 and 4 of the bridge lane (`research/cg_bridge_channels_20261204/`).
C3 — the main open channel — asks for a map that constructs, from the
challenge points `(G, [d]G)` and public class data, a **class-side
instance whose vectorization solution reveals `d`**. This document says
what such an encoding must do, states the residual precisely, and lists
what remains open. The toy-scale observations it cites were recorded on
2026-12-04; their computations are parameter-side and are not tracked
(`AGENTS.md`, "Research Gate", §1) — provenance is in REPORT.md.
`[pcc:unverified]`

## 1. The writing constraint

An encoding Φ consumes `(E_0, G, Q = [d]G)` and produces class-side
data X. For a vectorization oracle (C5, charged one call per query) to
reveal `d` from X, the `d`-dependence of X must be **injective on a
domain of size ~N**: X takes ~N distinct values as `d` ranges. So Φ
must *write* `d` into a class-side alphabet of capacity ≥ N. Two
questions follow: (i) which class-side alphabets have that capacity,
and at what conductor; (ii) through what computable operations the
writing can happen. The answers split C3 into a dichotomy.

## 2. The two branches

**Branch (a): the alphabet's conductor divides r (the challenge
order).** The r-level structure — the only torsion that can host the
challenge points — lives in the r-division field `F_{p^k}`,
`k = ord_r(p)`. All writing and reading of r-level data is arithmetic in
that field: **the C2 channel, priced by k**. Since r is prime, this
branch is exactly conductor-r arithmetic.

**Branch (b): the conductor n is coprime to r.** Then the n-level data
— the whole alphabet of ray-class fibers, edge characters, level
matrices — is **D-free public structure** (round 2: the level matrices
are Frobenius-commuting units built from torsion alone; the crater and
its labels are D-free by Lemma A's world). Writing `d` into a D-free
alphabet requires a **computable map `f: ⟨G⟩ ≅ Z/N → alphabet`**, that
is, a computable invariant of Q valued in public structure. This is the
world Lane 1's closure machinery addresses on the selector side: the
coset criterion and the descent-consistency obstruction that closed the
P-192 selector gate. Equivariant maps from the challenge torsor to
public torsors are characters or selector structures, and the
cheap-and-total ones on P-192 are torus power maps or composites,
screened non-exact there. The residual class is *non-equivariant*
computable invariants.

*Capacity observation (round 3).* The alphabet at conductor n is the
unit group of the Frobenius algebra `F_n[π]/(π² − tπ + p)`: cyclic of
order n² − 1 when the polynomial is inert, of order (n − 1)² when it
splits, n(n − 1) when it ramifies. Hosting r values therefore needs a
conductor near √r — at the toys 11, 17, 19 and 37 against √r ≈ 7.8, 12.3,
18.8 and 31.1. Subgroup-level constructions write nothing: at prime
order G generates E(F_p), `π − [1]` is an endomorphism of degree r with
kernel E(F_p), and `E/⟨G⟩` is `E₀` itself, so `j(E/⟨[d]G⟩) = j(E₀)` for
every d.

## 3. A writing map is useless without a reading

The oracle returns the class or fiber element relating a base instance
to X; the adversary must then recover `d` from that answer. So the
bridge is a **pair**:

- **write** `W: ⟨G⟩ → fiber` (cheap, from Q's public data);
- **read** `R: oracle answer → Z/N` (cheap).

The pair `(W, R)` is a **transparent encoding** of the challenge group
into an oracle-solvable alphabet. This is the "map from ⟨G⟩ to an easier
group" shape the lab's K-163 and transfer lanes start from, arrived at
from the class-field side. Three structural cases:

**Homomorphic.** If `W` is a group homomorphism, it is determined by
`w = W(G)`, an element of order N in the fiber, and `W(Q) = w^d`.
Evaluating that *without knowing d* requires the correspondence to be
computable as torsion structure — a conductor-N level structure carrying
the challenge points. That is branch (a).

**Selector-structured.** Not homomorphic, but a small circuit with the
algebraic structure Lane 1 classified: closed non-exact on P-192.

**Unstructured.** Without structure, counting binds. Enumerating all `d`
at the four toys (round 4): `x mod n*` at the capacity conductor
saturates at exactly n* slots with 2.7–9.1% of d-pairs colliding,
fixed low-degree hashes mod n* with 5.3–18.7%, Kummer powers with
24–50%; the only near-injective cheap map is x itself, whose reading is
the DLP. Division-field degrees at and above the capacity conductors ran
from about n to n² (40, 136, 360 and 36 at n = 11, 17, 19, 37), so a
capacity-conductor level datum is an object of size Ω(√N) before any
arithmetic. Injectivity on the challenge set is the exceptional,
structured case.

## 4. The residual

After these rounds, C3's open core is a **transparent non-homomorphic
encoding**: a cheap map `W: ⟨G⟩ → fiber-slice`, injective on the
challenge set, with a cheap inverse `R`. Three observations fix its
status:

1. Its existence for *any* DLP-hard group would be a transfer attack in
   its own right; none is known in the literature or the lab's lanes.
2. The homomorphic and selector-structured subfamilies are priced or
   screened.
3. The unstructured subfamily is birthday-limited and Ω(√N)-sized at
   capacity conductors.

Whether one exists is the bridge lead's remaining question.

## 5. Scope and limits

- The collision figures are at toy scale over specific families (modular,
  Kummer, low-degree hashes); they are evidence for a profile, not a
  proof that every cheap family fails. The counting constraints
  (pigeonhole, capacity, representation size) are the scale-free parts.
- "No transparent encoding exists" is an assumption-backed stance
  (representation-independence of the DLP under efficient encodings),
  not a theorem; a candidate would reopen the lane — and would be a
  major DLP result independent of class fields.
- Division-field degrees are Frobenius-order degrees at the measured
  conductors; the Ω(n) floor held at every measurement but is an
  empirical observation at these scales, not a bound.
- The Frobenius algebra stood in as the alphabet for the level-fiber
  family; exact ray-class kernels depend on the CM order, which changes
  sizes by a constant factor and leaves the √r threshold unchanged.
