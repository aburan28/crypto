# The selection-function audit: writing maps, readings, and the transparent-encoding residual

Round 4 of the bridge lane (`research/cg_bridge_channels_20261204/`).
Round 3 (`C3_DICHOTOMY.md`) decomposed C3 into conductor branches and
named a residual: non-equivariant computable invariants. This round
sharpens that residual to its precise shape. Measurements:
`selection_audit.sage`, frozen in SELECTION_AUDIT_RESULTS.json (full
enumeration over d ∈ Z/r at each toy). `[pcc:unverified]`

## 1. A writing map is useless without a reading

An encoding Φ produces class-side data X = Φ(Q); the vectorization
oracle (C5, one charged call) returns the class/fiber element c
relating a base instance to X; the adversary must then recover d from
c. So the bridge is a **pair**:

- **write**: W: ⟨G⟩ → fiber (cheap, from Q's public data);
- **read**: R: oracle-answer → Z/N (cheap).

The pair (W, R) is a **transparent encoding** of the challenge group
into an oracle-solvable alphabet: a cheap, cheaply-invertible
correspondence between the DLP instance and a structure the oracle
solves for free. This is exactly the "map from ⟨G⟩ to an easier group"
shape the lab's K-163 and transfer lanes pin — now arrived at from the
class-field side.

## 2. The three structural cases

**Homomorphic.** If W is a group homomorphism ⟨G⟩ → fiber, it is
determined by the image of G — an element of order N in the ray-class
fiber — and evaluating W(Q) = w^d *without knowing d* requires the
correspondence to be computable as torsion structure: a conductor-N
level structure carrying the challenge points. Since r is prime, that
is branch (a) — the r-division field, priced by the embedding degree
(measured dead in round 1). **Homomorphic transparent encodings are
branch (a).**

**Structured algebraic.** Non-homomorphic but small-circuit, with the
algebraic structure Lane 1 classified (torus power maps and
composites): closed non-exact on P-192 by the coset criterion, the
descent-consistency obstruction, the confinement census, and the
exactness-window law. **Selector-structured encodings are Lane 1's
world — screened.**

**Arbitrary cheap maps.** Without structure, the counting and birthday
constraints bind:

- *Pigeonhole/capacity* (round 3): the oracle-readable alphabet at
  conductor n is the fiber, size ~n²; distinguishing N values of d
  needs n ≳ √N.
- *Representation*: conductor-n level data lives in the n-division
  field — measured degrees at/above the capacity conductors: 40 (n=11),
  136 (n=17), 360 (n=19), 36 (n=37) — ~n to n² at every measured
  conductor, never below n−1: **a Q-dependent level datum at capacity
  conductor is an Ω(√N)-sized object**, before any arithmetic.
- *Birthday* (this round's measurement): a cheap selection into
  capacity-sized slots does not come near injectivity on the challenge
  set. Full enumeration at each toy:

| family (toy scale) | image | max preimage | colliding d-pairs |
|---|---|---|---|
| x itself (control) | ~r/2 | 2–3 | 0.1–1.6% |
| x mod n* (capacity conductor) | exactly n* | ~r/n* | 2.7–9.1% |
| deg-2/3 hashes mod n* | 6–25 | up to 98 | 5.3–18.7% |
| Kummer x^((p−1)/ℓ) | ≤ ℓ+1 | ~r/ℓ | 24–50% |

The only near-injective cheap map is x(Q) itself — whose reading is
the DLP. Every cheap map with a small, oracle-shaped output saturates
far below capacity and collides on a constant fraction of pairs:
**injectivity on the challenge set is the exceptional, structured
case**, which is precisely what Lane 1's machinery screens.

## 3. The residual, named precisely

After this round, C3's open core is a **transparent non-homomorphic
encoding**: a cheap map W: ⟨G⟩ → fiber-slice, injective on the
challenge set, with a cheap inverse R. Three observations fix its
status:

1. Its existence for *any* DLP-hard group would be a transfer attack
   in its own right — a fortiori for the class-side fiber; none is
   known in the literature or the lab's lanes.
2. The homomorphic and selector-structured subfamilies are priced or
   screened (the two cases above).
3. The unstructured subfamily is birthday-limited (measured) and
   Ω(√N)-sized at capacity conductors (measured representation).

The bridge lane's census now states the whole question as: **does a
transparent encoding of the challenge group into ray-class fiber data
exist?** — with every exhibited family priced, screened, or
measured-limited.

## 4. Scope and limits

- The birthday table is at toy scale over specific families (modular,
  Kummer, low-degree hashes); it is evidence for the profile, not a
  proof that every cheap family fails — the counting constraints
  (pigeonhole, capacity, representation size) are the scale-free
  parts.
- "No transparent encoding exists" is an assumption-backed stance
  (representation-independence of the DLP under efficient encodings),
  not a theorem; a candidate would reopen the lane — and would be a
  major DLP result independent of class fields.
- Division-field degrees are the Frobenius-order degrees at the
  measured conductors; the Ω(n) floor held at every measurement but is
  an empirical law at these scales, not a bound.

[pcc:unverified]
