# Engine search / counting oracle — scope (T3 obligations 2-3 critical path)

Status: **scope document from the iteration-45 investigation; the engine
search is not yet implemented.** No pcc claim; every number
[pcc:unverified][SCRATCH-UNCERTIFIED].

The acceptance-rate test (T3 obligation 3, H2) and the full cost data
(obligation 2) need the engine's decomposition search. This document scopes
it: the counting mechanism, the lexLeast walk, the brute-force baseline
measured at the smallest size, and the implementation plan.

## 1. The counting mechanism (the key fact)

`edge_value` (upstream_fast_ecdlp/lean/ECDLP/L56_EdgeCount.lean:67):

```
(edgeNet ...).toGNet.toNet.value
  = (univ.filter fun d => (∀ i s, ok i s (d i s)) ∧ ∀ c, N0.Holds (F c) (...)).card
```

**The edge network's `.value` is the cardinality of the satisfying
assignments** — i.e. the count `Zc m x τ` of decompositions `R = P₁+…+P_m`
(x(P_i) < B) whose encoded string has prefix `τ`. So the counting oracle
query "does a decomposition with prefix τ exist?" (`Zc m x τ > 0`) is the
network value's positivity, and the network value is the count.

This is the object the native engine search must compute. The witness
computations (iterations 41-44, `engine_witness_big.rs`) verify ONE
decomposition (a given tuple); the counting oracle counts ALL of them. They
are the two directions of the same constraint system: `Gad.value(vals) == 0`
per gadget (witness) vs the network `.value` = the number of solutions
(count).

## 2. The lexLeast walk (the search structure)

`lexLeast m x` (Challenge.lean / L61_Final.lean:38-40): the lexicographically
least decomposition string with prefix `π = pre x`, or `none`. The walk
(`stepF`, `walk_inv`): start at `π`; at each of `m*(L+1)+1` steps try
`π++[false]` then `π++[true]`, querying the counting oracle
(`Zc m x τ > 0`) for which extension has a completion; move to the first
that does. `lexLeast_eq_iter` ties the walk to `lexLeast`.

So the engine search = the prefix walk + the counting oracle at each step.
The counting oracle is the network value (section 1); the walk is the
control structure.

## 3. The brute-force baseline (measured at the smallest size)

At the smallest size with valid decompositions (p=13, a=2, b=3, m=2; B=4),
the counting oracle by brute force = enumerate the m-tuples of base points
(x < B) and count those summing to R. Measured (reference `netlib` +
`brute_force`, group-law sum):

- base points (x < B=4): 4 — `(0,4),(0,9),(3,6),(3,7)`;
- |E(F_13)| = 18 (17 affine + infinity);
- **sumset size = 6; base-curve acceptance |sumset|/|G| = 6/18 = 0.333.**

The brute-force oracle is `R ∈ sumset?` — it does NOT scale (the tuple count
is ~(2B)^m ~ p for B ~ p^{1/m}, exponential in the digit count). The
counting network (section 1) computes the same count in p^{o(1)} (Theorem
2(ii)); that is what makes the engine subexponential.

## 4. Base-curve vs random-model coverage (the subtlety for H2)

The p=13 measurement (0.333) is the **base-curve** acceptance
|sumset_E|/|G_E|. Theorem 3's `c_m(κ) = 1/(8·16^m·κ·c_E)` is the fraction
that decomposes on a **random model** `E_u` (the dilation orbit); for m=2,
κ=1 it is 1/155648 ≈ 6.4e-6 — a different object from the base-curve 0.333,
and the two coincide only in the model-averaged asymptotic sense (the README:
"averaging over the p−1 isomorphic models of the curve guarantees enough of
them"). So the H2 acceptance-rate test must measure the oracle rate **over
the models** (the engine's actual call structure), not the base-curve
sumset fraction; the p=13 number is a setup baseline, not a c_m check.

## 5. Implementation plan (iteration 46+)

1. **Native counting oracle** `Zc m x τ`: the edge-network value. The
   network is the gate network (FA/MID/IB/CAR, iteration 36-40 bignum layer)
   set up so its value = the count; the native port evaluates the value (the
   DFT/carry mechanism aggregated over assignments), not a single witness.
   This is the big piece — the ETH counting-engine construction, distinct
   from the witness verification (iterations 41-44).
2. **lexLeast walk**: the prefix walk (section 2) querying the counting
   oracle; returns the least decomposition or none.
3. **Acceptance-rate test (H2)**: run the oracle over presented points
   (planted shift, uniform in G) at the chosen m* (iteration 34), measure
   the acceptance rate, compare to c_m(κ) within a factor 2 — over the
   models, at >= the measured sizes.
4. **Full cost data (obligation 2)**: Nd (iteration 34) x per-call cost
   (the oracle cost T = kappa*len(nodes), iteration 33) + linear algebra, at
   >= 8 sizes, with the o(1) treatment + held-out + exponential-competitor
   fit.

## 6. Relationship to the landed chain

- Iterations 35-40: the witness-verification direction (Sim.accept, gate
  level) — checks ONE decomposition.
- Iterations 41-44: the native witness computation mod p — computes the
  witness values for a given tuple.
- This scope: the counting direction — counts ALL decompositions (the
  network value), which the lexLeast walk queries.

The counting network reuses the iteration-38 bignum field layer and the
iteration-36-40 gate machinery; the new piece is the value aggregation (the
count) rather than the per-witness accept.

All statements [pcc:unverified][SCRATCH-UNCERTIFIED]; the p=13 measurement
is a reference-based brute-force baseline (netlib + brute_force group law);
toy/development tier; single host.

## 7. Refinement (iteration 46): the reference's count is brute-force; the ETH engine is the efficient path

The iteration-46 investigation + measurement (p=37, a=2, b=5, m=2) refines
section 1:

- **The reference's counting (check_network.py Part 1) is brute-force
  enumeration + witness verification**, not an efficient network-value
  evaluation. Its count `Z` is computed as (check_network.py:71-75):
  ```
  Z = 0
  for tup in tups:            # tups = bf.distribution(R) — ALL generic tuples
      w = sp.witness(tup)     # enumerating the factor base, summing to R
      Z += sim.accept(w)      # native witness verification per tuple
  ```
  i.e. Z = the sum of `sim.accept(witness(tup))` over the brute-force
  enumerated tuples (`bf.distribution` enumerates all m-tuples of factor-base
  points and groups by sum). Measured: p=37, m=2, target R=(18,8) with 4
  generic decompositions — **Z = 4 = want** (the brute-force prefix count),
  validating the witness-accept correspondence and the count.
- **The efficient p^{o(1)} count is the Lean network value**, stated by
  `edge_value` (L56_EdgeCount.lean:67) and `forced_value`
  (L35_Forced.lean:13,150: "Net.value of a forced network with 0/1 local
  checks = the number of assignments of the free variables") — the ETH
  counting-engine construction. It is NOT natively implemented in the
  reference (netlib/check_network only brute-force verify).
- **Implication for the native counting oracle:** the mirror-size acceptance-
  rate test (obligation 3) needs the ETH engine — the network value evaluated
  as a counting circuit (the free-variable aggregation over the forced
  network), not the per-witness accept. The building blocks are native
  (the iteration-38 bignum field, the iteration-36-40 gate machinery, the
  iteration-41-44 witness computation); the new piece is the value
  aggregation: evaluating the forced network so its value = the count of
  free-variable assignments passing the local checks, in p^{o(1)}.
- **The brute-force contraction does NOT scale** (~(2B)^m ~ p tuples for
  B ~ p^{1/m}); the ETH engine's p^{o(1)} is what makes the engine
  subexponential (Theorem 2(ii)).

All [pcc:unverified][SCRATCH-UNCERTIFIED]; the p=37 measurement is
reference-based (netlib + brute_force); toy/development tier; single host.

## 8. Native counting-oracle interface (iteration 47 plan)

The native ETH counting engine, scoped from sections 1-7. The interface:

```text
// The counting oracle: Zc m x prefix = the number of generic decompositions
// R = P_1+...+P_m (x(P_i) < B) whose encoded string (x-bits + sign bits,
// each x_i on ell = bitlen(B-1) bits) starts with `prefix`. This is the
// edge network's .value (edge_value, L56_EdgeCount.lean:67), computed as
// the ETH counting-engine value -- the count of free-variable assignments
// of the forced network passing the 0/1 local checks (forced_value,
// L35_Forced.lean:150) -- in p^{o(1)}, NOT the brute-force contraction of
// section 7.
fn counting_oracle(p: &Big, a: &Big, b: &Big, m: u64, R: &(Big, Big),
                   prefix: &[bool], par: &Par) -> usize

// The lexLeast search (L61_Final.lean:38-40): the prefix walk, querying the
// counting oracle for which extension (π++[false], π++[true]) has a
// completion, over m*(L+1)+1 steps; returns the least decomposition or None.
fn lex_least(p: &Big, a: &Big, b: &Big, m: u64, R: &(Big, Big),
             par: &Par) -> Option<Vec<(Big, Big)>>
```

The new piece versus the landed native chain (iterations 35-44) is the value
aggregation: the gate machinery (iteration 36-40) and bignum field (iteration
38) evaluate ONE witness; the counting engine evaluates the forced network so
its value = the count of free-variable assignments. The witness computation
(iteration 41-44) supplies the per-assignment constraint checks that the
local checks (0/1) of the forced network reuse.

All [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier; single host.
