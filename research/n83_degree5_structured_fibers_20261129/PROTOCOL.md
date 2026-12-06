# Frozen protocol: structured degree-five norm-label fibers

Frozen on 2026-11-29 before implementation or measurement. This is a
correction and follow-up to merged PR #4759. That PR screened a model in which
projected labels were independent and uniform; it did not evaluate the actual
two-parameter degree-five map. This experiment may reject a precisely costed
structured route, but it may not convert a failed random-label model into a
general rejection. [pcc:unverified]

## Question and typed map

On

```text
C: v^2 + u^2 v = u^7 + u,
phi(u,v) = (u^3, u v + 1),
E: y^2 + x y = x^3 + 1,
```

let `X=(u0,v0)` be a generic reduced degree-three class and let
`k=k1*u+k0`. Form

```text
V = u^2 + v0 + k*u0,
U = (u^7+u + u^2*V + V^2)/u0
  = W0 + u^2*k + k^2*u0.
```

For `k1 != 0`, `U` is monic of degree five after unit normalization and
`[U,V mod U]-5*infinity=X`. Factor

```text
U = product_i g_i^(m_i)
```

over the base field. For every irreducible closed-point factor `g_i`, compute
the residue-field norm

```text
N_i = sum_{j=0}^{deg(g_i)-1} phi(u,v)^(q^j) in E(F_q),
L_i = [4]N_i in E[127].
```

The executable must check, with multiplicities,

```text
sum_i m_i*N_i = phi_*(X),
sum_i m_i*L_i = [4]phi_*(X),
```

and reconstruction of `X` for every admitted candidate. No factorization type,
including inseparable/repeated support, may be silently dropped.

The primary object is the `2+3` map

```text
(k0,k1) -> (L2,L3),  L2+L3=[4]phi_*(X),
```

where the degree identifies the ordering. The fixed-sum identity leaves one
group label, so the prior probability `(B/r)^2` is only a null model, not a
lower bound on the cost of targeting a fiber.

## Exact n=9 primary arm

Use `GF(2^9)=GF(2)[z]/(z^9+z+1)`, `#E=508=4*127`, the same canonical
order-127 generator and factor-base order as
`research/n83_norm_fiber_rr_router_20261118`.

For each `a=1..126`, set `X=phi^*([a]G)`. Exhaust every

```text
k0 in GF(2^9), k1 in GF(2^9)^*;
126*512*511 = 32,965,632 candidates.
```

The identity class is an exceptional control, not part of the generic primary
denominator. Emit a deterministic rolling digest of the ordered candidate
records and aggregate all rejection/failure reasons.

For every class emit:

- exact factorization-type counts, including all partitions of five and
  repeated-factor signatures;
- the complete 127-entry `2+3` fiber count indexed by `log_G(L2)`;
- first witness `(k0,k1)` and deterministic scan cost for each reached label;
- distinct tuple count, total collisions and a fiber-size histogram;
- occupied `k1` slices per target label, solutions per occupied slice, maximum
  slice multiplicity and whether the fiber is an affine line in `GF(q)^2`;
- all reconstruction, curve, Frobenius-orbit, descent, subgroup, norm-sum and
  projected-sum failures.

Aggregate across classes: label coverage, missing-label witnesses, quantiles of
fiber and first-hit sizes, cross-class collisions, and dependence on the RHS.

## Registered controls

1. **Matched random-label null.** For each class preserve its exact number of
   `2+3` candidates and assign `L2` independently and uniformly in 127 labels
   using seed `0x8309_2026_1129_0501`; set `L3=rhs-L2`. Report the same fiber,
   slice and first-hit statistics. This is a comparison, not the rejection
   model.
2. **Kernel-coset control.** Exhaust all `(k0,k1)` for transported scalars
   `{1,2,3,5,8,13,21,34}` after adding the fixed certified nonzero Prym class
   from the degree-four experiment.
3. **Ordinary-ambient control.** Exhaust all `(k0,k1)` for eight deterministic
   ambient degree-three classes drawn with seed `0x8309_2026_1129_0502`.
4. **Exceptional controls.** Identity, target two-torsion pullback, the fixed
   Prym class and its seed divisor; classify every degree drop and repeated
   support.
5. **Positive norm controls.** Degree-1 through degree-5 irreducible supports
   constructed over the toy field must close their Frobenius orbit, descend to
   `E(F_q)` and agree with direct split-orbit evaluation whenever a splitting
   extension is enumerated.

The primary result is not silently reduced if runtime is high. Any bounded
development sample is labeled `development_only`; the primary run must be
submitted unchanged or reported as not run.

## Targetability and cost obligations

The census is structural evidence, not by itself an algorithm. If the `2+3`
map reaches labels with positive-dimensional fibers, derive the explicit
system in `(k0,k1,g0,g1)` for

```text
g(u)=u^2+g1*u+g0 divides U
and [4] Norm_g(phi(u,V(u))) = T.
```

Then implement or bound an actual target-fiber solver. Charge failed slices,
factorization/root finding, exceptional fibers, norm/projector evaluation and
verification. A claim that targetability is polynomial-time requires an
executable solver or a cited theorem whose hypotheses are checked; dimension
counting alone is insufficient.

For each surviving relation design report complete cold costs for:

- factor-base construction and known encodings;
- relation RHS generation and every miss;
- targeted fiber solve or enumeration;
- duplicate filtering and independently useful rank;
- large-prime recombination if used;
- sparse matrix dimensions, memory and linear algebra;
- individual logarithm and final exponent in order 127 (then symbolically in
  the actual n=83 order `r`), never the ambient Jacobian order;
- matched source Frobenius+negation rho.

The finite-crossover gate is strict: advance beyond n=9 only if a complete
model predicts a finite crossover below strong source rho. However, failure to
construct or analyze the inverse fiber is an **open obligation**, not evidence
that no inverse exists.

## Decision boundary

- **Supported rejection:** exact map measured; a concrete inverse/collection
  algorithm is implemented or rigorously bounded; all phases are charged; its
  lower confidence/cost case still has no finite crossover against rho.
- **Supported survivor:** exact certificates pass and a complete measured
  route predicts a finite crossover; freeze a separate n=13/19/23 protocol.
- **Open:** fibers are correlated or target-rich but their inverse cost/rank
  consequences are unresolved, or the exhaustive run is incomplete.

The old independent-uniform model alone can produce only the third verdict for
this construction.

## Sources and prior evidence

- C. Diem, *Index Calculus in Class Groups of Plane Curves of Small Degree*,
  IACR ePrint 2005/119: free divisor representations, Riemann--Roch relation
  generation and factorization obligations.
- C. Diem, *Index calculus with double large prime variation for curves of
  small genus with cyclic class group*, arXiv:math/0606607: large-prime graph
  accounting.
- E. Gorla and M. Massierer, *Index Calculus in the Trace Zero Variety*,
  arXiv:1405.1059: a nearby example where norm/trace geometry must be modeled
  in coordinates rather than replaced by generic labels.
- `research/n83_jacobian_projector_20261031`,
  `research/n83_norm_fiber_rr_router_20261118`, and
  `research/n83_higher_degree_image_rr_20261119`.

The owner-private research ledger was checked on 2026-11-29 and contained no
record for this exact structured fiber. No novelty or literature-exhaustion
claim is made.
