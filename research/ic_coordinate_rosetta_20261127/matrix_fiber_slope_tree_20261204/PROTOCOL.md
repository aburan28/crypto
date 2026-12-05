# Matrix-fibre and slope-tree structural qualification

**Status:** frozen before result generation

**Fixture:** the public order-251 subgroup of
`v^2 = u^3 + 5u^2 + u` over `F_1019`, already certified by the matched
coordinate-degree study.

**Evidence label:** `[pcc:unverified]`

## Question

Can two non-eliminating presentations preserve the exact relation semantics of
the existing fixture while exposing smaller local algebraic pieces?

1. Represent each quadratic fibre `u^2-wu+1` by multiplication by `u` in the
   basis `(1,u)`, and evaluate Montgomery `f_3` on the tensor product of three
   such two-dimensional algebras.
2. Represent a four-leaf Montgomery sum by explicit affine chord slopes, using
   either a balanced pair tree or a left-deep chain on the same ordered leaves.

This is a deterministic structural qualification. It does not invoke F4 or an
external CAS and does not measure solving degree, degree of regularity, wall
time, relation collection, linear algebra, recovery, Curve25519-scale behavior,
or an ECDLP advantage. `[pcc:unverified]`

## Frozen inputs and construction

- Field, curve, subgroup, generator search, two-element x-coordinate factor
  base, and Montgomery `f_3` agree with
  [`../degree_study/PROTOCOL.md`](../degree_study/PROTOCOL.md).
- The fibre matrix uses column vectors in basis `(1,u)`:

  ```text
  M(w) = [[0,-1],[1,w]],   M(w)^2 - w M(w) + I = 0.
  ```

- For `w_i = u_i + u_i^-1`, form the three commuting 8-by-8 operators
  `M(w_1) tensor I tensor I`, `I tensor M(w_2) tensor I`, and
  `I tensor I tensor M(w_3)`. Evaluate the source Montgomery `f_3` by matrix
  addition and multiplication. Its determinant must equal both the direct
  product over the eight scalar lifts and the fourth power of the square-free
  quotient relation.
- Fibre controls cover all 1,018 nonzero field elements for the characteristic
  identity and all four ordered factor-base fibre pairs against every 250
  nonzero subgroup target. The planted target must vanish; the registered
  target `[37]G` must reject all factor-base pairs. A one-entry matrix mutation
  must be detected.
- The four-leaf witness is the lexicographically first tuple from
  `([9]G,[27]G,-[9]G,-[27]G)^4` for which every chord used by both topologies
  has a nonzero x-denominator and every intermediate and final point is affine.
  Both topologies use that same ordered tuple and final target.
- Each leaf has the same quadratic x-factor-base constraint as the prior
  affine-slope arm. Leaf and intermediate curve equations are cubic. Each
  generic addition node has the three usual quadratic chord/output equations.

There is no randomized stream, so the experiment-seed policy has no seed to
record.

## Frozen outputs and decision rule

The native Rust producer emits canonical JSON containing:

- fixture and selected-witness coordinates;
- counts for every exact and negative control;
- for the scalar `u`, square-free `w`, balanced slope tree, and left-deep slope
  chain: variable count, equation count, nonzero term count, maximum input
  degree, and a deterministic min-fill primal-graph elimination-width upper
  bound; and
- a SHA-256-free semantic receipt made entirely from recomputed exact fields.
  File custody hashes are supplied separately by repository tooling.

The run passes only if every characteristic, determinant/direct-lift/quotient,
planted, negative, topology, polynomial-witness, and corruption control passes.
Balanced topology is reported as strictly better only if its width upper bound
is strictly smaller than the paired chain. Equality is reported as equality.
No graph-width observation is translated into a Groebner solving-degree claim.

## Sources checked

The shared KB wrapper returned `research-kb: no executable found` for the exact
mechanism, its negative form, and adjacent Weil-restriction/tree queries. The
bounded fallback was:

- [`../LEAD-CKM19-NATIVE-PARITY.md`](../LEAD-CKM19-NATIVE-PARITY.md) and Cheng,
  Kodera and Miyaji, DOI `10.1587/transfun.E102.A.1061`, for native Montgomery
  and Edwards presentations and the distinction between support and complete
  attack cost;
- [`../degree_study/PROTOCOL.md`](../degree_study/PROTOCOL.md) and
  [`../degree_study/CAS_REPLAY.md`](../degree_study/CAS_REPLAY.md), for the
  exact fixture, `Norm(f_3)=h_3^4`, evidence boundary, and unresolved external
  basis-equality checkpoint; and
- `src/cryptanalysis/{ic_coordinate_degree.rs,semaev_higher.rs}`, for the
  existing exact formulas and higher-arity elimination context.

No unavailable-KB result is used as an absence or novelty claim.
