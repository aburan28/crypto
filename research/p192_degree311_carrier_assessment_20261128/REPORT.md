# P-192 degree-311 and orbit-carrier assessment

**Status:** source-linked assessment; all scientific statements are producer
assertions pending independent PCC review. [pcc:unverified]

**Repository pin inspected:** `014a4835b9195ce8c6807728d12f08d2efc032ee`.
The earlier transient workspace that held additional component benchmarks was
replaced before this pull request was prepared. Those measurements are listed
only as unretained leads and are not promoted as repository evidence.

## Question and boundary

This report separates three constructions that had been discussed together:

1. a proposed degree-311 horizontal isogeny whose kernel generator is represented
   over `F_(p^5)`;
2. the exact order-five scalar carrier and ten-element signed orbit in
   `round44-p192`; and
3. the marked norm-response and direct-extraction lineage in `round60-p192`
   through the before-data `round72-p192` scope.

The assessment covers public NIST P-192 parameters and deterministic toy or
known-answer controls only. It does not execute an unknown-key search, create a
leaderboard row, or assert a measured end-to-end advantage.

## Narrow findings

- The repository contains an explicit order-five scalar `mu`, a five-point cache,
  a signed ten-element canonical orbit, label transport, and exact planted
  collision extraction in `round44-p192`. The controls are deliberately planted,
  not a discovered collision. [pcc:unverified]
- The four-coordinate carrier in that round is an exact cyclotomic representation,
  but a generic translation updates four curve coordinates. Against the standard
  negation-orbit baseline, the ideal iteration factor is `sqrt(5)` and the literal
  addition-work ratio is therefore `4/sqrt(5) = 1.788854`. This is a derived work
  model, not a wall-time measurement. [pcc:unverified]
- The `round44-p192` equal-storage derivation gives an optimistic field-work factor
  of at least `sqrt(5)/2 = 1.118034` for its four-coordinate carrier, even if the
  fifth representative and canonicalization are free. [pcc:unverified]
- Exact searches of the inspected CM/P-192 subtree found no semantic
  `degree-311`, `phi_311`, or `311-isogeny` source that composes the degree-311
  map with the order-five carrier. Absence is scoped to the materialized subtree
  and repository pin; it is not a universal absence claim. [pcc:unverified]
- Later rounds do not rely on a free `E^4` update. Rounds 62--69 transport and
  compress a target-dependent first response; Round 71 gives a written reduction
  to an `O(r^(2/3+epsilon) polylog(p))` response constructor; Round 72 freezes a
  native direct-extraction scope but contains no outcome yet. The fast MME backend
  and a full P-192 response remain unimplemented in the inspected pin.
  [pcc:unverified]

The correspondence graph is in [correspondence.svg](correspondence.svg). The
derived cost gate is shown in [cost-gate.svg](cost-gate.svg); neither is a
performance benchmark.

## Evidence obligations

| Obligation | Status | Evidence and exact scope |
|---|---|---|
| Order-five carrier exists | Supported, producer evidence | `round44-p192/carrier_dimension.py` and `report.md`; exact integer matrix and marked eigenvector checks |
| Ten-element signed canonical orbit | Supported on declared controls | `round44-p192/report.md`; ten planted extraction controls, not collision discovery |
| Carrier is linked to the degree-311 isogeny | Unknown / source not found | No semantic linkage in the inspected subtree at the pinned revision |
| Degree-311 map is a five- or ten-edge return | Not supported by repository source | No explicit return path or same-curve composition located |
| Literal four-coordinate update lowers total addition work | Refuted for this cost model | Four additions divided by ideal `sqrt(5)` iteration reduction is greater than one |
| A different representation can beat the cost gate | Open | Must supply a complete update plus representative selection below `sqrt(5)` matched addition-equivalents |
| Marked-response construction is executable on P-192 | Partial | Selected-block controls exist through Round 71; no full order-`r` response |
| Direct scalar extraction is executable | Before-data only | `round72-p192/scope.json`; no result artifacts at the inspected pin |
| End-to-end speedup or subexponential break | Not established | No complete matched public-target run or scaling evidence |

## Typed correspondence graph

Let `E/F_p` be the public P-192 curve and `E(F_p)[r]` its prime-order
subgroup.

```text
E(F_p)[r] --Psi_mu--> E(F_p)^4
    |                    |
    |                    C_mu
    |                    |
    +<------R------------+

E[311](F_(p^5)) --kernel lead--> E --phi_311--> E'

(G,Q,U coordinates) --marked response--> zero index j
                                      --Round72 equation--> candidate k
```

`Psi_mu`, `C_mu`, and `R` belong to the generic carrier. The proposed
`phi_311` belongs to a different typed edge ending on an isogenous curve `E'`.
No repository artifact inspected here supplies a commuting square between
those two rows. The marked-response path is a third mechanism; its horizontal
transport rounds preserve a target-dependent first coefficient rather than
turning the degree-311 edge into a curve automorphism.

## Cost accounting

| Component | Quantity | Evidence type | Limitation |
|---|---:|---|---|
| Ideal signed-orbit step reduction, orbit 2 to orbit 10 | `sqrt(5) = 2.236068` | birthday-model derivation | requires a compatible, sufficiently mixing walk |
| Literal `E^4` translation | 4 curve additions | operation count | excludes canonicalization, hashing, labels and memory |
| Literal work ratio | `4/sqrt(5) = 1.788854` | derived | matched negation baseline; greater than parity |
| Round-44 equal-storage lower factor | `sqrt(5)/2 = 1.118034` | derived generic field-work model | not an executed walk arm |
| Round-61 current complete norm backend | linear in `r` | implementation boundary | small-curve controls only |
| Round-71 proposed fast response | `O(r^(2/3+epsilon) polylog(p))` | written reduction | fast backend and full-width execution absent |

The `r^(2/3+epsilon)` response bound is larger than generic rho's
`r^(1/2)` exponent. It is a construction milestone, not evidence of a faster
complete DLP algorithm. [pcc:unverified]

## Repository lineage checked

- `round44-p192`: explicit five-point cache, signed orbit, collision labels,
  companion carrier, equal-storage cost theorem.
- `round45-p192`--`round47-p192`: subgroup-only two/three-coordinate actions and
  a complete but expensive three-coordinate labelled transition; no mixing
  estimate.
- `round48-p192`: descent requirement for a point-computable invariant.
- `round59-p192`--`round61-p192`: signed-carrier bounds, transverse norm action,
  and Mobius orbit collision equations.
- `round62-p192`--`round69-p192`: calibrated first response, horizontal
  transport, signed block algebra, resultants, denominator caching and one-norm
  contraction.
- `round70-p192`: fixed-fiber geometry controls and explicit obstruction for the
  tested correspondence.
- `round71-p192`: surface-product response and written fast-MME reduction.
- `round72-p192`: before-data scope for retaining zero indices and extracting a
  scalar candidate; no run output at the inspected pin.

## Unretained transient leads

Before this PR was opened, a separate transient workspace reported additional
GMP/CPython component timings, a bounded matrix search, a toy walk, and a
degree-311 class-form search. The environment was replaced and the raw files,
source hashes, seeds, and commands are no longer available. Under the repository
evidence rules, those numbers are **not evidence** and are deliberately omitted
from the findings and graphs. Reproducing them requires a native, preregistered
run with the current seed, benchmark-record, isolation and visual-report gates.

## Next discriminating actions

1. Execute the already frozen Round-72 native scope and independently replay
   every small-curve scalar, every zero-denominator control, and every declared
   P-192 planted witness.
2. Implement the Round-71 product/MME backend natively and compare its exact
   outputs with the classical reference before assigning a P-192 cost.
3. If the degree-311 edge is still claimed as part of the carrier, supply its
   kernel certificate, target curve identity, return/composition path, induced
   action on `E(F_p)[r]`, and complete invocation schedule.
4. Admit an orbit-walk performance claim only after the full candidate step,
   matched optimized negation baseline, cycle handling, memory and target
   verification are measured under one frozen protocol.

## Sources checked

- Repository files at `014a4835b9195ce8c6807728d12f08d2efc032ee`,
  especially `research/cm-isogeny-attack-20261107/round44-p192/report.md` and
  Rounds 45--72 listed above.
- Bernstein, Lange and Schwabe, *On the correct use of the negation map in the
  Pollard rho method*, https://eprint.iacr.org/2011/003.pdf .
- Bernstein, De Feo, Leroux and Smith, *Faster computation of isogenies of large
  prime degree*, https://arxiv.org/abs/2003.10118 . [pcc:unverified]
- Kedlaya and Umans, *Fast polynomial factorization and modular composition*,
  https://users.cms.caltech.edu/~umans/papers/KU08-final.pdf .

The shared research-KB tools and local wrapper were unavailable in this
runtime; the search therefore used the pinned repository lineage and the
primary sources already cited by it. No novelty claim follows from that search.
