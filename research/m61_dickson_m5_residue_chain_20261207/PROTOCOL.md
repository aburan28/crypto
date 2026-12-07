# Frozen protocol: compact Dickson residue-chain search

Date: 2026-12-07 UTC. Tracking PR #7231 merged before source; successor PR
pending at this freeze. This is a representation experiment for the unresolved
[five-column complete-query problem](../../problems/m61-dickson-five-column-complete-query.md).
It reuses the public toy curve, coordinate inputs, exact 2+3 comparator and
independent replay contract of the merged
[five-column study](../m61_dickson_m5_20261204/PROTOCOL.md). It does not mint a
PCC claim or assert an index-calculus exponent.

## 1. Question and competing hypotheses

On `E40/Fp: y^2=x^3-3x+40`, let `Q=Q_(R,b,c,u,v)` be the monic quintic
section polynomial from the parent protocol and let

```
z_0 = x,
z_(j+1) = z_j^2 - 2 mod Q.
```

For dyadic `B=2^t`, the five-column predicate is `z_t=0`. The expanded
candidate in PR #6742 substituted every recurrence and materialized five
polynomials in `(b,c,u,v)`; it completed the `p8191/B8` planted/miss pair and
hit frozen resource limits on all six larger cells.

The successor tests two competing explanations.

- **H-compact:** retaining each `Q`-dependent residue as five coefficient
  variables avoids the expanded high-degree tower and lets F4 complete at
  least one frozen `B16` planted/miss pair under the unchanged cap.
- **H-elimination:** F4 recreates the eliminated tower through the auxiliary
  variables, so the first genuine lift at `B16` reaches a resource limit or
  has no useful reduction in complete, like-scoped solver work.

The experiment can reject this implementation of H-compact. A toy completion
cannot establish `O~(B)`: the solver currently exposes exact structural and
row-reduction counters but not a complete field-operation ledger for every F4
helper path.

## 2. Exact compact system

Write

```
Q(x) = x^5 + q_4 x^4 + q_3 x^3 + q_2 x^2 + q_1 x + q_0.
```

For a coefficient vector `C=(C_0,...,C_4)`, define `R_Q(C)` by squaring
`sum C_i x^i`, subtracting two, and reducing coefficients of `x^8,...,x^5`
in that order using `x^5=-sum_(i=0)^4 q_i x^i`. This is a fixed-width
polynomial map. No division, root choice or hidden branch occurs.

Constant-fold the first residues through

```
C_0 = (0,1,0,0,0),
C_1 = (p-2,0,1,0,0),
C_2 = (2,0,p-4,0,1).
```

For every `j=3,...,t-1`, introduce five variables `C_(j,0),...,C_(j,4)`
and the five equations

```
C_j - R_Q(C_(j-1)) = 0.
```

Add the final five equations `R_Q(C_(t-1))=0`; at `B8`, where `t=3`, this
means `R_Q(C_2)=0` and introduces no residue variables. The frozen variable
order is

```
b,c,u,v,C_(3,0),...,C_(3,4),C_(4,0),...,C_(4,4),...
```

with grevlex. The resulting variable counts are 4, 9 and 14 for B8, B16 and
B32. Zero equations after normalization are omitted but recorded.

**Equivalence obligation.** The first five equations containing a new block
are monic assignments for that block. Induction therefore gives
`C_j = D_(2^j) mod Q` in every solution, and the final equations are equivalent
to `D_B mod Q=0`. The native builder must additionally test this identity by
evaluating both constructions on a deterministic parameter grid and on all
four inherited supplied sections. A one-coefficient residue mutation must be
rejected. Solver witnesses are accepted only after direct `D_B mod Q`
recomputation and the inherited independent elliptic-curve replay.

The compact form changes representation only. It does not restrict
`(b,c,u,v)`, receive planted leaves or section coefficients, or use a secret
scalar.

## 3. Frozen public cells and controls

The coordinate solver receives only `(p,B,r,s)` and public curve/base
parameters. The inherited cells are:

| gate | `p,B` | planted target | absent target | role |
| --- | --- | --- | --- | --- |
| G0 | `8191,8` | `(7706,1806)` | `(0,2791)` | no-lift regression against PR #6742 |
| G1 | `8191,16` | `(1283,3333)` | `(1,1857)` | first genuine compact lift |
| G2 | `131071,16` | `(79498,55590)` | `(0,81538)` | held field-size control |
| G3 | `131071,32` | `(48707,113968)` | `(0,81538)` | second residue block |

Each planted target has exactly one signed five-distinct-column tuple in the
parent study's native exhaustive truth; each absent target has zero. The new
qualifier must independently rebuild the Dickson roots and rational columns,
replay every returned section, and compare completed misses to the exact 2+3
arm. Parent receipts are references, not substitutes for new-call custody.

Before any scientific cell, native tests must pass:

1. direct expanded and compact evaluations agree for every point in the grid
   `(b,c,u,v) in S^4`, where
   `S={0,1,p-1,r,s mod p}` after deduplication, for all four `(p,B,target)`
   planted cells;
2. all four supplied positive sections satisfy every compact equation and
   direct `D_B mod Q=0`;
3. incrementing each exposed residue coefficient in turn makes its assignment
   fail;
4. B8 normalized compact polynomials equal the parent expanded polynomials;
5. target-in-base, duplicate-column, malformed output and one-field witness
   mutations are refused by the independent qualifier.

The grid is deterministic and exhaustive over its declared finite set. This
study introduces no random stream, so no seed manifest is needed.

## 4. Arms, accounting and execution order

For every admitted coordinate cell run, in alternating order:

- **compact candidate:** the system in Section 2, followed by native F4
  preflight and solution traversal;
- **exact 2+3 reference:** the parent's native comparator, including cold
  triple-table setup and full miss scan;
- **expanded reference:** the committed PR #6742 structural/result receipt for
  the same coordinate. No expanded scientific process is rerun.

The candidate records:

- public-system construction additions, multiplications, generated terms,
  normalized terms, maximum total degree, variables and equations by stage;
- F4 pairs, symbolic monomials, matrix rows/columns/entries, degree reached,
  solving degree and row-reduction field multiplications for preflight and
  solve separately;
- specialization/root-selection/final-filter counters exposed by the solver,
  rejected assignments, direct-remainder replay and EC witness replay;
- process wall, user, system and peak RSS, while labeling shared-host timing
  diagnostic rather than a speed measurement;
- source, Cargo lock, binary, command, stdout, stderr and receipt hashes before
  and after each call.

The F4 ledger is explicitly **partial** unless its own reconciliation says
operation and memory tracking are complete. A completed exact verdict with a
partial ledger remains unpriced and cannot pass the asymptotic cost gate.

Run gates sequentially:

1. G0 planted then absent under 120 seconds each. Any disagreement with the
   parent system or independent replay invalidates the arm.
2. G1 planted then absent under 120 seconds each. This is the first
   discriminating compact-lift pair.
3. Admit G2 only if both G1 calls complete without a resource refusal and all
   controls remain valid.
4. Admit G3 only if both B16 pairs complete; use 180 seconds per call.

Each child has one thread, a 2 GiB `RLIMIT_AS`, and unchanged F4 limits:
`max_pairs=100000`, `max_symbolic_monomials=250000`, and
`max_matrix_entries=8000000`. Preserve the first timeout, allocation failure,
panic, incomplete traversal or replay rejection as censored. Do not retry a
cell or alter variable order, degree bound or limits after observing it. A
changed representation is a separately frozen arm.

The owner requested Git-only custody and explicitly waived S3 for this
continuation. Raw outputs are compact and must be committed under this study;
commands use the repository's explicit checkpoint/benchmark skip reasons and
do not imply S3 durability.

## 5. Decision rules

- **Representation rejection:** G1 reaches a frozen timeout/resource limit,
  produces an invalid assignment, or cannot independently certify its miss.
  This rejects this state-variable/grevlex implementation, not all compact
  circuits or solvers.
- **Finite implementation improvement:** both G1 calls complete and their
  like-scoped structural/F4 counters are lower than the corresponding censored
  expanded prefixes without any correctness loss. This admits G2, but is not
  an asymptotic result.
- **Scaling candidate:** G0 through G3 all complete, exact counters reconcile,
  and complete work is compatible with near-linear growth in B. This justifies
  a separately frozen larger-B, rank and descent study. Four toy sizes cannot
  prove an asymptotic bound.
- **Inconclusive:** a censor occurs before enough like-scoped work is exposed to
  distinguish representation growth. Record the precise missing counter or
  solver capability and select a materially different encoding.

No outcome here establishes M61 relation yield, row rank, arbitrary-target
descent, an `O~(p^(2/5))` ECDLP algorithm, or a comparison with Pollard rho.

## 6. Requirement-to-evidence map

| Requirement | Planned evidence | Completion rule |
| --- | --- | --- |
| exact compact predicate | Rust unit/grid certificates plus direct remainder replay | every frozen control agrees; all mutations refused |
| coordinate-only positive/miss | raw candidate call and independent qualifier per cell | witness replay or exact comparator-backed miss; censors stay censored |
| representation comparison | compact structural/F4 counters beside immutable expanded receipts | same public input and explicitly like-scoped units |
| reproducible resource boundary | pre-call source/binary manifest and child `rusage` | hashes stable; one call per frozen cell/cap |
| full cost | construction ledger plus F4 reconciliation status | unset unless every solver phase is accounted |
| larger IC claim | rank, linear algebra, descent and cold rho study | outside this protocol and remains open |

## 7. Sources checked

- Petit, Kosters and Messeng, *Algebraic Approaches for the Elliptic Curve
  Discrete Logarithm Problem over Prime Fields*, PKC 2016,
  DOI `10.1007/978-3-662-49387-8_1`, author PDF SHA-256
  `a53030a6cde720c354aebfb65b1eb01e07766ce2d26e543d77f2516c0a49ef5b`.
  Sections 3--5 are direct prior art for replacing a high-degree membership
  polynomial by a low-degree auxiliary chain; their measurements also warn
  that extra variables can make Gröbner solving worse.
- Semaev, *Summation Polynomials and the Discrete Logarithm Problem on
  Elliptic Curves*, ePrint 2004/031, for the underlying point-sum predicate.
- The merged parent protocol/report and the complete-query problem record for
  the exact E40 geometry, prior expanded results and named successor.
- The repository KB wrapper has no executable in this runtime. Current lead
  atlas YAML payloads were not readable through the GitHub contents API, so
  the fallback review is bounded and makes no novelty claim.

A planned cell is not an executed experiment. Source, runner and qualifier
hashes must be committed before G0 starts.
