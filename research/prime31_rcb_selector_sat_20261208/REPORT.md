# Why complete-RCB selector SAT is the next Prime31 discriminator

Status: source-linked lead review and prospective experiment design. It reports
no new execution result and makes no novelty, complexity or speed claim.

![Decision flow from canonical predicate to promotion](figures/decision-flow.png)

## Finding

The next informative experiment is not another RR9 run, another materialized
Kummer table or another local full-adder rewrite. It is a formula-level and
global-topology replacement inside the exact weighted-selector circuit:
complete Renes--Costello--Batina homogeneous-projective addition, generated
from pinned EFD programs, across every ordered eight-leaf parenthesization.
Whether it helps is unmeasured. [pcc:unverified]

This lead is attractive for one narrow reason. The prior full-coordinate SAT
encoding preserved the ideal semantic interface--indices and signs only--but
compiled exceptional equality, inverse, doubling and infinity branches into a
large Boolean graph. The RCB formulas are complete and branch-free under their
pinned assumptions, so they can remove that overhead without exposing the
projective intermediates as semantic solver choices.

## Prior routes and the remaining gap

| Route | Strongest observed boundary | What it teaches this protocol |
|---|---|---|
| Weighted selector SAT | B4 planted circuit: 860,856 variables; all selected backends timeout, one OOM | Preserve the typed predicate; replace the branch-heavy EC network |
| Common-support RR9/F4 | 52-variable B8 known-positive row times out near 16 GiB | Keep RR9 type-separated; do not call it a weighted-selector backend |
| Kummer/S3 SAT | About 35% of full formula size, but 200 semantic bits at B2; all six rows timeout | Formula size is insufficient; forbid existential state inputs |
| Explicit Kummer tensor | Rank 31 and 1,024 targets recovered, but 9.65x shared-BSGS work at 1,024 targets | Reject any candidate that reconstructs a `Theta(B^4)` setup |
| Pair-domain QF_FF | B2 planted positives complete in some encodings; natural and B3 controls remain unknown | Tiny satisfiability alone is not a scaling discriminator |
| Bounded multiplier rewrites | Frozen local/global corpora through joint full adders exhausted under their gates | Change the EC composition network, not another member of the closed rewrite grammar |

All table entries summarize committed producer-side evidence and remain
`[pcc:unverified]` unless their cited record says otherwise.

## Exact difference under test

The semantic predicate is unchanged:

```text
public:  E/F_p, Q, S_0,...,S_7
unknown: i_0,...,i_7 and s_0,...,s_7
check:   sum_j (-1)^s_j S_j[i_j] = Q
```

At B4 this is 24 semantic bits, not the 860,000-plus functional gate wires.
At B2 it is 16 bits. The RCB candidate must keep those counts exactly.

Two pinned EFD programs supply the only new arithmetic:

- mixed addition, program digest
  `4ba5ac202b416fac73e705d194092f8176d9d71c6d9184ec3020b9897694588d`;
- full addition, program digest
  `35346d824e10e7e8be32fdf0f6746c8eb03841c7eddc01fbf3ce149af97e0971`.

The sequential candidate uses seven mixed additions. Other trees trade mixed
for full additions and may change separators, live boundaries and Boolean
factor-graph width. That tradeoff is why all 429 trees and several automatic
contraction orders are scored before a SAT process runs.

## The decisive experiment sequence

1. Reproduce the archived baseline bytes.
2. Generate all candidate networks from one typed IR and exact formula records.
3. Search topologies and contraction orders using only frozen structural
   metrics: graph size/degree, width bounds, live boundary, GF(2) cut rank,
   peak payload, exact table operations when tractable and Boolean costs.
4. Exhaust F31 field, curve-pair and B1/B2 selector/sign controls; sample the
   preregistered F127 panel; reject every fixed mutation.
5. Apply the 70% static gate. Candidates that miss it consume no solver time.
6. Run the staged B2/B3/B4/B6 ladder, then the complete frozen B8 control panel.
7. Keep B12/B16 hidden until B8 passes; require solver-native work slopes below
   four before B31.
8. Only then establish the arbitrary-width family invariant and insert the
   oracle into the complete rank-31/1,024-target cost model.

This sequence separates four questions that earlier campaigns sometimes made
look interchangeable: semantic correctness, structural compressibility,
solver behavior and complete index-calculus economics.

## Kill conditions

The lead ends immediately for an invalid formula assumption, a surviving
mutation, an extra semantic state, a wrong model, a false UNSAT or failed affine
replay. It ends before SAT if no candidate reaches both 70% static thresholds
without a width regression. It ends as bounded solver exhaustion after the
frozen timeout/OOM rule, or as held-out rejection when B12/B16 work growth is
not below `B^4`.

Each ending rejects only this frozen representation and resource envelope. It
does not establish a SAT lower bound or rule out prime-field index calculus.

## Sources

- Prime31 selector, RR9, Kummer SAT and complete tensor records:
  `research/prime31_shared_coefficient_membership_20261118/`.
- Prime31 frontier status:
  `research/p31_frontier_revalidation_20261204/STATUS.md`.
- Pinned EFD catalogue and validation:
  `src/prime_ecc/efd/catalogue.json` and `src/prime_ecc/efd/tests.rs`.
- Independent repository implementations of complete RCB formulas:
  `src/ecc/p256_point.rs` and `src/ecc/isogeny_scalar_mul.rs`.
- Exact protocol, controls and custody boundaries: `PROTOCOL.md` in this
  directory.

The shared KB was unavailable, as recorded in the protocol and session log.
The filtered private-ledger search found no exact matching record; that absence
is not a novelty claim.
