# H120 holonomy-cocycle spectral-shift result gate

Protocol: `H120-HOLONOMY-COCYCLE-SPECTRAL-SHIFT-OOS-001`

Status: **`NO_SHORT_RECURRENCE` local producer evidence**. This gate reports
the frozen candidate and controls without fitting a replacement.
[pcc:unverified]

## Pre-result chain

| Gate | Commit |
| --- | --- |
| Registration | `0ed7fd8a07` |
| Literature/overlap boundary | `8685fe1433` |
| Protocol and randomness | `86fd0c1acb` |
| Structural selector source | `b4247412b1` |
| Locked panel and checker | `1e83fc9bb6` |
| Scientific source gate | `78f376fe16` |
| Verifier arm-field custody | `2756b768f1` |

The custody correction changed only the verifier's lookup for an already
serialized arm name. The producer, panel, seeds, candidate, null, controls and
output bytes never changed. The first unread verifier refusal is retained.
[pcc:unverified]

## Outcomes

The four stress primaries produced 467 held-out matches. In the 4,096 frozen
pair-preserving null replicates, 1,011 statistics were at least this large, so
the plus-one upper-tail p-value is `1012/4097 = 0.247010...`. The association
gate fails. [pcc:unverified]

| Curve | `(q,e)` | `B` | Prefix order | Cyclic order | Held out | Exact short |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| stress 491 | `(5,14)` | 21 | 22 | 448 | 84/407 | no |
| stress 547 | `(5,10)` | 22 | 22 | 520 | 109/477 | no |
| stress 571 | `(3,14)` | 23 | 24 | 546 | 182/501 | no |
| stress 607 | `(5,12)` | 24 | 24 | 600 | 92/553 | no |

Every one of the 16 measured prime projections—not only the four primaries—has
cyclic linear complexity exactly `r-1`. Every cyclic complexity is divisible
by its frozen `e=ord_r(q)`, as the spectral decomposition predicts. There are
zero exact-short primaries, so the conditional factor/eigenfunctional and toy
exponent-recovery stages do not execute; both cost buckets remain zero.
[pcc:unverified]

## Controls, costs and custody

Two qualified producers emitted byte-identical result, 8,022-row ledger and
32,768-row seed stream. Two independent verifier passes reconstructed all
rows and used 2,101,916 repeated additions each. Selected-tuple,
projected-index, canonical-generator, recurrence and seed-pair mutations were
all rejected after hashes were re-bound. [pcc:unverified]

All semantic controls are clean: 3,944 target-independent spectrum checks,
zero basis or negation mismatches, zero planted-recurrence failures and zero
rational-section/zero failures. Setup, input, coordinate-query and statistical
operations remain separately reported in `result.json`; exhaustive selector
and null costs are not hidden. [pcc:unverified]

```text
7381dc94a10e9b97b894f6bac65aec547419a734c3be18c041271935821c53a8  result.json
5bd6cb80b567879bc7701bfce419944d6a7fc6d23e31f112d5efb8b7eee749f1  ledger.tsv.xz
a47b4513c6af68940f2ced335e69975aad2655408d9491fb25f7da5baa8b32b4  seed-streams.tsv.xz
6748cba0f95dee9f883493d337832ba825962e02952896eda46bedfa5fd5ae67  decoded ledger.tsv
99c2fb87f1073712cb367990c775d6896a67921ca980611841fa096d202f9ec2  decoded seed-streams.tsv
```

The retained package is
[`evidence/h120-holonomy-cocycle-spectral-shift-local-20261211/`](evidence/h120-holonomy-cocycle-spectral-shift-local-20261211/).
This is local replay evidence, not an independent hosted run.
[pcc:unverified]

## Formal and claim boundary

The pinned Lean build completed 3,167 jobs. The exact audit covered three
theorems with zero failures and no trusted `native_decide`: cyclic
constant-difference descent, exact-order power collision and calibrated
spectral collision. Concrete selector, recurrence and cost premises remain
experimental. [pcc:unverified]

This closes the frozen low-order linear-recurrence/spectral-shift candidate on
eight measured small prime-field curves. It does not establish generic-prime
scalar recovery, subexponential runtime or a speed improvement. The observed
maximal complexities make another recurrence fit on these sequences
inappropriate; any successor must preregister a distinct mechanism and fresh
panel. [pcc:unverified]
