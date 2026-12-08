# Symmetric product lift of the balanced projective PDP system

Producer result, 2026-11-29. This is a finite local diagnostic selected after the balanced-tree panel, not an independent asymptotic confirmation. [pcc:unverified]

## Algebraic and cost boundary

For each finite leaf pair, the candidate adds `q=x1*x2` and keeps `s=x1+x2` as an expression. Its projective pair link is

`(s²-4q)u² - 2(s(q+a)+2b)uz + ((q-a)²-4bs)z² = 0`.

The two pair links have total input degree four instead of six, with two quadratic definitions for the new `q` variables. The terminal `S3` and normalized identity charts are the same as in the balanced arm. Eliminating the two monic definitions `q_i-x_(2i)x_(2i+1)` from the lifted coordinate ring substitutes each product back into its pair link and recovers the original balanced system. Thus projection to the original coordinates is an isomorphism of the two presented solution schemes; the lift changes solver presentation, not the true relation set. The cold process still rebuilds the factor base and oracle for each target. The native F4 count covers elimination multiply-adds only; root extraction field multiplies are shown separately. [pcc:unverified]

The frozen inputs and limits are in `PROTOCOL.md`. Source SHA `014f64e3da69dbb3c900c9de2a28ac0cf1dca610` generated all 80 panel processes in `evidence/panel-20261129-v1/`. `manifest.tsv` records both release binary hashes and the selected CPU; its SHA-256 is `231224f2f5444d5a28ef6b48e4dbcd87d72ae6a3514cc672edb6bd0e6a3ceb32`. `SHA256SUMS` verifies all retained outputs (its own SHA-256 is `c1c53266623796bb2baa25c1da6f1fe2160eb39ad5c68fca9aab7c082a0b1380`). The two earlier failed implementation smokes and the passing route/trace smoke are retained separately under `evidence/`.

## Frozen comparison

All 80 processes exited 0; no process deadline was reached. All 80 oracle outcomes matched the independently enumerated group-law reachable set, and every returned signed witness re-added to its target. The pair-lift arm prepared degree-leading equations `[4,4,4]` and four free F4 variables; the balanced arm had `[6,6,4]` and two free variables. Across the panel, six calls had no solver censoring and 74 did. [pcc:unverified]

| p | t | target | balanced F4 ops | pair-lift F4 ops | balanced extraction field mults | pair-lift extraction field mults | pair-lift F4 stop |
|---:|---:|---|---:|---:|---:|---:|---|
| 769 | 2 | cancellation | 18,836,024 | 5,713,732 | 72,404 | 304,131 | dense guard, degree 5 |
| 769 | 2 | fixed scalar | 7,765,563 | 34,907,685 | 0 | 0 | completed |
| 769 | 3 | cancellation | 119,661,796 | 1,833,947 | 12,810,397 | 3,328,021 | dense guard, degree 5 |
| 769 | 3 | fixed scalar | 84,618,956 | 1,833,947 | 12,783,460 | 3,345,495 | dense guard, degree 5 |
| 12,289 | 2 | cancellation | 18,836,703 | 5,719,040 | 79,213 | 314,027 | dense guard, degree 5 |
| 12,289 | 2 | fixed scalar | 7,768,904 | 34,935,844 | 0 | 0 | completed |
| 12,289 | 3 | cancellation | 119,738,095 | 1,833,947 | 12,883,750 | 3,353,930 | dense guard, degree 5 |
| 12,289 | 3 | fixed scalar | 84,678,540 | 1,833,947 | 12,830,198 | 3,371,397 | dense guard, degree 5 |

Both pair-lift `t=2` cancellation calls stopped at an attempted dense reducer of 1,051,252 entries; both balanced calls completed. The two `t=2` pair-lift fixed-scalar calls completed but used about 4.5 times as many F4 elimination operations as balanced. All eight `t=3` comparison calls were solver-censored in both arms. The pair-lift `t=3` calls stopped at degree five with an attempted dense reducer of 1,165,069 entries. Their smaller recorded F4 counts are work **before an earlier stop**, not completed decomposition costs. Pair-lift extraction work remained millions of field multiplies on the positive cases. Process intervals include the independent reference calculation, so they are diagnostics rather than a matched deployment timing claim. [pcc:unverified]

The median full-process intervals over each four-cell comparison arm were 44.9 ms (balanced `t=2`), 62.9 ms (pair lift `t=2`), 1,947.5 ms (balanced `t=3`) and 259.0 ms (pair lift `t=3`). The `t=3` interval difference reflects earlier solver stops. Each process includes factor-base construction and oracle preparation; their phase intervals and operation ledgers are retained in the individual JSON records. These local intervals are not a performance scaling estimate. [pcc:unverified]

## Rank and verdict

The separate rank replayer rebuilt the base, checked target coordinates, re-added every signed witness, reconstructed the coefficient rows and performed elimination over `F_751`. Among 64 rank targets it found 27 valid relations, with total rank 5/5; the first 32 yielded 13 hits and rank 4/5. All 64 F4 calls stopped at degree-five dense guards, including the 27 hits. **Uncensored F4 hits: 0; uncensored F4 rank: 0/5.** The full rank is therefore from solver-censored extraction. `rank.json` and every case output are included in the checksummed panel. [pcc:unverified]

This exact lift did not meet the frozen success screen: no `t=3` F4 call completed, and the required rank was not obtained from uncensored F4 relations. The finite panel also supplies no asymptotic bound of `p^{o(1)}` per cold attempt. A further candidate needs a presentation that completes these solves within explicit limits, together with a separate asymptotic solver-cost argument. The local measurements do not support an EKS or full-size curve performance claim.
