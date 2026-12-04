# Auxiliary filters on prime-field covers

The broadest auxiliary selector reached full projected rank in **19 of 32**
cells. Eight direct samples at the same source-pair budget had a median that
reached full rank in **20 of 32** cells. At that budget, the cover selector
beat the direct median in 3 cells, tied it in 20, and lost in 9.
[pcc:unverified]

The all-lift exact-zero pair set matched the source diagonal and inverse-pair
set exactly in **32 of 32** cells. Both controls give 2,306 distinct pairs and
a sum of 378 ranks across separate matrices. [pcc:unverified]

![Projected rank and full-rank cells](rank.svg)

[Report PDF](REPORT.pdf) · [Raw counts](evidence/primary.csv) ·
[Summary](evidence/summary.csv) · [Exact-zero replay](evidence/zero.csv) ·
[Exact curve identities and factor-base digests](evidence/identities.jsonl)

## Arms and controls

| Auxiliary selector | Distinct source pair additions | Auxiliary add calls | Summed projected rank | Sum of matched direct median ranks | Full rank, cover / median direct |
|---|---:|---:|---:|---:|---:|
| One lift, exact zero | 38 | 2,158 | 13 | 6 | 0 / 0 |
| All lifts, exact zero | 2,306 | 13,135 | 378 | 410 | 4 / 4 |
| All lifts, kernel of [2] | 3,104 | 26,270 | 567 | 594 | 9 / 10 |
| All lifts, kernel of [4] | 3,813 | 39,405 | 705 | 739 | 9 / 10 |
| All lifts, kernel of [8] | 4,441 | 52,540 | 806 | 853.5 | 11 / 12 |
| All lifts, [2] and nonzero offsets | 7,143 | 78,674 | 1,109 | 1,128.5 | 19 / 20 |

Counts sum separate cells over 16 synthetic split models, two factor bases
per model, and eight fields from 101 through 16,381. The full direct census
reaches rank \(B-1\) in all 32 cells. The matched samples stop at the
candidate's number of distinct source pair additions. Each cell's direct
rank is the median of eight independently seeded samples without replacement.
The summary reports counts above, below and equal to the candidate so that
paired variation stays visible. The exact-zero single-lift arm collects some
early relations and reaches full rank in zero cells. [pcc:unverified]

Operation counters record calls to the curve addition routine, including
identity cases, with source, auxiliary and verification counts separated.
Field multiplications, inversions and lookup operations have no common price
in this experiment. Source projection and factor-base selection are shared
setup, reported separately. The broadest arm also used 65,345 auxiliary
lookup probes and emitted 28,044 lift witnesses before deduplication to
7,143 source pairs. Verification and elimination counters are in the raw
records. The comparison measures rank at equal source-pair work. Cold wall
time, matched rho, target descent, and asymptotic scaling remain unmeasured.
[pcc:unverified]

## Cover and exact-zero control

The split model \(C:y^2=x^6+a x^4+b x^2+1\) has two degree-two maps over the
working prime field.

~~~mermaid
flowchart LR
    C["C: y² = x⁶ + a x⁴ + b x² + 1"]
    E1["E₁: v² = u³ + a u² + b u + 1"]
    E2["E₂: v² = u³ + b u² + a u + 1"]
    H["Order-r source subgroup"]
    C -->|"Degree 2: (x², y)"| E1
    C -->|"Degree 2: (1/x², y/x³)"| E2
    E1 -->|"Cofactor multiplication [h]"| H
    E2 -->|"Auxiliary selector"| P["Signed lift-pair witness"]
    H -->|"Signed source verification"| R["Projected rank"]
    P --> R
~~~

For a pair with opposite second images, equality of those images'
\(u\)-coordinates gives \(x_1^2=x_2^2\). The source images then have the
same \(u\) and differ at most by sign. If the second images are both infinity,
both lifts have \(x=0\), where the same source conclusion holds. Source
infinity is excluded from the factor base.

Conversely, keeping \(y\) and negating \(x\) preserves the first image and
negates the second. Keeping \(x\) and negating \(y\) negates both images.
Those two choices supply the auxiliary zero witness for every diagonal or
source inverse pair. The argument uses the all-lifts base and the two maps
above. The single-lift arm can select a subset. The direct control reconstructs
the entire all-lift set with a point index, one diagonal per label and
lookups of inverse labels. It uses no second-curve arithmetic.
The nonzero-offset experiment stands separately.

## Custody and rerun

The original Python panel, including the uncorrected model slots that failed
ordinarity and the corrected replay, is preserved in
[historical-panel.tar.gz](historical-panel.tar.gz). Its timings are historical
shared-host diagnostics. The native follow-up reselects bases from the
corrected split models using the seeds in [fixtures.tsv](fixtures.tsv).
[Source and historical panel PR #5879](https://github.com/isogeny-labs/crypto/pull/5879)

From this directory, compile and compare output against the primary and
structural-control records.

~~~sh
g++ -std=c++20 -O2 -Wall -Wextra -Wpedantic -Werror census.cc -o /tmp/cover-census
/tmp/cover-census fixtures.tsv | cmp - evidence/primary.csv
/tmp/cover-census fixtures.tsv --zero-control | cmp - evidence/zero.csv
/tmp/cover-census fixtures.tsv --base-records | cmp - evidence/base-records.csv
python3 identify.py | cmp - evidence/identities.jsonl
~~~

The two recorded native primary executions matched 1,760 data rows byte for
byte. The exact-zero replay also matched. For the four \(p=101\) cells,
independent enumeration of every eligible lift pair matches all six bucket
selectors. Each distinct row was checked by signed elliptic arithmetic with
an independently implemented inversion routine. The build, pre-call and
post-call manifests pin each run, including the exact source revision.
The analysis lives in [summarize.awk](summarize.awk). The figure and PDF
use recorded counts only. No canonical scoreboard or benchmark graph changed.

## Sources checked

The research-kb wrapper was unavailable in this environment. The
[same-field principal-divisor result](https://github.com/isogeny-labs/crypto-autoresearcher/pull/3553)
bounds its studied divisor-based collection family.
[The Q2 density study](../fp_ic_p25_20261129/goal_engine/Q2-covers.md)
compares product collisions and source collisions. This follow-up tests
auxiliary predicates with more lifts and offsets at matched source-pair
budgets. The genus-two transfer uses the split-Jacobian framework of
[Howe, Leprévost, and Poonen](https://arxiv.org/abs/math/9809210).
