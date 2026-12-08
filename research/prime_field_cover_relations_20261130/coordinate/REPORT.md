# Coordinate indexing of split-cover pair filters

The x-coordinate index reproduced every tested pair set from the signed
reference. In the nonzero-offset arm, the scalar index reduced online
inversions from **26,006 to 13,066** and online multiplications from
**78,324 to 52,318**. Batch inversion reduced the inversion count to **134**
with **91,114** multiplications. All three methods returned the same 7,143
source pairs, 3,580 verified rows, and 1,109 summed rank across 32 matched
cells. [pcc:unverified]

![Online field operation counts](coordinate-operations.svg)

[PDF report](REPORT.pdf) · [Per-cell counts](evidence/counts.csv) ·
[Totals](evidence/summary.csv) · [Independent formula sweep](evidence/exhaustive.log)

## Same pair sets and separate costs

| Arm and selector | Setup inversions | Online inversions | Online multiplications | Online adds/subtracts | Pair-set size |
|:--|--:|--:|--:|--:|--:|
| Nonzero offsets, signed reference | 5,967 | 26,006 | 78,324 | 182,144 | 7,143 |
| Nonzero offsets, scalar x-coordinate | 5,967 | 13,066 | 52,318 | 91,312 | 7,143 |
| Nonzero offsets, batched x-coordinate | 5,967 | 134 | 91,114 | 91,312 | 7,143 |
| Torsion, signed reference or x-coordinate | 5,967 | 0 | 0 | 0 | 3,104 |
| Torsion, source Möbius index | 32 | 32 | 62,258 | 20,798 | 3,104 |

Counts sum 32 separate fixture cells in eight prime fields. All offset
selectors make 32,686 index probes and report 14,038 lift witnesses before
source-pair deduplication. The maximum online batch contains 980 denominators.
The batched offset selector uses 6,101 inversions with setup included, compared
with 31,973 for the signed reference. The two x-coordinate forms have the
same add/subtract count. Moving from scalar to batch costs exactly three
extra multiplications per inverse call avoided in this implementation.
Memory traffic and field inversion internals are outside those operation counts.
[pcc:unverified]

The Möbius selector uses no auxiliary point doubling. Its conversion from
the shared representation takes 17,805 multiplications in setup. Its complete
one-time torsion-root census across 16 models takes 65,048 cubic evaluations,
130,168 multiplications and 195,192 additions. With that census charged,
its arithmetic totals are 64 inversions, 210,231 multiplications and 215,990
additions. The signed torsion selector uses 5,967 inversions, 35,802
multiplications and 47,736 additions. The Möbius route therefore trades
inversions for field work and additional probes. It also builds the raw
coordinate index, so the advance in inverse count alone establishes no
cold advantage. [pcc:unverified]

All arms reuse the same signed cover support and source projection.
The unchanged shared lift setup makes 263,690 source curve-add routine
calls across the panel. Signed source-row verification and rank computation
use the existing collector on the exact matched pair sets. The summed torsion
rank is 567 from 882 rows and the summed offset rank is 1,109 from 3,580 rows.
The offset selector keeps the 19/32 full-rank result from PR #6043 and its
matched direct median keeps 20/32. This follow-up measures improvements in
representation cost. Its pair coverage and rank are inherited exactly.
No wall time, rank advantage over direct source collection, or target descent
is credited. [pcc:unverified]

## Why the coordinate keys suffice

The shared model has
\(C:y^2=x^6+a x^4+b x^2+1\).
The source and auxiliary maps are
\(\pi_1(x,y)=(x^2,y)\) and \(\pi_2(x,y)=(1/x^2,y/x^3)\).
The raw source coordinate \(u\) and the auxiliary coordinate \(z\) satisfy
\(z=1/u\). Changing the sign of \(x\) fixes the source point and negates
the auxiliary image. Using all rational lifts makes each source label's
auxiliary support closed under sign. It remains sign-closed after doubling.

~~~mermaid
flowchart LR
    C["Signed rational lifts on C"]
    S["Source labels in order-r subgroup"]
    A["Sign-closed auxiliary images, then [2]"]
    K["Auxiliary x-coordinate neighbors"]
    P["Distinct source-index pairs"]
    R["Verified projected rows and rank"]
    C -->|"Degree-two source map, then cofactor"| S
    C -->|"Degree-two auxiliary map"| A
    A -->|"Fold signs and share denominator"| K
    K --> P
    S --> P
    P --> R
~~~

For a chosen doubled input \(A\) and allowed doubled offset \(D\), the
required partner lies among the x-coordinates of \(D+A\) and \(D-A\).
For distinct affine abscissas the squared slopes share the denominator
\((x_D-x_A)^2\). The code uses one reciprocal for both slopes. The identity
case passes through the other x-coordinate. Equal affine x-coordinates give
the identity and, for a non-2-torsion point, one doubling x-coordinate.
A rational point and its negative have the same x-coordinate, so a signed
representative of each indexed partner is available in the support.

For rational auxiliary 2-torsion \(T=(t,0)\) and monic cubic \(f\), the
addition law gives \(z(A+T)=t+f'(t)/(z(A)-t)\). After reciprocal
coordinate change this yields
\[
u(A+T)=\frac{1-tu(A)}{t+(f'(t)-t^2)u(A)}.
\]
The implementation treats zero and infinity in projective coordinates.
Translation by the rational 2-torsion points enumerates precisely the
matches for \([2](A+B)=O\), using the sign-closed partner support.
The torsion root table is computed independently of the pair index.

## Inputs, checks and replay

The paired cases reuse [the exact source fixture manifest](../fixtures.tsv)
and [curve and factor-base identities](../evidence/identities.jsonl) from
[PR #6043](https://github.com/isogeny-labs/crypto/pull/6043). The earlier
[same-field cover report](https://github.com/isogeny-labs/crypto-autoresearcher/pull/3553)
addresses relation yield in its principal-divisor family. This run
compares representations of existing auxiliary filters. The research-kb
wrapper could not run because this environment lacked its executable.

Every pair **set**, including indices, matched the legacy reference inside
the native executable. The postprocessor also checked every pair, distinct
row and rank count against the published prior output. A separate sweep
covered all ordered auxiliary point pairs on both distinct p=101 models,
including identity, tangent and pole cases. It passed **22,864** x-neighbor
identities and **452** torsion translations using independent signed group
arithmetic. Both native runs returned identical 224 data rows and identical
sweep output. [pcc:unverified]

~~~sh
out=$(mktemp -d)
sh build.sh "$out"
"$out/coordinate" ../fixtures.tsv > "$out/counts.csv" 2> "$out/exhaustive.log"
cmp "$out/counts.csv" evidence/counts.csv
cmp "$out/exhaustive.log" evidence/exhaustive.log
awk -f summarize.awk ../evidence/primary.csv evidence/counts.csv
~~~

The build, pre-call and post-call manifests pin the source revision,
qualifying executable, fixtures and exact output hashes. The native
operation census runs on one host. No benchmark leaderboard or canonical
performance graph changes are warranted from these scope-limited counts.
