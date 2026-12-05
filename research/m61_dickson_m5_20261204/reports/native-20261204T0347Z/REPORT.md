# Five-column Dickson coordinate search on E40

**Decision.** The normalized quintic section gives an exact coordinate
system on the stated affine, target-outside-base domain. The source-frozen
coordinate solver completed the planted and absent $B=8$ queries, but all
four $B=16$ queries and both $B=32$ queries were **censored** under the
fixed resource caps. Complete F4 field work is unavailable even for the
two complete toy verdicts. This experiment does not establish a complete
$\widetilde O(B)$ query, an $O(p^{2/5})$ ECDLP, or a matched-rho win.
Relation rank and arbitrary-target descent were not measured. No PCC is
claimed.

## Question, method and exact geometry

For $E_{40}/\mathbf F_p:y^2=f(x)=x^3-3x+40$ and dyadic Dickson
$D_B$, take the rational $x$-columns among its $B$ simple roots. A query
receives only public $(p,B,R=(r,s))$; the frozen panel has affine $R$
outside the base and no zero-ordinate columns. Five distinct signed
columns $P_i$ summing to $R$ correspond to a normalized section

$$
F=A+(ux+v)y,\quad A=x^3+b x^2+c x+d,\quad
d=s(ur+v)-r^3-br^2-cr.
$$

Its norm $W=A^2-f(ux+v)^2$ vanishes at $r$, so
$Q=W/(x-r)$ is a monic quintic. The relation criterion is
$D_B\bmod Q=0$. If $Q$ divides squarefree split $D_B$, its five roots
are distinct rational base columns. If $ux+v$ vanished at one root,
$A$ would also vanish there; $W$ would have a double root, contradicting
squarefreeness of $D_B$ and $r$ outside the base. Thus
$y=-A/(ux+v)$ recovers five rational curve points. The divisor of $F$
is their sum plus $-R$ minus $6O$, giving $\sum_i P_i=R$.
Conversely, $L(6O)=\langle 1,x,y,x^2,xy,x^3\rangle$ supplies a
section through the six distinct points. Its $x^3$ coefficient cannot
vanish: a member of $L(5O)$ cannot have six distinct zeros. Normalize
that coefficient to one. The identity, target-in-base and zero-ordinate
branches are outside this panel and require separate handling. The
independent verifier rejected an explicit duplicate-$x$ construction.

Sources: [frozen protocol](../../PROTOCOL.md), [coordinate solver](../../solver/src/main.rs),
[native qualifier](../../runner/src/main.rs), [control verifier](../../control/verifier.rs),
and [finite identity proof map](../../identity/PROOF_MAP.md).

## Frozen native measurements and custody

The [native control panel](../../evidence/native_controls_rust_20261204T0331Z/panel_summary.json)
used a Rust scheduler, a Rust producer, and an independently implemented
Jacobian verifier. All eight fixed supplied-section planted/absent cells
passed; five one-field corruptions were refused for their intended
substantive reasons. The [analysis](../../evidence/native_analysis_20261204T0348Z/analysis.json)
rechecked 84 raw SHA/byte pairs and all caps. The controls use exhaustive
toy truth enumeration internally and never count as coordinate-search
successes. Their open-before-run [benchmark record](../../../../benchmarks/records/20261204T0331Z-m61-dickson-m5-rust-controls.json)
pins source head `635040ab2647`, producer/verifier binaries
`d6b80f30fb8e`/`9e395c9ca840`, and runner `944fc34d3109`; full
digests are in the [pre-call manifest](../../evidence/native_controls_rust_20261204T0331Z/pre_call_manifest.json).

| $p/B$ | rational columns $L$ | tuples checked per target | planted/absent truth | root setup Fp mul | exhaustive truth Fp mul | planted supplied section / quotient Fp mul |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8191 / 8 | 5 | 32 | 1 / 0 | 424 | 3,972 | 522 / 135 |
| 8191 / 16 | 9 | 4,032 | 1 / 0 | 644 | 499,972 | 527 / 180 |
| 131071 / 16 | 8 | 1,792 | 1 / 0 | 760 | 279,556 | 599 / 180 |
| 131071 / 32 | 11 | 14,784 | 1 / 0 | 1,256 | 2,306,308 | 604 / 225 |

The earlier Python-scheduled controls and Python-generated plot remain
[diagnostic history](../run-20261204T0309Z/RUN.md). They violate the
repository's [implementation-language rule](../../../../AGENTS.md) for
experiment orchestration and research result generation. Their frozen
raw receipts were not rewritten; the native repeat has its own record.

The [paired panel](../../evidence/native_paired_20261204T0347Z/post_call_manifest.json)
ran one fresh process per candidate/comparator cell, 2 GiB child
address-space caps, 120 s at $B=8,16$ and 180 s at $B=32$, and
alternating arm order. It used a separately copied immutable native
qualifier, distinct build/pre-call/post-call manifests, and raw SHA/byte
custody. The [open-before-run benchmark record](../../../../benchmarks/records/20261204T0346Z-m61-dickson-m5-paired.json)
pins source head `58fed084a66d`, solver `f9a90143b3e4`, baseline
`23059a2d6bfa`, and runner/qualifier `a9af73bcde07`; full hashes
are in its [pre-call manifest](../../evidence/native_paired_20261204T0347Z/pre_call_manifest.json).
Post-call source and binary hashes were unchanged. The frozen Rust
[analyzer](../../report_native/src/main.rs) checked 94 paired raw
SHA/byte pairs, eight qualified baselines, eight qualifier receipts,
and zero candidate replay rejections. The candidate received only
coordinates and an opaque ID derived from those public inputs; the
independent qualifier rechecked section, point, distinct-column and
group-sum equations and cross-checked misses against the exact native
2+3 comparator and frozen toy truth. Shared-host wall/CPU
times are diagnostics, with one sample per cell and no timing interval.

| $p/B$; target | F4 verdict | expanded input terms | F4 row mul subset | 2+3 probes first / full | 2+3 query Fp mul |
| --- | --- | ---: | ---: | ---: | ---: |
| 8191 / 8; planted | relation | 467 | 76,861,528 | 1 / 40 | 162 |
| 8191 / 8; absent | exact miss | 212 | 36,618,144 | 40 / 40 | 2,160 |
| 8191 / 16; planted | censored: F4 cap | 8,914 | 26,063,326 | 1 / 144 | 162 |
| 8191 / 16; absent | censored: F4 cap | 8,913 | 25,833,111 | 144 / 144 | 7,776 |
| 131071 / 16; planted | censored: F4 cap | 8,915 | 26,060,121 | 1 / 112 | 210 |
| 131071 / 16; absent | censored: F4 cap | 5,698 | 20,499,914 | 112 / 112 | 7,840 |
| 131071 / 32; planted | censored: symbolic cap | — | not reached | 1 / 220 | 210 |
| 131071 / 32; absent | censored: symbolic cap | — | not reached | 220 / 220 | 15,400 |

At $B=16$, three preflights crossed the 250,000 symbolic-monomial
limit during basis update; the p131071 absent case crossed the
8,000,000 matrix-entry limit during symbolic workspace construction.
The $B=32$ input construction stopped at 30,003,200 counted symbolic
coefficient products in **each** cell, before F4 began. These are
resource censors, not certified misses. The $B=8$ planted preflight
and solve each charged 38,430,764 row-reduction multiplication
equivalents; the absent preflight charged 36,618,144. The two complete
toy verdicts have no complete F4 field-work counter.

![Separate counted work scopes for eight frozen inputs. The left panel
shows only F4 row-reduction multiplications; gray bars are censored
prefixes. The B32 zeros mean F4 was not reached after 30,003,200
symbolic products, not a free query. The right panel counts the 2+3
query but excludes its triple-table setup. The axes have separate
scales; no cross-panel ratio is valid.](../../figures/native-costs.png){ width=100% }

The exact [2+3 comparator](../../baseline/baseline.rs) builds
$8\binom L3$ signed triple entries once per base, then probes
$4\binom L2$ signed pairs per query. It filters overlapping columns,
replays group sums, and deduplicates the ten pair/triple partitions of
each five-leaf witness. Its triple-table Fp multiplication setup for
the four bases is respectively 4,320, 36,288, 31,360, and 92,400;
these costs are charged once in a cold multi-query ledger. The
comparator is an exact correctness/cost reference with $\Theta(B^3)$
setup and $\Theta(B^2)$ query, not an $\widetilde O(B)$ method.
The F4 candidate expands five remainder polynomials in four section
parameters, then invokes preflight and solve; both calls are charged.
Its reported `field_ops` covers row reduction only, leaving F4
preprocessing, specialization, and root selection unpriced. A
candidate/comparator cost ratio would therefore be invalid.

## Full index-calculus ledger

Let $N=\#E(\mathbf F_p)$ and $L\approx B/2$. The exact
uniform-target expected signed-tuple multiplicity is
$\lambda_5=32\binom L5/N$. It is **not** the hit probability: at
p8191/B16, $\lambda_5=4032/8024\approx0.5025$, while exact
target support is $3488/8024\approx0.4347$; at p131071/B32,
$\lambda_5=14784/131017\approx0.11284$, while support is
$14370/131017\approx0.10968$. The toy support counts and group
orders come from the [native verifier](../../control/verifier.rs)
and the [frozen protocol](../../PROTOCOL.md).

For M61/B4096, the prior [native root census](../../../m61_root_spectrum_20261203/REPORT.md)
gives $L=2031$, $N=2305843009662956113$, and
$\lambda_5\approx0.00397693694$. A **Poisson heuristic**, not a
measured M61 hit rate, predicts about 511,711 coordinate queries for
the first $L$ accepted rows before rank oversampling. No M61
coordinate solver measurement was made.

If a complete miss-inclusive coordinate query cost
$C_5(B)=\widetilde O(B)$, the idealized relation ledger would be
$\widetilde O(N/B^3)$ and sparse linear algebra
$\widetilde O(B^2)$. Balancing at $B\approx N^{1/5}$ gives the
**conditional** $\widetilde O(N^{2/5})$ target. Cold root setup, all
misses, witness filtering, rank repair, group arithmetic, and
arbitrary-target descent must also fit. If $C_5(B)=B^\alpha$ with
$0\le\alpha\le1$ and those other terms fit, reoptimizing $B$
would give exponent $2/(6-\alpha)$; the tested solver supplies no
complete $\alpha$.

Under an *independent uniform weight-five row heuristic*, $L$ rows
leave $L(1-5/L)^L\approx13.7$ columns uncovered at $L=2031$.
Roughly $(L/5)\log L\approx3093$ rows bring the expected uncovered
count to one, before rank and sign dependencies. This is not a row-rank
result. The analogous M61 arbitrary-target descent needs about 252
queries under the same Poisson heuristic, not a measured cost.

The exact **expanded** remainder has an $\Omega(B)$ output floor.
Set $\gamma=s-r^2$ and specialize $(b,c,u,v)=(w,\gamma,1,w)$.
Then $Q$ has repeated root $-w$. If
$D_B\bmod Q=\sum_{i=0}^4e_i x^i$, evaluating at that root gives
$\sum_i(-w)^i e_i=D_B(w)$, since dyadic $D_B$ is even. For
dyadic $B<p$, $D_B(w)$ has $B/2+1$ nonzero coefficients. Thus the
expanded five-equation representation has at least that many terms,
and some parameter degree is at least $B-4$. The repeated-root
specialization is a polynomial-identity argument, **not** a valid
five-distinct-column witness. This floor does not bound a compact
circuit or all solvers. The tested expanded F4 construction is one
concrete search path.

## A separate conditional lead

For the same M61/B4096 base, the eight-column tuple expectation is
$\lambda_8=256\binom{2031}{8}/N\approx786274.8614$. A
known-log residual could in principle yield many rows from one target
if a complete multi-output extractor cost $\widetilde O(B^2)$ **total**
and produced independent rows. There is no such extractor, rank result,
or arbitrary-target descent here; naive full 4+4 tables require
$\Theta(B^4)$ entries. In a generic random-list screen, sampling $t$
four-sums on each side gives about $t^2/N$ matches. With $N\asymp
B^5$, obtaining $B$ rows requires $t\asymp B^3$, above the batch
target. This is a model calculation, not a lower bound against
structural or implicit extraction.

## Proof status and next gate

| Claim | Evidence | Formal status and missing bridge |
| --- | --- | --- |
| Quintic section equivalence on stated domain | Written divisor/Riemann--Roch argument above, independent native toy controls | No Lean theorem; needs elliptic rational-function divisors and the $L(6O)$ evaluation/sum bridge, including exceptional branches. |
| Sextic synthetic division and repeated-root identities | Two [finite M61 identity certificates](../../identity/evidence/MANIFEST.md), independent native replay and mutations | Both records have `proof:null`. [Proof map](../../identity/PROOF_MAP.md) gives intended commutative-ring Lean statements; no kernel proof. |
| $\Omega(B)$ expanded remainder support | Written specialization argument above | No Lean theorem; needs Dickson coefficient/support and multivariate specialization bridge. The finite certificates alone do not prove the all-$B$ floor. |
| Conditional $\widetilde O(N^{2/5})$ ledger | Explicit balance under a complete $\widetilde O(B)$ oracle and rank/descent assumptions | The required oracle and rank/descent bounds are absent; no ECDLP complexity theorem. |
| Toy positive/miss outcomes | Native qualifier, exact truth controls and raw custody | Executed finite checks, not a general solver proof. |

The [identity proof map](../../identity/PROOF_MAP.md) records the
environment preflight: `lean`, `lake`, `elan`, and `lean4checker` are
unavailable; there is no `.lake`/Mathlib or `crypto-lean` checkout, and
the AGENTS-mandated `lean-instance-gate` skill file is absent in both
worktrees and `/workspace/.agents`. Thus no Lean file was edited, no
Lean theorem was built, and no axiom audit was claimed. An unconditional
sextic synthetic-division identity has a plausible commutative-ring
formal statement; its on-curve corollary needs $s^2=f(r)$. The general
section equivalence still needs the divisor/evaluation bridge.

The next exit is the [complete-query blocker record](../../../../problems/m61-dickson-five-column-complete-query.md):
freeze a compact quotient-circuit search that finds a verified relation
or certifies a miss using only coordinates, prices **all** field/group
work under the planted and absent controls, and measures row rank,
arbitrary-target descent and matched rho. The present expanded F4 route
does not clear that gate.

## Reproduction and figure source

The committed [Rust analysis source](../../report_native/src/main.rs)
consumed the two native panel directories and wrote the
[analysis JSON](../../evidence/native_analysis_20261204T0348Z/analysis.json)
and [SVG source](../../evidence/native_analysis_20261204T0348Z/costs.svg).
It independently matched 84 control and 94 paired raw files against
their post-call SHA/byte inventories. Analyzer binary SHA-256 was
`6281bbeb63ed4a487da89f14b515f26200d8676f927543b28f05e489b9a9419a`.
A [scratch one-byte paired-receipt mutation](../../evidence/native_analysis_20261204T0348Z/TAMPER.md)
was refused with the intended raw-hash mismatch (exit 1); committed
raw evidence was unchanged.
From the repository root:

```sh
/workspace/.cargo-target-m5-report/release/m5-native-report \
  research/m61_dickson_m5_20261204/evidence/native_controls_rust_20261204T0331Z \
  research/m61_dickson_m5_20261204/evidence/native_paired_20261204T0347Z \
  NEW_EMPTY_ANALYSIS_DIR
```

The Rust SVG was rendered with compiled Inkscape at 150 dpi and
palette-quantized with compiled ImageMagick; exact commands are in the
[native analyzer README](../../report_native/README.md). Excluding variable PNG
time/text chunks retained the 150 dpi resolution metadata and gave a
byte-identical second render. The indexed
[PNG](../../figures/native-costs.png) is 53,389 bytes; the source
[SVG](../../figures/native-costs.svg) is 6,604 bytes. This report PDF
is rendered from this Markdown source with Pandoc/XeLaTeX and its
pages were visually inspected. The figure compares scopes only and
contains no estimated speedup ratio.
