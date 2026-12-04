# Dickson quartic search: exact expanded-input bound and bounded toy panel

This study tests the three-parameter quartic from the parent
[`QUARTIC_LEAD.md`](../m61_root_spectrum_20261203/QUARTIC_LEAD.md) on public
E40 toys. The question is the cost of finding a quartic, or certifying a
miss, from a target's **coordinates**. A fast check of a supplied quartic
does not answer that question. The frozen inputs, caps and censor rules are
in [`PROTOCOL.md`](PROTOCOL.md). The native producer uses the repository's
[`f4_fp`](../../src/cryptanalysis/f4_fp.rs); a separate Rust program
enumerates every signed four-distinct-column relation for exact replay.

## Visual record

The [baseline run report](reports/run-20261204T0015Z/RUN.md) and
[native run report](reports/run-20261204T0038Z/RUN.md) link each plotted
quantity to its raw receipt. The [probe-count graph](figures/baseline-probes.svg),
[native-counter graph](figures/native-costs.svg), and
[phase-multiplication graph](figures/phase-multiplications.svg) are generated
by [plot_costs.py](figures/plot_costs.py). The [result PDF](REPORT.pdf)
contains this report and the visual record. No canonical full-ECDLP
performance graph changes: this panel measures selected coordinate-query
components and has no complete attack or matched-rho result.

## Exact expanded-input bound

Let `R=(r,s)` lie on `y²=f(x)=x³−3x+40`, and let
`Q_{R,a,b,v}(x)` be the monic quartic obtained by removing the known root
`x=r` from

`(x+v)²f(x) − (ax²+bx+c)²`, where `c=s(r+v)−ar²−br`.

Write `D_B(x) mod Q=Σ_{i=0}³ u_i(a,b,v)x^i`, with
`D_1=x`, `D_{2n}=D_n²−2`. For every dyadic `B=2^t≥2` with `B<p`, on **every** affine
target on this curve,

`Σ_{i=0}³ |supp(u_i)| ≥ B/2+1`, and `max_i deg(u_i) ≥ B−3`.

For the derivation, specialize `a=0,b=s` while leaving `v` indeterminate.
Then `c=sv` and direct monic division gives

`Q=(x+v)² (f(x)−f(r))/(x−r) = (x+v)²(x²+rx+r²−3)`.

Thus `x=−v` is a root of `Q` and the polynomial identity for the
remainder yields

`Σ_i (−v)^i u_i(0,s,v)=D_B(−v)=D_B(v)`.

The standard Dickson expansion is

`D_B(v)=Σ_{j=0}^{B/2} (−1)^j [B/(B−j)] binom(B−j,j) v^(B−2j)`.

Each of its `B/2+1` coefficients is nonzero in `Fp` when `p>B`:
the binomial arguments and denominators are below `p`, and the endpoint
coefficient is `2(−1)^(B/2)`. Specialization and multiplication by a
single power of `v` cannot increase monomial support. The leading
`v^B` term forces some `u_i` to have parameter degree at least `B−i`.
An independent algebra review checked the factorization, support and
degree arguments.

Formalization status: the general bound has a written proof here but no
checked Lean theorem. This runtime has no `lean`, `lake` or
`lean4checker` executable, so the required Lean instance gate and a
kernel-checked build could not run. A faithful future formalization must
connect monic remainder specialization and support under specialization
to the nonvanishing Dickson coefficients for every dyadic `B<p`;
finite toy checks would not discharge those obligations.
Two replayable finite-field evaluation records check the
[specialization factorization](identity/evidence/quartic-specialization.identity.certificate.json)
(`IDC1h6e33dca0f7ccd041`) and the
[`B=16` Dickson expansion](identity/evidence/d16-expansion.identity.certificate.json)
(`IDC1h34550abd9fd83f61`) at deterministic points over `Fp` for
`p=2^61−1`. Their `proof` fields are null. These checks do not certify
the all-dyadic-`B` support bound; the written derivation above carries
that claim. The [issuer/checker and receipts](identity/README.md)
record an extra-seed replay and a rejected one-coefficient mutation.

The specialized quartic has a repeated root and is inadmissible as a
relation. It remains a valid polynomial-identity specialization. This
is an **output-size** lower bound for materializing the four raw expanded
remainder polynomials, as the frozen producer does. It is not a field-
operation lower bound for a compact circuit, a shared precomputation,
another equivalent polynomial system, or a special resultant. The
measured symbolic-operation ledger below prices this particular
materialization.

For the admissible dyadic choice `B=4096` on `p=2^61−1`, this gives at
least 2,049 raw terms and degree at least 4,093 before F4; these are
representation floors, not measured F4 costs. The frozen producer
rebuilds and writes the four expanded polynomials on every coordinate
query. In the uniform-sum model at `B≈r^(1/5)`, its `Ω(B)` writes per
query over `T≈r^(2/5)` residuals require `Ω(r^(3/5))` word work in
relation collection alone. This closes the requested `r^(2/5+o(1))`
scale for this **unshared materialization path**. It does not close a
compact or shared decision circuit.

## Full one-target cost model

Let `L≈B/2` be the number of rational Dickson-root x-columns and `N` the
full curve-group order. Under the stated uniform-sum heuristic, allowing
both signs on each of four distinct columns gives

`λ₄≈16 binom(L,4)/N≈B⁴/(24N)` expected relation tuples per residual
query. Only when `λ₄≪1` is the hit probability approximately `λ₄`.

With full witness extraction, collecting `L` relations takes about
`T≈12N/B³` coordinate queries under the same uniform model, including
misses. The cold one-target cost must add fixed
root/base setup, `T` complete decision queries, witness recovery,
the sparse relation matrix and a modeled `Õ(L²)` linear solve, and
descent of an arbitrary coordinate target, which needs about `1/λ₄`
more queries when `λ₄≪1`. Rank and sparse-solver costs are unmeasured in
this toy panel.
For selected E40 over `p=2^61−1`, `N=7r` with
`r=329406144237565159`; full-group acceptance uses `N`. If a method
projects to the prime-order subgroup and accepts seven torsion offsets,
it must charge all offset decisions or establish a shared circuit. The toy
panel does not establish relation yield or a matched-rho ECDLP result.

If complete miss-inclusive query work scales as `C(B)=B^α`, the
fixed choice `B≈r^(1/5)` gives relation exponent `(2+α)/5`, below
rho's `1/2` only for `α<1/2`. If the same complete law holds for
admissible base sizes and `0≤α<3`, balancing `r/B^(3−α)` with `B²` gives
`B≈r^(1/(5−α))` and exponent `2/(5−α)`, below rho's `1/2` for `α<1`.
For nondecreasing query work (`α≥0`), the requested `2/5+o(1)` needs
`α=o(1)` in either model, with setup
and descent within the bound. A finite toy doubling ratio establishes no
such scaling law. Explicit raw-polynomial materialization already has
`Ω(B)` word output by the lemma; a compact decision representation
remains a separate question.

## Exact comparator and bounded solver panel

The standalone [`baseline.rs`](baseline/baseline.rs) builds all
`4 binom(L,2)` signed distinct-column pair sums, stores collisions,
probes every signed pair complement for each coordinate target,
filters disjoint columns and replays every distinct witness. Its
committed [`run_all.py`](baseline/run_all.py) applies the same 2 GiB and
120/180-second per-case envelope as the F4 panel. Pair-table setup is
reusable once per `(p,B)`; each recorded process recomputes it, and
phase receipts permit charging it once in a one-target model. Exact
curve-order scans are separated from comparable algorithm setup: the
baseline labels its scan `validation`, while the native producer records
it under `setup.group_order_*`; the raw receipts retain both full costs.

The 13-case baseline [raw panel](evidence/baseline_panel/baseline_summary.json)
completed under the caps. The two geometric B4 cells had fewer than four
rational columns. Non-geometric cases used 24, 40, 112 or 144 pair entries
and the same number of probes per target. Each of the six planted
targets returned one replayed witness; all seven absent targets returned
none. An independent scratch exact enumeration compared all 13 baseline
tuples and receipts; the frozen Rust verifier will check the same target
truth sets during the native panel. These are chosen finite controls,
not sampled relation frequencies.

The native [`run_panel.py`](run_panel.py) called the optimized frozen
producer once on each of the same 13 coordinate targets, with the
precommitted [`run_one.py`](producer/run_one.py) enforcing the wall and
address-space caps. Both same-prime B8 planted/miss pairs completed and
passed the independent partial verifier before B16 solving. The final
[panel summary](evidence/native_panel/panel_summary.json) reports 13
completed cases, **zero censors**, and full independent replay. Every
planted target had one recovered solution and every absent target had
none. The two B4 bases with fewer than four rational columns stopped
before polynomial expansion; the other five absent rows have completed
F4 inconsistencies. The frozen verifier enumerated every signed
distinct-column toy four-sum, checked the exact witness tuples and
curve orders, and ended `VERIFIER_OK cases=13 censored=0 partial=0`.

| Target | Native outcome | Expanded terms / degree | Symbolic Fp muls | Charged F4 row mul equivalents | Producer wall ms | 2+2 probes |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| p367 B4 planted | 1 solution | 25 / 2 | 78 | 919 | 1.45 | 24 |
| p367 B4 absent | inconsistent | 25 / 2 | 78 | 915 | 1.42 | 24 |
| p8191 B4 absent | geometric | 0 / 0 | 0 | — | 0.01 | 0 |
| p8191 B8 planted | 1 solution | 351 / 10 | 1,903 | 3,135,061 | 13.19 | 40 |
| p8191 B8 absent | inconsistent | 201 / 10 | 564 | 3,085,997 | 8.71 | 40 |
| p8191 B8 legacy | 1 solution | 351 / 10 | 1,903 | 3,134,751 | 12.49 | 40 |
| p8191 B16 planted | 1 solution | 3,307 / 26 | 155,654 | 2,207,850,314 | 717.11 | 144 |
| p8191 B16 absent | inconsistent | 3,304 / 26 | 154,254 | 2,205,871,303 | 669.00 | 144 |
| p131071 B4 absent | geometric | 0 / 0 | 0 | — | 0.01 | 0 |
| p131071 B8 planted | 1 solution | 351 / 10 | 1,903 | 3,126,825 | 32.99 | 24 |
| p131071 B8 absent | inconsistent | 201 / 10 | 564 | 3,079,747 | 22.85 | 24 |
| p131071 B16 planted | 1 solution | 3,308 / 26 | 155,654 | 2,208,038,241 | 673.46 | 112 |
| p131071 B16 absent | inconsistent | 2,474 / 26 | 51,825 | 2,206,154,482 | 763.62 | 112 |

All numbers in this table are individual coordinate queries from the
[raw native receipts](evidence/native_panel/panel_summary.json) and the
frozen [analyzer output](evidence/analysis.tsv). No planted/miss time is
pooled. The legacy p8191 B8 planted row was fixed by the parent study.
Other planted and absent fixtures were selected from exact truth before
the native run, so this table measures solver behavior rather than
relation yield. The p367 B4 four-lift instance is a selected positive
control and is excluded from scaling comparisons.

### What the cost counters cover

The symbolic builder separately counts every sparse coefficient
addition and multiplication, including terms later cancelled, and
records maximum support and parameter degree. `normalise` scales each
nonempty input polynomial to monic, adding one inversion per polynomial
and one coefficient multiplication per retained term; its inverse algorithm's
inner arithmetic is not included in that short count. Numeric root,
column, group-order and witness operations are separate in each JSON
receipt. For example, p131071/B16 root search and column lifting used
564 and 704 Fp multiplications; an exact curve-order *validation* scan
used 4,456,414 more. The latter is separated from algorithm setup in
comparisons. A positive p131071/B16 witness recovery used 446 Fp
multiplications and seven inversions in the producer's own arithmetic.

`SolveReport.field_ops` charges scalar row multiplication equivalents
for reducer applications, pivot normalization and elimination. The
existing engine batches and defers modular reduction; `count_ops`
records represented row spans, so the roughly 2.2 billion B16 counts
must not be read as CPU instructions or a complete measured field-op
sum. Its F4 preprocessing, root extraction and substitution field
arithmetic are unmetered here. The B16 maximum matrix dimensions were
2,300 columns and 798–2,193 rows. Their producer process wall times
were 0.669–0.764 seconds, CPU times 1.08–1.28 seconds and peak RSS
135–140 MiB on a 5-vCPU AMD EPYC 9V74 cloud host. Rust was 1.100.0;
the process address-space cap was 2 GiB. These wall times include
per-process setup and group-order checks, but exclude compilation.
The baseline's measured algorithm phases and full child process costs
are likewise separate in its [receipts](evidence/baseline_panel/baseline_summary.json).

The same-target 2+2 comparator used 24, 40, 112 or 144 pair-table
entries, one group addition per entry, then the same number of
complement group additions and hash probes per query. Its counted
query multiplications were 408, 1,080, 3,920 or 3,888, respectively,
including exponentiation inside affine inversions. Its table-building
multiplications were equal to the corresponding query count. At B16,
the native **symbolic expansion alone** used 51,825–155,654 Fp
multiplications, more than the comparator's table plus query
multiplications (7,776–7,840) on these targets. This is a lower-bound
phase comparison, not a total IC-vs-rho ratio: the native F4 field
ledger is incomplete, and neither program collects relations, performs
their matrix elimination or descends a previously unseen ECDLP target.

For planted targets, B8→B16 increased expanded input terms by about
9.42×, symbolic multiplications by 81.8× and charged F4 row
equivalents by about 705×. B16 absent targets also charged about
2.206 billion F4 row equivalents. These are finite toy diagnostics,
not an asymptotic fit. The exact support theorem gives the scoped
asymptotic failure of **unshared explicit materialization**. No
polylogarithmic four-sum miss test emerges from F4 here.

### Replay, reproducibility and next test

The independent [verifier](verifier/verify.rs) was committed before
scientific execution. Its full [replay output](evidence/native_panel/panel_logs/full_panel.verifier_call.stdout)
checks all 13 cases, including the exact empty truth sets. A separate
[one-field mutation](evidence/mutation/p367_b4_pos_q0_plus1.tsv) changed
only the p367 planted witness's `q0` from 2 to 3. The same frozen
verifier exited 1 with `quartic coefficients disagree with (a,b,v)`;
the original TSV and both raw verifier streams remain in
[`evidence/mutation/`](evidence/mutation/verifier_receipt.json).

The producer source is commit `4bac02f36a`, the independent verifier
is `eac879366f` plus staged replay `5d84e12f8f`, the baseline is
`adad420585`, and the panel runner and analyzer are `a261f4c2e1` and
`8eed566c1b`. Build the native producer with
`cargo build --release --offline --manifest-path producer/Cargo.toml`,
compile the standalone verifier and baseline with `rustc -O -D warnings`,
then invoke `run_panel.py` and `baseline/run_all.py` on **new empty**
output directories. The native binary SHA-256 in the preserved receipts
is `0a405e9de811992b17d707fb12f82e0e59ea2af6b2a27c68eae3ce3fe16c9948`.
The full `analyze_receipts.py` output is preserved as
[`analysis.json`](evidence/analysis.json) and
[`analysis.tsv`](evidence/analysis.tsv); it refuses mismatched caps,
identities and B16 gates. The research-KB and Conductor services were
not available in this sparse runtime; the protocol records the
repository and primary-source review, without a literature-absence
claim.

The remaining structural question is a compact **zero/miss decision**
for four disjoint Dickson subtrees. Such a decision circuit would let
one split each subtree recursively to recover a witness with
`O(log B)` more decisions after a hit. Its zero test, setup, rational
lift handling and all-miss cost remain open. Same-day
[`S5` transfer work](../pplus_s5_dickson_transfer_20261203/REPORT.md)
already derives a factor-four work recurrence for a separated
subresultant lift and for gatewise four-child packing; repeating those
circuit classes would not answer this question. A discriminating next
study is to seek a **global** target-specialized identity before that
four-child interface, using the Dickson composition structure to avoid
materializing the Semaev-3 pair norm
`F₁₂(U)=∏_{x₁∈T₁,x₂∈T₂} S₃(x₁,x₂,U)`. For disjoint size-`b` root sets,
this product has degree exactly `2b²`: each factor in the repository's
[`S3` formula](../../src/cryptanalysis/ec_index_calculus.rs) has residual
leading coefficient `(x₁−x₂)²≠0`. That degree is not a sparse-support
or compact-circuit lower bound. Then freeze exact
planted/absent controls and the ordinary-field work recurrence. The raw
expanded-quartic failure does not resolve that different compact-circuit
question.
