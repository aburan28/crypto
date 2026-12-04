# Global Dickson y-chart: exact section guards and coordinate search

This study tests the missing coordinate-input four-point decomposition query
for the Dickson base on public E40 curves. The [frozen and amended
protocol](PROTOCOL.md) fixes the inputs, caps, native source order and censor
rules. The [pipeline diagram](figures/pipeline.svg) separates the supplied
section test from the unresolved parameter search. The selected M61 control
and toy checks establish algebraic components. The source-frozen
[Rust coordinate panel](reports/run-native-20261204T0338Z/RUN.md) gives
a negative result for the lifted F4 search under its cap. An earlier
Python-scheduled panel remains historical diagnostic evidence; its
experiment path did not satisfy the repository's native rule, so the
second attempt used unchanged inputs and caps with Rust transport and
analysis.

## Exact supplied-section characterization

Let `E/Fp: y²=f(x)=x³−3x+40` be nonsingular, with prime
`p≡7 (mod 12)` and `p∉{7,19}`. Let `B` be dyadic, with a rational
Dickson-root base, and let the input `R=(r,s)` satisfy `s²=f(r)` and
`D_B(r)≠0`. A normalized section through `−R` is

`F(x,y)=a x²+b x+c+y(x+v)`, with
`c=s(r+v)−a r²−b r`.

Its x-resultant `J(y)=Res_x(f(x)−y²,F)` is monic of degree five and has
the known factor `y+s`; put `H=J/(y+s)`, a monic quartic. In
`A=Fp[y]/H`, write `Y` for the class of `y` and define

`U=D_B(Y²−40)`, `V=Y^p−Y`, `T=s−b+a(v−r)`.

**Derived characterization.** A supplied `(a,b,v)` yields four
distinct-column rational Dickson-base points summing to `R` exactly when
`U=V=0` and `T≠0`, under the contracts above. This is a given-section
decision, not a way to find `(a,b,v)` or certify no such triple exists.
The independent [Rust verifier](verifier/verify.rs) also reconstructs
the points and their sum on the fixed controls.

Here is the geometry behind the criterion. `V=0` makes the quartic split
with four distinct rational y roots. A simple y-root of `J` has a unique
rational common x-root of the curve and section polynomials. The removed
root `y=−s` cannot reappear in `H`: if `U=0` there, the Dickson
composition law gives `D_3(D_B(r))=0`; because `3` is nonsquare in this
prime class, `D_B(r)=0`, contrary to the target contract. Thus each H
root lifts to a rational section point. On E40,
`y²−40=D_3(x)` and `D_B(D_3(x))=D_3(D_B(x))`, so `U=0` forces every
recovered x into the Dickson base. The section divisor then gives the
four-point sum `R`.

Distinct rational y roots may still come from `P` and `−P` in one
x-column. Writing `H=y⁴+h3 y³+h2 y²+h1 y+h0`, the independent
coefficient guard

`G=h1²−h1 h2 h3+h0 h3²=−∏_{i<j}(y_i+y_j)`

vanishes exactly on an opposite pair when `H` is split and squarefree.
This includes the case where one *single* root is `y=0`: it creates no
opposite pair. A direct `Res(H(y),H(−y))` would vanish on that valid
zero-ordinate case and is therefore the wrong guard. Subtracting the
section equations at `(x,y)` and `(x,−y)` shows that an opposite pair
requires `x=−v`. With `A_sec(x)=a x²+b x+c`,

`A_sec(−v)=(r+v)[s−b+a(v−r)]=(r+v)T`.

The factor `r+v=0` leaves the target's other ordinate in `H`, contrary
to `U=0` and `D_B(r)≠0`. If `T=0`, the section factors as
`(x+v)(a x+b−a v+y)`; its vertical fibre contributes an opposite
base pair unless the split-squarefree or target-outside-base contracts
fail. Therefore `T=0`, `G=0`, and zero discriminant of the independently
recovered x-characteristic polynomial agree on admitted `U=V=0`
sections. Evaluating `T` uses one Fp multiplication and three field
additions/subtractions after the section parameters are known. It does
not reduce the cost of finding them.

The verifier recovers x independently via the pseudo-remainder identity

`a²(f(x)−y²)−(a x−d)F=L(y)x+K(y)`,

where `d=y+b`, `e=c+vy`, `L=d²−ae−3a²` and
`K=a²(40−y²)+de`. For admissible candidates, `gcd(L,H)=1` and
`X_sub=−K/L mod H` agrees with the compact Dickson inverse
`X=D_k(Y²−40)`, `3k≡1 (mod 4B)`. The verifier checks both and the
discriminant of `det(ZI−M_X)`; none is replaced by a producer flag.
The written argument is not a Lean proof. Finite identity certificates
[`IDC1h2b53791357bcd87f`](identity/evidence/section-factor.identity.certificate.json)
and [`IDC1h2e03b44ce1911f7b`](identity/evidence/opposite-root.identity.certificate.json)
check the section factor and opposite-root coefficient identities,
respectively, with `proof:null`. A separate Rust checker accepted 80
additional library points and 128 direct evaluator points per identity;
issuer and checker rejected independent mutations. These are finite
evaluations, not proofs of the conditional characterization.

## Fixed exact controls

The producer and separate verifier implement the protocol's eight toy
controls. The p8191/B8 planted section has `U=V=0`, `G=2121`,
`T≠0` and x-discriminant `388`; the duplicate-column section also has
`U=V=0` but `G=T=0` and x-discriminant zero. A p31/B8 valid section
contains one `y=0` base point and has `G=20`; a second p31 section
contains a duplicate column and has `G=0`. For the p31/B8 absent
target `(13,11)`, exhaustive enumeration of all `31³=29,791` section
triples finds five `U=V=0` candidates, all rejected by the independent
distinct-column checks. That exhaustive control is charged and is
separate from the 13-cell F4 panel. Nonrational-fibre, noninvertible
pseudo-remainder and wrong-prime-class controls also receive explicit
rejections. The fixed-control [verifier source](verifier/verify.rs)
recomputes the resultant by a cubic-quotient determinant rather than
calling the producer's resultant routine.

## Selected M61 supplied-section bridge

The standalone native [M61 control](m61_control/README.md) and its
[frozen receipt](m61_control/evidence/frozen_control/manifest.json)
recompute the protocol's torus generator, all `4096` Dickson roots,
`2031` rational x-columns, four fixed points, their target sum, monic
quartic and `U=V=0`, `T`, `G`, compact x-map and discriminant. A second
reader independently checked the source/receipt hashes and the algebra.
The local Rust control's counted work is:

| Phase | Fp add/sub calls | Fp multiplications | Fp inversions | Group-add calls |
| --- | ---: | ---: | ---: | ---: |
| Root/base construction | 69,919 | 695,963 | 1 | 0 |
| Supplied-section matrix/recovery | 5,539 | 5,703 | 4 | 0 |
| Section/group replay | 63 | 428 | 3 | 4 |
| Separate sample `[N]` check | 1,026 | 18,848 | 150 | 154 |

Exponentiation and inversion internals are included in multiplication
counts; direct field negations, sorting and allocation are outside those
field counters and inside process wall. The sample `[N]` checks do not
re-establish the previously reported group order. The fixture includes
the four leaves and section parameters, so it establishes neither a
coordinate-input search nor a certified miss. The repository's F4
backend requires `p<2³²`, so the planned native search panel uses
comparable toy fields rather than M61 itself.

## Native Rust coordinate panel and full cost gate

The [Rust panel](evidence/native_panel_rust_20261204T0338Z/panel_summary.json)
ran the same 13 coordinate cells once. Its separate [Rust
analyzer](evidence/native_panel_rust_20261204T0338Z/analysis.json)
verified the build/pre/post manifests, copied immutable verifier
qualifier, raw process hashes, fixed resource caps and commands, eight
producer controls, full verifier replay and four one-field mutation
refusals. It recorded **four complete B4 verdicts, five B8 external
allocation censors and four B16 gated construction-only censors**.
The p367/B4 planted and absent cells again recorded 669 lifted input
terms and 2,181,830,911 and 2,179,827,850 partial F4 row-reduction
multiplication equivalents. All five B8 producer processes exited
`-6` near the 2 GiB address-space cap without a coordinate decision;
their 65.488–106.696 s child walls are local host diagnostics. The
B16 pair gates stayed shut, and B16 performed construction only.

The new [dated run report](reports/run-native-20261204T0338Z/RUN.md)
lists every native cell, source/binary hash, verifier receipt and
censor. Its [Rust-derived chart](figures/native-panel-status.svg)
separates decisions, external failures and gated constructions; wall
bars are fractions of the frozen caps and imply no end-to-end speed
ratio. The native result is a **negative for this tested lifted F4
implementation**, not a lower bound for compact quartic search. It
does not supply the complete `B^o(1)` witness-or-miss query needed
for the `p^(2/5)` four-column ledger.

### Historical Python-scheduled diagnostic panel

The first frozen [local panel](evidence/native_panel_local_20261204T0222Z/panel_summary.json)
finished its 13 scheduled calls. The [independent analyzer](evidence/native_panel_local_20261204T0222Z/analysis.json)
reports `verified_with_censors`: four complete coordinate verdicts and
nine censors. All eight fixed controls, the full independent panel replay,
both partial B8 pair replays, and four one-field mutation refusals passed.
Its scheduler and receipt analyzer were Python, so these values are
retained only as historical diagnostics; the separate Rust panel above
is the compliant result for this study.
The mutations changed target x, verdict, x-discriminant, or witness x;
the verifier rejected each for the intended substantive mismatch.

| Coordinate cells | Frozen result | Measured search evidence |
| --- | --- | --- |
| p367/B4 planted and absent | One four-column relation for `(26,350)` and a certified miss for `(4,183)` | 11 variables, 12 degree-11 equations, 669 terms each; F4 row-reduction equivalents `2,181,830,911` and `2,179,827,850`; peak RSS 143,424 and 143,336 KiB. |
| p8191/B4 and p131071/B4 absent | Complete geometric refusals | Only two and three rational x-columns, respectively, so four distinct columns are impossible. |
| Five p8191/p131071 B8 searches, including the legacy planted cell | **Undetermined external censors** | Each process exited `-6` with `memory allocation ... failed` in raw stderr, at 2,085,892–2,087,556 KiB peak RSS and 67.835–105.348 s wall. None hit the 120 s wall cap or wrote a producer JSON/TSV. The internal allocation site and exact B8 circuit counts are unknown. |
| Four p8191/p131071 B16 cells | **Preregistered construction-only censors** | Both corresponding B8 planted/miss pairs failed the admission gate. The B16 constructions have 19 variables, 20 equations, degree 11 and 1,271–1,891 input terms. No B16 F4 search or coordinate verdict ran. |

The runner completed its schedule; this does not mean 13 complete
searches. In particular, none of the B8 censors is a certified miss.
The B16 construction-only path also did **not** run the
given-triple diagnostics promised by protocol §3: all four
`candidate_count=0, all_accepted=true` fields are vacuous. That
protocol deviation is left visible rather than counted as a passed
control. The first reproducible follow-up is a separately frozen B16
supplied-section diagnostic; it would still leave coordinate search
unresolved.

For the two comparable p367/B4 F4 cells, the previous expanded-x
system recorded `919` and `915` row-reduction equivalents, with
25 expanded input terms. The lifted y system recorded roughly 2.18
billion equivalents and 669 terms. The matched exact 2+2 baseline
used 1,105 and 1,030 **full counted Fp multiplications** (816
table-plus-query multiplications in each). These counters have
different scopes: the F4 equivalents omit preprocessing, construction,
root selection and recovery, whereas the 2+2 totals count its own
field work. They cannot be converted into a total speed ratio. Still,
the lifted input's compact source did not give a low-memory complete
search even at B8 under the frozen 2 GiB cap. This closes only the
implemented lifted F4 arm under that cap; it is no lower bound for
other quotient solvers or circuit representations.

The lifted straight-line circuit has a compact description in
`O(log B)` quotient steps. Eliminating its intermediate states gives
the same four expanded remainder equations; a small input is not a
fast solver. Direct quotient reduction makes polynomial equations of
total degree up to 11, and the B16 lift crosses the native F4 packed
Grevlex threshold of 15 variables. The F4 `field_ops` counter prices
row-reduction multiplication equivalents only; construction, solver
preprocessing, root selection, specialization, rejected candidates,
point recovery, setup, rank and descent require separate charges.
The p367 F4 receipts report `solving_degree=5`, but both input and
reached degree are 11. The former is a solver diagnostic, not evidence
for a general low-degree bound. All incomplete and undetermined
searches remain censored.

The producer's fixed-degree y-root splitter tries shifts `0..63`, then
an exhaustive fallback. Every split attempt and fallback test is
recorded. This deterministic stream has an `O(p)` worst-case witness
path, even if no fallback occurs in a finite panel. Uniform random
shifts would give an expected constant number of degree-four splits
by a character-sum argument, but that is a separate algorithmic arm,
not a bound for this implementation.

For factor-base column count `L≈B/2` and full curve order `N`, a
uniform-sum heuristic gives
`λ≈16 binom(L,4)/N≈B⁴/(24N)` tuples per residual and
`Q≈L/λ≈12N/B³` relation-collection coordinate queries, including
failures. Cold one-target work must add root/base setup, complete
per-query search/miss cost `C(B)`, every witness, rank and sparse
linear algebra `Õ(L²)`, and arbitrary-target descent at roughly
`1/λ` more queries when `λ≪1`. Seven E40 torsion offsets, if used,
need seven charged decisions or a demonstrated shared computation.
For actual M61 with `L=2031`, `N=2305843009662956113`, the same
heuristic yields `λ≈4.90495×10⁻⁶`, about `414,071,137` relation
queries and `203,876` descent queries. Those are modeled counts, not
measured attack runs or a matched-rho comparison.

At fixed `B≈r^(1/5)`, a complete `C(B)=B^α` law would give relation
exponent `(2+α)/5`. If the same law held across valid base sizes and
`0≤α<3`, balancing against `B²` linear algebra would give
`2/(5−α)`. The requested `2/5+o(1)` needs `α=o(1)` plus setup,
rank and descent within that bound. The present compact evaluator
supplies no such law for finding parameters or certifying misses.

## Ten earlier search leads and the remaining gap

The following are previous repository results reviewed for this work;
their original controls were not rerun here. Each entry names the
specific missing step rather than treating a partial identity as a
decomposition oracle.

| Lead and existing evidence | Checked scope | Missing `p^(2/5)` step |
| --- | --- | --- |
| [Lucas/μ_n elimination](../fp_ic_p25_20261129/leads/d_engine/RESULTS.md) | 300 toy identities; nine BM checks | Joint four-summand solve still needs quadratic base work. |
| [Additive/quotient hash](../fp_ic_p25_20261129/goal_engine/round3_orbit_hash/RESULTS.md) | 2,240 native toy histograms | Pair-bucket support slope `0.999859` leaves quadratic queries. |
| [Endomorphism orbit](../fp_ic_p25_20261129/goal_engine/RESULTS.md) Q1 | 385 toy solves | Constant factor only; no query-exponent reduction. |
| [Cover/Jacobian transfer](../fp_ic_p25_20261129/goal_engine/RESULTS.md) Q2 | 12 toy cells | Complementary factor dominates the attempted transfer. |
| [Integer/CRT height model](../fp_ic_p25_20261129/goal_engine/RESULTS.md) Q3 | Null-distribution toy test | No usable root-box bias or shortcut. |
| [Root lift-mask DFT](../m61_root_spectrum_20261203/REPORT.md) | M61 support `4950/4950` | No sparse Fourier mask. |
| [Root-scaling orbit quotient](../m61_root_spectrum_20261203/REPORT.md) | `5,985,362` singleton pair keys | No orbit compression of pair search. |
| [Rank-four pair-coordinate generator](../m61_root_spectrum_20261203/REPORT.md) | Native B54/79/98 rank controls | Exact pair-set intersection and miss certificate remain open. |
| [Interval group-ring circuit](../m61_interval_locator_20261129/REPORT.md) | Exact M61 B8 control | Target coefficient extraction still creates cubic shifted requests in its first grid; adjacent to the m4 problem. |
| [Expanded x-quartic F4](../m61_dickson_quartic_solver_20261203/REPORT.md) | 13 native coordinate cells | Unshared raw remainder output is Ω(B) per query; a compact search remains open. |

The current y-chart adds an exact supplied-section test and a cheap
distinct-column guard. The coordinate panel shows a severe component
regression for its tested lifted F4 search and leaves the full query
cost unresolved. Analytic-only routes in prior studies are not counted
as native tests in this table.

## Reproduction and reporting scope

The native run's [dated report](reports/run-native-20261204T0338Z/RUN.md),
[raw panel](evidence/native_panel_rust_20261204T0338Z/),
[Rust analyzer](native_panel/src/analyzer.rs), [producer](producer/src/main.rs),
[verifier](verifier/verify.rs), [M61 control](m61_control/README.md), and
[protocol](PROTOCOL.md) provide the reproducible path. Its source head
was `7303c37d54`; the Rust runner release binary SHA-256 was
`48f0aa353f4f0c9ef9d7aa1328ce4ecd08eed778e70088cccddc623b80d740f3`.
The unchanged producer and copied verifier hashes were
`f002de5d0a188515d2deefb2a21da37d885e1053cf67ffe88202d1cde0e634cf`
and `f683356df75c2f4743e16700b975a29ff51a39a8e8918fdce6033fed779e6fd5`.
The local shared 5-vCPU host, 2 GiB producer `RLIMIT_AS`, 120 s B4/B8
and 180 s B16 wall caps are in the native receipts. No native cell was
rerun after seeing an outcome. The [native status plot](figures/native-panel-status.svg)
shows every complete or censored cell without converting local wall
time into algorithmic cost. The first [Python-scheduled run
report](reports/run-20261204T0222Z/RUN.md), [raw panel](evidence/native_panel_local_20261204T0222Z/),
[export](evidence/native_panel_local_20261204T0222Z/experiment-export.json),
[analyzer](analyze_receipts.py), and [plot](figures/search-costs.svg)
remain historical diagnostics with their original hashes and timing.

No new PCC ID is minted. The coordinate-input PCC gate concerns full
arbitrary-target evaluation and matched-rho cost, which neither a
planted section nor a toy F4 component supplies. The EKS default
backend was unavailable in this runtime: no AWS/EKS route or live
budget readback. Local process wall, CPU and RSS are therefore
diagnostics outside EKS admission; the complete ECDLP rank, descent,
relation yield and matched rho were not measured.
