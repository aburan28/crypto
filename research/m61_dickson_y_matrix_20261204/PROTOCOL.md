# Frozen plan: global Dickson y-quartic decision system

Date: 2026-12-04 UTC. Draft PR #6731 targets main after result PR
#6724 merged. This protocol precedes any native run for
this study. Public E40-family toy curves and the selected M61 curve;
no PCC ID, full ECDLP
solver or matched-rho speed claim is proposed.

Pre-run amendment 1 (2026-12-04): add exact coefficient-only
opposite-ordinate guards and `y=0` edge controls, including one
guard-filtered absent query. No producer source
was frozen and no scientific panel had run when these were added; retain
the original protocol commit in history.
Pre-run amendment 2 fixes a separate selected-field **supplied-section**
bridge before its native control is built or run. The F4 search panel
remains the 13 toy cells and eight toy geometry controls below.

Native provenance correction (2026-12-04, before the second panel): the
first completed panel used Python to schedule Rust calls and analyze
their receipts. Repository policy also forbids Python experiment
harnesses, benchmark drivers, replay tools, and research result
generation. Preserve that entire first attempt as historical diagnostic
evidence. The second attempt keeps the exact 13 coordinate inputs,
order, eight controls, 2 GiB address-space cap, 120/180 s producer wall
caps, B8-to-B16 gate, independent Rust verifier, and four one-field
mutations. It uses a source-frozen Rust runner and Rust analyzer. A
separately copied, immutable verifier qualifier runs before coordinate
calls, with its hash and outcome in a distinct pre-call manifest;
build and post-call manifests use distinct names. The Rust producer and
verifier algorithms are unchanged. Run the second panel once in a new
empty directory, retain every raw receipt and censor, and do not
replace the first attempt's evidence or use its timing for a new
performance claim. A source or cap change after the second attempt
requires another labelled attempt.

## 1. Question and prior boundary

For nonsingular `E/Fp: y²=x³−3x+40`, a coordinate target `R=(r,s)`
with `s²=r³−3r+40`, and a
dyadic Dickson root base of degree `B`, can a **global quartic matrix
system** find a signed four-distinct-column relation or certify a miss
in complete per-target work `B^o(1)`? Evaluation at a supplied section
is cheap; finding or ruling out its three parameters is the missing
step. The study must count every unsuccessful coordinate query.

The [prime-field IC study](../m61_p25_ic_20261129/REPORT.md) §2, §4 M4
already prices the `r^(2/5)` balance and observes `O(log B)` checking
of a supplied x-quartic without a search oracle. The
[root-spectrum quartic lead](../m61_root_spectrum_20261203/QUARTIC_LEAD.md)
derives the `L(5O)` conic section and exact x-coordinate condition.
[PR #6724's report](../m61_dickson_quartic_solver_20261203/REPORT.md)
closes **unshared raw expanded x-remainder materialization** at
`Ω(B)` writes per query, while leaving compact circuits open. The
[S5 transfer report](../pplus_s5_dickson_transfer_20261203/REPORT.md)
closes separated coefficient lifting and gatewise four-child packing,
not a global pre-interface rewrite. The
[invariant-norm report](../pplus_s5_invariant_norm_20261203/REPORT.md)
bounds explicit unordered pair state, not this circuit.

Primary sources reviewed: [Semaev 2004](https://eprint.iacr.org/2004/031.pdf)
defines summation-polynomial/resultant relations and leaves the bounded
system solve conditional; [Petit–Kosters–Messeng 2016](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf)
§§3 and 5 already study low-degree composed prime-field factor bases
and prices relation solving; [Bhargava–Zieve](https://websites.umich.edu/~zieve/papers/manjul.pdf)
gives classical Dickson root/composition structure.
[Faugère–Gaudry–Huot–Renault](https://citeseerx.ist.psu.edu/document?doi=f9e44d0863407d01137386b10ef130caef6e4c74&repid=rep1&type=pdf)
§§2.2–2.3 already discusses y-coordinate projection for IC. [Diem 2011](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/59B877810708C90F6287972486A5BF0C/S0010437X10005075a.pdf/div-class-title-on-the-discrete-logarithm-problem-in-elliptic-curves-div.pdf)
and [Amadori–Pintore–Sala 2017](https://eprint.iacr.org/2017/609.pdf)
do not supply a charged search/miss bound for this toy condition. The
research-KB MCP/CLI is unavailable in this sparse runtime. No novelty
or literature-absence conclusion follows.

## 2. Candidate, necessary guards, and exactness controls

Define `f(x)=x³−3x+40`, `D1(z)=z`, `D_{2n}(z)=D_n(z)²−2`, and the conic
section through `−R`

`F(x,y)=a x²+(b+y)x+c+v y`, `c=s(r+v)−a r²−b r`.

The parent quartic lead derives that this normalized `xy` chart covers every
five-point section formed by four distinct nonidentity base points and
`−R`: a section with zero `xy` coefficient lies in `L(4O)` and cannot
have those five zeros. A point with `y=0` is nonidentity and can occur
once; its positive and negative lifts coincide. Retain the distinct-point
and distinct-column premises when interpreting an algebraic inconsistency
as a miss.

Let `J(y)=Res_x(f(x)−y²,F(x,y))`; its leading y coefficient is
identically one, so division by the known factor `y+s` gives a monic
degree-four `H(y)=J(y)/(y+s)`. Verify both facts independently. Work in
`A=Fp[y]/H`, with `M_y` the multiplication-by-y matrix. For a supplied
triple, compute

`U_B=D_B(M_y²−40 I)`, `V_p=M_y^p−M_y`.

Require prime `p≡7 (mod 12)`, `p∉{7,19}` (the singular members of this
prime class), and `D_B(r)≠0` for the target; the listed main-panel targets meet
this contract, and a target inside the base needs a separate branch.
`V_p=0` is the split-squarefree check for `H`. For `p≡7 (mod 12)`,
`3` is nonsquare and the exact composition identity
`D_B(y²−40)=D_3(D_B(x))` on E40 makes the base-y predicate equivalent
to `D_B(x)=0` for each **rational** section point. A rational y root
can also arise from a nonrational x fibre with multiplicity; the
split-squarefree check must reject such cases. On dyadic roots,
`D_3` permutes the base because `gcd(3,4B)=1`; distinct base
x-columns therefore have distinct `y²−40` values.

**The two matrix equations alone are insufficient.** Four different y
roots can include `P` and `−P` from one x-column. To recover the x map,
choose `k` with `3k≡1 (mod 4B)`. The Dickson root representation
`x=z+z^{-1}`, `z^{4B}=1`, gives
`D_k(D_3(x))=x` for every `D_B` root. Thus evaluate the **compact**
quotient element `X=D_k(M_y²−40I)` and its multiplication matrix
`M_X`, and require the discriminant of `det(TI−M_X)` to be nonzero.
For a split `H`, this is the distinct-x-column guard; it uses
`O(log B)` fixed-width quotient multiplications without an inverse.

There is also a constant-degree **early guard**. Write
`H(y)=A(y²)+y C(y²)`, with `A(t)=t²+h2 t+h0`, `C(t)=h3 t+h1`, and define
`G=Res_t(A,C)=h1²−h1 h2 h3+h0 h3²`.
For the four roots `y_i`, this also equals
`−∏_{i<j}(y_i+y_j)`.
Under `U=V=0` and the stated prime/target contracts, `G=0` exactly
when two distinct rational y roots are opposites, hence their recovered
x-columns coincide. A common root `t=0` would give `h0=h1=0` and a
repeated zero root of `H`, contrary to `V=0`; a nonsquare common `t`
would make `H` nonsplit. Evaluate `G` in five Fp multiplications and
two additions/subtractions, but still run the independently computed
`X` discriminant and point replay. This guard cheaply rejects a
supplied triple; it does not find triples or certify a coordinate miss.

An even shorter section-side check is
`A_sec(−v)=a v²−b v+c=(r+v)(a(v−r)+s−b)` for
`A_sec(x)=a x²+b x+c`. A distinct opposite-ordinate pair in the
same x-column forces `x=−v` by subtracting its two section equations,
so it forces `A_sec(−v)=0`. Conversely, when this value is zero,
`F=(x+v)(a x+b−a v+y)` has a vertical component. Its two fibre
ordinates must survive in split-squarefree `H`: if they are nonrational,
`V` fails; if they coincide at `y=0`, the resultant has a repeated zero
root after the target root is removed, so `V` fails; if one equals the
removed `−s`, `U` would force the target x into the base. Thus, under
the full `U=V=0` and target-outside-base contracts, `A_sec(−v)=0`
is equivalent to `G=0` and the x-discriminant vanishing. Evaluate it
as `v(a v−b)+c` in two Fp multiplications and two additions/subtractions.
The factor `r+v=0` is itself impossible under `U=0` and
`D_B(r)≠0`: the vertical target fibre leaves `y=s` in `H`, failing
`U`. Thus the equivalent **bilinear guard** on a valid matrix solution
is `s−b+a(v−r)≠0`, evaluated with one Fp multiplication.
Consequently the supplied-section conditions `U=V=0` and this one
inequality characterize four distinct rational Dickson-base points
whose sum is `R` under the stated contracts. The verifier must still
independently reconstruct and replay them. This is a supplied-section
test only, not a parameter-search method.

As an independent x-recovery check, put `d=y+b`, `e=c+v y` and use
the x-pseudo-remainder identity (valid also when `a=0`)

`a²(f(x)−y²)−(a x−d)F(x,y)=L(y)x+K(y)`, where
`L=d²−a e−3a²` and `K=a²(40−y²)+d e`.

When `gcd(L,H)=1`, its `X_sub=−K L^{-1} mod H` must equal the
Dickson-recovered `X`. Under `U=V=0` and the target-outside-base
contract, `L` is invertible: if `L(y0)=0` at an `H` root,
the resultant relation also forces `K(y0)=0`. The cubic and section
then have at least two common x roots (or the section is identically
zero there when `a=0`), so `J` has a repeated `y0` root. Since `V=0`
makes `H` squarefree, this can only be the removed root `y0=−s`.
There `U=0` would imply `D_3(D_B(r))=0`; nonsquare `3` forces
`D_B(r)=0`, contrary to the contract. The producer must still check
the gcd explicitly, and the separate verifier tests the implication
on all fixed controls; do not treat a failed inverse as an empty query.
A failed inverse, singular/repeated `H`, or a candidate
whose four recovered points do not lie on E40, satisfy `F`, have
distinct x, lie in the Dickson base, and sum to `R` is rejected as a
witness. Such rejection is not automatically a certified coordinate
miss: the search must enumerate or exclude every admissible triple.

Freeze these independent geometry controls before any solver run:

| Control | Exact input | Required outcome |
| --- | --- | --- |
| planted p8191/B8 | `R=(5653,7768)`, `(a,b,c,v)=(1557,1926,6294,7501)`, `H=y⁴−2608y³+2931y²−367y+3182` | `U=V=0`, `G=2121`, `A_sec(−v)=2301`, `k=11`, Dickson and subresultant x maps agree, x-discriminant `388`, four distinct columns and point-sum replay |
| duplicate-column p8191/B8 | `R=(7334,6051)`, `(a,b,c,v)=(4646,3550,1934,6154)`, `H=y⁴−1898y³+1234y²−732y+2371` | `U=V=0`, `G=A_sec(−v)=0`, x-discriminant `0`; x sequence `(1594,2037,1294,2037)`; exact distinct-four-column truth is absent |
| nonrational fibre p8191/B8 | `R=(5653,7768)`, section `(a,b,c,v)=(1,7871,877,976)` at `y=1614` | raw resultant vanishes through a quadratic x pair, but its y root is repeated; reject via split-squarefree check, never count it as a witness |
| noninvertible subresultant p8191/B8 | `R=(5653,7768)`, `(a,b,c,v)=(1,945,5296,16)`, `H=y⁴+3211y³−741y²+2126y+3170` | `H` splits with roots `{202,423,1819,2536}` but `gcd(L,H)=y−423`; refuse x-map inversion. This section meets `y=−s` at another point and need not satisfy `U=0` |
| prime-class counterexample p47/B4 | `u=44`, `y=15` or `32`; rational x preimages `9,18,20` have D4 values `35,0,12` | y-only base test overaccepts x=9 and 20; refuse the `p≡7 (mod 12)` shortcut outside its domain |
| zero-ordinate planted p31/B8 | `R=(14,13)`, `(a,b,c,v)=(12,2,29,2)`, `H=y⁴+6y³+12y²−8y` | split squarefree roots `{0,6,7,12}`, `U=V=0`, `G=20`, `A_sec(−v)=11`, distinct x and point-sum replay; a direct `Res(H(y),H(−y))` vanishes because `y=0` and would wrongly reject it |
| zero-ordinate duplicate p31/B8 | `R=(25,11)`, `(a,b,c,v)=(26,5,23,20)`, `H=y⁴−7y³−5y²+4y` | split squarefree roots `{0,6,7,25}`, `U=V=0`, `G=A_sec(−v)=0`, duplicate x rejected; direct opposite-polynomial resultant vanishes here too |
| guard-filtered miss p31/B8 | coordinate target `R=(13,11)` | exhaustive toy truth has no four-distinct-column relation; separately enumerate all `31³` section triples to check the exploratory count of five `U=V=0` triples, all rejected by `G=0` and the independent x-discriminant. This is a fixed small control, not the asymptotic search arm |

The p8191/B8 duplicate-column target is a **new absent-target control**
in addition to the inherited panel. Re-evaluate all listed coordinates
and polynomial/divisibility facts in an independent Rust checker;
retained scratch calculations are not its oracle.

## 3. Fixed coordinate panel and schedule

Reuse the exact 13 public `(p,B,R)` cells, sorted root columns and
signed distinct-column truth sets in the
[parent protocol](../m61_dickson_quartic_solver_20261203/PROTOCOL.md)
§2. For clarity: p367/B4 has planted `(26,350)` and absent `(4,183)`;
p8191/B4 absent `(0,2791)`, B8 planted `(6414,4782)`, absent
`(0,2791)`, legacy planted `(5653,7768)`, B16 planted `(8109,7732)`
and absent `(1,1857)`; p131071/B4 absent `(0,49533)`, B8 planted
`(108224,47405)` and absent `(0,49533)`, B16 planted `(127649,31352)`
and absent `(0,49533)`. The B4 p8191/p131071 cells are geometric
refusals with fewer than four rational x-columns. All target inputs
are coordinates only; no planted leaves, scalar or answer flag reaches
the producer. The additional duplicate-column target is checked by
the independent truth enumerator and by the supplied-triple guard.

The producer must first pass all eight fixed geometry controls above.
Keep the p31/B8 guard-filtered miss as a separate exhaustive developer
control with its own operation count. It is not one of the inherited
13 coordinate panel cells or evidence for a subpolynomial search.
Then run p367/B4 planted+miss, the p8191/B4 and p131071/B4 geometric
refusals, p8191 and p131071 B8 planted+miss and
the p8191 legacy control. Run a prime's B16 **search** pair only if
both of that prime's B8 planted/miss cells complete and pass independent
replay within the cap. Otherwise retain B16 circuit-construction and
given-triple diagnostics and label its search cells preregistered
censors. Do not erase or relabel any failed search.

### Separate selected-field bridge

On `p=2^61−1`, `B=4096`, fix `N=2305843009662956113` from the prior E40
census and the norm-one torus seed `a0=4`,
`g=((a0²−1)/(a0²+1),2a0/(a0²+1))` in `Fp[i]/(i²+1)`,
`z=g^(2^47)=(1956871666301528361,1817534817091370585)`.
Independently require order `4B=16384`, exactly `4096` distinct Dickson
roots, `2031` rational x-columns, and no zero-ordinate column. Fix the
first four sorted canonical points `(x,min(y,p−y))`:

`(842095219061443,487383198153964255)`,
`(951067144996755,690846449868707306)`,
`(2895607918236197,146346831070724671)`,
`(4356267752523923,1015528253174638712)`.

Their fixed target is
`R=(1828457499931826038,1239401429278660386)`; the supplied section
has `(a,b,c,v)=(1902134277519223836,1615373725029876117,1649224170353772160,1058914580577802415)`.
The expected monic `H` coefficient vector, low to high, is
`[2031157834278842530,589479623367389202,1387864677060207328,2271581286159352958,1]`.
The independent native control must recompute the torus/base census,
curve equations, target group sum, determinant resultant, `H` roots,
`U=V=0`, Dickson inverse `k=10923`, `T=250399504100672884`,
`G=190041972999836783`, and x-discriminant `427141883309276191`;
count its field work and refuse every mismatch. These are pre-run
expected values from exploratory scratch, not inputs to the 13-cell
coordinate search. The existing `f4_fp` requires `p<2^32`, so this
bridge checks only a **supplied section** on M61 and provides no M61
parameter search or certified coordinate miss.

Use an external per-process virtual-memory cap of 2 GiB and wall caps
of 120 seconds for B4/B8, 180 seconds for B16. Record host CPU,
thread count, Rust/compiler version, process wall, CPU and peak RSS.
Every incomplete Gröbner result, timeout, allocation refusal, unknown
solution count, or unproved empty variety is **censored**. Only an
exact geometric `columns<4` check, a complete algebraic
inconsistency certificate, or certified exhaustive parameter
extraction followed by rejection of every candidate may be called a
miss by the producer; the
independent enumerator checks every reported witness and empty toy
truth set. The separate verifier must reject a one-field witness,
target, guard or verdict mutation.

## 4. Native arms, counters, and reproducibility

Build one Rust producer and a separate Rust verifier, committing both
and their source hashes **before** any new scientific panel run. Derive
the producer's `J` from the resultant formula; the verifier computes
the determinant of multiplication by `F` in the cubic quotient
`Fp[y][x]/(x³−3x+40−y²)` as an independent polynomial route. The
given-triple arm evaluates `H,U,V,G,X` and the x-discriminant by
fixed-width quotient arithmetic, counting Fp additions,
multiplications, inversions and exponentiation steps, including failed
split/guard tests. The separate verifier reconstructs the subresultant
map `−K/L` where defined, checks equality to the Dickson x map,
reconstructs four curve points and their sum. Give every geometric and
algebraic rejection a reason.

For complete witness extraction from a split quartic, the native arm
tries deterministic shifts `c=0..min(p,64)−1` on each nontrivial factor:
first `gcd(F,y+c)`, then
`gcd(F,(y+c)^((p−1)/2)−1)` and recursive splitting. If those shifts
do not split it, scan `y=0..p−1` exhaustively and charge every test.
Record split attempts and fallback tests separately. This fixed stream
has no uniform-shift expected-time guarantee, and the complete
implementation has an `O(p)` worst-case witness path. A future
independently seeded uniform-shift arm would be a separate attempt,
with its own seed manifest and cap/censor accounting.

The search arm uses a **lifted straight-line Dickson circuit** rather
than expanding `D_B(y²−40) mod H` into three-parameter polynomials.
Represent each four-coefficient quotient state separately, introduce
variables for intermediate dyadic states, add the exact quartic
reduction equations for each squaring, and constrain the final state
to zero. Eliminating those state variables recovers exactly the four
expanded remainder equations: this is a definitional extension, not an
algebraically easier solution set. Count all variables, equations, input monomials, parameter
degree, construction Fp operations and memory. Use the repository's
native `f4_fp` with the same Grevlex and degree-cap conventions as the
parent, recording all F4 phase counters and marking unmetered phases.
Do **not** silently substitute a scalar solution or an expanded
degree-`2B` y-polynomial. The split and distinct-x conditions can be
checked numerically on complete candidate sets; if the solver cannot
certify complete candidate extraction, an all-rejected set is censored
rather than a miss. An optional symbolic guard must be separately
counted and cannot be used to reinterpret a timed-out search.

Keep fixed-root/base setup reusable once per `(p,B)`; charge every
coordinate search, split check, guard, witness recovery, all rejected
candidates and absent-query work. The exact 2+2 control and parent
expanded x-quartic receipts are comparators on matched cells. The
previous exploratory explicit y-chart screen gave 1,010 raw remainder
terms versus x's 25 on p367/B4 and 10,286 versus 351 on the p8191/B8
legacy cell. Those finite screens motivate the lifted circuit; they
are **not** an asymptotic law or a complete solver-cost comparison.

Source order: commit this protocol; commit producer and independent
verifier; freeze source hashes, fixtures, controls and caps; run each
scientific panel once into a new empty evidence directory; retain raw
TSV/JSON, stdout/stderr, process exits and resource receipts; run full
independent replay and mutation. Source or cap changes after a run
create a labelled new attempt and preserve the earlier evidence.

## 5. Cost and decision gate

For a root base with `L≈B/2` rational x-columns and full group order
`N`, the uniform-sum model gives `λ≈16 binom(L,4)/N` tuples per residual
and `T≈12N/B³` coordinate queries for `L` relations with full witness
extraction. A cold single-target ECDLP ledger must add root/base setup,
all successful and failed searches, witness work, rank/sparse linear
algebra `Õ(L²)` and arbitrary-target descent (roughly `1/λ` more
queries when `λ≪1`). Seven E40 torsion offsets, if used, need seven
charged decisions or a demonstrated shared circuit. The toy panel
measures none of relation yield, rank, final DLP or matched rho.

At fixed `B≈r^(1/5)`, complete query cost `C(B)=B^α` changes the
relation exponent to `(2+α)/5`. Reoptimizing a valid `0≤α<3` law
gives `2/(5−α)` when balanced against `B²` linear algebra. The
requested `2/5+o(1)` needs `α=o(1)` in both, plus setup/descent within
the same bound. Finite doubling ratios alone are diagnostics. An
`O(log B+log p)` **given-triple** evaluator does not pass the gate;
the search must return a witness **or a certified miss**, including
split/distinct-x filtering, in `B^o(1)` work, with a source-derived
recurrence and no cross-target amortization. If this gate fails or
times out, document the exact representation, phase and control that
failed. It closes only that implemented circuit/search class.
