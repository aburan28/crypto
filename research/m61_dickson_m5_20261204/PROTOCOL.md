# Frozen protocol: five-column Dickson section search

Date: 2026-12-04 UTC. Draft PR #6742. Public toy curves
`E40/Fp: y²=x³−3x+40`, with `p=8191` or `131071`; a separate
supplied-section bridge may use `p=2^61−1`. This protocol precedes the
native producer, verifier and coordinate-search panel. The question is whether
a **complete** coordinate-input five-distinct-column query, including a
certified miss and witness recovery, can cost `Õ(B)` on a Dickson base of
size `L≈B/2`. No PCC ID or ECDLP speed claim is proposed.
Pre-run amendment 1 freezes an explicit repeated-column control below.
No native source, binary, or scientific panel existed at this amendment;
retain the original protocol commit in history.
The m=5 time-`B` cost threshold is already identified in the
[prior prime-field IC study](../fp_ic_p25_20261129/report/REPORT.md)
and the owner-pinned [active goal](../../docs/ACTIVE.md). This study
tests a particular E40 quintic section and native coordinate search;
it does not present that cost balance as a new algorithm.

## 1. Why five points, and the exact query contract

For a dyadic Dickson degree `B`, let `D_1(x)=x` and
`D_{2n}(x)=D_n(x)²−2`. Let `X_B={x∈Fp:D_B(x)=0}`; retain an x-column
when `f(x)=x³−3x+40` has a rational square root, and permit both
ordinates. In the fixed cells below, `D_B` splits with simple roots,
`y=0` is absent, and the target `R=(r,s)` is affine and has `r∉X_B`.
Verify these premises independently before interpreting a result.
The candidate producer must generate roots from a norm-one torus seed,
not scan all `p` x-values. Freeze the Cayley seeds `a=4` at p8191 and
`a=5` at p131071, giving respectively
`g=(2410,6746)` and `(80660,120989)` in `Fp[i]/(i²+1)`.
Independently check `g^(p+1)=1` and `g^((p+1)/2)=−1`; since `p+1` is
a power of two, each has full order. With
`z=g^((p+1)/(4B))`, enumerate
`x_j=z^(2j+1)+z^(−2j−1)` for `0≤j<B`, deduplicate and check every
root. Count torus exponentiation, all `B` roots, rationality tests and
sorting in setup. The verifier may scan `x=0..p−1` independently to
validate the complete truth set, but its `O(p)` validation scan is not
an algorithmic setup shortcut.

A query receives only `(p,B,r,s)`, plus public curve/base parameters.
It returns at least one independently replayed signed five-distinct-column
decomposition, or an exact certificate that none exists. A positive query
may stop after its first checked witness; a miss must complete the search.
It does not receive a scalar, planted leaves,
section parameters, expected answer or truth-set membership. A refusal,
resource limit, unresolved F4 basis, missing field-root extraction or
unreplayed witness is **censored**, never a miss.

The exact section through `−R` has the normalized form

```
F(x,y)=A(x)+(u x+v)y,
A(x)=x³+b x²+c x+d,
d=s(u r+v)−r³−b r²−c r.
```

Its four free parameters are `(b,c,u,v)`. Define the monic quintic

```
Q_{R,b,c,u,v}(x)=[A(x)²−f(x)(u x+v)²]/(x−r).
```

The division is exact from the displayed `d`. The proposed coordinate
system is the five coefficient equations

```
D_B(x) mod Q_{R,b,c,u,v}(x) = 0.                 (1)
```

**Exactness obligation.** On the stated affine target-outside-base domain,
a solution of (1) gives five distinct rational base x-roots. At one of
these roots, `u x+v=0` would force `A(x)=0`, making it a repeated root
of `(x−r)Q`; since `r` is not a base root and `Q|D_B` with `D_B`
squarefree, this cannot occur. Therefore `y=−A(x)/(u x+v)` is rational
at each root. It lies on E40 and the section, and the divisor of `F`
shows the five points sum to `R`. Conversely, for five distinct base
columns summing to affine `R` with `r` outside the base, the six points
including `−R` are the zeros of a nonzero function in `L(6O)`.
The coefficient of `x³` cannot vanish: a member of `L(5O)` cannot have
six distinct zeros. Scaling that coefficient to one yields a unique
normalized section satisfying (1). The native independent checker must
rederive the quintic, all roots, nonzero denominators, point equations,
distinct columns and group sum rather than accept a producer flag.

The identity target `R=O` needs its `L(5O)` branch; a target with
`r∈X_B` is already a signed base point and needs direct lookup.
Neither may be silently declared a miss by (1). A zero-ordinate base
column contributes one point rather than two signs; the fixed panel
has none, but a generalized yield formula must account for it.

## 2. Frozen planted/absent cells and geometric controls

The eight query cells are four paired planted and absent coordinate
inputs. They were selected by exploratory Python enumeration before this
native protocol, and are **expected values**, not native results.
Within each `(p,B)`, the independent Rust verifier must reconstruct
`X_B`, all rational columns, the exact signed five-distinct-column truth
set and the group order from public parameters, without calling producer
helpers. It must verify both expected truth outcomes and the supplied
section control. Query mode must receive only the coordinate target.
Each frozen planted target has exactly one signed five-tuple in the
exhaustive toy truth, and each absent target has zero. These are
expected values to be recomputed natively. The table's
`distinct nonidentity targets` is base-wide support, not the
per-target tuple count.

| `p, B` | `N`, rational `L` | signed five-tuples; distinct nonidentity targets | planted `R=(r,s)` | absent `R=(r,s)` |
| --- | ---: | ---: | --- | --- |
| `8191, 8` | `8024`, `5` | `32`; `32` | `(7706,1806)` | `(0,2791)` |
| `8191, 16` | `8024`, `9` | `4032`; `3488` | `(1283,3333)` | `(1,1857)` |
| `131071, 16` | `131017`, `8` | `1792`; `1792` | `(79498,55590)` | `(0,81538)` |
| `131071, 32` | `131017`, `11` | `14784`; `14370` | `(48707,113968)` | `(0,81538)` |

For supplied-section controls only, reconstruct the first five sorted
rational columns with their canonical `min(y,p−y)` ordinates, sum them,
and solve the six linear section equations including `−R`. Check the
following expected low-to-high quintic coefficients and free parameters,
but do not pass them to the coordinate-query producer:

| `p, B` | `(b,c,d,u,v)` | `Q` low-to-high |
| --- | --- | --- |
| `8191, 8` | `(6050,2776,8012,7992,5988)` | `[6379,7324,5307,2839,4778,1]` |
| `8191, 16` | `(6441,139,4339,962,2815)` | `[3299,2009,5673,1727,6113,1]` |
| `131071, 16` | `(3902,30434,17630,74616,1969)` | `[72722,53001,73984,47287,42713,1]` |
| `131071, 32` | `(123778,16699,91794,37669,126385)` | `[37635,50197,121698,63163,55206,1]` |

Controls must include: an accepted planted section, a one-field section
coefficient corruption rejected by independent quintic/divisibility
recomputation, a repeated-column construction rejected as a five-column
relation, an absent coordinate target, and a target-in-base branch.
The repeated-column p8191/B8 control uses leaves
`(1294,1614),(1294,6577),(1594,284),(2037,1043),(6897,3210)`;
their exact sum is `R=(530,2594)` outside the base. The normalized
section has `(b,c,d,u,v)=(7657,5576,7900,2110,5454)` and
`Q=[6848,7361,5283,4941,3266,1]` low-to-high. The independent
checker must observe `Q(1294)=Q'(1294)=0` and
`D_8 mod Q=[1990,3877,1470,6404,2509]`, and reject it as a
five-distinct-column relation. These numbers are exploratory expected
values, not a coordinate search result. Also test a direct duplicate-x
input list refusal.
The verifier must check at least one planted point sum by an independently
implemented Jacobian law. Record all exact truth-set counts and mutation
reasons. A supplied-section pass never counts as a successful coordinate
search or certified miss.
At protocol freeze, these planted/absent outcomes and sections are
exploratory expected geometry only. A separately source-frozen native
coordinate solver must earn its own complete verdicts.

The control producer writes exactly one header and one data row per
fixed cell in a tab-separated file. Freeze the ordered columns as:

```
schema,id,p,B,r,s,verdict,L,truth_count,tuples_checked,order,seed_a,seed_trials,root_add,root_mul,root_inv,truth_add,truth_mul,truth_inv,truth_group_calls,section_add,section_mul,section_inv,quotient_add,quotient_mul,quotient_inv,b,c,d,u,v,q0,q1,q2,q3,q4,q5,leaves
```

Here `schema=m5-section/v1`, `truth_count` counts signed tuples for
that coordinate target, and `leaves` is five x-sorted `x:y` pairs
separated by commas. On an absent row, the section, quintic and leaves
fields are `-`. The independent verifier parses the fixed header and
recomputes truth and section geometry; producer operation counters are
scope diagnostics, not independently calibrated full F4 work.

## 3. Candidate search, comparator and source freeze

The first **candidate**, not a claimed algorithmic bound, is a global
search of the four-parameter system (1): construct `Q` from coordinates,
compute `D_B mod Q` using the Dickson doubling circuit, then ask the
repository's prime-field F4 solver for `Fp` solutions or an exact empty
variety verdict.
Check each returned section and deduplicate signed five-column
witnesses. A complete empty F4 variety, after independent truth replay,
may certify a toy miss. Record whether the implementation expands all
five remainder polynomials, retains the compact circuit, or introduces
auxiliary states. Do not call `O(log B)` supplied-parameter evaluation
an `O(log B)` search. Exploratory symbolic expansion on one p8191 target
had 467 total input terms at B8 and 8,913 at B16, with no admitted B32
result; these are design warnings, not native measurements or an
asymptotic law. The candidate must meet the **complete** `Õ(B)`
miss-inclusive query gate, not just find planted inputs.
The section coefficient `u` must remain unrestricted: an exploratory
full p8191/B16 tuple scan found 3,204 distinct `u` values among 4,032
tuples, but only 12 tuples with `u` in the 16 Dickson roots. Restricting
`u` to root values is therefore not a complete search. Explicit
pair-sum annihilator/translated-polynomial materialization is also
excluded as an `O(B)` shortcut: exploratory B16/B32/B64 coefficient
sequences were dense. These are pre-run screens, not native solver
measurements or universal lower bounds.

Freeze the exact producer/verifier sources, dependency revisions, build
commands and binary hashes **before** launching the eight-cell search
panel. Use deterministic execution: no randomized solver choices or
fixture search after seeing a result. If randomness is introduced, publish
`isogeny-labs/experiment-seeds/v1` streams and pairing before the run.
Each cell gets one fresh process, a 2 GiB `RLIMIT_AS`, one thread, 120 s
wall cap at B8/B16 and 180 s at B32. Configure F4's internal allocation
admission to `max_pairs=100000`, `max_symbolic_monomials=250000`,
`max_matrix_entries=8000000` before the run; report its first limit
refusal as incomplete. Preserve external allocation, timeout, panic,
solver-incomplete and verifier-rejection receipts. No cap relaxation or
post-outcome source edit is an invisible retry: a changed arm needs a
new protocol/record.

The matched exact **2+3 comparator** precomputes all
`8*binom(L,3)` signed distinct-column triple sums once per `(p,B)` and
indexes them by full curve point. Each coordinate query enumerates all
`4*binom(L,2)` signed pair sums, probes `R−pair` and filters disjoint
five-column witnesses. It must enumerate the full query for a certified
miss, replay each emitted point sum, and deduplicate the
`binom(5,2)=10` pair/triple partitions of a witness. Record both the
first-witness stopping cost and the full-scan diagnostic cost for a
planted target; use the former for the coordinate-query comparison.
For the four bases, expected triple-table sizes
are `80, 672, 448, 1320`; pair-probe counts are `40, 144, 112, 220`.
Count table setup once in cold one-target work, not once per panel query
or zero times. The comparator has `O(B³)` setup and `O(B²)` query work;
it is a correctness/cost reference, not a p^(2/5) method.

Record full field addition/multiplication/inversion counts, group
additions, construction terms and memory, complete F4 work and any partial
row-reduction counters separately, per-query wall/CPU/RSS, all rejected
candidates, witness recovery and independent verification. A partial
F4 `field_ops` value is never substituted for total field work. Use the
same public coordinates and process envelope for the candidate and
comparator. Timing from a non-isolated host is diagnostic only.
If the backend cannot account for its complete F4 preprocessing and
specialization work, a completed toy verdict may be reported as exact,
but its total cost is **unpriced** and cannot pass the `Õ(B)` gate.
Every scientific run needs an open `bench.record/v1` before launch, raw hashes,
a closed censored or completed record, and source-linked run/visual PDF.

## 4. Full cost gate and decision rule

Assuming roughly uniform five-point sums and no zero-ordinate columns,
`lambda_5=32*binom(L,5)/N≈B^5/(120N)` is the expected **tuple count** at
a uniform full-group target. It is not itself the hit probability: the
toy hit probability is the exact distinct-target support divided by `N`,
and any M61 `1−exp(−lambda_5)` conversion is a Poisson heuristic only.
At `B≈N^(1/5)` and `C_5(B)=Õ(B)` complete work per coordinate query,
including misses, about `L/hit_probability` queries give `L` rows
before rank oversampling, and relation work is `Õ(N/B³)=Õ(N^(2/5))`.
The cold single-target ledger is

```
base/root setup + relation queries * complete C_5(B)
+ all witness filtering + measured rank oversampling
+ sparse linear algebra + arbitrary-target descent.
```

Sparse linear algebra needs `Õ(L²)` work only if the actual rows have
sufficient rank; test it, and account for extra rows needed to cover
columns. At M61/B4096, prior root census gives `L=2031`,
`N=2305843009662956113`, `lambda_5=0.0039769369373` and the
Poisson-model first-`L` row count about `511711` coordinate queries,
before rank repair. The analogous descent is about `252` coordinate
queries under that model, each charged `C_5(B)`. These are projections,
not measured M61 searches. A seven-torsion projected-subgroup route must
charge seven target offsets or demonstrate shared evaluation; full-group
acceptance uses `N`, not `r=N/7`.

A complete `C_5(B)=B^alpha`, `0≤alpha≤1`, would balance
`N/B^(4−alpha)` relation work with `B²` sparse linear algebra at
`B≈N^(1/(6−alpha))`, for total exponent `2/(6−alpha)` if setup,
rank and descent fit. `alpha=1` is the requested `2/5`; `alpha=0`
would be `1/3`, but neither is achieved by a section check. Exact
source expansion has an `Omega(B)` output floor, which leaves the
linear m5 target logically possible while precluding a constant-cost
**expanded** input. A concrete solver requires a measured complete
search/miss law, not an input-size estimate.
For the expansion floor, set `gamma=s−r²` and specialize
`(b,c,u,v)=(w,gamma,1,w)`. Then `A=(x+w)(x²+gamma)`, and `Q` has the
repeated root `−w`. If `D_B mod Q=Σ_{i=0}⁴ e_i x^i`, evaluating at
that root gives `Σ_i (−w)^i e_i(w,gamma,1,w)=D_B(w)`. For dyadic
`B<p`, all `B/2+1` coefficients of `D_B(w)` are nonzero, while each
monomial of an expanded `e_i` specializes to at most one power of `w`.
Thus total expanded support is at least `B/2+1`, and some parameter
degree is at least `B−4`. The repeated-root specialization is not a
valid witness, but it is a valid polynomial identity. This does not
bound a compact circuit or its solver.

The primary decision is **pass** only if both planted and absent
coordinate inputs complete at each admitted B, independent truth and
mutation controls pass, and the charged cold cost is consistent with
`Õ(B)` per query across the fixed sizes without hidden setup or
unmetered search phases. A finite doubling ratio cannot establish an
asymptotic law, so even a toy pass remains conditional. Any incomplete
search is censored; a measured growth or resource failure is a precise
failure of that implemented arm, not a general lower bound. Do not mint
`PCC-*`, claim a complete ECDLP algorithm, or compare favorably with
matched rho until a coordinate evaluator has cleared the repository's
full-scalar controls and complete cost gate.
