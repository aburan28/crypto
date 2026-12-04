# Frozen test plan: coordinate-input Dickson quartic solver

Date: 2026-12-03 UTC. Parent PR #6717 is merged; draft PR #6724
targets `main`.
Public E40-family toy curves only. This protocol precedes native solver
execution. No PCC ID, ECDLP speedup, or asymptotic solver claim is proposed.

## 1. Question and prior boundary

For `E/F_p: y²=x³−3x+40`, a target `R=(r,s)` with `x(R)` outside the
root base, and Dickson degree `B=2^t`, the parent
[`QUARTIC_LEAD.md`](../m61_root_spectrum_20261203/QUARTIC_LEAD.md)
constructs the monic quartic `Q_{R,a,b,v}(x)` from three parameters. Four
distinct rational base points sum to `R` exactly when an admissible
`(a,b,v)∈F_p³` satisfies all four coefficients of
`D_B(x) mod Q_{R,a,b,v}(x)=0`; witness roots and ordinates are then
recovered and replayed. Checking a **given** `Q` by repeated Dickson
squaring takes `O(log B)` operations in a quartic quotient. This study asks
what it costs to **find** a solution or certify an empty coordinate query.

Prior repository evidence checked: the selected [E40 m=4
report](../m61_p25_ic_20261129/REPORT.md) §4 M4 already records the
cheap given-quartic test and uncharged search; [PR #6717's
report](../m61_root_spectrum_20261203/REPORT.md) supplies the exact toy
control and selected root-spectrum limits; the [explicit invariant
study](../pplus_s5_invariant_norm_20261203/REPORT.md) closes only
explicit quadratic pair state. The repository's
[`f4_fp`](../../src/cryptanalysis/f4_fp.rs) is an existing native
Grevlex solver; [`five_leads_mixed_f4.rs`](../../src/bin/five_leads_mixed_f4.rs)
shows its `solve` API. The [PKM Gröbner speedup
report](../pkm_groebner_speedup_20261126/REPORT.md) is a different
low-degree isogeny-base workload, not this three-parameter system.
Primary sources: [Semaev 2004](https://eprint.iacr.org/2004/031.pdf),
[Petit–Kosters–Messeng 2016](https://www.iacr.org/archive/pkc2016/96140156/96140156.pdf)
§3.3, and Faugère's 1999 F4 paper. The research-KB MCP tools are absent
in this runtime and `scripts/research-kb status` exits 127 in the sparse
checkout. No novelty or literature-absence claim follows.

## 2. Fixed geometry and input manifest

Set `f(x)=x³−3x+40 mod p`, `D_1=x`, `D_{2n}=D_n²−2`.
Enumerate **all** roots of `D_B` in `F_p`, sorted by least nonnegative x.
Keep a factor-base column if `f(x)` is a nonzero square and choose the
smaller root `y≤(p−1)/2`; both signs are available in relations. Require
the exact root count `B`, `4B | p+1`, nonsingularity, and the group-order
checks below. Every target is a public affine coordinate pair on the
curve, nonzero, with x outside the root set. The solver receives only
`p,B,r,s`, the curve constants, and public setup. It must not receive
the planted four points, a scalar, or an answer flag.

| ID | `p` | `B` | Rational columns | `#E(F_p)` | Target `(r,s)` | Expected control |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| `p367_b4_pos` | 367 | 4 | 4 | 399 | (26,350) | planted |
| `p367_b4_miss` | 367 | 4 | 4 | 399 | (4,183) | absent |
| `p8191_b4_miss` | 8191 | 4 | 2 | 8024 | (0,2791) | geometric refusal, fewer than four columns |
| `p8191_b8_pos` | 8191 | 8 | 5 | 8024 | (6414,4782) | planted |
| `p8191_b8_miss` | 8191 | 8 | 5 | 8024 | (0,2791) | absent |
| `p8191_b8_legacy` | 8191 | 8 | 5 | 8024 | (5653,7768) | parent study's planted control |
| `p8191_b16_pos` | 8191 | 16 | 9 | 8024 | (8109,7732) | planted |
| `p8191_b16_miss` | 8191 | 16 | 9 | 8024 | (1,1857) | absent |
| `p131071_b4_miss` | 131071 | 4 | 3 | 131017 | (0,49533) | geometric refusal, fewer than four columns |
| `p131071_b8_pos` | 131071 | 8 | 4 | 131017 | (108224,47405) | planted |
| `p131071_b8_miss` | 131071 | 8 | 4 | 131017 | (0,49533) | absent |
| `p131071_b16_pos` | 131071 | 16 | 8 | 131017 | (127649,31352) | planted |
| `p131071_b16_miss` | 131071 | 16 | 8 | 131017 | (0,49533) | absent |

These inputs were selected by an exact scratch **group-law truth
enumeration before any native solver run**. It found, respectively, 16,
0, 0, 80, 80, 80, 1,894, 1,894, 0, 16, 16, 1,120 and 1,120 distinct
four-sum target points over the corresponding bases; the repeated counts
refer to one base, not separate experiments. These are fixture-selection
facts, **not** a held-out relation-yield result. The first positive was
the sum of the first four canonical columns, with sign bits all zero;
the misses were the first canonical affine point with x outside the
root set that was absent from the complete four-sum truth set together
with its negative. The `p8191_b8_legacy` target was fixed by the parent
study. The B=4 cells on p=8191 and p=131071 cannot supply a planted
four-distinct-column control; preserve them as honest setup-level
refusals. The p=367 cell supplies the B=4 planted control but is
selected for all four roots lifting and is excluded from any scaling
fit. p=131071 has odd curve order, like selected E40; p=8191 has even
curve order. The quartic reconstruction itself checks rational y and
does not rely on an odd-order twist shortcut.

## 3. Native producer and independent truth checker

The producer uses the existing `crypto_lib::cryptanalysis::f4_fp` API,
not a new unreviewed F4 implementation:

1. Form `c=s(r+v)−ar²−br` and the four `q_i(a,b,v)` from the parent
   lead. In the symbolic ring `F_p[a,b,v][x]/(Q)`, start at `U=x mod Q`
   and repeat `U←U²−2` for `t` levels. Emit the four coefficient
   polynomials of `D_B mod Q`, **counting all symbolic coefficient
   additions, multiplications, reductions, retained monomials, peak
   support, and maximum parameter degree**. The operation convention is
   fixed: a sparse polynomial product performs one field multiplication
   and one field addition into an initially zero accumulator for *each*
   pair of nonzero input terms, even for a first insertion or a term
   that later cancels. A sparse polynomial sum or difference performs
   one field addition for each term of its right operand (subtraction
   counts as addition); scalar multiplication performs one field
   multiplication per retained input term. Quartic reduction counts the
   same sparse operations for every elimination of a high x-power using
   the monic `Q`, including coefficients that cancel. Constant or
   monomial construction with no modular arithmetic costs zero. Report
   addition and multiplication counts separately, along with the number
   of eliminated x-terms. Count every target separately; only fixed
   root/base setup can be shared across queries.
2. Convert to `f4_fp::Poly` with `normalise`, then run
   `solve(&equations,3,p,&F4Options::new(Ordering::Grevlex,32)
   .with_budget(...))`. Record `Solutions`, `Inconsistent`, or
   `Undetermined`, timeout/resource status, solving degree, maximum rows
   and columns, F4 runs and row-reduction multiplications. The public
   `SolveReport.field_ops` counts **Fp multiplications in row reduction
   only**, excluding row additions. Record full
   process wall, CPU and peak RSS, input conversion, root-selection,
   specialization and final-check phases separately; do not equate
   `field_ops` with complete solver arithmetic.
3. On every returned `(a,b,v)`, reconstruct `Q`, recover its four
   distinct roots and rational ordinates, check all point equations and
   their sum, and record rejected candidates. A complete query must
   either emit an independently replayable witness or return a
   genuinely established miss. `Undetermined`, timeout, allocation
   refusal, a truncated basis used as an unverified miss, or process
   failure is **censored**, never an empty-query result.

The separate verifier has its **own field and group arithmetic**. It
enumerates every four-distinct-column signed sum for each base, checks
all manifest targets, independently evaluates the coefficient equations
for each producer solution, replays the four points and checks that no
reported witness is missing or invalid. For a producer's claimed miss,
the finite truth set must be empty. The verifier must reject a one-field
mutation of a solution, target or verdict. Equality of the producer's
full parameter-solution set with independently derived hyperplane
parameters is desirable; without it, claim only exact decision/witness
on these finite controls, not all-solution extraction.

The frozen producer/verifier interchange is TSV, with one `case` row
`case\tid\tp\tB\ttarget_x\ttarget_y\tverdict\ttimed_out\tsolution_count`
and zero or more `solution` rows
`solution\tid\ta\tb\tv\tq0\tq1\tq2\tq3\tx1\ty1\tx2\ty2\tx3\ty3\tx4\ty4\tvalid`.
Points are sorted by x. `verdict` is `solutions`, `inconsistent`, or
`undetermined`; an invalid candidate (`valid=0`) must be retained and
rejected by the verifier, not silently dropped. A separate JSONL holds
the cost fields and source identity. The verifier checks the exact
manifest and all TSV fields. No result-generating source, fixture,
budget, or verdict rule changes after the native sources are frozen.

## 4. Frozen schedule, caps, and decisions

Run the exact input/identity checks for **every** manifest row and
symbolic expansion for **every non-geometric** row. Precompute Dickson
roots and rational columns once per `(p,B)` and charge the setup,
including root search, square tests, and canonical ordinate recovery.
For each setup, report the number of x-values tested, modular additions,
multiplications and inversions in the root and square-test path, plus
CPU, wall and peak RSS. Modular exponentiation counts its actual square
and multiply steps. The two geometric B=4 refusals stop at the exact
`rational_columns<4` check; record that decision and cost. Any separate
diagnostic expansion on those rows is labelled and excluded from the
query cost.
Run the p=367 B=4 planted/miss pair, then both B=8 planted/miss pairs
plus the legacy planted control. Run the B=16 F4 pair on a given prime
only if that prime's B=8 planted **and** miss both return complete,
verified verdicts within budget. Otherwise still retain the B=16
expansion and mark the two B=16 solver cells `preregistered_censor`.

Use Grevlex, ordinary pair-degree cap `32`, and per-query wall caps of
`120 s` at B=4/8 and `180 s` at B=16; cap process virtual memory at
`2 GiB`. Record the actual host CPU, threads, Rust version, wall,
CPU and max RSS. The F4 deadline and an external process deadline must
both apply. A timeout or cap result retains its partial counters but
does not advance a witness/refusal correctness gate. If a cap prevents
useful progress, revise it only in a **new** protocol and seed namespace;
do not reinterpret this frozen panel.

Source order: commit this protocol; then commit source and an independent
verifier before scientific runs; record source hashes; execute producer
with the fixed manifest; run verifier and mutation test; retain raw
JSONL/TSV, stderr, exit statuses and resource receipts. Any source fix
after a scientific run creates a new, labeled attempt, preserving the
original evidence.

## 5. Full cost interpretation and admission gate

For the selected E40 curve, `N=7r`; an exact full-group four-sum has
mean `λ≈16 binom(L,4)/N` for `L≈B/2` rational x-columns. Collection of
`L` rows needs `T≈L/λ≈12N/B³` coordinate residuals under the uniform
model. If projected acceptance permits any of seven torsion offsets,
the nominal trial count changes but a one-target quartic solver must
charge all seven queries unless it supplies a shared offset circuit.
The cold single-target ledger is factor-base/root setup, `T` calls
including every miss, witness recovery, sparse linear algebra
`Õ(L²)`, and arbitrary-coordinate target descent (about `1/λ` more
queries under the same model). The measured toy curves are controls;
none is a finite matched-rho speed result for E40.

The **explicit expansion plus F4 route** gets a positive structural
admission only with complete planted and absent verdicts, independent
replay, and a miss-inclusive charged query work recurrence. If its
per-query work is `C(B)=B^α`, the relation exponent at `B≈r^(1/5)` is
`(2+α)/5`. A dyadic doubling ratio at least `√2` corresponds to
`α≥1/2` and cannot beat rho asymptotically at this balance; the
`r^(2/5+o(1))` target requires `α=o(1)`. Finite B=8→16 ratios are
diagnostics, not proofs of a recurrence. Input-expansion monomials and
field operations are an unconditional lower bound on this *explicit*
solver's work; row-reduction counts alone are insufficient for a speed
claim. Generic two-plus-two search on the **same toy base and targets**
is the comparator, with table setup, all per-miss probes, witness checks
and actual group additions counted. State any F4 preprocessing or root
arithmetic that remains uncounted, and do not present an incomplete
field-operation sum as a complete cost or matched-rho ratio.

A failed gate closes only this explicit expanded-polynomial F4
implementation and these frozen fixtures. It does not refute a compact
arithmetic-circuit solver, special resultant, or Dickson transfer.

## Pre-run amendment 1: fixed-base threshold and incomplete resource reason

An independent referee checked the cost interpretation after the first
protocol commit and **before any scientific solver run**. The `√2`
doubling threshold above is only the rho comparison at the **fixed**
choice `B≈r^(1/5)`. If the same complete per-query law `C(B)=B^α`
permits reoptimizing `B`, the relation phase is `r/B^(3−α)` and balances
`B²` linear algebra at `B≈r^(1/(5−α))`, giving exponent
`2/(5−α)` for `α<3`. This reoptimized model beats rho when `α<1`;
it still reaches `2/5+o(1)` only when `α=o(1)`. Neither finite fit is
a proof of this law. A candidate must report both the fixed-base and
reoptimized comparison, with setup and descent charged.

`SolveReport` exposes `timed_out`, but does not identify every allocation
refusal in its public fields. A producer may retain an external process
failure or a known admission message, but otherwise reports the precise
reason as unavailable and labels any incomplete `Undetermined` result
**censored**. It must not infer a resource-limit cause from
`timed_out=false`.

## Pre-run amendment 2: geometric identity-check responsibility

The two geometric B=4 producer cells stop after an exact root and
rational-column census proves fewer than four columns; their producer
query cost excludes a subsequent full curve-order scan. The separate
verifier computes and checks the full group order for **all 13** rows,
including those two cells, before accepting any panel result. This
clarifies the `exact input/identity checks` requirement in section 4
without moving work into the early-refusal query. No scientific native
solver cell preceded this amendment.
