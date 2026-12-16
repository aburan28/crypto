# Prime-field cube-root investigation

This is an ongoing investigation of **cold, one-target elliptic-curve DLP over
prime fields**. No practical cube-root algorithm or rho crossover is claimed.
All runs below use public synthetic curves on a shared Linux host, in one
thread, and are development evidence. Source, protocol, manifest, raw data and
independent verifier files are alongside this report.

A separate deterministic prime-field claim and a published critique of its
specified finite costs are summarized in [the deterministic-lead review](DETERMINISTIC_LEAD_REVIEW.md).
That critique does not establish a cube-root crossover for the lead studied
below, and neither claim has been independently verified here.
The [public research status](PUBLIC_RESEARCH_STATUS.md) also records a newer
separate conditional preprint and the scope of a public claim tracker.

An [audit of a lab automorphism proposal](AUTOMORPHISM_RANK_AUDIT.md) found
that its free orbit-sum rows can overlap the pre-existing row space, so their
raw-rank gain is not always the number of rows. Their claimed zero contribution
after folding remains valid under the stated eigenvalue assumptions. This
corrects a relation-counting assertion; it does not establish a speedup.

The lab's later [radical-field and rigidity artifacts](RADICAL_BRIDGE_RECEIPT_AUDIT.md)
provide useful coverage sublemmas. Two hash-matched radical-field files pass
local Lean and axiom checks with cached dependencies. The separate later
rigidity module also passes a local Lean 4.36 build, selected axiom checks and
`leanchecker --fresh`. The full geometric and counting composition remains
open. The separate
[round-cost audit](ROUND_COST_AUDIT.md) identifies the uniform failure and
singular-path cost condition needed for an end-to-end expected-time bound.
The pinned fixed-curve coverage theorem now also has a [local conditional
replay](FIXED_COVERAGE_AUDIT.md); its signature still assumes the geometric
nondegeneracy and factor-base variance hypotheses.

A [later P-256 campaign evidence audit](P256_CAMPAIGN_EVIDENCE_AUDIT.md)
distinguishes its reported planted full-size decompositions from its small-curve
cold runs. Its summary verifier does not independently read the raw receipts,
and the original campaign PR says no data files were committed. Those lab
measurements are separately reported evidence; they are not among the local
synthetic runs described below and do not establish a cube-root threshold.

### Two-target 38-bit base-size and memory sweep

The frozen [protocol](SIX_P38_SWEEP_PROTOCOL.md) tests the permuted complete
solver at p=274877906899 on two new same-point targets with B=80, 120, 160,
180. All eight runs completed within the caps. The independent
[replayer](verify_six_p38_sweep.py) checks every residual, signed witness,
rank transition and scalar, plus all 24 Brent controls; full per-arm records
are in [the summary](six_p38_sweep_summary.json).

At B=180 the two cold times were 3.020 and 3.012 seconds, 0.0576 and 0.0532
times their respective B=80 times. Peak resident memory rose from 76,400 and
76,520 KiB to 876,376 and 877,812 KiB. B=180 remained 123.4 and 126.7 times
slower than same-point negation-folded BSGS. These are exploratory shared-host
toy results, not a growing-family exponent, an optimized-rho comparison, or
a demonstration of the desired decomposition oracle.

An additional [public-parameter check](verify_p38_parameters.py) verifies by
trial division that both the field modulus and the claimed subgroup order are
prime, checks the curve and point equations for all eight headers, and checks
`nG=O`; since G is affine and n is prime, G has exact order n. This does not
rely on enumerating the curve. The [Hasse bound](https://math.mit.edu/classes/18.783/2017/Lecture1.pdf#page=22)
and the exact check `2n>p+1+floor(2√p)` then show that n is the only
positive multiple of n in the allowed interval. Since n divides the curve
order, the full curve order is also n, and each checked target lies in ⟨G⟩.
The existing transcript replayer checks each
reported residual, returned witness, rank transition, and final scalar; it
does not independently prove the absence of a witness for a logged miss or
re-measure the recorded timings. Its reported peak RSS belongs to the whole
process, which runs baseline controls before the candidate. The clocks are
self-reported, and the two targets on one field remain exploratory evidence.
The parent process also recorded wall time for the complete run. In all eight
receipts it exceeds the sum of the candidate and four control intervals;
for B=180 the gaps are approximately `0.648 s` and `0.625 s`
([arithmetic check](audit_p38_timing.py)). Those gaps include work outside
the timed intervals and process overhead; the existing records cannot assign
them uniquely or provide a separately timed full candidate process. Thus the
`3.020 s` and `3.012 s` figures above are timed candidate intervals, not
whole-process elapsed times. The parent timer is a separate recorded clock,
not a fresh independent rerun.
The [provenance audit](P38_PROVENANCE_AUDIT.md) confirms all five entries in
the pre-run manifest match their current files. That manifest does not cover
the subsequent receipts or every verifier dependency; a later hash snapshot
supports future comparison but cannot authenticate the historical run.

The 38-bit benchmark also does not meet the preprint's Theorem 1 size
hypothesis for `m=5,6,7`. Its exact values of `floor(p^(1/m))` are `194`,
`80`, and `43`, respectively, all below the theorem's minimum of `300`
([integer check](check_p38_theorem_size.py)). For m=6 and m=7 the stated
size condition alone requires `p≥300^6` and `p≥300^7`, respectively, in
addition to the theorem's other assumptions. These integer floors are not
performance crossovers or claims that the floors themselves are prime. The
measured toy also uses a different decomposition implementation, so its
timings cannot directly validate or refute the preprint's cost theorem.

An [ideal-probe cost model](SIX_PROBE_MODEL.md) explains why larger bases can
help: charging a Θ(B³) triple table and all queries leads to expected
Θ(B³+p/B²+B²), minimized at B≈p^(1/5) with exponent 3/5. This assumes
independent uniform probes and independent relation rows; real witness
partitions are correlated, so it is neither a measured exponent nor a lower
bound on coordinate-specific methods. The three toy fifth-root scales are
73, 111 and 194, near the larger tested bases.

For a different route that harvests many witnesses per residual, a
[rank calculation and exhaustive toy control](AFFINE_RANK_BARRIER.md) show
that any number of witnesses from one nonzero residual cannot determine the
target log from those linear equations alone, even with mixed signs. With a
fixed coefficient sum, two distinct residuals remain insufficient. A second
mixed-sign batch reaches full rank in the toy; three suitably chosen batches
remove the fixed-sum obstruction. These results do not rule out a fast
multi-witness oracle or use of other information.

The complete solver now also has an [early target-pivot variant](SIX_EARLY_PROTOCOL.md):
it stops once the target log is determined instead of requiring all base logs.
All 40 fresh paired processes and their query prefixes replayed independently.
One of ten targets on each field stopped early, saving 4 and 19 queries;
median candidate/control cold ratios were 1.000 and 0.994, so there is no
meaningful median speedup in this small panel. Median candidate/BSGS ratios
were 70.2 and 72.3. The [replayer and summary](sixearly_summary.json) retain
all runs; this is a correctness-preserving implementation option, not an
exponent change.

For the separate upstream formal lead, a [source-witness audit](FORMAL_WITNESS_FLOOR.md)
now pins the actual fixed-m oracle's proof source and derives an elementary
floor on one displayed sufficient auxiliary bound. That particular witness
cannot itself fit even a relaxed p^(1/6) budget below approximately
4.87×10^16 prime bits. The displayed concrete engine cost bound gives a larger
necessary floor under that same relaxed comparison, and its short-input
branch uses a precomputed decision tree. These are not runtime lower bounds
or complete crossovers: further constants remain existential, and the paper's
coverage and complete pipeline have not been independently verified here.

For statement fidelity, the pinned upstream `Challenge.lean` definitions
match those in `ECDLP/L35_Challenge.lean` textually, and the two theorem
propositions match after whitespace removal. This source comparison does not
verify the proof or the paper's end-to-end argument. The pinned original
`ECDLP.L104_Final` module was then built successfully with Lean 4.35.0 and the
upstream source; the resumed build's [receipt](lean_l104_resume_receipt.json)
and [transcript](lean_l104_resume.log) are retained. Running the upstream
`Solution.lean` printed exactly `propext`, `Classical.choice`, and `Quot.sound`
as its theorem's axioms ([output](lean_solution_axioms.log)). This reproduces
the fixed-m decomposition theorem with downloaded pinned Mathlib cache
artifacts, which were not fresh-checked. It does not validate the paper-only
coverage and end-to-end proof, produce a practical implementation, or resolve
the finite-size crossover.

The theorem measures total encoded input length, including the prefix, rather
than prime bit length alone. For canonical coefficients and coordinates below
`p`, a prefix no longer than a possible output, and fixed `m`, the source's
binary encoding has length `O_m(log p)`; its bound therefore implies
`p^o(1)` for those calls. Arbitrarily long noncanonical inputs or prefixes do
not have that input-size guarantee. The preprint states the same qualification;
this source check does not extract a finite-time constant. The counting statement
also permits its machine and constants to depend on fixed `m`; it does not by
itself justify letting `m` grow with input length.

The installed Lean checker also replayed the final module against its imported
environment successfully ([receipt](lean_module_replay_receipt.json),
[output](lean_module_replay.log)). A distinct `--fresh` replay of the module
and imported constants reached its 180-second limit without a result
([receipt](lean_fresh_receipt.json)). A separate extended run also reached
its 900-second limit without a result
([receipt](lean_fresh_extended_receipt.json)); neither timeout reported a
proof failure.
The successful local narrower replay still trusts the imported environment and uses
the same Lean kernel, so it is not an independent external verification.

The upstream challenge and solution modules subsequently both built under a
resident-memory guard. A different, theorem-targeted `lake comparator` run
reached the solution export but hit its 120-second limit before a statement
comparison or Nanoda verdict ([receipt](lean_comparator_rss_receipt.json),
[log](lean_comparator_rss_2.log)). The run peaked at approximately 6.8 GiB
summed process RSS. This timeout neither rejects the theorem nor independently
verifies it; the successful builds continue to rely on the cached dependencies.

Separately, the pinned upstream commit has a successful
[GitHub CI run](https://github.com/kaarelkaarelson/fast-ecdlp/actions/runs/41396680438).
Its job log reports that Nanoda accepted the exported `subexponentialRate`
solution and the statement comparator passed. This is stronger external
evidence for that fixed-m decomposition statement; it is not our own completed
second-kernel run. The workflow fetches Mathlib cache and checks the version-1
`lean/` project, not the later `v2/lean` project or the full ECDLP proof.
See [the CI audit](UPSTREAM_CI_AUDIT.md) for the job and scope.

The separate version-2 counting claim has a
[source-level statement audit](V2_COUNTING_STATEMENT_AUDIT.md): its input and
decomposition-string definitions match the original challenge text, and its
time parameter is total encoded input length. A resource-guarded sequential
build now locally checked the version-2 counting proof against the challenge
type and reported only `propext`, `Classical.choice`, and `Quot.sound`
([receipt](v2_counting_serial_guard_receipt.json),
[axiom output](v2_counting_serial_guard_21.log)). The check uses cached
dependencies; it is not a fresh-kernel replay of every import or a full ECDLP
proof. A separate comparator run also reports acceptance by Nanoda and Lean's
kernel for the exported counting solution and a match to the challenge type
([details and export provenance](V2_COUNTING_STATEMENT_AUDIT.md)). A separate
[Isogeny Labs receipt](https://github.com/isogeny-labs/workspace/blob/59f228e2ccc3c504c9a12c15c948a5684c00a420/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-source-audit-20261203/LEAN_REBUILD_RECEIPT.md)
reports an independent-clone build of the same pinned source and the three
standard axioms for the counting theorem; the present review has not located
its complete raw build log. Its challenge file contains
an intentionally admitted target; the axiom report above is the evidence
that the checked proof does not depend on that admission. This conclusion
cannot be inferred from the source comparison or the README's matching-example
argument alone. A small
standalone Lean control aborted under its address-space limit before an
axiom report and gives no verdict on the version-2 theorem.
A scoped source scan found only the intentional challenge `sorry` token in
the version-2 module directory, and no direct textual use of the target
outside type references. That scan alone is a source observation, not an axiom
check of the proof or its imported dependencies.
Separately, a guarded local Lean 4.36 artifact now proves the exact flagged
`--verified --jobs=1 --progress=10000 --compare` command dispatch down to the
checker's `compareJsonG` comparison goal, including kernel-checked literal
parsing of `--jobs=1` and `--progress=10000`, with only `propext`,
`Classical.choice` and `Quot.sound`; this closes the earlier formal
command-scope qualification for the observed exit-0 comparison run but does not
widen the result's mathematical scope
([audit and receipts](V2_COUNTING_STATEMENT_AUDIT.md)).

The formal decomposition theorem alone is not the full ECDLP bound. For
arbitrary group structure, the preprint's Section 6 first gives an end-to-end
bound with a cubic linear-algebra term, `p^(3/m+o(1))`; at m=7 that is
`p^(3/7+o(1))`, above cube root. Its stronger `p^(2/m+o(1))` result also
uses the separate sparse-linear-algebra inputs it labels `(W')` or `(W'')`,
along with its paper-only coverage and group arguments. The classical
[Wiedemann paper](https://www.enseignement.polytechnique.fr/informatique/profs/Francois.Morain/Master1/Crypto/projects/Wiedemann86.pdf)
and [Chen et al. preconditioner paper](https://persweb.wabash.edu/facstaff/turnerw/Publications/cekstv-2002.pdf)
support sparse black-box linear algebra in their stated settings, but the
specific reductions and complete costs used by this preprint have not been
independently audited here. Assessing the asymptotic m=7 margin requires
checking those steps as well as the decomposition module.

The exponent comparison uses `p` as the size parameter; it is not a uniform
speedup over a subgroup-order-aware baseline for every choice of `P`. For
every prime `p > 3`, the nonsingular curve `y² = x³ - x` has the point
`P=(0,0)` of order two, so an instance with `Q ∈ ⟨P⟩` has only two possible
answers and a constant-group-operation baseline. Comparing `p^(2/m+o(1))`
with `p^(1/2)` therefore does not prove an instance-by-instance improvement
when the order of `P` is small. This observation does not refute the stated
`p`-based upper bound, and no actual asymptotic running time is inferred from
an upper bound alone.

For a family whose subgroup order satisfies `n = p^(α+o(1))`, comparing the
claimed `m=7` upper-bound exponent `2/7` with the usual square-root scale
`n^(1/2) = p^(α/2+o(1))` gives a strict exponent margin only for `α>4/7`.
Comparing with the subgroup's cube-root scale `n^(1/3)` gives a strict margin
only for `α>6/7`. At equality the unspecified `o(1)` terms decide nothing.
These are comparisons of asymptotic bounds, not lower bounds on actual cost;
for smaller α the displayed p-based upper bound alone cannot certify the
corresponding improvement.

Even that subgroup-size comparison is not always the strongest baseline.
If the factorization `n=∏ℓ_i^e_i` is known, the standard
[Pohlig–Hellman bound](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec09.pdf#page=6)
has group-operation cost `O(b log b + ∑ e_i√ℓ_i)` for `b=log n`, with
factorization and field-operation costs charged separately. Thus, for a family with largest
prime factor `ℓ_max=p^(β+o(1))`, this baseline has exponent at most `β/2`
up to subexponential factors. Comparing *these bounds* gives the claimed
`m=7` exponent a strict margin only if `β>4/7`; equality is inconclusive.
For example, a hypothetical order `n=rs` with both prime factors of size
`p^(1/2+o(1))` has subgroup cube-root scale `p^(1/3+o(1))`, but a
Pohlig–Hellman group-operation bound `p^(1/4+o(1))`, below the preprint's
claimed `p^(2/7+o(1))` bound. This is a conditional comparison, not an
existence claim for such a curve family or a lower bound on actual runtime.

The Chen et al. preprint's introduction and Section 7 describe sparse
preconditioning for inhomogeneous systems over small fields without a binary
search, while its Section 2 states size-based polylogarithmic black-box cost
objectives. The elliptic-curve preprint states a sharper rank-parameterized
input `(W')`; those passages alone do not independently verify its exact
`O(r)` product and `O(rN log² N)` overhead formulation. A size-based
soft-quadratic solver could still suffice for the displayed exponent when the
matrix dimension is `O(p^(1/m))`, but the reduction, success probability,
field-operation costs, and actual hypotheses still require checking. This is
an audit gap, not a counterexample to `(W')`.

The related [Kaltofen–Saunders analysis](https://kaltofen.math.ncsu.edu/bibliography/91/KaSa91.pdf)
does give a rank-sensitive bound for sampling a solution after the rank is
known, with a suitable nonsingular leading block and randomized
preconditioning. Its separate rank-discovery theorem is stated with `O(N)`
matrix applications, rather than `O(r)`, and its success estimate depends on
field size. This explains why that result alone does not establish the exact
all-field, rank-parameterized `(W')` input including setup. In the present
matrix-size regime, a size-based soft-quadratic bound can still be compatible
with the exponent, subject to the other unverified conditions above.

One separate probability sanity check concerns the sampler's omission of the
identity. The paper's described square-root sampling gives every affine point
equal probability: a nonzero square is accepted with either sign equally
likely, and a zero is accepted half the time. For any nontrivial finite group,
the number of generating ordered pairs with neither entry equal to the
identity is at least one third of the number of all generating ordered pairs:
replace an identity entry by the other entry, and each resulting pair has at
most three preimages. Thus conditioning both independent samples to be
nonidentity retains at least one third of the original generating probability,
which is sufficient for the paper's looser factor-of-16 comparison. This is a
check of that sampling factor only, not of its coverage or total success bound.
The [generation-bound audit](GENERATION_BOUND_AUDIT.md) also checks the
transition from the cited totient estimate to the paper's stated denominator,
including invariant factors 1 through 15 where a separate finite argument is
needed. It relies on the classical group-generation count and totient bound;
it does not verify the other round-success events or expected cost.

For the main theorem's different input `(W'')`, the nonsingular-field part
has a closer match in [Kaltofen and Saunders, Section 2](https://kaltofen.math.ncsu.edu/bibliography/91/KaSa91.pdf).
Their Lemma 1 gives failure probability at most `d/q` for a uniformly chosen
projection over a field of size `q`, where `d ≤ f` for an `f`-dimensional
system. Thus the paper's condition `q > 4f²` makes that particular failure
probability less than `1/(4f)`. The same section describes a verified
nonsingular solver with at most `3f` black-box applications and quadratic
field arithmetic. This supports that specific solver input, provided its
matrix is nonsingular; it does not establish the planted matrix's
nonsingularity, account for all lifting and bit costs, or verify the paper's
combined success probability and end-to-end bound.

The pinned upstream toy implementation `impl_b/wied.py` has a separate
zero-right-hand-side edge case even when its matrix is nonsingular. A bounded
[control](variance_solver_contract_control.py) used an identity matrix over
a public finite field: its nonzero-vector case returned and verified, while
the zero-vector case reached the two-second limit. In the source, the zero
sequence makes the retry condition repeat on every iteration. The separate
`impl_a` function returned the correct zero vector on the same input
([receipt and source hashes](variance_solver_contract_control.json)). This
is a toy-implementation finding, not a counterexample to the paper's
mathematical theorem or evidence that this input occurs in a complete run.
An [instrumented two-level lifting control](lifting_contract_control.py)
also starts with a nonzero vector: both implementations receive a zero
residual at the second level, after which `impl_b` reaches its two-second
limit while `impl_a` completes and verifies ([receipt](lifting_contract_control.json)).
This confirms how the toy edge case can arise inside that synthetic lifting
call; it does not establish reachability in the full curve construction.

There is also a distinct proof obligation in the paper's solver inputs.
`(W'')` assumes a nonsingular matrix, while `(W')` is a Las Vegas solver for
a consistent system. Algorithm H'' step (iii) says a singular block is
detected and the round ends, but neither input states a detection
probability, attempt bound or cost for that step. Checking a
returned solution alone cannot prove nonsingularity: a singular zero matrix
with a zero right-hand side has a valid solution. [Wiedemann's paper](https://www.enseignement.polytechnique.fr/informatique/profs/Francois.Morain/Master1/Crypto/projects/Wiedemann86.pdf#page=2)
discusses singular cases separately and states that an inconsistent system
can yield a singularity certificate; the present audit has not checked the
applicable termination, cost and memory guarantees for the preprint's path.
The paper's toy pipeline uses a separate
matrix inversion check, while the sparse solve is tested separately. The
present audit has not established a uniformly terminating, correctly charged
singular-block path for the full stated procedure. A low probability of such a
block alone does not bound expected runtime if its handling can run forever.
This is a gap in the present cost audit, not a proof that the theorem is false.
A [later bounded-detector note](SINGULAR_PATH_REPAIR.md) supplies a
capped-attempt repair with a small control; the preprint states the
detection-and-abort branch but not this capped interface.

The [round-cost audit](ROUND_COST_AUDIT.md) spells out the missing composition:
the paper's conditional success bound `δ = 7 σ_gen/16`, together with a
uniform conditional expected cost `C` for each *entire* round, would give
expected total cost at most `T_setup + 16 C/(7 σ_gen)`. This remains true for
adaptive histories and does not require independent rounds. The paper's
nonsingular solver guarantee alone does not supply the needed cost bound on
singular rounds; no claim about an actual infinite runtime follows.
The same note checks the arithmetic behind the paper's round-success constant
using conditional bounds and exact fractions. This supports the stated
constant only under the paper's preceding probability and solver assumptions;
it is not a proof of those assumptions or of finite total cost.

The cited source provides a more specific partial result for an inconsistent
system: [Wiedemann, Sections II–III](https://www.enseignement.polytechnique.fr/informatique/profs/Francois.Morain/Master1/Crypto/projects/Wiedemann86.pdf#page=2),
states that its deterministic Algorithm 2 can produce a singularity witness
in that case. For an `f × f` matrix with application cost `w`, the stated
cost is `O(f(w + f log f log log f))` field operations, with `2f²` extra
memory locations. For fixed `m` and the paper's sparse `O(mf)` matrix,
this is soft-quadratic field-operation time for this *particular
inconsistent* case, but quadratic extra storage. Section 6 of the elliptic
curve preprint separately claims `p^(1/m+o(1))` space; the cited deterministic
method does not itself establish that space bound. This observation does not
rule out a different linear-space method. A singular system with a consistent
right-hand side is also not covered by this inconsistent-case certificate.
These are source-level statements, not an independent verification of an
integrated implementation, field bit costs, or full algorithm success.

The singular-block path is not merely a hypothetical matrix-interface case.
In the paper's stated multiplicity model, every unshifted row sums to `m`.
On a good model, `f≥6m`, so the sampled range `0≤ν<ν₀`, with `ν₀≥4f²`,
includes `ν=m`. At that value the shifted block annihilates the all-ones
vector. If the round has a prime `ℓ>ν₀` and reaches the large-prime branch,
an ordinary multiplicity row has sum `m≠0 mod ℓ`, so the stated row equation
has no solution modulo `ℓ`. Under the paper's generation and transcript
independence hypotheses, `ν=m` has conditional probability `1/ν₀` after
fixing the model and conditioning on the queried points, oracle answers and
cap decisions, but not on the hidden sampling tags. Given the paper's good-
model coverage and generation hypotheses, completing row collection at that
shift has positive probability, so the case is not just a formal choice of
matrix whenever the large-prime branch exists. The abstract finite-
sum implication is kernel-checked in [row_sum_obstruction.lean](row_sum_obstruction.lean)
([axioms](row_sum_obstruction.log)). A further [Lean check](row_multiplicity_link.lean)
uses the pinned upstream `multRow` definition directly to prove the row-sum
and inconsistency statements, assuming `m≠0` in the coefficient ring
([receipt](row_multiplicity_receipt.json), [axioms](row_multiplicity_0.log)).
Both checks use cached dependencies; the connection to sampled rounds and
their probability remains a separate written argument. This establishes a real
conditional bad-round case, not that the paper's theorem is false: a solver
with an appropriately bounded singular-case outcome could handle it, and the
[bounded-detector note](SINGULAR_PATH_REPAIR.md) supplies such an outcome with
a capped-attempt verified Wiedemann interface and a terminating abstract
control. It does not show that the preprint states that interface, that its
`O(f/ℓ)` solver constant satisfies the finite slack check, or that its full
expected-cost theorem is otherwise complete. The cost of detecting and
terminating the forced singular round is therefore no longer an unbounded
unknown, but it remains a specification and constant-check obligation for the
paper as written. The source now pinned in the note states detection and
round-abort but gives no detection probability or attempt bound. For that probability argument, the pinned upstream
`trans_count_indep`
theorem states that each fixed answer transcript has the same number of tag
preimages under any two history-dependent shifts, assuming the evaluation map
is surjective. The previously checked `round_failure_le` proof explicitly
uses it. Once the model and sample count are fixed, equal nonzero transcript
counts justify uniformity over the initially uniform shifts; this conditions
on observable transcripts, not on the hidden tags. Random oracle coins require
the paper's stated independence assumption. This identifies the formal
dependency, but does not supply the missing singular-path cost.
An [abstract singular-system control](singular_path_control.py) confirmed the
linear-algebra certificate on a synthetic row-sum-seven matrix with seven
distinct entries per row: the sparse toy reached its two-second cap, while the
separate dense helper reported singular ([receipt](singular_path_control.json)).
Distinct entries alone do not establish that this matrix is realizable as a
generic elliptic-curve transcript. An earlier diagonal control was not valid
as such a transcript because its rows repeated one point; its
[receipt](singular_path_control_initial.json) is retained. The general row-sum
implication above does not depend on either artificial matrix.

Even if the `p^(2/7+o(1))` claim and all its dependencies are correct, the
asymptotic statement alone cannot determine a numerical crossover. For any
proposed bound P₀, the cost function `C p^(2/7)` with `C>P₀^(1/21)` has that
asymptotic exponent yet exceeds `p^(1/3)` throughout `p≤P₀`. This elementary
countermodel shows why explicit constants and a valid finite-size error bound
are necessary; it is not a lower bound on the paper's actual algorithm.
More concretely, if a complete analysis established `T(p) ≤ p^(2/7) H(L)`
for `L=Nat.size p`, then `H(L) ≤ 2^((L−1)/21)` would be sufficient to certify
`T(p) ≤ p^(1/3)`, since `p ≥ 2^(L−1)`. Here `H` must include every charged
phase, implementation constant and expected repetition; the present sources
do not give a verified finite `H`, so this inequality is a criterion rather
than a numerical threshold or a lower bound on actual running time.
For a source-level illustration, the [witness audit](FORMAL_WITNESS_FLOOR.md)
now also applies this `1/21` allowance to the particular long-input engine
certificate. It yields a large necessary bit-length condition for using that
certificate within the allowance, not a threshold for the actual algorithm;
the short-input branch has its own separate cost and representation issues.

Two version-2 component modules also built on the same cached dependencies
([receipt](lean_v2_receipt.json), [build log](lean_v2_build.log)). Their
[axiom and statement output](lean_v2_axioms.log) reports the same three standard
axioms for a matrix identity conditional on an invertible block, a unit
criterion conditional on nondivisibility, and a finite-abelian-group generation
bound conditional on a sample-count hypothesis. These checks verify those
specific declarations, not that their hypotheses hold in a complete run or
that the full paper-only probability and cost composition is correct.

One numerical step in the paper's probability accounting can be checked
without a prime table: assuming its per-prime failure bound `2ℓ^(−9)`, the
total is at most `2(2^(−9)+∫₂^∞ x^(−9) dx)=5/1024<0.005`. This supports the
stated `0.995` simultaneous-generation bound once its per-prime hypotheses
hold; it does not verify those hypotheses or independence of other stages.

Two further version-2 modules were reproduced using the same cached
dependencies, in a dependency-ordered build that kept just one Lean module
compiling at a time ([receipt](lean_v2_serial_receipt.json)). The
[statement and axiom output](lean_v2_serial_7.log) reports only the three
standard axioms for `cap_bound`, `runFinal_sound`, and `runFinal_complete`.
The first assumes the oracle accepts at least a specified fraction for every
history and that the number of draws is large enough; the last assumes
pairwise-coprime nonzero moduli and already-valid local solutions. This
checks those conditional probability and final-phase statements, not that
their hypotheses hold or the complete pipeline has the claimed cost. An
initial parallel build was deliberately interrupted after its memory use
became unsuitable for the shared host ([receipt](lean_v2_conditions_receipt.json));
the later serial build completed all eight recorded commands successfully.

The pinned `L114_Main` module also built successfully and its
`round_failure_le` declaration reports only those three standard axioms
([receipt](lean_v2_round_receipt.json), [statement](lean_v2_round_1.log)).
It combines the abstract acceptance, matrix-singularity, and lattice-generation
failure terms under explicit finite-group, modulus, surjectivity, and generation
bound hypotheses. Its acceptance term remains an input, and the statement does
not supply a concrete implementation cost or prove the geometric coverage
required to invoke it. It uses the same non-fresh-checked dependencies.
The later noncomputable abstract `algSpec` supplies the round specification's
row-relation field when accepted oracle outputs are assumed sound; its
`algSpec_row_rel` statement also checks with the same standard axioms
([output](lean_v2_link.log)). This does not establish the oracle's acceptance
rate or an executable solver.

## A stronger control for the anchor lead

The [generic-bound audit](GENERIC_BOUND_AUDIT.md) records why a generic
constant-success cube-root query claim would conflict with Shoup's lower
bound. It also states the random-encoding and random-input conditions: the
bound does not directly apply to a fixed concrete elliptic-curve encoding or
rule out a genuinely representation-specific method.

The earlier anchor factor-base constructor makes each anchor as a known scalar
multiple of G. Retaining those construction scalars and walking the target to
the pair graph avoids re-solving them. On the earlier 20 toy points, the cold
24×24 control took a median 6.94 ms, versus 27.61 ms for the earlier relation
solver; this is noncontemporaneous and exploratory. It beat the weaker Brent
rho median in 19/20 cases, but that rho lacks the negation map.

A stronger same-arithmetic **negation-folded BSGS** control was then tested on
20 fresh points with alternating order. BSGS recovered every point and took a
median 2.09 ms versus 6.98 ms for the known-log pair graph; the latter lost all
20 pairs. An independent integer-arithmetic checker replayed both answers.
BSGS also passed all 108 nonzero logs on the p=101 prime-order control. The
point-addition counters omit scalar setup and do not constitute full cost
accounting. This known-log construction is generic in its group operations and
equality lookups; it does not supply a coordinate-specific cube-root oracle.

## Six-term decomposition at the cube-root base size

For a factor base B≈p^(1/6), six-summand relations with B independent rows
and sparse B² linear algebra fit p^(1/3) only if the charged average
single-witness locator cost is O(B) per query, including misses, under the
stated coverage model. This condition does not itself establish coverage,
rank, or an algorithm. The implemented generic 3+3 locator instead builds
and scans Θ(B³) signed triples. It accepts coordinates and preserves all
collisions, signs and infinity cases. An exhaustive p=101 control matched an
independent Python truth set on all 108 points, including 58 misses.

Batching 1,024 point-addition denominators replaced most individual inversions
with batch inversions. All **192 paired queries** across three fields retained
exactly the same witnesses, misses and probe counts, with every witness
independently replayed. Median batch/original wall ratios were 0.277, 0.258
and 0.252 at B=35, 50 and 80; misses still made 52,360, 156,800 and 657,280
probes respectively. This is a component constant-factor improvement, not a
change in the cubic probe count.

The locator was integrated into a cold one-target solver, including base and
table construction, every failed query, modular elimination and verification.
All six predeclared runs reached full rank and recovered the planted target:

| p approximately | Targets | Rank | IC cold time | Same-point BSGS | Locator probes |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2³¹ | 3 | 36/36 | 1.05–1.45 s | 1.96–2.27 ms | 33.7–47.3 million |
| 2³⁴ | 2 | 51/51 | 3.58–4.05 s | 4.71–5.03 ms | 104.6–113.1 million |
| 2³⁸ | 1 | 81/81 | 24.78 s | 28.51 ms | 613.5 million |

The 38-bit control's median of three same-point Brent rho attempts was
254.73 ms; all 18 rho attempts in the six primary runs verified. Python code
independently recomputed every residual αG+βQ, replayed every signed witness,
recomputed every rank transition and verified every recovered scalar. The
full raw transcript includes misses and query counts. BSGS and Brent are
measured controls, but this is not an isolated host or a strongest-rho run.
The new solver is hundreds of times slower than BSGS here. Nothing from this
panel establishes an asymptotic exponent or a claim about deployed curves.

The subsequent full-cost base sweep and ten-target-per-field holdout found
that B=70 rather than B=35 at 31 bits and B=100 rather than B=50 at 34 bits
reduced median paired cold time to 0.229 and 0.214 of the smaller-base arms.
All 40 holdout processes were independently replayed. These candidates still
cost median 140.5× and 175.5× same-point BSGS, with maximum resident sets of
35,192 and 111,460 KiB. Host-contention outliers remain in the raw data.

Rotating the traversal start using the public residual coordinates was then
tested on a separate 20-target-per-field confirmation. All 80 complete
processes were independently replayed; every matching-prefix success/miss
agreed. Median paired rotated/original probe totals, including misses, were
0.626 and 0.635, below one on all 40 target pairs. Cold-wall ratios were 0.695
and 0.682, below one on 19/20 pairs in each field. The original rank hypothesis
was not confirmed: the median difference in dependent rows was zero in both
fields. Full misses still scan the entire Θ(B³) table; neither result changes
the claimed complexity. Protocols, manifests, raw outputs and independent
verifiers are named `SIX_BASE_*` and `SIX_ROTATION*` in this directory.

A subsequent component test randomized the triple order once using a public
field-and-base seed. On 128 fresh residuals, total permuted/rotated probe
ratios including misses were 0.437 and 0.332; independently replayed witnesses
and all hit/miss decisions agreed. A 20-target held-out **full cold solver**
panel then charged permutation construction and all relation/rank work. It
gave median paired candidate/rotated cold ratios of **0.627** and **0.575**,
with 10/10 candidate wins at each field. Candidate medians were 133.83 ms and
405.93 ms, still 73.45× and 83.93× same-point BSGS in the median paired
comparison. All 40 processes and 120 Brent controls verified independently;
maximum candidate RSS was 36,396 and 114,912 KiB. The primaries are finite,
shared-host constant-factor results; the table and exhaustive misses still
grow cubically in B. See `SIX_PERMUTATION_PROTOCOL.md`,
`SIX_PERMUTED_DLP_PROTOCOL.md`, and their raw and summary receipts.

## Theoretical schedule boundary, and its limits

[Kaarelson v2](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf)
states a fixed-m p^(2/m+o(1)) algorithm: m=6 is an asymptotic cube-root
exponent with a remaining o(1) term, and m=7 supplies a strict exponent margin.
The construction is unrefereed; the paper distinguishes its formalized
decomposition statements from paper-only coverage and end-to-end arguments.

The paper's Section 5 coverage bound has a large explicit constant, independent
of the oracle's hidden cost. For m=7 and κ=4, its stated formulas give
`c'_7=4,831,297,536` and `c_7(4)=1/41,500,529,828,730,765,312`. At
`X=floor(p^(1/7))≥208`, its lower bound on the probability of a good model is
at least `25/52`; these bounds are sufficient guarantees, not estimates or
limits on actual coverage. The paper-only coverage proof has not been
independently verified here.

At the main theorem's stronger `X≥300`, the paper's displayed good-model
draw cap alone is at least about `1.34×10²²`. As detailed in the
[round-cost audit](ROUND_COST_AUDIT.md), a certificate that charges every
permitted draw one unit cannot itself fit a `p^(1/3)` budget when p has at
most 220 bits. The algorithm may stop much earlier: this is a limitation of
that specific cap-only certificate, not a lower bound on actual runtime or a
finite crossover.

Using the classical [Weil character-sum bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v19i3p35/pdf/#page=4), the paper's Lemma F can be sharpened to `12X` for `A≠0` and `12X+2` for `A=0`: putting `s=√p`, the nonnegative identity `11(s²−1)−(X−1)(11s+5)=(s−X)(11s+5)+6(s−1)` gives the first bound, and the at-most-two exceptional pairs give the extra 2.
Chebyshev then bounds the bad-size probability by `48/X` or `48/X+8/X²`, respectively. Combining the latter with the paper's separate energy/Markov bound at `κ=4` and `X≥208` gives the conditional good-model lower bound `2807/5408 ≈ 0.51905`, versus the paper's `25/52 ≈ 0.48077`.
This improves a sufficient constant under the paper's stated hypotheses; the geometric energy argument remains unverified here, and this does not determine an actual probability or a finite runtime threshold.

For the variance step, the independent check is as follows. Let `ℓ(z)=z³+Az+B` and `h(z)=ℓ(z)ℓ(rz)` for a ratio `r` of distinct interval elements. The roots of `ℓ` are simple. If `h` is a constant times a square, its two cubic factors have the same root set, forcing `ℓ(rz)=r³ℓ(z)`; coefficient comparison leaves only `r=-1` when `A≠0`, which the interval excludes, or `r³=1` when `A=0`. The latter case has at most two ordered pairs, as proved below. For every other pair, `h` is nonsquare, and `z h(z)` is nonsquare because its valuation at zero is odd (one when `B≠0`, three when `B=0`). The cited Weil bound applies to degrees 6 and 7; excluding zero costs at most one in the first sum and nothing in the second. Hence each nonexceptional off-diagonal contribution is at most `11√p+1`. Diagonal contributions are at most `p−1` each, and each exceptional contribution is at most `p−1`; summing gives the variance bounds above. This uses the classical Weil theorem as an external input; it is not a new proof of that theorem.

An [exact finite control](coverage_variance_control.py) checked every nonsingular coefficient pair and every integer `1≤X≤floor(sqrt(p))` for `p=101,103,109,127`: 48,380 pairs and 499,802 pair/interval cases, with no bound violations ([results](coverage_variance_control.json)). The largest observed variance divided by `X` was `94/51`; 13,458 selected direct point-count comparisons also agreed. This is finite evidence, not a proof beyond those fields.

One finite component of that proof is the exceptional-ratio pair count for
the `j=0` case. An [independent exhaustive control](coverage_exceptional_pairs.py)
found exactly two such ordered pairs at `X=floor(sqrt(p))` for each of the
1,124 primes up to 20,000 with nontrivial cube roots of unity
([results](coverage_exceptional_pairs.json)); primes without such roots have
none, and smaller intervals are subsets. An independent trial-division count
confirms the number of eligible primes. This supports the paper's at-most-two
claim on the tested range. An independent argument establishes the subclaim
generally: for either nontrivial root ω, any pair (a,b) has
`a²+ab+b²` divisible by p and strictly below 3p; since p≡1 mod 3 and this
quadratic form is 0 or 1 modulo 3, it must equal p. Two pairs for the same ω
have determinant divisible by p and of absolute value less than p, hence are
parallel; equality of their positive quadratic norms forces them equal. There
is therefore at most one pair per root. This does not verify the rest of the
coverage argument.

For the paper's geometric nondegeneracy lemma, a source-level audit found the
character-projection argument consistent with its hypotheses. Its inputs
include the [summation-polynomial zero criterion](https://eprint.iacr.org/2010/177.pdf#page=7)
over an algebraic closure and the [finite-kernel property of nonzero elliptic-curve endomorphisms](https://math.mit.edu/classes/18.783/2013/LectureNotes14.pdf#page=1).
The [PDF overbar audit](PDF_OVERBAR_AUDIT.md) corrects two contrary claims in
an older lab ledger: visual inspection confirms that the pinned paper states
both relevant results over algebraic closures. Text extraction dropped the
overbars, and the ledger's finite-field example does not contradict the
rendered statements. This resolves those specific source-reading objections,
not the complete coverage proof. The audit also identifies other lab notes at
a pinned workspace commit that repeat the same reading; those external records
have not been modified.
In the `A=0` two-element character class, one can check nonvanishing without
assuming that an integer coefficient is nonzero modulo `p`: if
`ψ=[a]+[b]ζ` and `ζ²+ζ+1=0`, then `ψ([a]+[b]ζ²)=[a²−ab+b²]`.
For integer `(a,b)≠(0,0)` this norm is positive, and multiplication by a
nonzero integer is a nonzero endomorphism even in positive characteristic.
Thus `ψ` has finite kernel; this supports the paper's special-case step.
This is a written audit using standard external theorems, not a formal proof
or independent verification of the complete energy and runtime arguments.

The subsequent energy and probability bookkeeping also checks at source
level under those inputs. Even-multiplicity coordinate tuples contribute at
most `(2m−1)!! 4^m X^m`; the other tuples contribute at most
`2·4^m D'_(2m) X^(2m)/(p−1)` on average because the audited nonzero
polynomial has degree at most `D'_(2m)` and each root has at most two relevant
dilations. The generic-tuple exclusion leaves at least half the tuples when
`f≥6m`, and Cauchy–Schwarz gives the paper's stated coverage fraction. Markov
and the variance estimate combine by a union bound; independence is not
needed. This is a source-level reconstruction conditional on the cited
standard theorems and the geometric argument, not a machine-checked proof or
an end-to-end cost analysis.

There is a reproducibility discrepancy in the pinned upstream source at
`d1deb5abe008e981206ed58cbd83012b6afc3740`: the paper's m=2 formula gives
`c_2(1)=1/1,277,952`, agreeing with its rounded example, whereas
`scripts/coverage/semaev/check_cm.py` and its recorded output use a different
formula and report `1/155,648`. For m=7 the two inverse constants differ by
`2,903,424/272,539` (about 10.65). That script therefore does not check the
current paper's displayed constants; this discrepancy alone does not refute
the paper's coverage theorem or its asymptotic order. The integer arithmetic
was independently kernel-checked in [coverage_constants.lean](coverage_constants.lean)
with Lean 4.35.0; the relevant arithmetic declarations depend on no axioms. That arithmetic
check is not a formalization of the coverage theorem.

The script's stated growth envelope nevertheless also holds for the paper's
current constants. In fact, for all m≥2,
`1/c_m(1) ≤ 64 m (64 m)^m`, equivalent to the script's log₂ bound. For m≥4,
the arithmetic–geometric mean inequality gives `(2m−1)!! ≤ m^m`, and
`4^m ≤ m^m`; substituting these into the paper's `c'_m` formula yields the
bound. The m=2 and m=3 cases are checked in `coverage_constants.lean`.
This establishes the displayed **constant-growth inequality** from the
paper's formula; it does not establish the coverage theorem that uses it.

The paper's Table 5 computes **necessary model scales against rho**, not a
complete finite-size cube-root crossover. Its threshold discussion applies an
Anthropic-engine recurrence to an edge network; the fixed-m oracle in its
Theorem 2 uses a different Rudich–Rousseau Lean engine, whose finite-size cost
constants the paper says were not extracted. These models must not be equated.

There is a further [inequality-direction issue](THRESHOLD_INEQUALITY_AUDIT.md)
in the written threshold argument: the paper's equation (3) is an upper bound
on engine cost, while the later discussion cites it for a lower bound. The
former alone cannot establish the latter. The model calculations below remain
checks of their explicit coefficient tests; they are not necessary bounds on
actual runtime, and this observation does not refute the paper's theorem.

For the *specified alternate recurrence* and edge-network upper-bound
constants, an exact-rational coefficient-budget calculation finds:

| Test | First passing level | Necessary bound on log₂ L, L=ceil(log₂ p) |
| --- | ---: | ---: |
| m=5 relation coefficient vs p^(1/2), positive control | 45 | about 6.7554×10¹⁶ |
| m=6 relation coefficient vs p^(1/3) | 48 | about 5.4043×10¹⁷ |
| m=7 relation coefficient vs p^(1/3) | 48 | about 5.4043×10¹⁷ |

Level 47 fails the latter two coefficient inequalities; 48 passes. This is
the threshold of one modeled coefficient test, **not** a sufficient full-cost
crossover, a bound for the actual fixed-m formal engine, or a universal lower
bound on other algorithms. In particular m=6 linear algebra already sits at
the cube-root exponent, and the finite constants and lower-order terms are
not all priced. `threshold.py` gives the earlier lower-bound test and
`recurrence.py` rigorously encloses this particular recurrence; the two
protocols explicitly record the engine distinction and scope.

## Reproduce

Run the independent checks against the stored receipts:

```sh
cd research/prime_cube_threshold_20261207
python3 verify_control.py
python3 verify_bsgs.py
python3 verify_threshold.py
python3 recurrence.py
python3 verify_sixsum.py
python3 verify_sixbatch.py
python3 verify_sixdlp.py
python3 verify_six_base_sweep.py
python3 verify_six_base_holdout.py
python3 verify_sixrotation.py
python3 verify_sixrotation_confirm.py
python3 verify_sixpermutation.py
python3 verify_sixpermuted_dlp.py
```

Each `run_*.py` overwrites its named raw receipts, so archive those files before
rerunning. The Rust sources are standalone generated snapshots; the manifests
hash the binaries, generators and frozen protocol at execution time. The
initial small p=101 rho smoke had two failed attempts, retained in its receipt;
the six primary runs had no failed rho attempts.

The next exponent-moving step is a coordinate-exploiting six-term locator
with total setup and miss cost below the generic triple scan, plus independent
witness, coverage and rank checks. The [pair-spectrum problem](../../problems/prime31-exact-pair-spectrum-query.md)
records existing limited obstructions and the open nonlinear-selector route.
