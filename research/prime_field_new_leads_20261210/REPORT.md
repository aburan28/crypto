# Additional prime-field ECDLP leads: mechanisms, discriminators and kill criteria

**Review date:** 2026-12-10  
**Review base:** branch tracking commit `74a6e077bd`, `origin/main` at `963cd6d3de`, and the explicitly named sibling-repository export.  
**Standing:** source review and experiment design only. No experiment was launched and no scientific claim, solve, proof, or matched-rho result is introduced. Every quoted laboratory result remains `[pcc:unverified]`.  
**Companion:** [LEAD_MAP.svg](LEAD_MAP.svg) is the claim-boundary map; [REPORT.pdf](REPORT.pdf) contains this report and the map.

## 1. Answer and scope

There is still no identified **cold, single-target, low-memory cube-root algorithm** for generic prime-field ECDLP in the reviewed record. Bernstein–Lange gives \(N^{1/3}\) online work only with \(N^{1/3}\) group-specific advice and \(N^{2/3}\) precomputation. Kaarelson's fixed-\(m=6\) construction states \(p^{1/3+o(1)}\) time with \(p^{1/6+o(1)}\) space, not the low-memory objective; its complete ECDLP argument is not supplied by the decomposition formalism alone. These boundaries are assessed in the canonical [December 8 report](../prime_field_lead_assessment_20261208/REPORT.md), not reopened here.

This review asks a narrower question: **which additional mechanisms deserve the next discriminating experiment after `Report_T`/support selectors, six-term coordinate locators and Wronskian sparse-circuit decoding?** The response is an execution ranking, not a claim that a new asymptotic algorithm has been found.

The highest-priority candidates are:

1. split-graph triangular extraction with work shared across all four sign branches;
2. GAG presentation planning, but only if its representation gain survives complete query and setup accounting;
3. isogeny-transported relation production when a special source curve has a genuinely cheaper algebraic solver;
4. automorphism-equivariant PKM systems on special curves, against the automorphism-discounted reference;
5. two elliptic-surface probes: selected generalized-Jacobian sections and, separately, a global height/lattice lifting interface.

A December 9 reconciliation adds a direct decomposition-envelope evaluator as a cross-cutting proposal. It is unrun and should be tested on the split-graph instance rather than opened as another unrelated survey. `[pcc:unverified]`

## 2. Ranking and claim boundaries

| Priority | Mechanism | Evidence now | What would change the assessment | Scope if successful |
|---:|---|---|---|---|
| 1 | Split-graph triangular/FGLM extraction | Exact secant degree reduction and actual toy F4 component data | Share sign-branch elimination and recover roots without coordinate-cube enumeration, with total relation cost below the same-base dense arm | Generic in principle, but only for constructible split-graph bases; cold setup charged |
| 2 | GAG presentation planning | Data-dependent presentation selection has large matrix-cell reductions in a sibling export | Lower **total** relation-production work after representation search, misses, X search, lifting, root recovery and rank are included | Solver/presentation engineering unless query complexity also falls |
| 3 | Isogeny-transported relation production | Exact scalar and relation-yield transport; native costs can differ sharply | A special source solver produces rank-valid relations cheaply enough to pay for map construction/evaluation and target descent | Primarily special curves or reusable isogeny families; not automatically generic |
| 4 | Automorphism-equivariant PKM | Low-degree rational coordinate symmetries at \(j=0,1728\); prior special-\(j\) cost null | A lower-degree decomposition system that wins after the faster automorphism rho reference and all setup are charged | Special-curve only |
| 5a | Selected generalized-Jacobian section | Complete degree-three fiber census; selected-section split frequency is unmeasured | A coordinate-evaluable section with split yield or relation-rank yield above the uniform-fiber reference | Structured relation sampler; no exponent inference from a bias alone |
| 5b | Global elliptic-surface height/lattice lift | Surface relation machinery exists, but no uniform coordinate-only lift into a useful global height system | An explicit surface, sections and specialization whose height relations determine the target scalar modulo \(r\) without enumerating lifts | Conditional family construction; currently an interface obligation, not an algorithm |
| Cross-cutting | Direct decomposition-envelope construction | Exact proposed representation, no execution | Construct roots/witnesses directly below resultant elimination cost on the split-graph fixture | Representation or solver component only until end-to-end accounting |

The ordering reflects the size of the **next information gain**, not present performance. Priorities 4 and 5 are deliberately below the first three because their applicability or input interface is narrower.

## 3. Common acceptance contract

Every experiment below receives a target only through its public curve coordinates. Known-scalar generation is fixture construction and is excluded from the target-dependent interval. Every returned relation is replayed with curve arithmetic, and every completed DLP run checks `[k]G=Q`.

For relation-based candidates, the accounting unit is the complete cold interval

\[
C_{\rm cold}=C_{\rm base}+C_{\rm setup}
 +N_{\rm attempts}(C_{\rm locate}+C_{\rm miss}+C_{\rm witness})
 +C_{\rm rank}+C_{\rm LA}+C_{\rm descent}+C_{\rm recovery}+C_{\rm check}.
\]

Record memory separately. Report relation coverage, independent rank and witness correctness alongside operation counts. Price native work under the repository's `w=0,0.1,1` GAE band and include calibrated field-operation pricing when available. A component comparison uses the same component interval in both arms; unmeasured end-to-end fields stay null.

Common controls are:

- the same curve, factor-base cardinality, target population and frozen seeds;
- an A/A copy of the reference and a planted positive control;
- a support/cardinality-matched random or nongraph base where applicable;
- fresh held-out seeds after tuning;
- all failures, extraction caps, timeouts and memory refusals retained.

For a component protocol, **positive closure** means exact output equality and candidate/reference total cost at most `0.90` on three consecutive development sizes and fresh holdouts, with the lead-specific structural gate also satisfied. **Negative closure** applies only to that protocol and parameter range. **Obstructed** means the mechanism works but setup, memory, misses, extraction or recovery dominates. A failed control makes the cell inconclusive.

No component positive is an ECDLP speed claim. That stronger statement requires the complete cold pipeline, growing-size evidence, the strongest applicable rho reference and independent validation.

## 4. Lead 1 — split-graph triangular/FGLM extraction

### Exact mechanism and current state

For \(E:y^2=f(x)\) over \(F_p\), choose a degree-\(d\) polynomial \(h\) for which

\[
h(T)^2-f(T)=a^2\prod_{v\in V}(T-v)
\]

splits completely with distinct rational roots. The signed graph base consists of \((v,\pm h(v))\). For a finite target \(R=(r,s)\), the secant system uses variables \(x,z,m\) and all four sign branches:

\[
\begin{aligned}
0&=m^2-x-z-r,\\
0&=xz-r^2-rm^2-A-2ms,\\
0&=\epsilon h(x)-m(x-r)+s,\\
0&=\eta h(z)-m(z-r)+s .
\end{aligned}
\]

The exact source theorem gives homogeneous top-ideal degree \(d+1\), versus \(2d+1\) for the dense presentation under its hypotheses. The subsequent study ran actual stock F4. On its complete toy populations, candidate secant degree and matrix width fell relative to the matched secant control, but branch-summed reduced pairs/rows rose relative to the same-base dense arm. The engine did not expose a complete field-operation total, so cost per usable relation remains unknown. The next implementation target named by that study is four-branch elimination sharing and exact triangular factorization. `[pcc:unverified]`

This is not just another generic sparse-FGLM nomination. It is a specific zero-dimensional system with a measured representation effect and a known extraction failure mode.

### Smallest discriminating experiment

1. Start with the frozen F17 fixture and the completed F83/F101/F127 `d=3,4,5` saved systems. Preserve the original 26 capped F127 `d=5` cells as a required extraction test, not as failures to discard.
2. Build a zero-dimensional triangular or rational-univariate representation from the secant ideal. Share common elimination across the four sign branches; deduplicate repeated relations only after exact witness recovery.
3. Compare four arms on identical targets: same-base dense, original four-branch secant, shared-elimination secant, and matched nongraph secant. Add the generic sparse-FGLM arm from `LEAD-MORE-sparse-fglm` when its quotient dimension and shape conditions hold.
4. Recover every \(x,z,m\), sign and group witness. Include doubles, inverse pairs, identity targets, unsatisfiable targets and repeated roots. Verify against the exhaustive group reference.
5. Charge graph construction, rejected graph proposals, shared setup, all branches, misses, basis conversion, root finding, relation deduplication and independent rank. Report quotient dimension and multiplication-matrix sparsity so the mechanism is observable.

**Structural gate:** no coordinate-cube or pair-table enumeration is hidden inside extraction; all saved root sets and witnesses agree exactly; total secant relation cost falls below the same-base dense arm after construction and all four branches are charged.

**Kill criteria for this protocol:** triangularization still requires \(\Theta(|V|^2)\) candidate assignments or an equivalent pair table; shared elimination leaves total candidate cost at least `1.10` times dense on three consecutive sizes; or graph construction/rejected proposals dominate before a growing-size trend appears. A sparse multiplication matrix alone is not enough to keep the lane open if total conversion and recovery remain more expensive.

## 5. Lead 2 — GAG presentation planning as a charged relation compiler

### Exact mechanism and current state

GAG/Holant-style planning changes the polynomial/tensor presentation before elimination. The planner chooses variable groupings, contractions and shared subexpressions using public structural data. The useful possibility is not a new relation distribution; it is a cheaper exact evaluator for the same decomposition predicate and witness set.

The sibling `crypto-autoresearcher:research/gag_presentation_matched_20261031/runs/run-001/export.json` records a `0.110x` monolithic matrix-cell ratio, `0.308x` representation-count ratio, `0.842x` linear-extension time ratio and `0.933x` nonlinear time ratio for the reviewed presentation comparison. These are source-reported development measurements at fixed scope, not cold ECDLP costs or asymptotic exponents. `[pcc:unverified]`

### Smallest discriminating experiment

1. Freeze identical split-graph and Semaev systems, targets and solver backend. Run the monolithic incumbent, the selected GAG presentation and a random-presentation control with matched support.
2. Require a machine-checked semantic bridge in both directions: every candidate solution lifts to the original system and every original witness is representable. Do not infer semantic completeness from a matrix-size reduction.
3. Instrument the full chain: presentation search, tensor/network construction, all X-coordinate candidates, failed searches, lift enumeration, triangular recovery, sign recovery, exact relation checks and independent rank.
4. Measure at least four growing field sizes after the fixed fixture. Separate one-system planning from reused planning and state the number of targets sharing setup.
5. Compare against the best exact native baseline and the strongest available external solver on the same exported systems when the solver-stage comparison is made.

**Structural gate:** identical solution sets and rank, no target-secret or planted-index planner input, and total candidate/reference cost at most `0.90` throughout the pricing band. An exponent discussion additionally needs the presentation-search and witness-recovery growth laws.

**Kill criteria:** the `0.110x` cell reduction disappears after lifting and misses; planning or representation construction overwhelms the solver gain; semantic conversion introduces extra fibers whose enumeration restores the incumbent cost; or only wall-clock constants move while total relation/query complexity is unchanged. In the last case retain the result as engineering, not as a new ECDLP route.

## 6. Lead 3 — isogeny-transported relation production

### Exact mechanism and current state

Let \(\phi:E_s\to E_t\) be an explicit rational isogeny that is an isomorphism on the order-\(r\) subgroups. Then

\[
Q=[k]P \quad\Longleftrightarrow\quad \phi(Q)=[k]\phi(P),
\]

and every source relation transports by additivity. The proposed mechanism is to generate relations where an algebraic factor base or solver is unusually cheap, then transport the target and witnesses to the curve on which the answer is needed. Map construction, kernel certification, evaluation of every base/target/witness point and reverse scalar verification all belong in the cost.

The R7.3 toy study found exact relation-yield transport in 120/120 checks and scalar transport in 120/120 checks. Native endomorphism-mixed walk costs differed across volcano levels, but the endomorphism walk was inferior to plain rho at both levels and iteration counts did not fall. The record explicitly lacks a level-dependent IC oracle. Isogenies preserve DLP difficulty; transport does not create a relation-yield advantage by itself. `[pcc:unverified]`

### Smallest discriminating experiment

Use a public toy isogeny pair for which the source admits a concrete split-graph, PKM or other algebraic base unavailable or expensive on the target. Compare four arms on the same scalar fixtures:

1. source-native generic base;
2. source-native special base;
3. target-native matched-cardinality base;
4. source-special relation production followed by certified transport to the target.

Freeze the map and its kernel certificate before targets. Record map-construction cost, per-point evaluation, relation validity, misses, matrix rank, target descent and final `[k]P=Q` verification on the requested curve. Include a wrong-map and a noninjective-subgroup negative control.

**Structural gate:** transported relations have the same coverage and independent rank as their source originals, while fully charged transported cost is below both applicable native arms across the frozen panel and pricing band.

**Kill criteria:** no source-native algebraic advantage exists; map construction/evaluation consumes that advantage; transport loses independent rank or target coverage; or any claimed benefit needs an undisclosed known-scalar map. A successful special-pair result remains special-curve evidence unless a cheap construction covers a growing target family.

## 7. Lead 4 — automorphism-equivariant PKM, with a vacuity guard

### Exact mechanism

On special curves, automorphisms supply low-degree coordinate symmetries: at \(j=0\), \(\zeta(x,y)=(\zeta_3x,y)\); at \(j=1728\), \(i(x,y)=(-x,iy)\). A PKM or tower presentation can use an automorphism-stable base and symmetric coordinates to reduce the number or degree of decomposition equations.

Two guards are mandatory:

- The condition \(x(P)=x([k]P)\) alone is vacuous on a large odd prime-order subgroup: it implies \([k]P=\pm P\), hence \(k\equiv\pm1\pmod r\). It is not a new relation source.
- Applying an automorphism to a relation multiplies every logarithm coefficient by the same known scalar modulo \(r\). It does **not** create an independent linear relation on the same columns. The only permissible claim is a cheaper algebraic decomposition presentation or a charged column/orbit reduction.

Prior special-\(j\) work recorded smaller S3 support but no complete cost gain after the automorphism-adjusted comparison. This lead is therefore special-curve and lower priority. `[pcc:unverified]`

### Smallest discriminating experiment

Construct the exact automorphism-stable PKM system and a cardinality/orbit-matched nongraph system on the same curve. Compare original Semaev, automorphism-symmetrized PKM and the prior PKM tower at equal group coverage. Check every algebraic solution against the original group relation and count only linearly independent rows. Charge base construction, extra charts, automorphism evaluations, misses and root recovery.

**Structural gate:** a reproducible degree or total-operation reduction survives against the best same-curve algebraic reference and against rho discounted by the same automorphism group.

**Kill criteria:** apparent extra rows are scalar duplicates; symmetry only halves storage while total work is unchanged; the special base has insufficient coverage; or the entire advantage is cancelled by the automorphism rho fold. Failure here closes this equivariant presentation, not every special-curve factor base.

## 8. Lead 5a — selected generalized-Jacobian sections

### Exact mechanism and current state

For a degree-three line bundle with underlying elliptic sum \(T\), the complete punctured fiber contains \(q^2\) effective divisors. A selected rational torsion section chooses one divisor for each torsion class. If that selection is cheap from public coordinates and its support is more often split than the uniform fiber, it could be a structured relation sampler.

The completed S59 census gives fully split fraction approximately \(1/6\) and 2-smooth fraction approximately \(2/3\) on both full-fiber fixtures, with exact formulas and small-field geometric controls. It explicitly leaves the selected-section frequency unmeasured. Those full-fiber frequencies are the reference, not a candidate advantage. `[pcc:unverified]`

### Smallest discriminating experiment

1. Specify the section solely by public curve and torsion data; record its coordinate evaluation cost and check that evaluation does not solve a DLP.
2. On the small exact-control curves, enumerate every class and compare selected-section split type with the complete-fiber distribution.
3. On the two public S59 fixtures, use frozen class samples and compare selected, uniform-fiber and independently randomized sections. Record distinct/double/triple, mixed degree-two and degree-three support categories.
4. For split divisors, recover the three signed points, verify their sum and measure independent relation rank. Charge section setup, evaluation, rejected divisors, witness recovery and linear algebra before considering a larger panel.

**Structural gate:** a preregistered split/rank-yield increase over uniform selection survives held-out classes, and section evaluation plus recovery is cheaper than the incumbent relation sampler.

**Kill criteria:** the selected-section frequency matches the full-fiber reference within the frozen uncertainty; selection depends on hidden scalar information; any support bias comes only from repeated points with no rank benefit; or evaluation costs more than direct divisor sampling. A frequency bias without rank and cost closure is insufficient.

## 9. Lead 5b — global elliptic-surface height/lattice interface

### Exact mechanism and missing bridge

A genuine height/lattice route needs a global surface \(\mathcal E\to B\), global sections \(s_P,s_Q\), and a specialization at a public base point giving the input pair \(P,Q\) on \(E(F_p)\). One would then use height pairings, intersection data or a small lattice to recover a relation between the global sections and reduce it modulo \(r\).

This is not supplied by a finite-field fiber relation. The missing obligations are:

- a uniform surface and section construction from arbitrary public curve coordinates;
- a specialization map compatible with the order-\(r\) subgroup and the unknown target scalar;
- bounds on section heights, lattice dimension and the number of candidate lifts;
- recovery of a modular scalar, not only an integer relation between specially chosen global points;
- complete construction, inversion and verification costs.

The Ulmer lane also has a different reference on its recorded panel: embedding degree four permits MOV/Frey–Rück transfer, so a surface mechanism there must be compared with the pairing/NFS route rather than only square-root rho. `[pcc:unverified]`

### Smallest discriminating step

The next step is a **construction obligation**, not a broad simulation. Exhibit one explicit family with an algorithmic coordinate-to-section lift and a written specialization/scalar compatibility argument. Only then run tiny known-answer examples comparing height-matrix rank and recovered modular scalar with exhaustive truth, using a random-section null and a wrong-specialization control.

**Structural gate:** polynomial-bounded lift data and lattice work, with at most \(r^{o(1)}\) candidate specializations to test for a subexponential route (or a separately stated smaller budget for an exponent target).

**Kill criteria for a proposed family:** no uniform lift exists; specialization does not determine the modular scalar; the number of candidate lifts or height coefficients forces enumeration at the reference cost; or the lattice recovers only a preselected global relation unavailable from the public finite-field input. This does not rule out other surface families.

## 10. Cross-cutting December 9 proposal queue

The following are real proposal artifacts, but they are **unrun** and should not be confused with the evidence-backed mechanisms above. `[pcc:unverified]`

| Existing proposal | Recommended connection | Exact first obstruction |
|---|---|---|
| `LEAD-MORE-sparse-fglm`, border bases, toric sparse resultants | Insert as solver arms in Lead 1, sharing its frozen systems and root checks | Quotient dimension, basis-construction cost and actual multiplication-matrix sparsity |
| Direct decomposition envelope | Construct on the split-graph secant ideal; compare resultant, dual-restricted and direct arms | A generic resultant may simply restate the incumbent elimination, and roots must retain witness labels |
| `LEAD-SMOOTH-split-cubic-coefficients`, dual tangents, higher-order jets | Use as alternative presentations only with exact charts and original-system equivalence | No additional bounded-degree equations or a cheaper witness section may result |
| Compiled decomposition, additive FFT/zeta tables, LSH filters | Consider only after a non-enumerative predicate exists | Setup and table memory can repay generic k-SUM under another name |
| Additive-energy or incidence-guided bases | Compare rank-valid relation yield per fully charged operation | Popular sums can reduce unknown-target coverage or independent rank |
| Holonomic telescoping | Apply to target-parametrized relation counts only if witnesses can be recovered | A recurrence for counts need not produce a decomposition or its signs |
| DRAT/FRAT refutation, Nullstellensatz pruning, MUS reduction | Use for certified misses inside a relation locator | Certificate size and checking can cost as much as exhaustive refutation |
| SAT local search, survey propagation, cube-and-conquer | Solver-engineering arms with exact fallback | Failed tries, restarts and exact verification must remain in the interval |

This reconciliation covers the 15-lead second batch, the 12-lead smoothness batch and the decomposition-envelope proposal on `origin/main`. It does not assert literature-wide novelty or completion of their protocols.

## 11. Deprioritized or separate live follow-ups

- **Zhang–Liu list decoding:** the agreement bound suggests candidate enumeration, and the authors' own talk says the method is not even square-root time. Do not substitute it for a sparse decoder. The paper PDF returned HTTP 403 in this review; the abstract, KB metadata and author statement were used.
- **Tensor ECDL:** retain as an asymptotic/native-kernel follow-up. Every recorded tensor experiment used `root_u=0`; recursive `root_u>0` and complete native-source/native-width cells remain the required test. It is not an additional decomposition-oracle candidate.
- **Class-group/elliptic-unit bridges:** still need a transparent nonlinear coordinate encoding and charged inverse. Existing pairings do not supply it.
- **CROSSMUL and combined extension-field recipes:** these ran and reduced extension-field costs, but their scope and frozen ladder are separate from a generic prime-field algorithm. `[pcc:unverified]`
- **`Report_T`, six-term locators and Wronskian decoding:** remain the canonical top three and are deliberately not displaced by this secondary ranking.

## 12. Recommended execution order

1. **Split-graph extraction first.** It has the clearest exact system, saved inputs, negative/censored cells and a concrete missing implementation. One native triangular/shared-branch experiment can decide whether the observed degree reduction has operational content.
2. **GAG on that same system second.** Reusing inputs distinguishes a genuine presentation compiler from a survey of incompatible fixed benchmarks.
3. **Transport only after a source-native solver win exists.** Otherwise isogeny evaluation is an extra cost with invariant relation yield.
4. **Run the selected-section census as a small independent falsifier.** It answers a precisely missing frequency/rank question without requiring a global lift.
5. **Keep PKM special-curve and global height/lattice work behind explicit structural gates.** Do not fund a large panel before the vacuity, independence and coordinate-lift checks pass.

The first three lanes converge on one useful output: a non-enumerative, coordinate-defined decomposition and witness extractor with misses, setup, rank and recovery charged. That is the relevant advance to test; smaller matrices or cheaper known-scalar arithmetic alone do not answer it.

## 13. Sources checked

### KB receipt and current-record precedence

Sources checked (KB): revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed `2026-11-20T01:04:31Z`; this is stale for December work, so current committed files and named active worktrees take precedence. Queries covered the exact split-graph, GAG, isogeny-transport and list-decoding mechanisms, their negative forms, prime-field applications and adjacent tensor/elliptic-surface records. Accepted source IDs:

- split graph `source:abae5c25dda31ef721a7d9e56490c7c3`;
- GAG planner `source:7957bdffd5730cca471c3b5cc8d42003`;
- isogeny transport `source:6dc4aae8f15ea3520242d94af9fcf8e8`;
- list decoding `source:2d29141bb4e2f53da242afb768f5db85`;
- tensor atlas/native records `source:07e5d98af18cd266c589f5df3951c24a`, `source:f5e44b0774dcda41f6274661180ff7aa`.

### Primary repository records

- `research/prime_factor_base_degree_20261031/SECANT_GRAPH.md` and `parallel_20261031/RESULTS.md`: exact secant system, degree theorem, actual F4 component comparison, extraction caps and next implementation target.
- `crypto-autoresearcher:research/gag_presentation_matched_20261031/runs/run-001/export.json`: fixed-scope GAG presentation comparison.
- `research/isogeny_fibers_20261010/round7/r7_3_conductor_sensitive/RESULTS.md`: transport invariance, primitive-cost differences and missing level-dependent IC arm.
- `research/prime_ic_leads_20261110/README.md`: PKM equation-count filter, multiple-consequence degree growth and translate/endomorphism base obstructions.
- `research/generalized_jacobian_degree_three_census_20261209/RESULTS.md` and `SECTION_SYMMETRY.md`: full-fiber reference counts and open selected-section frequency.
- `research/elliptic_surface_relations_20261208/ULMER.md` and `transfer_cost/`: surface-lane scope and pairing-transfer reference.
- `research/prime_field_moreleads_20261209/`, `research/prime_field_smoothness_leads_20261209/`, `research/decomposition_envelope_20261209/`: December 9 unrun proposal queue and exact closure contracts.
- `research/prime_cube_threshold_20261207/FORMAL_WITNESS_FLOOR.md`, `research/ecdlp-ic-frontier-20261204/GOAL_LOWMEM_CUBEROOT.md`, and `research/prime_field_lead_assessment_20261208/`: cube-root scope and formal/native boundaries.

### External literature

Petit–Kosters–Messeng, *Index Calculus in the Kummer Line* (PKC 2016, ePrint 2016/475); Amadori–Pintore–Sala, *On the discrete logarithm problem for prime-field elliptic curves* (FFA 2018); Bernstein–Lange (ePrint 2012/458); Corrigan-Gibbs–Kogan (ePrint 2017/1113); standard chord/tangent and Riemann–Roch treatments cited by the split-graph source. These sources motivate the mechanisms and controls; no literature-wide novelty claim is made.

## 14. Deliverable boundary

This report supplies prioritized mechanisms, controls, acceptance conditions and kill criteria. It does not execute those plans, alter any frozen result, update a leaderboard, or promote a claim. The exact next action is the split-graph shared-branch triangular extraction protocol; all other execution remains conditional on its own structural gate.
