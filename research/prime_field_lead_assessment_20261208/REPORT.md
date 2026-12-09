# Prime-field ECDLP and cube-root lead assessment

**Review date:** 2026-12-08  
**Review base:** `f461eeb31d` (`origin/main` when this branch was created), plus explicitly named active worktrees and upstream primary sources.  
**Standing:** source review only; no new experiment, theorem, PCC claim, leaderboard row, or benchmark row. Source-reported results quoted here remain `[pcc:unverified]` unless a signed PCC standing is named.  
**Companion:** [ATLAS.md](ATLAS.md) gives the canonical lead-by-lead disposition map. [LEAD_MAP.svg](LEAD_MAP.svg) is the explanatory route map.

## 1. Question and acceptance criteria

The requested objective is to chase the Isogeny Labs ECDLP leads toward a prime-field advance and identify the cube-root algorithm that actually exists. This review uses four separate acceptance questions:

1. **Known online cube root:** is there an algorithm with \(N^{1/3}\) online work on a fixed prime-field elliptic-curve group? Yes, but only with group-specific advice and expensive precomputation.
2. **Cold cube root:** is there a one-target algorithm whose complete setup-plus-recovery cost is \(N^{1/3+o(1)}\)? A fixed-\(m\) asymptotic construction claims this time exponent, with large space and impractical constants; the lab has not reproduced its complete end-to-end argument.
3. **Low-memory cube root:** is there such an algorithm with \(N^{o(1)}\) space? The cited fixed-\(m=6\) construction does not meet this requirement.
4. **Practical advance:** has any lab pipeline produced a fully charged cold one-target win over matched optimized rho with growing-size evidence? No such row was found. The canonical boundary remains `prime / vs_rho / not_achieved` in `docs/ic/boundary_targets.json`.

These are different claims. Combining them would repeat several historical accounting errors.

## 2. Executive findings

### 2.1 The established cube-root algorithm is a preprocessing tradeoff

Bernstein–Lange, *Computing Small Discrete Logarithms Faster* (ePrint 2012/458), gives a fixed-group table method. At the balanced point it uses about \(N^{1/3}\) table entries, about \(N^{2/3}\) precomputation, and \(N^{1/3}\) online group operations. Their abstract reports experimental constants 1.77 for a full group and 1.93 for an interval, with precomputation constants 1.24 and 1.21 respectively. These are external-paper results, not new lab measurements. `[pcc:unverified]`

Corrigan-Gibbs–Kogan (ePrint 2017/1113) state the following generic preprocessing constraints, with a proof in the cited primary source:
\[
  ST^2=\widetilde\Omega(\epsilon N),\qquad PT+T^2=\Omega(\epsilon N),
\]
for advice size \(S\), online time \(T\), preprocessing time \(P\), and success probability \(\epsilon\), up to the paper's stated conventions. This explains both why online cube root exists and why it is not a cold one-target cube-root algorithm.

Lab consequence: `LEAD-ICP-retained-setup-online` is correctly marked dominated when compared against an equally charged Bernstein–Lange reference. Old online IC wins over empty-table rho do not answer the cold question.

### 2.2 A fixed-\(m\) asymptotic cube-root claim exists, but not a practical solver

Kaarel Kaarelson's upstream `fast-ecdlp` repository claims, for every fixed \(m\), a Las Vegas prime-field ECDLP algorithm with expected time \(p^{2/m+o(1)}\). Its \(m=6\) instance therefore claims time \(p^{1/3+o(1)}\). The same paper's space statement is \(p^{1/m+o(1)}\), hence **\(p^{1/6+o(1)}\) space at \(m=6\)**.

The formal and informal boundaries matter:

- The upstream README says the decomposition machine is formalized in Lean, including its counting engine.
- The same README explicitly leaves the main discrete-log theorem, model-averaged coverage, Semaev/Weil/Schoof inputs, and sparse-linear-algebra bridge to paper proofs.
- The lab's source comparison found the `Challenge.lean` and `L35_Challenge.lean` propositions textually aligned, but this is not semantic or end-to-end validation.
- At the last T-46 log entry reviewed, the independent `ECDLP.L104_Final` build was still running; no final build or axiom result was available to this review. Intermediate modules printing standard axioms do not complete that check.
- `research/prime_cube_threshold_20261207/FORMAL_WITNESS_FLOOR.md` audits one displayed auxiliary bound and a noncomputable short-input decision tree. These are source-specific finite-cost observations, not lower bounds on every implementation.

**Correction to the existing lab note:** `research/ecdlp-ic-frontier-20261204/GOAL_LOWMEM_CUBEROOT.md` defines the goal as time \(p^{1/3+o(1)}\) **and space \(p^{o(1)}\)**, but its verdict says the asymptotic goal is satisfied while citing \(p^{1/6+o(1)}\) space. The time-only asymptotic claim and the low-memory goal must be separated.

The same note's modeled thresholds are enormous and are not practical crossovers. No deployed-curve consequence follows.

### 2.3 Tensor ECDL is a broader asymptotic lead with an unexercised fast kernel in the lab

Akshima et al., *A Subexponential Time Algorithm for Elliptic Curve Discrete Logarithm*, claim expected time \(2^{O(b/(\log b)^{1/4})}\) for \(b\)-bit prime fields using hashed factor bases and Boolean tensor contraction. The December 2 revision describes an alternative derivation through Anthropic's network-counting machinery; the reduction remains asymptotic and the authors call the algorithm galactic.

The lab already has a native implementation in `crates/hashed-ecdl-tensor` and the paired cryptanalysis binding. The canonical atlas row `LEAD-EXO-hashed-factor-base-tensor-ecdl` records:

- 416 replayed executions: 306 completed and 110 exhausted;
- complete tensor-m2 cells at 4,318–1,206,158 times matched rho;
- three complete native cells at 495.6–2,801.5 times matched rho;
- no completed native-source/native-width cells;
- finite fallback `root_u=0` in every row, so the recursive kernel was not exercised.

These are source-reported development results `[pcc:unverified]`, not an asymptotic refutation. The next useful tensor experiment must exercise `root_u>0`, fully price native work, and preserve exact source/binary custody. Repeating fallback cells cannot test the claimed mechanism.

Liu–Zhang–Ren (ePrint 2026/3020) is a separate deterministic, conditional result. ePrint 2026/3145 supplies a concrete-cost critique and parameter repair. Neither supplies a practical cube-root implementation.

### 2.4 The catalogued transfer routes contain no prime-field formula advantage

The ecdb snapshot was queried after reading `ecdb/docs/AGENTS.md`. For source curves whose base field has `field.kind='prime'`:

| Route class | Rows | Status | Formula verdict |
|---|---:|---|---|
| base-change descent | 2,172 | conjectural | boundary |
| same-field cover | 1,086 | proved construction | boundary |
| **total** | **3,258** | mixed as above | **0 formula-advantage, 0 formula-marginal** |

The `ratio_log2` range is \(-5.18\) to \(-4.042\) under the producer's formula. These are formula estimates, not measurements. The construction-status label concerns only the cover map; it does not imply subgroup transport or an easier destination solver. Source of record: the registry/cover/transfer files imported by ecdb, especially `docs/curves/`, `research/curve_transfer_infrastructure_20261118/REPORT.md`, and `docs/ic/boundary_targets.json`.

The validated leaderboard copy has eight prime rows at roughly 10–24 subgroup bits. Their best cold IC/rho ratios range from 5.47 to 13.46 in family B's unit. A separate later pair-graph development study reaches 44 bits and reports about 77.7 times tuned rho at that rung; it must not be merged numerically with the leaderboard family.

### 2.5 The practical bottleneck is still a non-generic decomposition locator

Across independent lead families, the same obstruction survives:

> Given an arbitrary target or residual only through its curve coordinates, find a useful factor-base decomposition, including misses, witness recovery, rank-relevant output, setup, and all native work, below the generic enumeration/table cost.

Current exact thresholds include:

- asymmetric \(m=4\) graph route: per-query exponent \(\theta<1/4\) is required for a sub-rho route, with the recorded generic route far above it;
- \(p^{2/5}\) design: a four-point oracle sufficiently below the generic pair-spectrum search;
- six-term \(p^{1/3}\) balance: average single-witness locator cost \(O(B)\) at \(B\approx p^{1/6}\), including misses, under the stated coverage model;
- generic 3+3 locator: \(\Theta(B^3)\) table and miss work, giving the ideal \(p^{3/5}\) balance rather than cube root;
- low-memory tableless route: a relation source with hit rate \(N^{-1/3}\) and \(N^{o(1)}\) retained state, which has not been exhibited.

## 3. Ranked live prime-field directions

The ranking below concerns potential to change the exponent, not present performance.

| Priority | Lead | What is real now | Missing discriminator | Primary record |
|---:|---|---|---|---|
| 1 | Translation-stable Boolean `Report_T` / support-selector circuits | Exact Dickson/m8 censuses, rank and held-out descent controls; a precise interface that could avoid \(\Theta(B^4)\) discovery | Implement `Report_T` with output-sensitive \(\widetilde O(n+h)\) behavior; reproduce the exact p8191/B32 census, misses, rank and translated target descent without secret indices or pair tables | `research/m61_dickson_m8_incidence_20261204/REPORT.md`; `problems/prime31-exact-pair-spectrum-query.md` |
| 2 | Coordinate-specific six-term multi-output locator | Batched, permuted and rotated generic 3+3 solver; complete toy cold solves; exact affine-rank obstruction | A locator below cubic table/miss scaling, with at least the independent residual/sign structure needed for target rank | `research/prime_cube_threshold_20261207/README.md`; `AFFINE_RANK_BARRIER.md` |
| 3 | Frobenius–Stickelberger sparse-circuit decoding | Exact Wronskian identities for \(m=3,4,5\); associative-bilinear no-go within its stated dimension scope | A prescribed-element minimum-weight circuit decoder that beats enumeration; random-like Berlekamp–Massey length is not such a decoder | `research/prime_field_ic_lab_20261205/{RESULTS,SUBEXP_STATUS,GL_OBSTRUCTION}.md` |
| 4 | Algebraic membership / PKM / split-graph / shared-coefficient routes | Several exact representations and scoped stage reductions | A sub-\(B\)-degree or non-enumerative membership test after Semaev substitution, followed by complete natural-positive relation extraction | `ATLAS.md` ICP rows; `research/summation_split_groebner_20261207/` |
| 5 | Fixed-\(m\) formal engine and BTN contraction | Strong asymptotic proposals; substantial formal/native artifacts | Complete semantic/proof audit and an admitted finite experiment that actually enters the recursive/fast path | upstream Kaarelson and Bochum sources; `problems/hashed-ecdl-tensor-backend.md` |
| 6 | Non-homomorphic class-group or elliptic-unit encoding | Generic class-move simulation bound and channel census; Miller/Tate pairing arithmetic | A cheap transparent coordinate encoding with nonlinear scalar dependence and a charged inverse; none exhibited | `research/cg_bridge_channels_20261204/REPORT.md` |
| 7 | Generic table/anchor/parity engineering | Large constant improvements and useful baselines | Only constant-factor work remains unless the relation source changes; do not label these as exponent advances | `research/prime31_graph_ecdlp_20261123/`; `research/anchor64_20261201/`; `research/prime_field_parity_followups_20261204/` |

A new typed support-selector protocol was visible as draft PR #7388 during the review, but only tracking content was present at that time. It is a proposed successor, not an outcome.

## 4. Current lane dispositions

### 4.1 Generic decomposition and complete toy solvers

- **Dense triple-sum graph (PR #7385):** 22/22 source-reported cold IC cells recovered scalars and full rank; triple sum lost every paired cold comparison. At matched \(B\), reported factors were 10.1, 51.2 and 138.3 at 16, 20 and 24 bits. The \(\binom{B+2}{3}\) table dominates. This closes the tested dense representation, not every sublinear 3SUM idea. `[pcc:unverified]`
- **Full m=6 native regime:** `research/ecdlp_cuberoot_fp_20261206/REPORT.md` carries complete 20–32-bit toy recovery and several engineering ratchets. The asymptotic family remains build-dominated near \(p^{3/5}\); the report explicitly says the \(p^{1/3}\) objective is blocked. `[pcc:unverified]`
- **T-46 six-sum:** larger bases, batch inversion, rotation and permutation improve constants. Full misses remain cubic in \(B\); the 38-bit arm remains over 120 times same-point BSGS in the quoted shared-host panel. `[pcc:unverified]`
- **Anchor64/anchor-scale:** compression reduces unknowns and setup, but fixed-base online descent trials fit exponent 1.005 over 31–42 bits. It is linear coverage work, not cube root. Original anchor work is multi-target/shared setup. `[pcc:unverified]`
- **Parity/XOR/three-generator elimination:** query counts fell substantially, but table construction, sampling, retries, memory and full verification were not all charged. Retain as an engineering lead only. `[pcc:unverified]`

### 4.2 Algebraic and solver representations

- **Split-domain Gröbner:** exact basis comparisons and grid/interpolation reductions are useful component results. The method still enumerates a Cartesian grid. Fresh-holdout, full-source, external-solver and complete-pipeline checks remain separate. `[pcc:unverified]`
- **Dickson m4/m5/m6/m8:** exact supplied-section, norm, residue-chain, SAT and coordinate-filter identities do not yet yield a complete cheap query. Several B16/B32 arms censored at frozen caps. The latest ordinary-CNF B16 and projected-AllSAT rows do not justify continuing unchanged. `[pcc:unverified]`
- **Wronskian/jet matroid:** the sparse-circuit problem remains open; the associative-bilinear no-go must not be broadened to non-associative or projective constructions.
- **Naive prime Semaev:** `LEAD-ICE-prime-field-semaev-solving-degree` and the cited literature close only the naive/chart-specific scope. They do not prove that every coordinate-reading algorithm is impossible.

### 4.3 Structural, isogeny, pairing and lift routes

- **Prime-field isogeny-to-weak:** closed for weaknesses determined by \((\#E,p)\). Trace, large subgroup order and embedding degree are isogeny-class invariants; prime fields have no GHS subfield descent. Reopening requires a new weakness varying within the class and an executable charged map.
- **Class-group bridge:** `research/cg_bridge_channels_20261204/REPORT.md` reduces the residual to a transparent non-homomorphic encoding or another nonlinear interaction. Counted class moves obey the lab's curve-aware generic simulation bound; pairings are priced by embedding degree. No encoding is exhibited.
- **Miller cocycle / elliptic units:** small tests of assumed instantiations were hash-like and had limited power. They do not close every normalization or auxiliary point. A useful successor must produce scalar-relevant nonlinear structure, not another evaluation identity. T-63's new `elliptic_unit_bridge_20261208` directory was not present in `origin/main` or the inspected branch HEAD, so no result from that active lane is assumed.
- **MOV/anomalous:** positive special-class algorithms, not generic prime-order routes. Self-pairing and one-point routes are closed only in their recorded torsion/embedding-degree scopes.
- **EDS/elliptic nets:** Hankel/translated-block and pairing-equivalent routes do not give an advantage. A target-specific nonlinear rank-\(\ge2\) locator remains a reopening condition.
- **Xedni/global lifts:** natural \(\mathbb Q^*\) lifting is obstructed by infinite rank; frozen function-field section shapes have their recorded height exponent. Finite unit-group or dimension-surplus variants remain separate. The standalone `work/xedni-prime-ic` project concerns multiplicative finite-field DLP, not ECDLP.
- **Same-field genus-\(g\) covers:** constructions exist, but ecdb prices all prime-source rows at boundary because order inflation overwhelms the destination IC in the recorded model.

## 5. The extension-field cube-root campaign is real progress but a different problem

The weak-cover \(E/\mathbb F_{p^6}\) lane defines its target as no phase growing more steeply than \(\ell^{1/3}\), where \(\ell\approx p^6/4\). It is not a generic \(E/\mathbb F_p\) result.

Corrections to stale lead descriptions:

- **CROSSMUL ran.** `relcut/runs/report/REPORT.md` reports relations ratio 0.98614 over 224 targets and about 0.85% composed end-to-end reduction, with identity gates passing. It is a constant-factor engineering result `[pcc:unverified]`.
- Nagao-noF4 arm C and rankskip/lacscale reduced selected phase costs. Block-Wiedemann's tested c4 schedule was a net loss because matrix Berlekamp–Massey dominated.
- The older ladder reported relations exponent 0.258 and LA 0.367 after lacscale; width-normalized LA was 0.323. The primary bitop reading still exceeded 1/3.
- The December 8 combined C1+C2+C3 report gives relations 0.918377, LA 0.436414 and composed E2E 0.912887 against its pre-cut baseline. It explicitly says the cube-root target is not reached and no rho ranking is made `[pcc:unverified]`.
- The combined-recipe exponent ladder in `ladder/amendment-combined/AMENDMENT.md` was frozen before outcomes; no combined-ladder result was present in the inspected worktree. The key unresolved question is whether W8 changes the primary LA exponent, not whether its constant fell.
- PR #6844's JV m=8 structural prototype is merged, but its own boundary is structural only: no complete-cost or exponent claim. It must not be confused with a finished m=8 whole solve.

Nothing in this lane directly removes the prime-field decomposition-oracle obstruction.

## 6. What is closed, and what must stay open

### Closed only in the recorded scope

1. Generic enumeration/table decomposition under the atlas's generic-group and time-memory models.
2. Dense triple-sum tables at the tested cells; explicit m8 coordinate discovery at its \(\Theta(B^4)\) representation.
3. Naive prime-field Semaev and specific explicit expanded/invariant representations.
4. Associative-bilinear low-dimensional models below the stated dimension bound.
5. Natural \(\mathbb Q^*\)-xedni and the listed fixed global-lift/section constructions.
6. Same-field cover advantage under the catalogued cost model.
7. One nonzero residual determining the target from its witness rows alone, even with arbitrary signs.
8. Special pairing/lifting constructions under their stated trace, embedding-degree and torsion hypotheses.

### Still open and should not be described as refuted

1. Non-enumerative coordinate selectors and translation-stable incidence extraction.
2. Sparse Wronskian circuit decoding outside the closed associative class.
3. Non-associative/projective theta and cocycle models.
4. General correctness and complexity of the external tensor-contraction premises.
5. Kaarelson's paper-only coverage and complete ECDLP reduction; the pending independent formal build.
6. Resource-censored F4/SAT cells beyond the exact rejected configurations.
7. Transparent nonlinear class-group/ray-fiber or elliptic-unit encodings.
8. New factor-base statistics with growing, held-out coordinate-visible bias.

A timeout is not nonexistence; a bounded null is not security; a formal decomposition theorem is not the whole ECDLP theorem.

## 7. Next actions that discriminate rather than repeat

1. **Finish the current T-46 formal check** without launching a duplicate: retain the final `L104_Final` exit status, axiom report, exact source pin and cache-trust boundary. Then independently review the paper-only coverage and linear-algebra bridge.
2. **Freeze the smallest `Report_T` implementation control** against the existing exact p8191/B32 census. Require all 1,385 rows, row identity, misses, rank, translated targets and complete setup/output costs. Stop if it materializes the quadratic/census join internally.
3. **Develop the typed support-selector EC-sum circuit** under PR #7388's intended scope, with a native independent qualifier and generic MITM/RR9 controls. Known-scalar or supplied-witness tests do not count as the locator.
4. **Specify one sparse-circuit decoder attempt** on the existing Wronskian fixtures. Compare against exhaustive prescribed-element circuit search and a random-base control; charge the decoder rather than remeasuring the determinant identity.
5. **For tensor ECDL, admit only a recursive-kernel successor** (`root_u>0`) with complete native-source/native-width cells and matched references. More fallback rows do not test the asymptotic claim.
6. **Keep generic engineering in its own ratchet.** Compact tables, parity reuse and anchor compression are worthwhile when they lower the named baseline, but they are not candidates for an exponent claim without a new relation mechanism.
7. **After any locator succeeds**, require cold one-target public inputs, all misses, setup, relation certificates, independent rank, target descent, scalar replay, matched optimized rho, the §5a band, memory, growing sizes and independent replay before promotion.

## 8. Coverage, artifacts and limits

- Canonical atlas coverage: all 30 `ic-prime` rows plus directly prime-relevant `ic-engine`, `exotic`, and `transfer` rows are listed in [ATLAS.md](ATLAS.md), with source IDs and exact next triggers. Binary-only, HNP/ML/quantum, and generic methodology rows are intentionally outside the prime-field mechanism map.
- December coverage: active Conductor lanes and the cube-root, prime3sum, summation-GB, elliptic-unit, mu4 and formal-engine worktrees were checked for changes after the KB cutoff. Binary-only mu4 arithmetic does not answer the prime-field question.
- Database coverage: ecdb transfer, boundary, leaderboard and claim indexes were queried. Database values were treated as copies of producer records, not new measurements.
- Literature coverage: Bernstein–Lange 2012/458, Corrigan-Gibbs–Kogan 2017/1113, Petit–Kosters–Messeng PKC 2016, McGuire–Mueller 2017/1262, Kaarelson upstream, Bochum December 2 revision, Liu–Zhang–Ren 2026/3020, and Saroha 2026/3145.
- **No new experiment was run.** This review does not discharge any frozen protocol or replace active T-46/T-65/T-63 work.
- **No atlas absence claim:** the KB snapshot ends at 2026-11-20 and two indexed records have inactive locations. Unindexed or newly created local work may exist; the report names the exact cutoff and active lanes inspected.
- **Session-log gap:** T-46 held `docs/session-logs/2026-12-08.md`; this branch deliberately did not edit it. The review evidence is preserved here instead.
- **Dashboard decision:** no new graphable measurement or promoted correction to a canonical cost row was produced. The boundary ledger, leaderboard, progress timeline, scoreboard and lab browser remain unchanged. This report corrects interpretation and records the live route map only.

## 9. Sources checked (KB)

KB revision `d47bbc4827ae4884b5df841f6110b2f2`, last refresh `2026-11-20T01:04:31Z`, `hybrid_current=false`. Queries included exact mechanism, negative, application, adjacent-field, atlas, tensor, formal-engine, class-group and Miller forms. Key opened sources:

- `source:0796a6e7f562f7a1e9ef2d54d338f74e` — `crypto:research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md`; separated preprocessing from cold ECDLP.
- `source:d339286b1078e3dc00779f6023937dcf` — `crypto-autoresearcher:knowledge/literature/KN-LIT-d8e1b9.md`; scoped naive prime Semaev limitation.
- `source:f79857b34aaea8b63405d16c7cb8b427` — generic-table decomposition obstruction and reopening oracle.
- `source:07e5d98af18cd266c589f5df3951c24a` and `source:f5e44b0774dcda41f6274661180ff7aa` — tensor atlas status and native implementation boundary.
- `source:62fbeabef90c3828dae38c6c1e146a06` — class-group bridge simulation next step; superseded in detail by the December closure report.
- `source:a2b53326db9d28095c27fd0df45abb21` and `source:f549e9b450b165f13e498c9ae2dccaea` — Miller transfer/cocycle scope.
- All canonical ICP and adjacent source IDs are listed row-by-row in [ATLAS.md](ATLAS.md).

External primary links:

- <https://eprint.iacr.org/2012/458>
- <https://eprint.iacr.org/2017/1113>
- <https://github.com/kaarelkaarelson/fast-ecdlp>
- <https://github.com/bochum-crypto/subexponential-ecdl>
- <https://eprint.iacr.org/2026/3020>
- <https://eprint.iacr.org/2026/3145>
- <https://eprint.iacr.org/2017/1262>
- <https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf>
