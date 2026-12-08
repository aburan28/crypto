# E40 Dickson five-column query lacks a qualified linear-cost solver

- **Status:** `investigating`
- **Kind:** implementation gap; incomplete cost measurement; empirical bottleneck, not a proved query lower bound `[pcc:unverified]`
- **Affected work:** [five-column protocol](../research/m61_dickson_m5_20261204/PROTOCOL.md), [compact-chain protocol](../research/m61_dickson_m5_residue_chain_20261207/PROTOCOL.md) and [result](../research/m61_dickson_m5_residue_chain_20261207/RESULTS.md), [selector-SAT protocol](../research/m61_dickson_m5_sat_20261208/PROTOCOL.md), [G0 result](../research/m61_dickson_m5_sat_20261208/RESULTS.md), [CNF-only B16 protocol](../research/m61_dickson_m5_cnf_b16_20261208/PROTOCOL.md), and [B16 result](../research/m61_dickson_m5_cnf_b16_20261208/RESULTS.md); related [broader low-degree cost problem](ic-low-degree-complete-cost-and-scaling.md)
- **Next action owner:** E40 prime-field index-calculus study
- **Last updated:** 2026-12-08

## Problem

The normalized quintic section gives an exact relation test when its four parameters are supplied, but the E40 study has no complete, fully charged `Õ(B)` **coordinate-input** query that finds five distinct Dickson columns or certifies their absence. This blocks the proposed `Õ(p^(2/5))` ECDLP route.

The frozen test domain is `E40/Fp: y²=x³−3x+40`, dyadic Dickson `B`, and affine targets outside the base on four planted/absent pairs at p8191/B8, p8191/B16, p131071/B16 and p131071/B32. The proposed M61/B4096 family has L2031 rational columns and expected signed five-tuple count `λ5=0.0039769369373` at a uniform group target; that is a tuple expectation, not a measured hit probability or a rank result. The required oracle receives only public coordinates and returns a replayed five-distinct-column witness or a certified miss, charging both outcomes.

## Evidence and uncertainty

- **Observed:** The [Rust-orchestrated control panel](../research/m61_dickson_m5_20261204/evidence/native_controls_rust_20261204T0331Z/panel_summary.json) passed eight supplied-section planted/absent truth cells and five substantive one-field mutation refusals. It internally enumerates toy truth; it is not a coordinate-input search.
- **Observed:** The [frozen paired panel](../research/m61_dickson_m5_20261204/evidence/native_paired_20261204T0347Z/post_call_manifest.json), with [open-before-run benchmark custody](../benchmarks/records/20261204T0346Z-m61-dickson-m5-paired.json), completed the p8191/B8 planted relation and absent miss. All four B16 candidate cells were censored by F4 preflight resource limits; both p131071/B32 cells were censored by the 30-million symbolic-product limit before F4. All eight exact 2+3 comparator cells passed the independent qualifier; no candidate replay was rejected. The 2 GiB child address-space and 120/180 s wall caps were unchanged, and post-call source/binary hashes matched pre-call custody.
- **Observed cost scope:** B8 candidate preflight plus solve counted 76,861,528 F4 row-reduction multiplication equivalents for the planted case; its absent case counted 36,618,144. These are a **subset** of F4 field work. B16 stopped after 20.50–26.06 million partial row multiplications; B32 stopped after 30,003,200 counted symbolic products. The exact 2+3 comparator fully counted query Fp multiplications and triple-table setup, but those full costs are not an equal-scope ratio to partial F4 counts. See the [native analyzer output](../research/m61_dickson_m5_20261204/evidence/native_analysis_20261204T0348Z/analysis.json).
- **Observed compact successor:** The [source-frozen residue-chain panel](../research/m61_dickson_m5_residue_chain_20261207/evidence/native_residue_chain_20261208T0030Z/post_call_manifest.json) completed both B8 controls, then censored both p8191/B16 calls at 8,011,756 symbolic-workspace matrix entries against the frozen 8,000,000 cap. G2/G3 were not launched. At B16 the compact input used 9 variables, degree 10 and 1,478--1,480 terms versus the expanded arm's 4 variables, degree 24 and 8,913--8,914 terms. The smaller input therefore did not yield a complete query. All launched receipts passed independent replay and custody; complete F4 work remains unavailable.
- **Observed selector-SAT successor:** The [source-frozen G0 panel](../research/m61_dickson_m5_sat_20261208/evidence/g0_20261208T0115Z/summary.json) generated one typed five-selector circuit in ordinary CNF and CryptoMiniSat CNF-XOR. CaDiCaL and CryptoMiniSat ordinary CNF both completed the p8191/B8 planted and absent controls; SAT models passed full gate and affine-EC replay, and the CaDiCaL absent proof passed the pinned DRAT checker. CryptoMiniSat CNF-XOR completed the planted row in 61.269 seconds but timed out without a verdict on the absent row at the frozen 120.014-second runner wall. The protocol therefore rejected that registered rendering/backend pair at G0 and did not launch B16. All forbidden-data counters were zero. Ordinary CNF remains a narrower, untested-at-B16 candidate.
- **Observed CNF-only B16 successor:** The [source-frozen B16 panel](../research/m61_dickson_m5_cnf_b16_20261208/evidence/b16_20261208T0220Z/artifacts/summary.json) completed only CaDiCaL on the planted target: SAT in 102.690 solver seconds with 659,907 conflicts and checked model replay. CryptoMiniSat absent, CryptoMiniSat planted and CaDiCaL absent each timed out without a verdict at the frozen 120-second cap. The post-solver grader confirmed planted/absent truth by enumerating all 4,032 signed assignments per target. The direct selector circuit is therefore rejected at B16 under these bounds; no p131071 held row is admitted. `[pcc:unverified]`
- **Derived, not formally proved:** The written `L(6O)` divisor argument in the [protocol](../research/m61_dickson_m5_20261204/PROTOCOL.md) gives the exact quintic equivalence on its stated affine out-of-base domain. A repeated-root specialization gives an `Ω(B)` term floor for the **expanded** remainder input when dyadic `B<p`. Neither statement gives a lower bound for a compact circuit or its solver. The finite Rust identity certificates, when issued, have `proof:null`; no Lean theorem is claimed. `[pcc:unverified]`
- **Suspected explanation:** Explicit coefficient expansion and F4 symbolic preprocessing dominate the tested algebraic representations. For the tested Boolean circuit, native XOR reduced serialized constraints but did not reduce bounded solve work on the B8 controls. These finite cap results do not determine an asymptotic law or rule out ordinary CNF or another encoding.
- **Missing capability:** A complete coordinate solver with full field/group and memory accounting, including F4 preprocessing and specialization; sufficient relation rank and arbitrary-target descent at M61; a cold matched-rho comparison.
- **What this evidence does not establish:** A universal query lower bound, an M61 relation yield, an ECDLP speedup, matched-rho improvement, or a security conclusion.

## What would unblock it

- [ ] A separately frozen native coordinate solver returns independently replayed positive witnesses and exact negative verdicts on the full paired control set. A timeout, resource refusal or unreplayed result is censored, not a miss. The solver must handle the identity/base/zero-ordinate branches or state and enforce a restricted theorem domain.
- [ ] Count complete cold setup, field and group work, allocation, F4 symbolic preprocessing, specialization, root extraction and missed queries. Establish `C5(B)=Õ(B)` for a complete query through a proved cost bound or a justified scalable algorithm; a finite toy fit alone is insufficient. `[pcc:unverified]`
- [ ] Measure relation coverage/rank after oversampling, sparse linear algebra, arbitrary-target descent, and full-group or explicitly projected-subgroup cold cost against matched rho on the selected M61 family.

The first two conditions qualify a candidate relation oracle. They do not by themselves establish the ECDLP exponent; the third condition remains separate.

## Next discriminating step

- **Action or proof obligation:** Do not tune or rerun the rejected direct selector circuit. A successor must change the predicate or representation materially and explain why it can certify both positive and negative queries below the transparent assignment frontier.
- **Inputs and controls:** Retain the merged B8/B16 formulas, exact truth grades and timeout receipts as immutable controls. Any new Boolean lead must use public inputs only, keep witness/truth isolation, and compare against the same miss-inclusive 2+3 and assignment frontiers.
- **Execution limits and stop condition:** Freeze a new mechanism before execution. Additional CDCL heuristics, preprocessing changes, solver portfolios or higher caps on the same formula are not a new lead.
- **Outcomes and next actions:** Review the separate m3 relation-enumeration/AllSAT proposal and non-Boolean complete-query leads. An m3 relation harvester is not by itself a five-column arbitrary-target oracle, so charge relation yield, enumeration blocking clauses, linear algebra and descent before promotion.
- **Recheck trigger:** A committed representation with a new structural invariant or a complete cost argument that changes the B16 work frontier; solver tuning alone does not reopen this result.

A planned step is not a completed experiment. Apply the repository's execution and archival rules before acting on it.

## Resolution and history

2026-12-04: Opened after the native supplied-section controls and frozen paired candidate/comparator panel. Unresolved. Recording this blocker does not satisfy its exit conditions.

2026-12-08: The compact quotient-residue-chain successor reduced B16 input degree and term count but both calls crossed the frozen matrix-entry cap. That registered implementation is closed negatively; the complete-query blocker remains open and moves to an exact SAT/Boolean selector experiment.

2026-12-08: The registered selector-SAT panel stopped at G0 because the required CryptoMiniSat CNF-XOR absent row timed out under the frozen cap. Both ordinary-CNF backends completed both B8 controls, so the mixed-rendering protocol is closed while a separately frozen CNF-only B16 discriminator remains open.

2026-12-08: Draft PR #7272 opened the prospective ordinary-CNF-only B16 protocol and dedicated runner mode. At the source-freeze boundary, zero B16 formulas and zero B16 solver calls had occurred; an executable receipt remained required before launch.

2026-12-08: The dedicated release executable and inherited grader/toolchain identities were bound in the PR #7272 receipt after both runner modes passed focused tests and strict Clippy. The receipt records zero generated B16 formulas, zero solver calls and zero CNF-XOR renderer calls before freeze.

2026-12-08: The ordinary-CNF-only B16 panel returned one checked SAT result and three timeouts. Complete truth grading passed after the solver phase, but the required absent certificate and both CryptoMiniSat verdicts were unavailable. The direct selector circuit is closed at B16 under the registered bounds; the complete-query blocker remains open.
