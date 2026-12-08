# E40 Dickson five-column query lacks a qualified linear-cost solver

- **Status:** `investigating`
- **Kind:** implementation gap; incomplete cost measurement; empirical bottleneck, not a proved query lower bound
- **Affected work:** [five-column protocol](../research/m61_dickson_m5_20261204/PROTOCOL.md), [compact-chain protocol](../research/m61_dickson_m5_residue_chain_20261207/PROTOCOL.md) and [result](../research/m61_dickson_m5_residue_chain_20261207/RESULTS.md); related [broader low-degree cost problem](ic-low-degree-complete-cost-and-scaling.md)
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
- **Derived, not formally proved:** The written `L(6O)` divisor argument in the [protocol](../research/m61_dickson_m5_20261204/PROTOCOL.md) gives the exact quintic equivalence on its stated affine out-of-base domain. A repeated-root specialization gives an `Ω(B)` term floor for the **expanded** remainder input when dyadic `B<p`. Neither statement gives a lower bound for a compact circuit or its solver. The finite Rust identity certificates, when issued, have `proof:null`; no Lean theorem is claimed.
- **Suspected explanation:** Explicit coefficient expansion and F4 symbolic preprocessing may dominate at larger `B`. The finite cap results do not determine an asymptotic law or rule out a different encoding.
- **Missing capability:** A complete coordinate solver with full field/group and memory accounting, including F4 preprocessing and specialization; sufficient relation rank and arbitrary-target descent at M61; a cold matched-rho comparison.
- **What this evidence does not establish:** A universal query lower bound, an M61 relation yield, an ECDLP speedup, matched-rho improvement, or a security conclusion.

## What would unblock it

- [ ] A separately frozen native coordinate solver returns independently replayed positive witnesses and exact negative verdicts on the full paired control set. A timeout, resource refusal or unreplayed result is censored, not a miss. The solver must handle the identity/base/zero-ordinate branches or state and enforce a restricted theorem domain.
- [ ] Count complete cold setup, field and group work, allocation, F4 symbolic preprocessing, specialization, root extraction and missed queries. Establish `C5(B)=Õ(B)` for a complete query through a proved cost bound or a justified scalable algorithm; a finite toy fit alone is insufficient.
- [ ] Measure relation coverage/rank after oversampling, sparse linear algebra, arbitrary-target descent, and full-group or explicitly projected-subgroup cold cost against matched rho on the selected M61 family.

The first two conditions qualify a candidate relation oracle. They do not by themselves establish the ECDLP exponent; the third condition remains separate.

## Next discriminating step

- **Action or proof obligation:** Test an exact Boolean representation instead of another Gröbner order. Use five strictly ordered public-base index selectors plus five sign bits, public constant-table lookup, and a branch-complete projective E40 addition circuit. Bit-blast field arithmetic modulo the Mersenne toy primes and compare proof-producing CNF with an XOR-aware SAT arm. The solver input must contain only `(p,B,R)` and the public base; no planted indices/signs, discrete logs, pair tables or half tables may enter the formula.
- **Inputs and controls:** Reuse the frozen B8/B16 planted/absent coordinates and exact 2+3 truth. Exhaustively compare the typed circuit IR with native EC arithmetic on every signed five-distinct-column toy tuple where feasible, require decoded-witness replay, reject malformed selectors and one-bit arithmetic mutations, and check every completed UNSAT result with an independently replayed proof format. Keep formula generation deterministic and hash the IR, CNF/XOR, solver binary, command and proof.
- **Execution limits and stop condition:** Freeze solver versions, one thread, memory/wall caps and formula variants before B8. Run B8 as the exact control and B16 as the first discriminator; hold out B32. Preserve the first timeout, memory refusal, proof-check failure or replay failure without retry or parameter tuning.
- **Outcomes and next actions:** A proof-checked B16 planted/absent pair with complete clause/gate/conflict/proof accounting admits the held field-size controls. Growth at or above the exact 2+3 frontier, a resource censor, or proof/replay failure rejects that SAT encoding. A finite completion alone does not establish near-linear query work or an ECDLP exponent.
- **Recheck trigger:** A committed typed Boolean IR, two equivalent SAT backends, exhaustive tiny controls, and proof-checked positive/miss receipts under frozen limits.

A planned step is not a completed experiment. Apply the repository's execution and archival rules before acting on it.

## Resolution and history

2026-12-04: Opened after the native supplied-section controls and frozen paired candidate/comparator panel. Unresolved. Recording this blocker does not satisfy its exit conditions.

2026-12-08: The compact quotient-residue-chain successor reduced B16 input degree and term count but both calls crossed the frozen matrix-entry cap. That registered implementation is closed negatively; the complete-query blocker remains open and moves to an exact SAT/Boolean selector experiment.
