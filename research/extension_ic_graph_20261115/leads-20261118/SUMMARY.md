# Graph-IC lead sweep, 2026-11-18: summary

Two rounds of parallel lanes over the open leads of the graph-based
extension-field index calculus (`research/extension_ic_graph_20261115/`).
Round 1 landed in PR #4654; round 2 is in PR #4741. Every number here is a
producer result labelled [pcc:unverified]; none is a validated row, and no
paid compute was used. Red-team reviews: round 1 findings are folded into
the lane READMEs and `docs/lessons/`; round 2 is verbatim in
[CRITIC_ROUND2.md](CRITIC_ROUND2.md).

## Results by lane

| Lane | Status | Result |
| --- | --- | --- |
| [run51-outcome](run51-outcome/README.md) | partial | No Run51 result exists in reachable stores. Pod `7zki4wnz56fzad` is no longer on the Runpod account (read-only listing, 2026-11-18T17:09Z). Originals were LOCAL on the dispatching host. |
| [descent-finder](descent-finder/README.md) | done | Descent ≈77% F4, ≈22% linear stage; 99.9% of descent work is spent on residuals that never decompose. Opt-in F4 trace replay cuts F4 multiplications 2.29x on recorded streams with exact agreement. |
| [descent-walltime](descent-walltime/README.md) | done | Same replay: local wall time 1.26–1.29x faster (indicative, non-isolated, not counterbalanced). Corrected counted ratio 1.68x / 1.60x; the round-1 "conservative 1.62–1.71x" label was wrong. Amendment 13's 3–16x loss does not apply to this replay design. |
| [complete-accounting](complete-accounting/README.md) | partial | Counted linear-stage patch with exact conservation tests (108 random systems, all 3,415 Run50 residuals). Hooks missed 9.43e11 bitops (+27.6% of hooked descent). Run50 lower bounds recounted at 0/0.1/1 GAE. Null-count gaps on both IC and rho still forbid any §5a ranking. |
| [rho-fold](rho-fold/README.md) | done | Negation (fold 2) is the strongest legitimate fold and is already registered. The reference is weaker than it could be in another way: schoolbook F_p6 pricing; a Karatsuba/Chung–Hasan tower would cut rho cost ≈1.58x (op-count model, not measured). The "fastest rho 36.9 s" is a lucky single walk (0.387×E[steps]); expected best ≈76 s. |
| [fresh-scaling](fresh-scaling/README.md) | done (draft) | Six-size fresh-target protocol draft and a tested Rust target generator; ≈55 CPU-h modelled. **Not freezable as written**: see critic F1, F2, F4, F8. |
| [independent-validation](independent-validation/) | done | Everything recomputable checks out (Q=[d]G, statistics and bootstrap bit-for-bit, Run50 repricing, descent-finder rerun). All sets are still `insufficient_evidence`: six claims are missing from the PCC ledger (dropped by merges) and LOCAL raw archives are not in custody. |
| [root-build](root-build/README.md) | done | f4_fp.rs and metrics errors were already fixed on main. Three merge-duplicate compile errors removed (plugins.rs duplicate test, a duplicate `channels` field, a duplicate `fn main`); scoped cargo checks pass. Full workspace, clippy and test execution not run. |
| [scout-graph-ic](scout-graph-ic/LEADS.md) | done | New leads L1–L6, led by using exact-log quadratic classes as a descent factor base. |
| [scout-repo-wide](scout-repo-wide/LEADS.md) | done | Lab-wide leads, stale lines and orphan candidates. |

## Distance to rho

All values are lower bounds over lower bounds on one exposed p1009 target, so
no ranking is permitted. Against the cheapest registered rho in
expectation (negation, batch 1, 1.549e14 bitops), the deferred graph arm's
recounted cost is 0.044–0.050 of rho across w = 0, 0.1, 1. Against a
Karatsuba-priced rho (9.78e13, a model), it is 0.070–0.079. Earlier figures
quoted against rho plain-b16 (0.0625–0.0705) used a single lucky walk as
the reference and should not be cited (critic F3).

## New leads, ranked by expected value per cost

1. Land the counted linear-stage patch in shared `src/` (complete-accounting [pcc:unverified]
   next step 1). This is an accounting change, not an improvement, and it
   raises future descent subtotals by about 28%.
2. L1 (scout-graph-ic): descent over exact-log quadratic classes, with
   factorization patterns (1^4,2), (1^2,2^2) and (2^3). The first step is a
   local, ~30 s pattern tally on the recorded stream.
3. Integrate F4 trace replay into the pipeline, opt-in, and run a counted
   local test. Isolated wall-time confirmation needs paid compute (M1).
4. Amend and then freeze the fresh-scaling protocol. Fixes are needed first:
   - the exponent test (F1);
   - full G-cov coverage (F2);
   - add the quadratic-table IC arm and a stronger rho (F4);
   - a p=2017 u64 overflow pilot (F8).
5. Fill the remaining null-count gaps (graph containers, RREF scans, PRNG
   internals, and rho setup/RNG), then attempt the first legitimate §5a band
   ranking.
6. Lab-wide (scout-repo-wide):
   - repair the malformed bench record blocking 16 others;
   - rotate dead AWS keys, which block every launcher and S3 path;
   - validate the tw2l Table-B lead;
   - clean up stale `docs/ACTIVE.md` lines.

## Owner decisions

- Runpod pod `replead-r1-20261116`: $1.04/h, running since 2026-11-16. It may
  hold the only copy of `research/representation_leads_20261109` output.
  Copy the data, then terminate it. The pods `hky-*` and `bl-ladder` belong
  to draft PR #4735, whose lifetime cap does not work, so they need explicit
  deadlines.
- Adopt the operation-level linear-stage counting convention in shared
  `src/`, and choose how 1 GAE is priced: the formula (331,250 bitops) or a
  measured walk step.
- Rho reference policy:
  - adopt a Karatsuba tower;
  - report expected cost with an interval rather than the minimum of single
    runs;
  - authorize an N≥20-seed rho run.
- Paid compute, in two blocks:
  - the isolated EKS A/B for trace replay;
  - the about 55 CPU-h fresh-scaling run, after the protocol is amended.
  Both are blocked until the AWS credentials are rotated.
- Whether `pcc ledger verify` should fail when claim files lack ledger
  entries (2,588 of 3,584 claim files currently do), and whether to re-append
  the dropped entries, labelled post-hoc.
- The two root-build fixes outside `src/`: one in `tests/` and one in
  `examples/`. Both are one-line duplicate removals.

## Round 3 (2026-11-19)

All results are [pcc:unverified]. No paid compute was used.

- [l1-pattern-tally](l1-pattern-tally/README.md): **L1 step 1 keeps the lead.**
  - On the recorded Run50 stream (3,419 solutions), (1^4,2) occurs 69 times against a kill threshold of 35 or fewer, and (1^2,2^2) 238 times against 110 or fewer.
  - Observed/predicted ratios are 0.97–1.11.
  - This confirms only the pattern-frequency assumption. The exact-log match rate, valid signed classes and any descent saving are still unmeasured.
  - Next: step 2 (an exact |D_universe| count), then the step-3 matched-rows test.
  - The 92 KB seed-389 rows file is LOCAL pending a store push; see the custody note.
- [fresh-scaling-v2](fresh-scaling-v2/README.md): the amended draft protocol fixes critic findings F1–F5 and F8 ([CHANGES.md](fresh-scaling-v2/CHANGES.md)).
  - The new exponent rule FAILs the lane's own e=3 model, which v1 passed.
  - G-cov now requires a count for every inventory row.
  - The table IC arm is primary, with a priced Karatsuba rho.
  - p2017 is dropped: the frozen worker refuses it, and several unreduced u64 sums mod l were found. The ladder is now p101–p1511.
  - Modelled compute is about 23 CPU-h, down from about 55.
  - It is still a draft. The owner decisions are listed in its README.
- CI hygiene on #4741:
  - clippy debt fixed in 9 examples, plus the library errors;
  - the n83 example now reads its store-managed CSV at run time;
  - the oversized data file was removed from Git.

## Round 4 (2026-11-19): L1 steps 2-3 and L5

All results are [pcc:unverified]. No paid compute was used.

- [l1-steps-2-3](l1-steps-2-3/README.md): **L1 gets a weak PROMOTE under the rule as written. A longer run of the same stream is inconclusive.**
  - **Step 2.** |D_universe| = 254,530 classes up to sign, out of 508,536 monic irreducible U over F_1009. f = 20,510 / 254,530 = 0.0806. The halving rule does not trigger.
  - **Step 3, prespecified seed-389 stream.**
    - Matched rows: 6 (Poisson 95% 2.2–13.1). Full splits: 2.
    - Ratio 3.0x, with a 95% interval of 0.54x–30x. This is PROMOTE by the ≥2x rule.
    - Against the model full-split rate it is 1.26x (0.46x–2.75x).
  - **Not prespecified: the same walk run to 30,000 residuals.**
    - 57 matched rows (47 from (1^4,2), 10 from (1^2,2^2)) and 31 full splits.
    - Ratio 1.84x (1.17x–2.95x), which is inconclusive. Against the model rate it is 1.36x (1.03x–1.76x).
    - The model itself expects about 1.51x at this f, so the 1.5x kill line falls on the model.
  - **Control.** The local rerun reproduces Run50's deferred collection exactly: graph stats, rank 508, every phase's bitops, the scalar.
  - **Checks.** All matched rows pass the group identity and the anchor witnesses. The affine path and elliptic replay for matched rows are not yet done.
  - **Next.** Only an M3-style paired protocol on fresh targets is justified. It needs ≥100 pooled successes per arm and a decision rule preregistered against the measured full-split rate. L2 (more anchors after rank readiness) is what raises f.
- [l5-kernel-split](l5-kernel-split/README.md): **C4 is closed.**
  - Krylov plus BM is 87.60% of linear-stage macs, above the >70% rule.
  - NF does 0 multiplications.
  - Per-kernel totals conserve exactly against complete-accounting.
  - The Krylov products alone are 17.4% of descent; they are the only linear-stage target worth optimizing.

## Round 5 (2026-11-19): L1 frozen paired protocol

All results are [pcc:unverified].

- [l1-paired/results](l1-paired/results/README.md): **INCONCLUSIVE**, because the interval straddles 1.5. [pcc:unverified]
  - 96 fresh p1009 targets; F = 555, M = 789.
  - ρ̂ = 1.42, 95% interval 1.27–1.59.
  - Every control passed, and every L1 row passed the full affine and elliptic replay.
- **Established:** on fresh targets, the verified descent successes per solution are 2.42x those of full splits alone, matching the model.
- **Not resolved:** the preregistered 1.5 line, which sits on the model's own expectation. No descent-cost or wall-time saving is claimed yet.

## Round 6 (2026-12-01): L1 × C1 frozen descent-cost protocol

All results are [pcc:unverified]. No paid compute was used.

- [l1c1-cost/runs](l1c1-cost/runs/README.md): **L1 and C1 each cut descent cost to K = 2 verified successes, and they compose.** [pcc:unverified]
  - 128 fresh p1009 targets, finished under Amendment 1 after two container restarts.
  - Counted cost (95% intervals):
    - R_L1 = 0.384 (0.336–0.439);
    - R_C1 = 0.634 (0.626–0.643);
    - R_L1C1 = 0.284 (0.252–0.321).
  - Counted verdicts: L1 MATERIAL-REDUCTION, C1 MATERIAL-REDUCTION, composition COMPOSES.
  - Interaction I = 1.17: SUB-MULTIPLICATIVE, NOT-SHOWN-WITHIN-10%.
  - Indicative wall time on a non-isolated host: R_L1C1 = 0.309 (0.260–0.369). L1 MATERIAL-REDUCTION, C1 REDUCES, composition COMPOSES.
  - Every control and gate passed, including counted and wall A/A, PC1, PC1b, PC1c, PC2, DC and freshness. There were 0 kill flags and 0 censored targets.
- **Established:** a measured descent-phase saving of about 3.5x counted (about 3.2x indicative wall) over the base Nagao descent on fresh targets. This is a component result, not a leaderboard row, and no distance to rho is computed.
- **Not done:**
  - the bench record and S3 custody of the 396 MB raw data (AWS keys expired);
  - the isolated wall-time confirmation;
  - folding L1+C1 into a full end-to-end IC run.

## Round 7 (2026-12-01): second-host wall replication on Runpod (Amendment 2)

All results are [pcc:unverified].

- [l1c1-cost/amendment-2/runs](l1c1-cost/amendment-2/runs/README.md): the wall ratios replicate on a shared Runpod Threadripper slice, with all 128 targets timed.
  - R_L1C1 = 0.307 (95% 0.270–0.351), against run 1's 0.309.
  - L1 and C1 are each MATERIAL-REDUCTION, and the combination COMPOSES.
  - WALL-DET and wall A/A pass (A/A ±0.9%). The counted block is recomputed identically.
  - The host turned out to be shared, so the label stays INDICATIVE. An isolated confirmation still needs a dedicated node.
  - Cost: about $0.10 of Runpod CPU time.

## Round 8 (2026-12-01): end-to-end composition with L1+C1, and L2

All results are [pcc:unverified], exploratory and post hoc. No new compute was run.

- [e2e-l1c1](e2e-l1c1/README.md): on run 1's 128 fresh targets, a full solve costs 4.29e12 bitops (mean lower bound) with the base descent and 3.03e12 with L1+C1.
  - End to end, L1+C1 is 0.706 of base (1.42x).
  - Relation collection is now 69% of the cost, linear algebra 15% and descent 16%.
  - Distance to rho at w = 0, a ratio of lower bounds that cannot be ranked: 0.0195 against registered negation rho and 0.031 against the Karatsuba model.
- **L2, single target: not worth running.** The upper bound on its saving (the whole L1+C1 descent) pays for at most about 24% more sources. That is far below where `D_exact` grows. Multi-target amortization on one curve stays open.
- **Next lever:** the relation-collection phase, and closing the null-count gaps that block a §5a ranking.

## Round 9 (2026-12-01): relroots, reusing the sieve's roots in relation collection

All results are [pcc:unverified].

- [relroots/runs](relroots/runs/README.md): a frozen, identity-preserving change. The candidate step uses the base roots that the line sieve already found instead of re-finding them by table evaluation and a membership loop.
  - On the 128 targets of l1c1-cost run 1, every output is byte-identical (IDENTITY, PC1 and PC0 pass).
  - **R_relations = 0.779 (95% 0.776–0.782): MATERIAL-REDUCTION.** Front end 0.818, end to end with the L1+C1 descent 0.848.
  - Indicative CPU of the whole prepare: 0.725.
- **End to end (post hoc):** 2.57e12 mean bitops, against 3.03e12 with L1+C1 alone and 4.29e12 for the original baseline (0.599 of baseline, 95% 0.572–0.627).
  - Distance to rho at w = 0 is now 0.0166 registered (0.026 Karatsuba), from 0.0195. These are lower bounds and §5a forbids ranking.
- **Next levers in collection:** line enumeration per B (23% of the old relations cost) and the line sieve (26%), now larger shares of a smaller phase.

## Round 10 (2026-12-01): frobsplit, Frobenius-matrix arithmetic in relation collection

All results are [pcc:unverified].

- [frobsplit/runs](frobsplit/runs/README.md): a frozen, identity-preserving change on top of relroots. x^{p²} and the quadratic-character power in the quartic split, and the sieve's Frobenius columns, are computed from a Frobenius matrix built once from x^p, instead of by repeated exponentiation.
  - On the same 128 targets, every output is byte-identical (IDENTITY, PC1 and PC0 pass).
  - **R_relations = 0.911 (95% 0.910–0.911): REDUCES.** Front end 0.930, end to end with the L1+C1 descent 0.943. Indicative CPU 0.971.
  - Relations against the original frozen pipeline: 0.710.
- **End to end (post hoc):** 2.42e12 mean bitops (0.565 of the original baseline, 95% 0.539–0.591).
  - Distance to rho at w = 0 is now 0.0156 registered (0.0247 Karatsuba), from 0.0166. Lower bounds; §5a forbids ranking.
- **Next lever:** the line sieve, about 38% of the post-frobsplit relations cost on the t0000 development profile [pcc:unverified]. Linear algebra (18%) and descent (21%) are now comparable shares.


## Round 11 (2026-12-02): invtab, an inverse table in the line sieve

All results are [pcc:unverified].

- [invtab/runs](invtab/runs/README.md): a frozen, identity-preserving change on top of frobsplit. The line sieve's per-step Montgomery batch inversion of 2a is replaced by a lookup in a table of (2y)^{-1} built once per prime, and the quadratic-pair wrappers stop copying and scanning the p-word counter array.
  - On the same 128 targets, every output is byte-identical (IDENTITY, PC1 and PC0 pass). A first launch was killed by a container restart at 46 targets and discarded; the result is from the unchanged relaunch.
  - **R_relations = 0.876 (95% 0.876–0.876): REDUCES**, as predicted. Front end 0.904, end to end with the L1+C1 descent 0.924. Indicative CPU 0.974: the counted gain rests on bitop/v1 pricing a table read far below a multiplication.
  - Relations against the original frozen pipeline: 0.622.
- **End to end (post hoc):** 2.24e12 mean bitops (0.522 of the original baseline, 95% 0.498–0.546).
  - Distance to rho at w = 0 is now 0.0144 registered (0.0229 Karatsuba), from 0.0156. Lower bounds; §5a forbids ranking.
- **Next levers:** the sieve's forward-difference additions (about 30% of the t0000 sieve profile [pcc:unverified]); linear algebra (20%) and descent (22%) of the end-to-end cost.

## Round 12 (2026-12-02): fdsq, advancing A₁′ instead of ωA₁′² in the line sieve

All results are [pcc:unverified].

- [fdsq/runs](fdsq/runs/README.md): a frozen, identity-preserving change on top of invtab. The sieve's first forward-difference table advances A₁′ (degree 4) instead of P₂ = ωA₁′² (degree 8), and 1/(2a) is read from a table indexed by u = A₁′(x).
  - On the same 128 targets, every output is byte-identical (IDENTITY, PC1 and PC0 pass).
  - **R_relations = 0.962 (95% 0.962–0.962): REDUCES**, as predicted. Front end 0.971, end to end with the L1+C1 descent 0.978. Indicative CPU 0.963: this saving is real native work.
  - Relations against the original frozen pipeline: 0.598.
- **End to end (post hoc):** 2.19e12 mean bitops (0.510 of the original baseline, 95% 0.488–0.535).
  - Distance to rho at w = 0 is now 0.0141 registered (0.0224 Karatsuba), from 0.0144. Lower bounds; §5a forbids ranking.
- **Correction to round 11:** the invtab results first committed run 1's input hash list as the run's RAW list; it is replaced by the run's own output list.
- **Next levers:** linear algebra (20%) and descent (23%) of the end-to-end cost are now about as large as the sieve's remaining share; the sieve's P₃ = Re(B²h) table (degree 9, the lines without shared arrays) is the largest remaining addition stream in it.

## Round 13 (2026-12-02): lasmall, small-coefficient Lanczos operator

All results are [pcc:unverified].

- [lasmall/runs](lasmall/runs/README.md): a frozen, identity-preserving change on top of fdsq, in the linear-algebra rank check. The Lanczos normal operator scales the vector by the random column weights instead of folding them into the matrix, so the ±1, ±2, ±3 entries (almost all of them) cost modular additions instead of 58-bit products; β uses the identity (Bwᵢ)·(Bwᵢ₋₁) = wᵢ·Bwᵢ.
  - On the same 128 targets, every output and every Lanczos step is identical (IDENTITY, STEPS, PC1 and PC0 pass).
  - **R_linear_algebra = 0.235 (95% 0.233–0.237): MATERIAL-REDUCTION**, as predicted. Front end 0.800, end to end with the L1+C1 descent 0.846. Indicative CPU 0.975: the rank check is a small native share.
- **End to end (post hoc):** 1.85e12 mean bitops (0.432 of the original baseline, 95% 0.412–0.452).
  - Distance to rho at w = 0 is now 0.0120 registered (0.0189 Karatsuba), from 0.0141. Lower bounds; §5a forbids ranking.
- **Next levers:** relations are 67% and descent 27% of the end-to-end cost; linear algebra is down to 6%. The sieve's P₃ table and the L1+C1 descent are the largest remaining streams.

## Round 14 (2026-12-03): divlead, polynomial division without the cancelled leading product

All results are [pcc:unverified].

- [divlead/runs](divlead/runs/README.md): a frozen, identity-preserving change on top of lasmall. Each reduction step of `FpRing::divrem` skips the product and subtraction for the leading coefficient, which is zero by construction, and writes the zero directly.
  - On the same 128 targets, every output and every rank check is identical (IDENTITY, RANK, PC1 and PC0 pass).
  - **R_relations = 0.946 (95% 0.946–0.946): REDUCES**, as predicted. Front end 0.950, end to end with the L1+C1 descent 0.964. Indicative CPU 1.007: the native effect is below what the shared host resolves.
  - Relations against the original frozen pipeline: 0.566.
- **End to end (post hoc):** 1.78e12 mean bitops (0.416 of the original baseline, 95% 0.397–0.436).
  - Distance to rho at w = 0 is now 0.0115 registered (0.0182 Karatsuba), from 0.0120. Lower bounds; §5a forbids ranking.
- **Next levers:** relations are 66% and descent 28% of the end-to-end cost. In the t0000 relations profile, the Frobenius step of line enumeration (about 20%) and the candidate checks (about 35%) are the largest stages [pcc:unverified].

## Round 15 (2026-12-03): quadtab, the quadratic factors of G from an incidence table

All results are [pcc:unverified].

- [quadtab/runs](quadtab/runs/README.md): a frozen, identity-preserving change on top of divlead. A table built once per process lists, for every line `B = x + b0 + b1·t`, the irreducible quadratic factors of `G = Im(B²h)`. Line enumeration then divides them out and runs the Frobenius only on what remains (degree 6 to 8), or skips it (degree 3 to 5). The degree-2 split reuses `edf_frob`'s random draws through traces.
  - On the same 128 targets, every output and every rank check is identical (IDENTITY, RANK, PC1 and PC0 pass).
  - **R_relations = 0.928 (95% 0.926–0.929): REDUCES.** Front end 0.934, end to end with the L1+C1 descent 0.952. The table build is charged in every target. Indicative CPU 0.925.
  - Relations against the original frozen pipeline: 0.525.
- **End to end (post hoc):** 1.70e12 mean bitops (0.396 of the original baseline, 95% 0.378–0.415).
  - Distance to rho at w = 0 is now 0.0110 registered (0.0174 Karatsuba), from 0.0115. Lower bounds; §5a forbids ranking.
- **Next levers:** relations are 64% and descent 29% of the end-to-end cost. The candidate checks (about 35% of relations on t0000 before this round) are the largest remaining relations stage [pcc:unverified].

## Round 7 (2026-12-03): ladder, how each phase grows with l

All results are [pcc:unverified].

- [ladder/runs](ladder/runs/README.md): a frozen local size ladder on fresh public targets (drand nonce) at p = 383, 661, 1009 and 1511, 24 targets each, with the quadtab configuration. All 96 targets reached rank; PC passed. Amendment 1 reprices rho at each size's bit width.
  - **Exponents in l:** relations 0.258 (95% 0.248–0.268), factor base 0.233, descent 0.034 (flat), front 0.273, total 0.126. All are below 1/3.
  - **Linear algebra is 0.423 (0.367–0.481), the one phase above 1/3.** Post hoc: at p1511, two targets retried failing rank checks, which are 40% of that size's linear algebra. A single successful check grows as 0.369 (0.365–0.374), and about 0.32 once the mod-l width is removed.
  - Distance to the (lower-bound) rho model: 0.204 at p383, 0.0455 at p661, 0.0157 at p1009 and 0.0068 at p1511. §5a forbids ranking.
- [descent-scaling-dev](descent-scaling-dev/README.md): a dev exploration. Per residual, the descent's F_p work is constant across p and its acceptance shows no trend, so the descent is a large constant, not a growing term.
- **Next levers toward the cube root:** predict a failing rank check before its three Lanczos attempts; cut the descent constant (acceptance per residual, early rejection of hopeless residuals). Round 8 (fqkara, Karatsuba field products) is frozen and running.

## Round 9 (2026-12-03): rankskip, refuse a rank check that cannot succeed

All results are [pcc:unverified].

- [rankskip/runs](rankskip/runs/README.md): a frozen, identity-preserving change on the 96 ladder targets. Arm A is the committed ladder run, checked against its raw digest. A scan of the matrix's occupied columns refuses a rank check when a column is empty. An empty column puts e_c in the kernel next to the log vector, so the rank is at most columns − 2 and no certificate is possible. The schedule and seeds advance as after a failed check.
  - PC0, IDENTITY and RANK-SOUND pass on all 96 rows. Arm B refused exactly arm A's 5 failed checks (4 on p1511 t0018, 1 on t0022) and no other check.
  - **Primary R_linear_algebra@1511 = 0.598 (95% 0.347–1.000003): INCONCLUSIVE** by the rule. The saving is concentrated on 2 of 24 targets: linear algebra there fell to 0.078 and 0.252 of A's.
  - **The linear-algebra exponent tightens from 0.423 (0.367–0.482) to 0.369 (0.365–0.374).** That is still above 1/3 in bitops. Width-normalized it is 0.325 (0.321–0.330), below 1/3. Front 0.266, total 0.122.
  - Distance to rho at p1511: 0.0065 registered, 0.0104 Karatsuba. Lower bounds; §5a forbids ranking.
- **Reading:** on p = 383–1511, no phase grows faster than l^(1/3) once the polylogarithmic mod-l width is removed [pcc:unverified]. In bitops, linear algebra is 0.036 above it.
- **Next levers:** extend the ladder to p = 1777 and 2027 (the u64 limit on l; about 9–12 GB per run, so the host must be otherwise idle), and cut the descent and relations constants.

## Round 8 (2026-12-03): fqkara, Karatsuba products in F_{p²} and F_{p⁶}

All results are [pcc:unverified].

- [fqkara/runs](fqkara/runs/README.md): a frozen, identity-preserving change on top of quadtab.
  - F_{p²} products take four F_p products instead of five, and squares use a dedicated formula. F_{p⁶} products take six F_{p²} products instead of nine.
  - On the same 128 targets, every output and every rank check is identical (IDENTITY, RANK, PC1 and PC0 pass).
  - **R_relations = 0.980 (95% 0.9799–0.9803): REDUCES.** Front 0.982, end to end with the L1+C1 descent 0.987. Indicative CPU 1.023: in native time, the extra additions offset the saved products on this host.
  - Relations against the original frozen pipeline: 0.514.
- **End to end (post hoc):** 1.677e12 mean bitops (0.391 of the original baseline). Distance to rho at w = 0 is 0.0108 registered and 0.0171 Karatsuba model (like for like on the tower arithmetic). Lower bounds; §5a forbids ranking.

## Round 10 (2026-12-03): qsplit, the quartic split in a quadratic subalgebra, plus leads 1-4

All results are [pcc:unverified].

- [qsplit/runs](qsplit/runs/README.md) is a frozen, identity-preserving change on 128 fresh p1009 targets, with arm A = fqkara.
  - **QSPLIT** powers t = r^{p+1} mod Q in F_p[T]/(T² − sT + n), because t is congruent to a constant modulo each quadratic factor.
  - **DEGSKIP** skips the Frobenius/DDF stage when no target degree is feasible.
  - IDENTITY, RANK, PC1 and PC0 pass on all 128 targets.
  - **R_relations is 0.9400 (0.9397–0.9402), REDUCES**, as preregistered (about 0.940). R_front 0.945; end to end with the L1+C1 descent 0.9616 (0.9605–0.9627).
  - End-to-end mean goes from 1.677e12 to 1.612e12. Distance to rho at w = 0 goes from 0.01083 to 0.01041 (registered) and from 0.01713 to 0.01648 (Karatsuba). These are lower bounds, and §5a forbids ranking.
- Leads 1-4 were chased in parallel as dev records, each checked by an adversarial reviewer that did not refute it.
  - [learnbound/dev](learnbound/dev/README.md): the C1 learning charge is about 263 times the tracked RREF it bounds. Counting it exactly would cut about 6.7% end to end, but that is accounting, so it is an owner decision and no saving is claimed. The identity-preserving trim is worth about 0.007%.
  - [lacscale/dev](lacscale/dev/README.md): Lanczos in the column-scaled basis keeps outputs identical and gives R_linear_algebra of about 0.90 on 3 targets. It is the next frozen protocol.
  - [nagao-early-abort/dev](nagao-early-abort/dev/README.md): negative. Failure is decidable only after about 95% of a residual's work, and skipping work changes the chain. The next descent lead is the F4 replay kernel (61% of Nagao).
- **Shares of the end-to-end mean now:** relations 62%, descent 31%, linear algebra 6%.

## Round 11 (2026-12-03): lacscale, Lanczos in the column-scaled basis

All results are [pcc:unverified].

- [lacscale/runs](lacscale/runs/README.md) is a frozen, identity-preserving change on the 96 ladder targets, with arm A = rankskip.
  - The Lanczos loop tracks u = C·w, so the column weights are applied once per iteration instead of twice. Every scalar and the kernel are equal mod l.
  - PC0, IDENTITY, STEPS and PHASES pass on all 96 rows.
  - **R_linear_algebra is 0.9005 (0.9004–0.9006), REDUCES**, as preregistered (about 0.90). By size it is 0.913, 0.905, 0.901 and 0.899; R_total is 0.9957.
  - The linear-algebra exponent goes from 0.3692 to 0.3673. Width-normalized it is 0.3234, below 1/3.
  - Distance to rho at p1511: 0.00650 registered, 0.01038 Karatsuba. These are lower bounds, and §5a forbids ranking.
  - Visual report: [lacscale/runs/report/REPORT.pdf](lacscale/runs/report/REPORT.pdf). Round 10's qsplit report is at [qsplit/runs/report/REPORT.pdf](qsplit/runs/report/REPORT.pdf).
- **Reading:** this is a constant on the 6% linear-algebra share, about −0.6% end to end. The largest remaining identity-preserving levers are in relations (62%) and in the descent's F4 replay kernel (about 19% end to end).

## Round 12 (2026-12-04): nagao-nof4, the pruned F4 replay in the Nagao descent

- Frozen protocol `nagao-nof4/PROTOCOL.md` (freeze 3045b96dc8), primary arm C. Red-team review
  (`nagao-nof4/dev/REDTEAM.md`) returned holds-with-conditions on the dev record and is folded in. Every
  number is [pcc:unverified].
- F4-free solvers lose: Macaulay, u-resultant, Hessenberg, block-companion determinant all cost 1.5× to
  >100× the F4 trace replay. Block Wiedemann (REDTEAM F5) is unresolved, not negative, and not measured.
- Instead the replay's dead work is pruned. Three arms over held-out t0012–t0127, 24 fresh cold p1009
  targets and the 96 ladder rows (236 targets): A unpruned; B row pruning with a sound randomized span
  check (k = 6, union bound 7.0e-12); C the back-substitution skip alone (no certificate needed).
- **Arm C REDUCES**: R_nagao 0.94456 (ci [0.94344, 0.94656]), R_descent_window 0.95741 (ci [0.95608,
  0.95909]), holding across all six strata. **Arm B INCREASES** (R_nagao 1.02373): the span check that makes
  dead-row pruning exact costs about 21% of the Nagao step, more than the pruning saves. Only the
  back-substitution skip pays off.
- Identity preserved: all STOP-gates passed (REPRO, IDENT across 27 det keys except `counted`, HASH, SHADOW
  on residuals with no F_p root included, REDO, CAP, WALL). 6 of 236 targets certified a live-row set other
  than the dev mask (flagged, not stopping; does not affect arm C).
- End to end: the compose-based descent share is 16.4%, so R_e2e_C is 0.9929 (about −0.7%). The dev record's
  −4.7% (from a 31% share) does not survive. Distance to rho (distance remaining, §5a): arm C reduces it
  slightly at every size (ladder-1511 rho_registered A 0.005509 / C 0.005450).
- Wall (F3, indicative, non-isolated host): A/A gate NOISE, so A/B and A/C NOT-RESOLVED; an isolated-host
  wall A/A and A/B is the open item.
- Run and visual report: [nagao-nof4/runs/README.md](nagao-nof4/runs/README.md),
  [nagao-nof4/runs/report/REPORT.pdf](nagao-nof4/runs/report/REPORT.pdf).

## Round 13 (2026-12-04): relcut, removing an inverse in candidate peeling

- Frozen protocol `relcut/PROTOCOL.md` (freeze 2fd9aee1d7), cube-root item 3, the first identity-preserving
  cut in relation collection (62% of the qsplit e2e). Dev record `relcut/dev/README.md`, red-team
  `relcut/dev/REDTEAM.md` (holds-with-conditions, folded in). Every number is [pcc:unverified].
- `CROSSMUL=1` removes one F_{p^2} inverse per base root in candidate peeling: the ordinate test y == ±b.y
  becomes −a(x) == ±b.y·c(x) (den != 0 is already checked, so multiplication by den is a bijection — exact).
  Both arms do one f.mul (it cancels); arm B omits the f.inv entirely.
- **R_relations 0.98614 (ci [0.98597, 0.98630]), REDUCES**, over 128 held-out p1009 targets plus the 96
  ladder rows. Unchanged with the four dev targets removed. Per stratum: heldout-1009 0.9864, ladder-383
  0.9906, ladder-661 0.9872, ladder-1009 0.9860, ladder-1511 0.9848 — REDUCES everywhere, the reduction
  growing with the prime as the inverse's bitop share rises with bits(p).
- Identity preserved: arm A reproduces the frozen qsplit relations byte-for-byte on all 128 held-out
  targets (PC0), every IDENTITY/PHASES/RANK gate passed, and arm B never increases relations.
- End to end (outside tables A–C): R_e2e 0.99148 composed with the frozen l1c1 descent (share 0.3102),
  about −0.85%. Distance to rho (distance remaining, §5a): arm B closer at every size (ladder-1511
  registered A 0.006508 / B 0.006460).
- Run and visual report: [relcut/runs/README.md](relcut/runs/README.md),
  [relcut/runs/report/REPORT.pdf](relcut/runs/report/REPORT.pdf).

## Round 14 (2026-12-04): bwiedemann, resolving nagao-nof4 REDTEAM F5 (block Wiedemann)

- Count-only prototype resolving the unresolved nagao-nof4 REDTEAM F5 finding: is block Wiedemann
  (option c4 — the m=6 "read functionals", n=1, with a matrix Berlekamp--Massey) a net reduction of the
  zero-dim linear stage? Lead `bwiedemann/`, every number [pcc:unverified]. This is a **negative result**,
  not a measured gain over the IC baseline.
- Instrument: the repository's canonical block Wiedemann `src/cryptanalysis/large_prime_graph/
  block_wiedemann.rs` (pinned byte-for-byte in `bwiedemann/SOURCES.sha256`, compiled unchanged via
  `#[path]`), whose `BwStats` already count `generator_mults` (sigma-basis field muls = the matrix BM),
  `sequence_spmv` (matvecs) and `projection_mults` (functional reads). Run at N = delta = 70 (and 64, 76),
  density ~17 nnz/row, schedules (m,n) = (1,1)..(6,1), 8 seeds.
- **Matrix BM at m=6, N=70 ~ 2.67e5 macs — about 3.6x F5's 7.4e4 break-even.** The matvec does fall to
  0.608x as F5 expected, but the sigma-basis matrix BM grows ~quadratically in m and overwhelms it. In the
  record's per-residual units, c4 (m=6) ~ 2.28x the current scalar Krylov+BM+projection (+~42% of the nagao
  7.137e8-bitop baseline). Robust across N in {64,70,76} and k in {12,17,24}. `generator_mults` is
  deterministic in (N,m,n), so N=70 is t0000's value — no per-target sequence extraction needed.
- No block schedule is a robust reduction of the actual pipeline; the small-m (m=2,3) near-even points sit
  inside the ~1.2e4-mac slack between the harness sigma-basis(1,1) baseline and the pipeline's tight scalar
  BM, so they are withheld. **F5 resolved: NEGATIVE** — the record's scalar-path decision stands, though
  both the record and F5 under-counted the matrix BM ~3.6x.
- Run and visual report: [bwiedemann/README.md](bwiedemann/README.md),
  [bwiedemann/runs/report/REPORT.pdf](bwiedemann/runs/report/REPORT.pdf). PR #6845.
