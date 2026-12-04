# R9: open problems, backlog, ACTIVE and session-log sweep (prime-field IC toward p^(2/5))

Date 2026-11-29. Read-only sweep. Nothing run, built or committed. All lab numbers are [pcc:unverified] unless a pcc claim id is named (none is named in the files read). Citation form repo:path:line, repo = crypto.
research-kb: ToolSearch "research-kb" found no such tool (only engineering github/asana MCP connection failures), so kb_status and search_knowledge were not run; swept by grep. No source_ids to record.
Coverage: 283 files under problems/ and backlog/ matched the keyword filter (name or first 20 lines; 215 files in problems/, 126 in backlog/, counts include non-matching). I read in full or by status/next-step sections the ~15 prime-field-IC ones listed below; the backlog XP-* dirs were identified by name only (card.json/README not opened), so backlog coverage is shallow.

## 1. Where things stand (derived from the files)

- The p^(2/5) exponent needs a decomposition engine at m=5 costing p^(<=1/5) per row. Nothing in problems/ or ACTIVE supplies one. [derived, from crypto:research/fp_ic_p25_20261129/sweep/R10-kaarelson-and-primefield-ic-e2e.md:75-77, which cites the Kaarelson v2 paper; paper claims not re-verified here]
- Measured work in the last 48 h is constant-factor and component work on 2^31-1 and toy fields, none moves the exponent. E.g. M31 graph-control cold wall 801 -> 41 ms at 4 threads (paired median 20.4x) [pcc:unverified] (crypto:docs/ACTIVE.md:14); this is the signed-couple, two-term-row source, still ~18x rho per an earlier line (crypto:docs/ACTIVE.md:91).
- Kaarelson-type exponent-improving rows have >=5 terms; the signed-matroid adapter consumes two-term rows only (crypto:docs/session-logs/2026-11-29.md:572).

## 2. Open problems (status, next discriminating step, unblocker)

P1 Prime31 exact pair-spectrum query (PR #4977, #4979). Status open, math algorithm gap plus separate native build dependency (crypto:problems/prime31-exact-pair-spectrum-query.md:3-4). Need exact O~(D^theta+h), theta<1, target-query algorithm vs the quasi-linear-in-D baseline (D<=B^2); stronger conditional target theta<1/2 (:25-26 area, section "What would unblock it"). Next step: exploit the leaf algebra and swap symmetry in R_M J_M = kappa C_M^2 without a quadratic-size target table (:31-33). Blocked on MATHEMATICS (lemma) plus original-root native build (third run 45113871392 failed compilation). ACTIVE restates it (crypto:docs/ACTIVE.md:605).
P2 Shared-S3 Prime31 validation/measurement (PR #4922). Open; compiler SIGKILL (cause unknown, OOM not established), no authenticated workflow dispatch, canonical protocol blob unreadable (VLT1 binary), no EKS admission; production full-chart dispatcher not implemented (crypto:problems/shared-s3-prime31-execution-gates.md:3-8 and evidence section). Blocked on INFRASTRUCTURE (gh/AWS/EKS/protocol access) plus ENGINEERING (chart adapter). ACTIVE: crypto:docs/ACTIVE.md:616.
P3 RR9 call-owned F4 / whole-collector accounting (draft PR #5274). Open; implementation and measurement gap; F4 counters are process-global, partial lower bounds; no run can get a fully-charged label (crypto:problems/rr9-f4-whole-collector-accounting.md:3-20). Next: route all allocation/scratch/root bookkeeping through call-owned accounting, then independent ledger review (:240-252). ENGINEERING.
P4 Vitse Prime31 full-library validation (PR #5016). Blocked on duplicate test module round73_mersenne_single_fold at prime_radical_root.rs lines 5097 and 5409, E0428, at main 71408278 (crypto:problems/vitse-prime31-full-library-validation.md:3,10-14). ENGINEERING (source owner). Note: ACTIVE line 99 reports later "full library run completed with four unrelated failures", so this record may be stale [open, unreconciled].
P5 Rootfinding complete-cost calibration. Open; native field operations not exposed in sealed ecbench records, need L2 panel with rho A/A (crypto:problems/rootfinding-complete-cost-calibration.md:3-6,40-42). INFRASTRUCTURE (isolated Linux host/L2) plus instrumentation. Companion ACTIVE: claim-grade rootfinder qualify, L2+Magma (crypto:docs/ACTIVE.md:101; L0 189/189 roots agree, median native/flint 1.4165 [pcc:unverified], crypto:docs/ACTIVE.md:100).
P6 Generalized rootfinding all-roots 8x. Open; needs complete canonical original-root output and a preregistered 20-hard-case gate with A/A<=10 percent (crypto:problems/generalized-rootfinding-all-roots-8x.md:3-4,35-50). ENGINEERING plus INFRA for the gate (blocked three-shard card).
P7 APS single-relation complete cost. Open; F4 counter excludes factor-base/label build, symbolic construction, root decoding, sign search, dedup, verification (crypto:problems/aps-single-relation-complete-cost.md:3-12). ENGINEERING (accounting). Newest APS items: prime-order labeled tower is not a univariate PKM composition; three-leaf yield <= 4t^2/(r-1) (crypto:docs/ACTIVE.md:597); block-local coefficient walks open (crypto:docs/ACTIVE.md:78).
P8 Prime-field conductor-gap algebraic oracle. Open; no native prime-field algebraic oracle in ecbench pipeline; next implement one bounded two-summand encoding on a small enumerable field vs MITM control (crypto:problems/prime-field-conductor-gap-algebraic-oracle.md:3-4,54-58). ENGINEERING.
P9 Prime-field chained transfer no advantage. Open derived/measured obstruction; a transfer must land on a lower-exponent DLP than sqrt(p); next: split-Jacobian census (cannot lower the exponent, constant only) (crypto:problems/prime-field-chained-transfer-no-advantage.md:3-5,55-73). MATHEMATICS.
P10 Cross-summand equation budget. Open proof gap (counting argument, not a theorem); need Theta(N) independent bounded-degree cross-summand equations in Theta(N) bounded-fibre unknowns; next: multiples and null-support controls at t=2,3, m=2..5 then m=4,N=20 (crypto:problems/prime-field-cross-summand-equation-budget.md:3-4,58-79). MATHEMATICS with a minutes-scale local control.
P11 Primo prime-field theory gap. Open; need native frontend with exact semantics for QF_BV/QF_FF encoding (crypto:problems/primo-prime-field-theory-gap.md:3-4,44-65). ENGINEERING; low priority for exponent.
P12 JV F4 minimum completed cases. Open validation gap, runtime cause unknown (crypto:problems/jv-f4-minimum-completed-cases.md:3-4,44-56). ENGINEERING/diagnostics.
P13 Refined RR5 cold comparison (PR #5142, Codex). Open; corrected-policy degree-32 output blocked on canonical tooling, image/launcher binding, live budget/access and S3 checkpoint; eleven raw files await artifact migration (crypto:problems/refined-rr5-cold-comparison.md:3-4,100-140; crypto:docs/ACTIVE.md:243). INFRASTRUCTURE plus math validation (F127 RUR coordinates).
(Binary-field items seen in filter, out of scope: gf2-fixed-schedule-f4-unavailable, binary-semaev-chain-sat-*; crypto:problems/.)

## 3. ACTIVE.md prime-field IC lines (Active items, quoted with PR)

- Parent task: prime-field ECDLP IC toward p^(2/5), sub-problems faster relation collection, F4/Groebner, generalized root finding (crypto:docs/ACTIVE.md:21; PR not named on that line).
- Open: PDP pair-lift dense-reducer cap sweep, draft PR #5522 (:29); replication stop-label correction, PR pending (:32); signed-matroid graph IC transfer to ordinary prime fields, tracking #5480/result #5487/#5488, cold comparison open (:37); PKM F4 oracle rebuild ledger, draft #5385 (:66); PKM oracle selector parity branch, #5383 tracking only (:67); M31 fresh-seed graph-IC vs optimized negation-rho, draft #5370 (:74); APS block-local walks (:78); RR5 priority correction #5345 (:79); B677 Semaev multi-witness delivery, #5348 (:81); claim-grade rootfinder qualify (:101); point-index e2e panel, draft #5288, native L2 and live S3 readback open (:103); Prime31 four-leaf base-size cost prescreen #4955 (:247); Semaev-only Frobenius complete charts (:157); PKM map sweep #5061 (:162).
- Done, with results: coordinate-input e2e solver, content PR #5554 (:27); balanced projective F4 panel, protocol #5495, impl #5502, result #5503 (:36), independent replay #5511 80/80 exact outcomes, 244/244 hashes, rank 5/5 fallback-assisted (:35); exact projective m>=4 PKM/Semaev F4 sweep, #5474/#5479/#5491, t=3 stopped at dense reducer guard (:39); APS-labeled tower control #5476/#5481/#5482/#5486/#5497 (:38); M31 15x goal #5322 (:14, :82-90).

## 4. ACTIVE.md Blocked section (prime-field IC, quoted lines)

- APS/PKM prime-order labeled tower, #5518/#5529 (:597). B677 Semaev delivery: cold EKS comparison not run, runtime has no AWS/EKS identity or native-command MCP, isolab-experiment.yml accepts registered ECBench methods only (:598). Trace-kernel basis #5121: needs S3 checkpoint upload and funded EKS admission (:599). RR5 B677 #4974: full-root CI stops on malformed binary_hyperelliptic_index_calculus.rs, no EKS request run (:607). Shared S3 #4922 (:616). Lazy-orbit sweep #4565: over monthly budget cap, no lab AWS identity (:631).

## 5. Session logs (newest two: 2026-11-28, 2026-11-29)

- 11-29 (read in grep scope; 11-28 only via ACTIVE-line cross-reference, not read in full): cold projective-chain F4 panel 96 processes, 89 exit 0, 7 timeouts all t=3 m=7, all 89 F4 calls censored with grid fallback (crypto:docs/session-logs/2026-11-29.md:300-302); extension: t=2,m=4 14/16 uncensored, t=3,m=4 0/16, size-guard cause traced to dense reducer block cap (:378, :458); balanced topology 80 attempts, t=2 F4 gains (e.g. 7.77 M vs 49.1 M multiply-adds), t=3 censored (crypto:research/projective_balanced_f4_20261129/RESULTS.md, table); B677 e2e: 668 useful rows, rank 506 after LP 162, 6,745 ms cold, recovered scalar 987654321, replay pass (crypto:research/primefield_ic_e2e_20261129/RESULTS.md:5-14); five-sum generic 2+3 MITM is B^3 = p^(3/5), tuned law p^(5/9) fitted 0.547 (:593).
- Open threads 11-29: find a >=5-term ordinary-prime decomposition source with cold cost below generic sum-table and matched rho (:603); matched EKS Spot cold comparison needs an AWS/EKS client the runtime lacks (:883); companion-reuse / stagewise large-prime tree (:1067).

## 6. Blocked on infrastructure versus mathematics versus engineering

INFRASTRUCTURE (AWS/EKS/S3/conductor/auth): P2, P5 (L2), P13, B677 cold EKS (ACTIVE:598), trace-kernel #5121, lazy-orbit #4565, point-index #5288, artifact upload (invalid AWS key, session log :504), conductor raw-object publication (ACTIVE:~620, missing AWS credentials), gh unauthenticated for workflow dispatch.
MATHEMATICS: P1 (sublinear query lemma), P9, P10, the missing p^(<=1/5) engine; Coppersmith-type small-root lattices reach only p^(1/6) per variable at S3 per R10 paraphrase of the paper [claimed].
ENGINEERING: P3, P4, P6, P7, P8, P11, P12; PDP dense reducer cap (#5522); balanced F4 t=3 censoring.

## 7. Instruments that exist (path check by ls; builds NOT run)

- research/prime31_graph_ecdlp_20261123/native/{main.rs,mitm_four.rs,mitm_four_fast.rs,rho_control.rs,split_gate.rs,bench_e2e.sh,Cargo.toml,Cargo.lock} exist; build recorded as passing in ACTIVE (:14,:87-90) [claimed].
- examples/ contains aps_pkm_labeled_tower_control.rs, aps_pkm_prime_order_gate.rs, aps_queued_workers.rs, aps_scalar_check.rs, aps_single_relation_check.rs, chained_s3_prime31_pilot.rs, gaudry_cubic_graph_compare.rs (exist; build state not tested here). Cargo.toml registers projective_chain_f4_cold at line 707.
- research/primefield_ic_e2e_20261129/{PROTOCOL.md,RESULTS.md,verify.py,b677.json,toy.json}; example primefield_ic_e2e.rs exists at examples/primefield_ic_e2e.rs (ls-checked; named in RESULTS.md:3).
- research/projective_balanced_f4_20261129/{native_sweep.rs,rank.rs,run.sh,PROTOCOL.md,RESULTS.md,REPLICATION.md}; research/rootfinder_qualify_20261128/PROTOCOL.md.
- Root-library full build is NOT known good: SIGKILL (P2), duplicate test module (P4), delimiter errors in binary_hyperelliptic_index_calculus.rs (ACTIVE:607).

## 8. Open items for the orchestrator

1. P4 status vs ACTIVE:99 conflict unreconciled. 2. 2026-11-28 log not read in full. 3. Backlog XP-* cards not opened. 4. No measured per-decomposition exponent e at m=5 exists; that is the discriminating measurement for p^(2/5) (R10:77). 5. research-kb unreachable.
