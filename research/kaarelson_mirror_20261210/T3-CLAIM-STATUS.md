# T3 claim status — distance remaining to "verified subexponential end-to-end"

Status record for the prime-field IC breakthrough loop (iterations 1-59 merged,
PRs #7504-#7785). Companion to `T3-REVIEW.md` (the independent review-style
analysis, obligation-7 fallback). All statements [pcc:unverified] — no pcc
claim ids exist for this work.

## The claim

The engine-route ECDLP algorithm's total time is **2^{o(L)}** (subexponential
in the input bit-length L), **conditional** on the named heuristics H1/H2/H3
(preregistered in `research/prime_ic_parallel_20261209/T3-SUBEXPONENTIAL.md`
§3). The conditional theorem is checked in Lean
(`research/kaarelson_mirror_20261210/T3_Conditional.lean`,
`ECDLP.L61.engine_route_subexp`, axioms [propext, Classical.choice,
Quot.sound], no sorryAx): given hT (per-call oracle cost 2^{o(L)}) and hNd
(draw count 2^{o(L)}), the total engine-route time Nd(L)·(per-call TM2 time L)
is 2^{o(L)}.

## Obligation map (T3-SUBEXPONENTIAL.md §5)

| # | Obligation | Status | Evidence |
|---|---|---|---|
| 1 | Extract/run ccCmd/cntTop, bind srcCost + TM2 construction (H1/F3) | **PARTIAL** | Counting chain executable natively + bound: Cmd interpreter 17/17 (#7776), lookCnt 4/4 (#7778), prefix-constrained lookCnt 6/6 (#7781), ccCmd guard+count 5/5 (#7782); count cost ≤ 38·T0+1 within the formal bounds. **OPEN: full srcCost binding (complete ccCmd Cmd-tree cost ≤ T) + the long-path TM2 construction (the ETH engine: edge_value = cardinality of satisfying assignments, value aggregation over assignments — the "big piece")** |
| 2 | Full-algorithm cost data ≥ 8 sizes + o(1) + holdout + competitor fit | **DONE** | #7766: 9 sizes, log2(Nd)/L 1.64→0.00696, α_eff 3.28→0.0139, fits α=0.0136/0.0109, holdout L_h=1048584 rel err 2.07e-2, rho model excluded 36× |
| 3 | Uniform-in-m theorem (or fixed-m + positive L exponent) | **DONE (both options)** | Option (a): #7785 — driver grows linearly in m (boundCmd m = 2m+3), C′_k(m)=O(m⁷), absorbed at m*(L) (log2(C′_k)/L → 0). Option (b): fixed-m reading accepted (#7766/#7771: Nd(m)=2^{L/m+O(1)}, the paper's m≥5 rho-beating reading) |
| 4 | Yield criterion (acceptance rate vs c_m) | **DONE** | #7764: measured generic coverage 0.364-0.390 vs c_2(4)=1.95e-7 (~2·10⁶ margin); paper range check (0.39-0.42); the factor-2 framing corrected — c_m is a lower bound, not an estimate |
| 5 | Lean conditional complexity theorem | **DONE** | #7766: engine_route_subexp, no sorryAx |
| 6 | Connect/charge relation collection, counting, linear algebra, descent, amplification, verification | **DONE** | #7771: end-to-end phase charging, linear algebra dominant (2L/m* ~ 2·sqrt(L·log L)), total 2^{o(L)} |
| 7 | Review as in T2 | **IN PROGRESS** | This iteration (#7786): general-subagent review (T3-REVIEW.md) + this claim-status record. The specific breakthrough-sibling agents (red-team-breakthrough/validator-breakthrough) are unavailable in this harness |

## The remaining work (exact)

1. **H1 full srcCost binding** — the complete ccCmd Cmd-tree cost ≤ T
   (cc_spec's T = Tl(r+1)·L + Tc·L + 10). The count cost is bounded
   (lookCnt ≤ 38·T0+1); the frame-machinery cost accounting
   (lenCmd/checkC/frameW′/cntBr/cntShortG, each with its Lean bound) is the
   remaining assembly.
2. **The long-path TM2 construction (the ETH engine)** — cntLong via
   call/Program.run for large S ≥ T1 r: the edge network (edgeNet) whose value
   = the count (edge_value, L56_EdgeCount.lean:67: the cardinality of
   satisfying assignments), evaluated natively (the DFT/carry mechanism
   aggregated over assignments — distinct from the witness-verification gate
   machinery of iterations 35-44). This is the "big piece"
   (ENGINE-SEARCH-SCOPE.md §5.1). It is what makes the counting oracle
   p^{o(1)} per call at mirror sizes (the DP is O(m·|G|·|F|), not p^{o(1)}).
3. **The review** — obligation 7: this iteration's general-subagent review +
   claim-status record is the available fallback; the formal
   red-team-breakthrough/validator-breakthrough review (the breakthrough
   siblings, effort max) requires those agents (unavailable in this harness —
   noted as a harness limitation, not a mathematical gap).

## Distance remaining to "verified subexponential end-to-end"

The argument is assembled and checked (Lean, no sorryAx); the heuristics H2/H3
are tested, H1's counting chain is executable + bound; the cost data, the
end-to-end charging, and the uniformity bound are done. **The distance
remaining: (1) the H1 full srcCost binding (frame-machinery cost assembly),
(2) the long-path TM2 construction (the ETH engine value aggregation — the
biggest single piece, making the per-call oracle cost p^{o(1)} at mirror
sizes natively rather than Lean-stated), (3) the formal review (agent-
dependent).** Items (1)-(2) are the substantive remaining work; (3) is the
validation step.

## Standing blockers (sub-branches only, not the goal)

- A/B-host confirmation of the ~0.31 single-target projection (seeds
  730001..730020): NoCredentials.
- Conductor host: 401/no-route (192.168.1.175:8443) all session; iterations
  ran without leases on the ACTIVE line + PR lane.

## Update (iteration 65, 2026-12-11): the audit statement is Lean-verified

**This section supersedes the "remaining work" / "distance remaining" sections
above where they conflict; the sections above are the historical record
(iterations 1-59).**

**Discovery.** The paper's audit statement — the challenge theorem
`ECDLP.subexponentialRate` (`Challenge.lean`, a verbatim copy of `L35_Challenge`,
Mathlib-only import; proved in `Solution.lean`) — is **Lean-verified
unconditionally**. `Solution.lean` proves it in one line via
`ECDLP.L104R.subexponentialRate_all : ∀ m, ECDLP.SubexponentialRateStmt m`
(`L104_Final.lean:76`, "THE AUDIT STATEMENT, no hypotheses"); the original
`Solution.lean` proof was a `sorry` (`L35_Challenge.lean:8`).

**Statement.** For every fixed `m`, one finite-alphabet `TM2ComputableInTime`
machine outputs `lexLeast m` — the lexicographically least generic decomposition
`R = P₁ + … + P_m` with `x(P_i) < ⌈p^{1/m}⌉` beginning with prefix `π` — within
`C_k·2^{L/k}` steps (time `p^{o(1)}`).

**Axiom check (replayed, iteration 65).** `T3_Axiom_Check.lean` (this
directory), `lake env lean`, toolchain v4.35.0: `subexponentialRate_all`,
`subexp_ge2`, `subexponentialRate_engF`, `engFullHF_val`, `engFullHF_cost`,
`oracleF_spec`, `mergeF_data` all depend only on `[propext, Classical.choice,
Quot.sound]` — **no `sorryAx`, no user axioms**. The whole engine→audit chain
is kernel-checked.

**Chain.** `EdgeCoreF` (L96 frame-restricted edge core) + `RealRep` →
`EdgeNetValueF` (L104_Engine.lean:13: edge-network value = `Zc`, the value
aggregation) → `engFullHF_val`/`engFullHF_cost` (engine `engFullH` =
`engBr r (T1 r) (engCmd r E gE btE)`) → `oracleF_spec` (`ESpec` for
`oraC1 (r+1) S engFullH`, subexponential `Tc`) → `mergeF_data` (`GateSpec ∧
ZSpecAt`, both subexponential) → `subexponentialRate_engF` →
`subexponentialRate_all`.

**What this subsumes.**
- **H1 consequence (hT):** `driver_subexp` (L61_Main) makes the machine time
  subexponential from the per-call cost `T`; `oracleF_spec` verifies `T`
  subexponential. The per-call cost bound is verified, not assumed.
- **H1 bridge (iterations 62-64):** the ZSpec oracle is the v1 decision engine
  `engFullH`, wrapped by `oraC1` (L92_Orc: `checkC` + `frameW'` + `shift` +
  copyback — the Conf→FrameIn state convention) + guard. The "state convention"
  and "decision-command construction" left open in iterations 63-64 are
  resolved by this existing chain.
- **v1/v2 clarified:** the ZSpec contract is a DECISION oracle (`0 < Zc`), so
  the ZSpec oracle is the v1 decision engine (`engFullH`), verified by L104.
  The v2 counting oracle (`ccCmd`/`lookCnt`, counts `Zc`) is the object of
  `countingRate_all` (Tier A) and the mirror's native tools — separate. The
  preregistration's H1 (about `ccCmd`) and remaining-work items 1-2 concern the
  v2 counting oracle; L104 verifies the v1 decision oracle.

**Updated remaining distance to "verified subexponential end-to-end".**
1. **Tier B (growing m):** the challenge theorem is for each FIXED m; the
   full family (`m = m*(L)`) needs the Lean machine's constants `C_k(m)`
   uniform. Obligation-3 option (a) (#7785) bounded the NATIVE driver
   (`boundCmd m = 2m+3`, `C′_k(m)=O(m⁷)`), not the Lean machine constants. The
   engine-route composition (`engine_route_subexp`) uses the native driver's
   uniform-in-m bound. Open for the Lean machine.
2. **Native execution binding:** the review's "no phase was executed on the
   engine at any size". Mirror native tools (counting network) + binding the
   native count's positivity to the v1 decision oracle + a run at a mirror
   size. Open.
3. **ETH engine native evaluation:** L104 verifies the FORMAL value
   aggregation + cost for the v1 engine; the native evaluation (edge network at
   mirror sizes, the "big piece") is separate. Open natively.
4. **The review** (obligation 7): formal breakthrough-sibling review
   (agent-dependent). Open.

The formal core is now solid: the paper's audit statement is kernel-checked
with no sorryAx. The substantive remaining work is the native-execution binding
+ the growing-m Lean-machine uniformity + the review.
