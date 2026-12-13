# T3-REVIEW — the engine-route subexponential claim (obligation 7, fallback reviewer)

**Date:** 2026-12-10. **Reviewer:** OpenCode subagent (this session); the
`red-team-breakthrough` / `validator-breakthrough` siblings named by the model-tier
table are unavailable in this harness, so this document is the obligation-7 fallback
review requested by the parent brief (T3-SUBEXPONENTIAL.md §5.7). **Scope:** the T3
claim "engine-route ECDLP total time = 2^{o(L)}, conditional on H1/H2/H3", iterations
32–59 across `research/kaarelson_mirror_20261210/` and
`research/prime_ic_parallel_20261209/`. **No pcc claim ids exist for this work; every
statement below is [pcc:unverified].** No file other than this one was modified; no
session-log entry was written (parent-session scope restriction).

**Read:** T3-SUBEXPONENTIAL.md (preregistration); RESULTS.md (all addenda 14–59);
T3_Conditional.lean + t3_conditional_lean.txt; ENGINE-SEARCH-SCOPE.md; upstream Lean
chain (L61_Final/L61_Main/L61_Challenge/L70_Capstone/L80_Final; v2 L132_Final/
L132_Cc/L115_Top/L109_Residue); paper.pdf pp. 22–25 (Theorem 3, Theorem 4);
check_cm.py. **Spot-checks run (outputs read in full):** engine_count_validation.txt
(360 checks, 0 mismatches), coverage_gen_validation.txt (6/6), cccmd_exec_out.txt
(5/5 ALL OK), t3_cost_data.txt, uniformity_bound.txt, t3_end_to_end.txt,
t3_conditional_lean.txt (`#print axioms`). Source files grepped for the claimed
mechanisms (cccmd_exec.rs Good-check/nlen/subprocess cross-check; lookcnt_exec.rs DP
leaf; engine_cmd.rs). All [pcc:unverified]

## (a) The argument chain — proved vs conditional

1. **Proved in Lean, unconditional, fixed m — exact counting.**
   `ECDLP.L132.countingRate_all : ∀ m, ECDLP109.countingRate m` (v2
   L132_Final.lean:141): for every fixed m a TM2 machine computes the exact count
   `count m x = Zc m x (pre x)` (L109_Residue.lean:24 `count_eq_Zc`) within
   `C_k·2^{L/k}` for every k, via `cc_spec` (subexponential source cost of `ccCmd`,
   v2 L132_Cc.lean:23), `gate_hook'`/`Th_subexp`, and the cubic source-to-TM2
   simulator. No hypotheses. [pcc:unverified]
2. **Proved in Lean, conditional on ZSpec+hT — per-call walk machine.**
   `L61_Main.driver_subexp` (L61_Main.lean:80): given `ZSpec m c T` (a command
   answering `0 < Zc m x τ` for driver prefixes within T source steps,
   L61_Final.lean:24) and `T L ≤ C_k·2^{L/k}`, the `lexLeast m` driver machine runs
   in `C'_k·2^{L/k}`. Proof read: plugs hT at 12k, absorbs `(L+1)^6 (T L+1)^6` by
   floor arithmetic. Interface non-vacuity: `subexponentialRate_zero` (m=0, T=1,
   L61_Zero.lean:34). [pcc:unverified]
3. **Proved in Lean, conditional on hT+hNd — the total (iteration 52).**
   `ECDLP.L61.engine_route_subexp` (T3_Conditional.lean:65): at fixed m, given hT
   (H1 consequence: per-call oracle cost `T L ≤ C_k·2^{L/k}` ∀k) and hNd (H2+H3
   consequence: draw count `Nd L ≤ C_N·2^{L/k}` ∀k), the total engine-route time
   `Nd L · M.time L ≤ C'·2^{L/k}` for every k, M the `lexLeast m` driver machine.
   Proof read and sound: both factors evaluated at 2k, `L/(2k)+L/(2k) ≤ L/k`
   (`Nat.le_div_iff_mul_le` + `div_add_mod`; 2⌊L/(2k)⌋ ≤ ⌊L/k⌋ holds). Axioms
   `[propext, Classical.choice, Quot.sound]`, **no sorryAx** (t3_conditional_lean.txt,
   for both `engine_route_subexp` and `driver_subexp`). [pcc:unverified]
4. **NOT proved — hT instantiation, even at fixed m.** `cc_spec` proves `CCSpec
   (r+1) (ccCmd r S) T` — the answer for the instance's **own** prefix τ = pre x only
   (L115_Top.lean:30) — while the driver queries arbitrary extensions τ ⊋ pre x
   (`okInst`, L61_Final.lean:16). The bridge (reduction `redInp x τ` / frame machinery
   + cost binding) exists in pieces (L109_Real.lean `pl_of_frame`; the v1 capstone
   `subexponentialRate_edge` under H_gate/H_tau/H_link/H_guard, L70_Capstone.lean:87)
   but is **not assembled**: `grep ZSpec` over the whole v2 tree returns no hits. So
   hT remains a hypothesis about the engine, not a theorem. [pcc:unverified]
5. **NOT proved — hNd as a measured fact.** hNd is the iteration-34 call-structure
   model (`Nd = 2(f+s)/c`, loop anchor f = X/2, s = f, X = ⌊p^{1/m}⌋, c = c_m; balance
   m* ~ √(L/log L)), evaluated natively in t3_cost_data.rs. Paper-derived formula; no
   engine execution behind it. [pcc:unverified]
6. **NOT formalized — uniformity in m.** `engine_route_subexp` is per fixed m; the
   growing family m*(L) needs uniform bounds on machine size and the Q/k0/cc/C_k
   dependencies. Iteration 59 answers the driver side natively/model-side only (§c.3);
   nothing is in Lean. [pcc:unverified]

**Net:** the chain is [Lean-proved conditional composition] × [open H1
extraction/cost-binding program] × [paper-derived hNd model, partially tested] ×
[native driver-side uniformity bound]. The claim "total 2^{o(L)}" holds **as a
conditional statement** given hT + hNd + uniformity; none of the three is currently a
theorem about the actual engine. [pcc:unverified]

**Scope note.** The paper's own result is fixed-m: Theorem 4 (paper p. 25) gives
expected time p^{2/m+o(1)} for fixed m ≥ 2, X ≥ max(12m, 208), constants uniform over
curves (beats rho for m ≥ 5). The repo's 2^{o(L)} claim goes **beyond** the paper via
the candidate growing balance m*(L); at fixed m, Nd(m) = 2^{L/m+O(1)} carries a
positive L exponent (iterations 52–54 state this explicitly). [pcc:unverified]

## (b) Heuristic status

**H1 (executable source correspondence) — counting semantics closed natively; cost
side open.**
- Closed (native, bound, non-circular): Cmd interpreter 17/17 vs Lean `Cmd.run`
  `#eval` (engine_cmd.rs, binding_cmd.lean/txt, iteration 55); lookCnt 4/4
  (lookcnt_exec.rs: encode/decode round-trip, count == engine_count Zc **as an
  independent subprocess**, cost ≤ 38·T0+1 per lookCnt_spec, iteration 56);
  prefix-constrained lookCnt 6/6 (tau ≠ [] vs an independent brute-force enumeration
  oracle, crosscheck_lookcnt_prefix.py, iteration 57); ccCmd guard+count 5/5 vs
  cc_spec (cccmd_exec_out.txt: 2 Good instances with native count == engine_count Zc
  and out == encodeNat(count); 3 non-Good rejections → zeroOut: Δ=0, R off-curve,
  tau.len 13 > nlen 12; iteration 58). The counting chain is executable natively and
  bound at the semantics level. [pcc:unverified]
- Fidelity caveat: the native executors are **path-by-path** — they implement the
  proved `dtree_run`/`dispatch_run` behaviour (the full Cmd tree has 2^|P| leaves,
  |P| ~ 7·i.len ~ 100+, infeasible), so fidelity rests on those Lean proofs plus the
  independent-binary cross-checks above. The cross-check chain crosses implementation
  boundaries at every step (Rust DP vs Python reference brute force; Rust interpreter
  vs Lean kernel `#eval`); no circularity found. [pcc:unverified]
- Open (named in iteration 58): (i) full **srcCost binding** — cost ≤ T for the
  complete ccCmd Cmd tree, the frame machinery (lenCmd/checkC/frameW'/cntBr/cntShortG,
  each with its Lean bound); (ii) the **TM2 construction** — `call`/Program.run
  simulation, the engine net and the cntLong long path (the interpreter's `call`
  constructor is explicitly not modeled, iteration 55); (iii) the CCSpec→ZSpec bridge
  of (a).4. [pcc:unverified]

**H2 (relation yield vs the Theorem-3 constant c_m) — bound verified at small sizes
with ~2e6 margin; framing corrected; asymptotic regime untested.**
- The iteration-50 correction is substantive and honest: c_m(κ) is a **worst-case
  lower bound** (Markov + Cauchy–Schwarz + X^{2m} ≤ p²; paper Theorem 3, p. 24), not
  an estimate of the density — the preregistered F2 ("more than a factor 2 off the
  predicted density") is not testable as literally written because no "predicted
  density" exists; the test became "the bound holds, record the slack". Measured
  **generic** coverage (the engine's acceptance object, over dilations w = u² — the
  correct random-model semantics per ENGINE-SEARCH-SCOPE.md §4): 0.364 / 0.384 /
  0.390 at p = 1009 / 4099 / 10007, m = 2, X = ⌊p^{1/2}⌋, vs c_2(4) = 1/(8·16²·4·624)
  = 1.95e-7 — margin ≈ 1.9e6 ("~2e6"); consistent with the paper's own range
  0.39–0.42 at those primes. Brute-force cross-check 6/6 (coverage_gen_validation.txt,
  p=13/37/101, m=2/3, every printed digit); generic ≤ all-sums at every reference
  configuration as expected. [pcc:unverified]
- What the margin does and does not show: it verifies the bound but also shows the
  bound is very loose — weak evidence that the draw-count model's c is realistic. The
  true acceptance rate at m* = 38–273 (mirror sizes) is **untested**; the paper's
  asymptotic regime (Theorem 4: X ≥ max(12m, 208)) is far from the measured panel
  (p ≤ 30013, X ≤ 173). Testing it needs the ETH engine (§d.2). [pcc:unverified]
- **Review finding — two different "Theorem-3 coverage constants" are in
  circulation, unreconciled.** check_cm.py (committed upstream; reproduced in
  iteration 34: 1/c_2(1) = 155648, 1/c_3(1) = 87818240, rel err ~1e-16) uses
  c_E = (2m−1)!!·2^m + 4^m·D_{2m} with D_4 = 4, D_{2m} = (2m−1)·2^{2m−3} → c_E(2) =
  76, c_E(3) = 2680. The paper's Theorem 3 (p. 24, primary source, internally
  consistent: Θ_2 = 48 = 3!!·4², D'_4 = 12 = 3·2², c'_2 = 48 + 48·12 = 624,
  c_m(κ) = 1/(8·16^m·κ·c'_m) = 1/(1.28e6·κ) for m=2) uses Θ_m = (2m−1)!!·4^m,
  D'_{2m} = (2m−1)·2^{2m−2}, c'_m = Θ_m + 3·4^m·D'_{2m} → c'_2 = 624, c'_3 = 16320.
  The two differ by 8.2× (m=2) and 6.1× (m=3) in 1/c_m. **Iterations 34/53/54**
  (call-structure model, m* balance, cost panel, end-to-end charging) used
  check_cm.py's constants; **iteration 50** (the H2 verdict) used the paper's. The
  Lean side is neutral (L49_Cover.lean carries an abstract `c`, no numerals). Impact:
  the 2^{o(L)} conclusion is **robust** — both constant families have
  log2(1/c_m) ~ m·log2(m) asymptotically, so the balance m* ~ √(L/log L) and
  log2(Nd(m*)) = o(L) survive either choice (the fixed-m m≥5 rho-beating reading also
  survives: log2(1/c_5) ≈ 45.9 paper vs 43.2 check_cm, both leaving log2(Nd(5)) − L/2
  < 0 at L = 256) — but the specific m*/log2(Nd)/α values on the panel are tied to
  the non-authoritative constant and should be regenerated against the paper's or the
  discrepancy reconciled in writing. [pcc:unverified]

**H3 (reference topology proxy remains small) — finitely tested; a proxy, not a TM2
measurement.** Iteration 32: native node_count.rs reproduced the reference
len(topology.nodes) on 76/76 source-bound cells, 0 mismatches (crosscheck_nodes.py,
upstream commit d1deb5abe008e981206ed58cbd83012b6afc3740); gates flat in L for g=16
(184 for L ≥ 256) and slow for g=768 (100 → 3168 over L = 64..16384, log-log slope
~0.6). Iteration 15: the g=768 gate growth was an artifact of the P-minimising D
choice — under gates-minimisation the proxy is flat (100) with cluster size P growing
linearly (~12.5× the P-minimum at L=16384). Five L values ≤ 16384 at fixed g; "gates"
is not the Lean machine's TM2 step count; the iteration-32 primary-source audit found
**no TM2-steps-per-topology-node bridge** in the Lean sources. The polynomial factors
are absorbed in 2^{o(L)} either way, but H3 remains the weakest-named heuristic.
[pcc:unverified]

## (c) Data (verified against the committed outputs)

**Obligation 2 — cost panel (t3_cost_data.rs / t3_cost_data.txt).** 9 sizes
L = 16..1048576, m* = 2..273; log2(Nd)/L decreasing 1.64050 → 0.00696 on all 9;
alpha_eff = 2·log2(Nd)/L: 3.28 → 0.0139. Competitor fits (all 9 sizes, LN unit,
r = 2^{L/2}): form A α = 0.01364 (K = 1.15e151, max|resid| 8.5e2); form B
(+ k·ln ln r): α = 0.01089, k = 128.1; window dependence α = 0.01182 (4 sizes) →
0.01364 (9 sizes) — the fitted exponent shrinks as the fit moves up. Holdout
L_h = 1048584 (≥ 8 bits above the largest fitted): frozen form-B prediction 7450.1 vs
model exact 7298.9, rel err 2.07e-2 (recomputed: 151.2/7298.9 = 0.0207 ✓); the rho
model (α = 1/2) predicts 262146 — off by 36× (262146/7298.9 = 35.9 ✓), excluding it.
**Critical reading:** the panel is MODEL-DERIVED — the tool evaluates the paper-derived
closed form natively, so the "holdout" is model-vs-model (extrapolation consistency,
labelled honestly in the file: "not statistical prediction") and the rho-exclusion is
near-tautological for a formula generated at m* ~ √(L/log L). It documents the model's
shape; it adds no external evidence. No engine execution at any size. [pcc:unverified]

**Obligation 6 — end-to-end charging (t3_end_to_end.rs / t3_end_to_end.txt).** 9-size
phase charging at m = m*(L): Schoof L³ (placeholder), factoring L^{1/2} (placeholder),
factor base X·polylog p, relation collection Nd(m*) draws/round × rounds O(log log p)
× per-call oracle 2^{o(L)} (Lean cc_spec, **no closed-form constant — the H1/ETH
gap**, stated in the file), linear algebra O(m f'²)·polylog p with f' ≤ 3p^{1/m},
descent/CRT and verification L³ (placeholders). Linear algebra is the dominant
closed-form phase at every size except L=16: log2 = 28.2, 59.4, 107.1, 212.8, 441.1,
898.7, 1836.9, 3764.7, 7733.1 (~2√(L log L)); the draws are the same order (28.2 →
7303.2). Composition: every phase 2^{o(L)} ⇒ total 2^{o(L)} via engine_route_subexp.
Placeholders labelled; nothing timed; the composition argument itself is exact.
[pcc:unverified]

**Obligation 3a — uniformity bound (uniformity_bound.rs / uniformity_bound.txt).**
The driver's only m-dependence is boundCmd m: native construction counts
lits(boundCmd m) = 2m+3 exactly, 17/17 YES for m = 0..16 (addL an opaque leaf);
cc(m) = 2000·(lits+1) = O(m); the machine-time constant C'_k(m) =
cc(m)·((1+D(m))²+1)³+1 with D(m) = 71(m+2)+100 is O(m⁷) (log2(C'_k)/log2(m):
71.5 → 11.9 decreasing toward 7); at m*(L): log2(C'_k(m*))/L = 4.47 → 0.0001
decreasing on the 9-size panel ⇒ C'_k(m*) = polylog(L) = 2^{o(L)} — the driver
m-dependence is absorbed; the growing-family machine time = 2^{o(L)}·2^{L/k}.
**Caveats (review):** (i) the oracle command enters as an m-independent placeholder
(C0 = 500 lits, labelled) — the real ccCmd-at-m grows with m (|G| = 6m−4 gadgets,
nlen = m·(sizeB+1)); the O(m)/O(m⁷) conclusion survives if the oracle size is O(m)
(plausible from the iteration-32 topology formula) but was never computed; (ii) the
bound covers the **driver** constants (cc, D, C'_k) — the per-call bound is
M.time ≤ C'_k(m)·(L+1)⁶·(T_m L+1)⁶ with T_m ≤ C_k(m)·2^{L/(12k)}, and the growth in
m of the **oracle's own cost constant C_k(m)** is bounded nowhere in this work;
(iii) MODEL-DERIVED, not runtime, and not in Lean. [pcc:unverified]

## (d) Gaps / weaknesses — named precisely

1. **H1 srcCost binding (open; iteration 58).** Cost ≤ T for the complete ccCmd Cmd
   tree — the frame machinery accounting (lenCmd/checkC/frameW'/cntBr/cntShortG, each
   with its Lean bound). Semantics bound (5/5); cost not bound natively. [pcc:unverified]
2. **The long-path TM2 construction / ETH engine — the "big piece"
   (ENGINE-SEARCH-SCOPE.md §7–§8).** The counting oracle at mirror sizes must be the
   edge-network **value**: `edge_value` (L56_EdgeCount.lean:67) — `.value` = the
   cardinality of satisfying assignments = the count Zc m x τ of decompositions with
   prefix τ — evaluated as the free-variable **value aggregation** over the forced
   network (`forced_value`, L35_Forced.lean:150) in p^{o(1)} (Theorem 2(ii)). This is
   distinct from the witness-verification gate machinery (iterations 35–44 check ONE
   decomposition). The reference's own count is brute-force enumeration + witness
   accept (iteration 46: p=37, Z = 4 = want) and does not scale (~(2B)^m ~ p tuples);
   the efficient network value is not natively implemented anywhere. The current native
   counters are moderate-p DPs (O(m·|G|·|F|), p < 2^63: engine_count 360/360,
   engine_lexleast walk 20/20) — the mirror-size (p ~ 2^L, L ≤ 16384) oracle, and with
   it the H2 test at m*, the native per-call cost at scale, and the TM2/cntLong path,
   all wait on it. [pcc:unverified]
3. **CCSpec→ZSpec bridge (review finding, (a).4).** hT is not instantiated in Lean
   even at fixed m: the v2 tree has no ZSpec mention; ccCmd's CCSpec answers only
   τ = pre x; the driver needs extensions; the reduction + cost assembly is open.
   Until it lands, the Lean conditional theorem's hT cannot be discharged from the
   existing chain. [pcc:unverified]
4. **Uniformity-in-m.** Option (a) is answered natively for the driver side only, with
   the oracle-size placeholder and the oracle cost constant C_k(m) unbounded (§c.3);
   option (b) (fixed m, positive L exponent L/m) is accepted in iterations 52–54 as
   the fallback reading. Neither option is formalized in Lean. [pcc:unverified]
5. **The two-constants discrepancy (§b, H2 finding).** The cost panel and m* balance
   are tied to check_cm.py's c_E rather than the paper's authoritative c'_m; the
   qualitative conclusion is robust, the numbers should be regenerated or reconciled.
   [pcc:unverified]
6. **The review itself (obligation 7).** The specific breakthrough siblings are
   unavailable in this harness; this document is the fallback. All cross-checks are
   intra-repo (each producer wrote both sides of its own comparisons); no external
   verifier has signed anything; no pcc claims, no benchrec records exist. [pcc:unverified]
7. **Minor.** cc(m) formula off-by-one between RESULTS.md iteration 59
   (2000·(lits+1)) and uniformity_bound.txt (2000·lits) — placeholder constant, no
   asymptotic impact. [pcc:unverified]

**Circularity check (explicit):** none found. Every native↔reference comparison
crosses an implementation boundary (Rust DP vs Python brute force; Rust interpreter vs
Lean `#eval`; native bitset coverage DP vs the reference's float-FFT committed output,
5/5 every printed digit). The quasi-circular items are model-internal self-consistency
checks (cost holdout, uniformity absorption, end-to-end composition) — all labelled
MODEL-DERIVED / "NOT measured runtime" in the source files themselves. [pcc:unverified]

## (e) Verdict

**Is the claim sound as a conditional statement? Yes — with the hypotheses exactly as
stated, and no overclaim detected in the Lean layer.** The composition theorem is
correctly stated and proved (standard axioms only; floor arithmetic verified by
reading; the 2k split is sound), the hT/hNd/uniformity decomposition matches the
preregistration, and the fixed-m vs growing-m readings are distinguished honestly in
every artifact. [pcc:unverified]

**Is it "verified subexponential end-to-end"? No.** Precisely:
- No phase has been executed end-to-end at any size on the engine. Every number in §c
  is a native evaluation of a paper-derived closed form. The genuinely measured
  artifacts are (i) semantics-level native validations — 360/360 (engine_count), 6/6
  (coverage_gen brute force), 5/5 (ccCmd), 20/20 (lexLeast walk), 17/17 (Cmd
  interpreter), 4/4 + 6/6 (lookCnt), 54/54 + 60/60 (gate-level Sim), 11/11 (witness) —
  all cross-checked against independent implementations, and (ii) the H2 bound check at
  p ≤ 30013 (~2e6 margin against a loose lower bound). [pcc:unverified]
- The binding hypothesis hT is not a theorem about the engine: the ZSpec instantiation,
  the full-tree srcCost, and the TM2/cntLong construction are open, and the ETH
  counting engine (value aggregation — the piece that makes the per-call cost p^{o(1)}
  at mirror sizes) does not exist natively. [pcc:unverified]
- hNd is a model whose key test (acceptance rate at m* = 38–273 vs c_m in the
  asymptotic regime, X ≥ max(12m, 208)) has not been run; the tested sizes are small-m
  and the tested quantity is a lower bound with huge slack. [pcc:unverified]
- Uniformity is driver-side, native, placeholder-dependent, and unformalized; the
  oracle-side constant growth is unbounded. [pcc:unverified]

**Distance to "verified subexponential end-to-end"** (ordered, each with its
acceptance artifact):
1. ETH counting engine: native forced-network value aggregation at mirror sizes (the
   big piece; building blocks landed and cross-checked: bignum field mod 2^M+1 722/722,
   gate Sim 54/54 + 60/60, witness 11/11). Acceptance: native count == reference at
   p ~ 2^L. [pcc:unverified]
2. H1 cost side: full ccCmd srcCost binding + TM2/cntLong construction; the
   CCSpec→ZSpec assembly in Lean — then hT becomes a fixed-m theorem and the
   conditional theorem upgrades toward unconditional. [pcc:unverified]
3. H2 at m*: acceptance-rate test at m* = 38–273 over dilations at mirror sizes vs
   c_m(4) using the **paper's** constants, with side conditions (X ≥ max(12m, 208),
   f ≥ X/2 ≥ 6m) verified. [pcc:unverified]
4. Uniformity: extend iteration 59 to the real ccCmd-at-m size (no placeholder) and
   bound C_k(m) growth; formalize the growing-family version in Lean. [pcc:unverified]
5. Regenerate or reconcile the panel against the paper's Theorem-3 constants (§b
   finding). [pcc:unverified]
6. Real charging: replace the L³/L^{1/2} placeholders with measured or bounded phase
   costs; at least one end-to-end run with a verified answer. [pcc:unverified]
7. Independent review by a breakthrough sibling (this document is the fallback) and pcc
   claim minting once the coordinate-input gate can be satisfied. [pcc:unverified]

**Weak links, ranked.** (i) hNd is the only link carrying the claim beyond the paper's
fixed-m p^{2/m+o(1)}: if the true acceptance rate at large m degrades faster than the
(very loose) c_m lower bound captures, the draw count grows and the balance shifts —
the 2^{o(L)} conclusion survives only while log2(Nd(m*)) = o(L), supported by both
constant families but untested in the large-m regime. (ii) The per-call walk contains
m·(L+1)+1 oracle calls (~L^{1.5}/√log L at m*) — polynomial, absorbed by the 2^{o(L)}
argument, but a constant-factor burden on any practical reading. (iii) H3 is the
weakest-named heuristic: "small" tested on five L values at fixed g, on a proxy (gates
vs P trade-off, iteration 15) with no TM2-steps-per-node bridge in the Lean sources.
[pcc:unverified]

**Bottom line:** sound as a conditional statement; approximately two construction
pieces (ETH engine value aggregation; ZSpec/srcCost/TM2 binding) plus one testing
campaign (H2 at m*) plus one formalization piece (uniformity) away from
"verified subexponential end-to-end". The repo's own labeling (MODEL-DERIVED,
"path-by-path", "placeholder", "not measured runtime", the fixed-m/growing-m split) is
honest throughout; the one correction this review adds is the unreconciled
check_cm.py-vs-paper coverage-constant discrepancy (§b). All statements
[pcc:unverified].
