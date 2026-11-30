# Exponent ledger: prime-field ECDLP index calculus, target r^(2/5)

Date 2026-11-29. Author role: exponent-ledger author (accounting, not advocacy).
All lab numbers are [pcc:unverified]. Nothing here was run or built; every figure is relayed from the sweep notes R1-R10 or derived below (derivations are labelled "derived" and are checkable by hand).

## 0. Sources and honest limits

- Sweep notes: `sweep/R1`..`R10` in this directory. R10 (Kaarelson claim ledger and the PR #5554 e2e study) was read in full in this session. R1-R9 enter through the nine summaries supplied with the task; their files were not re-read line by line in this session (token budget). Any cell below that says "per R<n>" is as relayed.
- research-kb MCP was unreachable for every reader (R1-R10), so there is no KB receipt, no `source_id`, and no novelty claim is made.
- No cited lab result carries a pcc claim id or a VALIDATION.json. Everything is `[pcc:unverified]`.
- A 4-line arithmetic check of the Prime31 model against the measured addition count was run (Section 2.3). That is the only computation in this session.

## 1. Notation and the master cost model

r = group order (about p). V = factor base (or "support"), |V| = B = r^beta. m = number of summands. Signed distinct m-tuples, so the mean number of decompositions of a uniform residual is

  y = 2^m C(B,m) / r  (KN-FIND-007: total yield over all targets equals the domain size, so the mean over uniform residuals is |D|/|G| for every base geometry; 1.000000 in 288 cells, Lean `sum_count` corroborates).

Rows needed: about B (+ Delta, Delta ~ 10 for PKM). Attempts A = max(1, B/y), i.e. A = m! r / (2^m B^(m-1)) when y < B.

  total(beta) = S (setup, incl. materialised tables) + A * T (per-attempt cost, failures included) + LA.

LA is sparse (Wiedemann) m*B^2 for weight-m rows; dense rank on f columns is f^3, which is r^(3/5) at f = B = r^(1/5) and is therefore not allowed at the target. T = r^gamma. With S = O(B), LA = m B^2 this gives the encyclopedia law (R1):

  e(m, gamma) = 2(1+gamma)/(m+1)         for gamma <= 1/m,
  e(m, gamma) = max(1/m + gamma, 2/m)    for gamma >= 1/m  (continuous at 2/m).

Budget for exactly e = 2/5 (derived from the law): m = 4: gamma <= 0 (T = r^o(1)); m >= 5: gamma <= 2/5 - 1/m (m=5: 1/5, m=6: 7/30, m=12: about 0.317). To merely beat rho (e < 1/2): m=4 gamma < 1/4; m=5 gamma < 3/10; m=6 gamma < 1/3.

## 2. What "m = 4 gives r^(2/5)" means

### 2.1 The model behind the line
Source: PKM tower note :453-467, encyclopedia README :157-159 (a quote), constant-explicit twin in the breakthrough program :117-142 (per R1). Model: total ~ m! r T / B^(m-1) + m B^2, optimum B ~ (m! r T)^(1/(m+1)), total r^(2/(m+1)) for T = r^o(1). m=2: 2/3, m=3: 1/2, m=4: 2/5, m=5: 1/3 (unsaturated; m=5 is out of range, see K2).

### 2.2 What it omits (each is a cost the line does not charge)
1. T = r^o(1) per attempt, **including refutation**. At the optimum beta = 1/5 the mean yield is y = r^(-1/5), so a fraction 1 - r^(-1/5) of the r^(2/5) attempts fail, and each failure must be certified in r^o(1). "A free oracle" is not enough: the oracle must answer "no" in polylog time too.
2. Setup is taken as O(B). A materialised pair spectrum costs B^2 = r^(2/5) time and memory (the encyclopedia's memory r^(1/5) is for the implicit base only). This equals the LA floor, so it does not change the exponent, but it forbids any scheme whose setup is above B^2 (e.g. the 3-sum table, B^3 = r^(3/5)).
3. Per-target lookups. Any design that touches each base point per target has T >= B = r^(1/5); the pair-table design touches D = B^2 entries per target, T = r^(2/5). The line charges neither.
4. LA is m B^2 sparse. Dense rank of the full factor-base block (f^3) would be r^(3/5). The Prime31 pipeline avoids this only by a large-prime graph plus a dense rank on f = 509 columns; that dense rank (about f^3/3 = 4.4e7 ring operations, derived, upper bound) is unpriced native work under AGENTS.md section 5a and is not in the 10.99M additions.
5. Constants: 2^m orbit/sign factor, Delta extra rows, number of queries rounded up to an integer, Aut folds. None enters an exponent.
6. Pricing: section 5a pricing of native work at 0, 0.1 and 1 GAE per operation is not applied by any evidence directory (R2).

### 2.3 Did the Prime31 evidence measure anything at that exponent?
No. Every Prime31 evidence directory is one fixed target, one prime (2^31 - 1), one seed, B = 677 (beta = log2(677)/31 = 0.303), m = 4 (R2). That point sits in the model's r^(2/3) regime (beta near 1/3), not the r^(2/5) regime (beta = 0.2, B = 73). No exponent was fitted, so no run measured e at all. Derived consistency check (the only computation here): with 1.05 B rows needed, y = 16 C(677,4)/n = 64.6 rows per query, Q = 11 queries, setup 2B^2 = 0.917M, probes 11 * 4 C(677,2) = 10.07M, total 10.985M additions, against the measured 10,987,751 (10,068,344 probes + 915,304 pair setup, within 0.03 percent). The model therefore predicts this pipeline's additions to the digit, which is evidence that its cost is exactly the T = D = B^2 materialised-probe cost (theta = 1 below) and nothing else.

## 3. Pipeline ledgers

Common reading rules: "attempt" = one random residual R = aG + bQ; "rate needed" is the per-attempt or per-query cost at which that pipeline's end-to-end exponent would be 2/5, under the master model of Section 1 (setup S <= r^(2/5), LA = m B^2, beta chosen optimally). Pair spectrum S2 has D = |S2| ~ B^2 entries.

### P1. m = 4 materialised pair spectrum with graph LA (the Prime31 pipeline)
- Setup: couple table of all +-S couples, D = 2 B^2 (915,304 at B=677); x-index plus Bloom filter; about 13.4 of 46 ms at 1 thread (R2).
- Per attempt (query): probe all D entries, 4 C(B,2) additions (about 916k at B=677), each counted as one addition. T = D^theta with theta = 1.
- Success per attempt: mean y = 16 C(B,4)/n = 64.64 signed 4-tuples at B=677 (KN-FIND-007: base-geometry invariant). In the r^(2/5) regime y = r^(-1/5).
- Relations needed: about 707 for B=677 (11 queries), about B + Delta in general.
- LA: large-prime graph elimination, then dense mod-n rank on the 509 FB columns, replay. 6.7 of 46 ms at 1 thread. Asymptotically m B^2 (sparse) or f^3 (dense).
- Optimal beta: 1/3 (exponent 2/3). Derived constant optimum for n = 2.147e9, integer Q, 5 percent row margin: B about 1200, Q = 2, about 8.64M additions, against 10.985M at B=677 (1.27x fewer; unmeasured).
- Exponent: e = 2/(5 - 2 theta) = 2/3 at theta = 1.
- Binding sub-problem: membership of R in the sumset S2 + S2 (queries: "exists a, b in S2 with a + b = R"), per query, given only O~(D) space.
- Rate needed for 2/5: per-query time D^theta with theta = 0 (polylog), at B = r^(1/5), D = r^(2/5). General: e = 2/(5-2 theta), so theta* = (5e-2)/(2e): e=2/5 -> 0; e=4/9 -> 1/4; e=1/2 (ties rho) -> 1/2; e=2/3 -> 1.
- Lab evidence: Section 2.3; solve median 27 ms (4T) / 52 ms (1T) on B677 (not the registered curve); 243x rho in additions (10,987,751 vs 45,177), 4.37x CPU, 2.57x wall against the predecessor and a weak (non-v5/v6) rho comparator.

### P2. m = 3 materialised pair table (R - P_k in S2 for some k)
- Setup: D = B^2 pair table. Per attempt: B probes (theta = 1/2 in D). Success y = 8 C(B,3)/r. Rows needed about B. LA m B^2 (sparse) or graph.
- Exponent: with query cost B^g, e = 2/(4 - g); g = 1 gives 2/3, g = 0 gives 1/2.
- Optimal beta: 1/3 at g = 1; 1/4 at g = 0.
- Binding: the pair-table setup plus B^2 LA force e >= 1/2 even with a free query. m = 3 can at best tie rho.
- Rate needed for 2/5: not reachable at any rate. Floor 1/2.
- Lab evidence: pair-table m=3 exponent 2/3 (R6); m3/m2 = 1.431 [1.225, 1.716] in counted GAE, so worse than m=2 (R4).

### P3. Chained S3 oracle (S4 as two chained S3, or S3 joined at an intermediate abscissa)
- Setup: base plus S3 root-finder state. Per attempt: enumerate the intermediate abscissa over the base (B candidates) and solve an S3 pair-root problem each, T >= B * c_rf (derived from "pairs-and-solve costs about (3/8) N c_rf", R4). Success y as P1. Rows about B. LA m B^2.
- Exponent: as P1 with T = B*c_rf, no change; the chained-S3 note itself says it does not improve the exponent (R2). Compressed separate-label scans cost (m-1)/(2m-3) > 1/2 (R6, crypto#5222); static-provenance trees and degree-explicit algebraic correspondences are excluded (Omega(sqrt n)).
- Binding: the root finder is a constant (c_rf) on top of an enumeration, not a source of sublinearity.
- Rate needed for 2/5: same as P1: theta = 0.
- Lab evidence: P9 chained transfer is an open derived obstruction (cannot beat the sqrt exponent); the Prime31 chained pilot is not in the sweep as a measurement. Entries here are as relayed and were not re-derived beyond the line above.

### P4. One-large-prime (and double-large-prime) graph gate
- This is an LA and relation-count modifier on P1/P2, not a decomposition source. Setup unchanged. Per attempt unchanged. Success unchanged.
- Relations needed: still at least the number of columns touched (B); the all-base control with no LP recovers d at 11 queries too (rank 672), so LP is not necessary at this size.
- LA: weight-2 row graph elimination is near-linear in rows; the residual FB block is dense. Double large prime gave 2.1x over an equal-envelope control (constants, one rung).
- Exponent: moves no exponent. At beta = 1/5 setup B^2 and LA B^2 are both r^(2/5), so making LA near-linear alone leaves e = 2/5 unchanged; to go below it both setup and LA would have to fall below B^2.
- Binding: not this stage (graph stage is about 7 of 46 ms).
- Rate needed: n/a (not the binding sub-problem). The relation count (A4) is the lever only if rows needed fall below B, which no source shows.

### P5. Semaev S_{m+1} decomposition via F4 on an interval or subgroup factor base
- Setup: O(B) (an interval needs none). Per attempt: one F4 solve of S_{m+1}(x_1..x_m, x(R)) = 0 with x_i restricted to the base, T = r^gamma. Success y = (2B)^m / (m! r) mean (interval, same invariance). Rows B + Delta. LA m B^2 sparse.
- Exponent: e(m, gamma) of Section 1. Measured F4 data (R3, Kummer-style PKM systems; interval-specific F4 evidence is thin): solving degree 6, 7, 7, then >= 8 at m=4, N = 8, 12, 16, 20; D independent of p (82 cells). Cost slope 1.6 / 2.1 / 2.4 bits of multiply-adds per variable at m = 2 / 3 / 4. Extrapolation with N about (4/5) log2 r gives gamma about 1.9 (3-point toy extrapolation, derived).
- Optimal beta: 1/5 at m=4 if gamma = 0; if gamma is as extrapolated, no beta gives e < 1 (derived: with T = 2^(s N), N = m beta log2 r, relation phase r^(1 + (s m - m + 1) beta) > r for s >= 1).
- Binding: solving degree of the algebraic presentation as the number of variables N grows (is D bounded in N?), i.e. T = poly(N) = polylog(r).
- Rate needed for 2/5: m=4, gamma = 0, i.e. T polylog; at 256 bits the admissible Macaulay degree is 3 (N^(2.37 D) <= 2^59). Measured degree 7 and rising. m=5: T <= r^(1/5); m=6: r^(7/30).
- Lab evidence: best prime-field component row (degree-32 isogeny map) D 6 -> 5, F4 multiply-adds 32x lower, but 2.2e5 to 5.3e5 times matched rho end to end at 13/14 bits; interval 9.6e5 to 1.2e6.

### P6. PKM tower factor bases (Kummer 2^t | p-1, Dickson torus 2^t | p+1, Velu isogeny towers)
- Setup: O(B), B = 2^t (Kummer 2^t mults; supersingular E' one draw; ordinary E' search about 1.05 * 2^t curves). Note p + 1 = 2^31 at p = 2^31 - 1 (checked), so the Dickson torus tower exists at the Prime31 prime and the Kummer one does not.
- Per attempt: F4 over the tower quotient ring, N = m t variables, T = r^gamma. Success y as P5 (KN-FIND-007: tower geometry does not change the mean). Rows B + Delta. LA m B^2.
- Exponent: as P5. Measured end-to-end: Kummer tower 30.3x to 141.3x rho at 20-28 bits (w=0), tower / plain base of equal size 0.999-1.012, ratio growing 0.26 +- 0.28 bits per bit of r.
- Optimal beta: 1/5 at m=4, N about 4/5 log2 r, t about 51 at 256 bits (R1: t = 64 for the beat-rho budget).
- Binding: same as P5. Preregistered rule on D = alpha + beta N: H0 if the lower 95 percent bound of the slope exceeds 0.25, H1 if the upper bound is below 0.10: m=2 H0 at threshold, m=3 and m=4 inconclusive, then m=4 NEGATIVE at N = 20 (R1). Isogeny tower (non-degenerate at infinity) has D = 7 at m = 4, N = 12 and nothing larger: the only family whose theory does not predict N + 1, and untested.
- Rate needed for 2/5: T polylog at m=4; beat-rho budget at 256 bits T < p^(1/4)/32, about 2^59 group operations.

### P7. APS single-relation route
- Setup: labelled disjoint factor base of size M = r^beta. Per attempt: one S_m = 0 solve on partitioned labelled sets (native F4 plus substitution), T = r^tau. Success per attempt min(1, c_m M^m / r) (mean, same invariance). Relations needed: 1 (B != 0), so LA is 0.
- Exponent: e = max(beta, 1 - m beta + tau). Taking m beta = 1: e = max(1/m, tau). No linear algebra, so no B^2 floor.
- Binding: the cost tau of one m-SUM solve on lists of size M = r^(1/m). Generic MITM is M^ceil(m/2) = r^(1/2) for even m, so a generic solver ties rho (derived, k-SUM reading, R5 + R4).
- Rate needed for 2/5: tau <= 2/5, i.e. time M^(2m/5) on size-M lists: m=3: M^1.2 (generic M^2); m=4: M^1.6 (generic M^2); m=5: M^2 (generic M^3); m=6: M^2.4 (generic M^3).
- Lab evidence: tiny fixtures only (F101, F103, F211, orders 97 to 227); no timing, no size ladder, no matched rho; counter excludes factor-base construction, polynomial construction, decoding, sign search; toy APS-PKM 11,162 additions vs rho 905 on 30 solved targets. No APS exponent exists in the lab files or in the sources R8 could reach.

### P8. Coppersmith small roots of S3 / S_{m+1}
- Setup: lattice build per attempt. Per attempt: one LLL on dimension d, poly(d, log p). Success: roots in a box of volume prod X_i <= p^(theta_m), theta_m = 2/((m+1) 2^(m-1)) = 1/3, 1/8, 1/20 for m = 2, 3, 4 (formula; m=2 is the lab value). Per-relation cost p/B^(m-1) at B = p^(theta_m/m) (R4: p^(5/6) at m=2), so total over B relations = p^(1 - (m-2) theta_m/m) = p^1, p^(23/24), p^(39/40) for m = 2, 3, 4 (derived from the relayed formula).
- Optimal beta: capped at theta_m / m = 1/6, 1/24, 1/80 (asymptotic reach per variable).
- Exponent: about 0.975 at m = 4.
- Binding: lattice reach. Needed delta per variable is 1/5 at m = 4 for beta = 1/5 (decomposition at all needs >= 1/(2(m-1)) = 1/6), reach is 1/80, a factor 16 short in the exponent. Triangular-lattice ceiling is 1/(m d) = 1/32 at m=4.
- Rate needed for 2/5: roots of size p^(1/5) per variable of S5 (degree 8 per variable) per attempt, i.e. 16x the reach. Not a rate on time; it is a rate on root size.
- Lab evidence: S3 falsifier 192 cells, 1920 trials, recovery 0/10 in all 96 cells with beta >= 0.20; S4 dim 455 did not finish in 5 h 10 min.

### P9. Generic k-sum and pair tables (lab incumbent)
- m=2 pair table: S = 0.75 r^(1/6)-scale tables, ops r^(2/3), about 1.58e6 x rho at 2^128, crossover only at r about 22.
- ksum: exponent k/(2k-1) (3/5 at k=3, 5/9 at k=5), "approaches BSGS, never below". Lab fits: ksum4 0.521 [0.506, 0.538] vs rho-neg 0.435; generic five-sum 0.547 [0.543, 0.554], 9.7x and 11.0x rho at 40 and 48 bits.
- Table-lookup decomposition bound S T^2 >~ r/|Aut| (claimed in the encyclopedia, citing the leads note; arity not stated in the relay).
- Sealed bound: the lowest admissible IC bound is prime ic.pipeline mitm, alpha 0.841 [0.646, 0.953], 22.7x floor [11.4, 40.1], dominated by every rho and BSGS arm at 0, 0.1 and 1 GAE; its factor base is fixed at size 32, so it says nothing about a growing base.

### P10. Kaarelson counting-engine route (R10)
- Setup M = p^(1/m). Per attempt: p^o(1) (claimed Lean-proved counting engine, galactic). Success: constant fraction on a random isomorphic model (Thm 3, paper-proved). Rows p^(1/m). LA sparse p^(2/m). Exponent p^(2/m): 2/5 at m = 5 (stated in p, not in r).
- Binding: the engine, whose o(1) beats the budget only past log2 log2 p of about 6.3e7 (4.4e7 under an extra assumption; 6.8e16 for the Lean-proved network), against 5 to 8 for real fields. The author's own argument puts the floor at 2.5e4. Never implemented or run. Unrefereed.
- Rate needed for 2/5: same budget as the m=5 row (tau <= 1/5); the paper's own all-constants thresholds at m = 12 are p^0.34 / 0.37 / 0.39 per attempt at 160 / 256 / 521 bits.

## 4. The target as a pair of explicit query specifications

Route A (m = 4): B = r^(1/5), D = |S2| = r^(2/5) (space and setup), mean y = r^(-1/5), attempts r^(2/5). Query: "for given R, is R in S2 + S2, and if so find (a, b)", in time D^0 (polylog). Equivalent to: "x(R - a) in X2 for some a in S2" in polylog time.
Route B (m = 5): B = r^(1/5), y = Theta(1), attempts about B, LA B^2 = r^(2/5). Query: "find five base points summing to R" in time B = D^(1/2) with space D = B^2 (generic: space B^3 and time B^2 gives 3/5; space B^2 and time B^3 gives 2/3).
m = 3 cannot do it (floor 1/2). m = 4 with theta < 1/2 beats rho; theta = 0 is 2/5.

Table-lookup bound check (derived, bound itself is claimed): with S T^2 >= r. m=4 class: setup S = B^2, T = sqrt(r/S): balancing gives e = 1/2 exactly (beta = 1/4). Route A violates it by r^(3/5) (S T^2 = r^(2/5)); Route B violates it by r^(1/5) (S T^2 = r^(4/5)). For m = 5 the bound alone allows e >= 3/7 about 0.4286 (derived under the bound, no algorithm known; speculative), 1/35 above 2/5. So 2/5 requires a non-table query (structural or algebraic), not a better table.

## 5. Distance to 2/5

- Baseline exponent 2/3 (P1 model, theta = 1). Distance to rho: 1/6. Distance to target: 4/15 = 0.267. Target is 1/10 below rho.
- Measured at 2^31: 243x rho in additions (derived, 10,987,751 / 45,177) against a weak comparator, so the true gap to a matched tuned rho is not smaller. Model-optimal B would give about 8.64M additions, about 191x. The model predicts IC/rho about 5 * r^(1/6) (about 190 at 31 bits), growing: no crossing at any size for T = D.
- If Route A's query existed at constants 1: cost about r^(2/5) * c against rho r^(1/2): below rho for r above about c^10.
- Nothing in R1-R10 reaches 2/5 without an unproven sublinear query: theta = 0 (Route A) or the (B^2, B) pair (Route B). The nearest measured query rate is theta = 1: r^(2/5) per attempt at the target base size, against r^0 required.

## 6. Key claims

(Machine-readable copy with dependencies is in the structured output; text is the same.)

K1 Master model and saturation law, Section 1; gamma budgets for 2/5: m=4 0; m>=5 2/5 - 1/m.
K2 The unsaturated 2(1+gamma)/(m+1) is invalid for gamma > 1/m. The breakthrough program's "m=5 beats sqrt(p) iff T << p^(1/2)" is stale; the correct bound is p^(3/10).
K3 m=4 at 2/5 needs T = r^o(1) including refutation (y = r^(-1/5), r^(2/5) attempts).
K4 m=3 cannot go below 1/2 with a free oracle (setup B^2 and LA B^2 force beta >= 1/4).
K5 m=4 materialised pair spectrum: e = 2/(5 - 2 theta); theta = 1 gives 2/3; theta* = (5e - 2)/(2e).
K6 KN-FIND-007: mean yield is geometry invariant, so base design (Sidon, tower, interval) cannot change attempts A; only T, S, LA and the row count move an exponent.
K7 Prime31 evidence measured no exponent; the model predicts its additions to 0.03 percent.
K8 At beta = 1/5, setup and LA are both r^(2/5); near-linear LA alone moves nothing; dense FB rank is r^(3/5).
K9 Table-lookup bound reading: 2/5 violates S T^2 >= r by r^(3/5) (A) or r^(1/5) (B); m=4 table class stops at 1/2.
K10 F4/PKM: D grows with N (6, 7, 7, >= 8); slope-based extrapolation gamma about 1.9; required bounded D (admissible degree 3 at 256 bits).
K11 Coppersmith: reach 1/80 versus needed 1/5 at m=4; total exponent about 39/40.
K12 APS: single relation, no LA, e = max(beta, 1 - m beta + tau); generic solver ties rho; needs time M^(2m/5).
K13 Kaarelson: 2/5 only at m = 5, in p, conditional on a galactic unrefereed engine; not run.
K14 Priced work: IC additions alone are 243x rho, so any non-negative price leaves the order unchanged; dense rank f^3/3 = 4.4e7 would dominate IC's own cost at 1 GAE per op.
K15 Honest default: nothing reaches 2/5 without an unproven sublinear query.

## 7. Candidates for tonight (4 vCPU, 15 GiB, hours)

Local development checks only; promotion needs the isolab-eks route, A/A, seed panel (docs/experiment-seeds.md), bench record and validation gate. None moves an exponent except possibly C3/C4 as measurements.

C1 Re-balance B: sweep B in {677, 900, 1050, 1200, 1500} with Q matched to rows needed; count additions and wall. Constant (model: 1.27x fewer additions at B about 1200, Q=2). Tool: native/mitm_four_fast.rs.
C2 Matched tuned rho on B677 (repository-native RhoV3 v5/v6) plus the section 5a 0/0.1/1 GAE band for both arms. Corrects the denominator; no exponent.
C3 Baseline exponent: run the pair-spectrum pipeline at several prime sizes (about 2^21..2^31) with B = c r^(1/3), fit log additions vs log r. Predicts 2/3. Measures the exponent the lab has never measured.
C4 Query-exponent microbenchmark: per-query cost vs D = 2^14..2^22, in counted additions (expected theta = 1) and wall (cache effects). Gives measured theta for K5.
C5 Price the unpriced work: counters for Bloom/hash lookups, graph and dense-rank ring operations; confirms K14. Constant/accounting only.
C6 Row count lever: sweep FB/LP split and count queries-to-solve over a seeded panel of targets. Constant (relations needed >= columns touched).
C7 Cost per row vs m at fixed B (m=3, 4 and 5 via 1+4 over the same table): derived 14.2k additions per row at m=4 against about 35k at m=5; checks K6 and shows generic m=5 loses. Constant.
