# PLAN: prime-field IC toward r^(2/5), experiments for tonight (2026-11-29)

All numbers [pcc:unverified]. Development checks on a 4 vCPU / 15 GiB shared container, not admitted runs (no EKS/S3 credentials here; promotion needs isolab-eks, A/A, seed panel per docs/experiment-seeds.md, bench record, validation gate). Scope: public/synthetic/toy parameters only.

## 1. Exponent status

The lab has never measured a prime-field IC exponent. Its best measured pipeline is the m=4 materialised pair spectrum at one prime (2^31-1), one seed, B=677 (beta 0.303): 10,987,751 additions, 243x a weak rho comparator (45,177); the model reproduces the addition count within 0.03 percent, so this run measures the cost T = D (theta = 1) and no exponent; the model exponent is 2/3 (distance to rho 1/6, to 2/5 4/15). Charged end to end (setup B^2, T per attempt including certified failures, sparse LA m B^2, dense rank f^3/3 and hash/Bloom work priced at 0, 0.1, 1 GAE per op), the m=4 route reaches 2/5 only if the per-query cost on membership of R in S2+S2 (D = B^2 = r^(2/5) entries, y = r^(-1/5), r^(2/5) attempts) is D^theta with theta = 0 (polylog, refusals included); the measured rate is theta = 1 and e = 2/(5-2 theta), so the missing sub-problem rate is a sublinear (non-table) pair-sumset membership query: table-lookup bound S T^2 >= r (claimed, not proved) caps the table class at 1/2. F4 route: needs bounded solving degree in N (measured 6, 7, 7, >=8 at m=4, N=8..20, gamma extrapolated about 1.9, toy extrapolation), root finding is not binding (schoolbook, constant only). No row beats matched rho.

### Corrections applied from verification (K1-K6)
- K1 (dropped as stated; convention made explicit). Unsaturated law e = 2(1+gamma)/(m+1) and the m=4, gamma=0 budget hold. The saturated branch max(1/m+gamma, 2/m) holds only if T is charged per relation (or per decomposition found) once y > 1; if T is per attempt returning all y decompositions, the law holds up to B^(m-1)=r (gamma <= 2/(m-1)) and e = max(gamma, 2/(m-1)) beyond. Budgets for exactly 2/5: m=4 gamma=0 (both); m=5 gamma=1/5 (both); m=6 per-relation 7/30 vs per-attempt 2/5; m>=7 per-relation 2/5-1/m vs per-attempt 2/5. Setup is B^2 (not O(B)) for the pair-spectrum design; polylog pair-sumset membership has no known algorithm, so all budgets are conditional on an unproven query; dense-rank and lookup work is unpriced under 5a.
- K2 (not "stale"). The m=5 bound is p^(3/10) only under one-relation-per-attempt; under A=max(1,B/y) the older condition (gamma<1/2) stands. Bounds are in r, not p. Open until the convention is chosen (experiment X1).
- K3 survives (T = r^o(1) including refutation at m=4). K5 survives (e = 2/(5-2 theta)).
- K4 restated: for m=3 with a materialised pair table (setup B^2), sparse LA m B^2 and at least unit cost per attempt, e >= 1/2 even with a zero-cost query. Not unconditional: a free m=3 solver on the APS single-relation route (no LA, no table) gives e = max(beta, 1-3 beta) = 1/3.
- K6 restated: for uniform residuals at fixed (m, B, pattern) the mean decomposition count is |D|/|G| for every base geometry (double-count identity). Geometry cannot change the exponent of A in the y<1 regime; it can change per-attempt success by a constant factor up to 1.582 (Sidon measured 1.107) and the row count via rank defects. The exponent moves only through T, S, LA, row count, m, B or non-uniform query design. KN-FIND-007 itself was not read (checkout empty; relayed via the encyclopedia and Lean sum_count). Base-construction cost belongs in S; Bloom/hash probes, graph elimination and dense rank must be priced at 0, 0.1, 1 GAE per op.

## 2. Experiments for tonight (ranked by information per hour)

Shared rules: seeds frozen as an explicit panel before running (docs/experiment-seeds.md), arms interleaved, raw failures retained, A/A arm run first to set the noise floor, counted metric reported with interval, no promotion claims.

### X1. Desk check: which cost convention, and the budget table (exponent theory)
- Hypothesis: the exponent budgets for m=5..8 differ between per-attempt and per-relation T exactly as in the K1 correction, and m=4 gamma=0 is convention-free.
- Instrument: smallest new code, a 60-line Python script (scratchpad, stdlib + fractions) minimising total(beta) = S + A*T + LA over beta, with A=max(1,B/y) and y=2^m C(B,m)/r; two conventions; B^2 setup included; plus the table-bound case S T^2 >= r. Also evaluate exact y at r=2^256 for m=4,5.
- Baseline arm: the ledger's law e = 2(1+gamma)/(m+1) / max(1/m+gamma, 2/m). Controls: negative = m=3 (must give 1/2 at gamma=0 with table+LA, and 1/3 on the APS route); positive = m=2 (2/3) and m=4 gamma=0 (2/5); A/A = rerun with alternative grid/step size (must agree to 1e-3).
- Metric: optimal exponent e per (m, gamma, convention) and gamma-budget for e=2/5, counted as exact rationals/float.
- Expected effect: reproduces m=5 gamma 1/5; shows m=6 budget 7/30 vs 2/5. Tests only the model, not the lab.
- Hours: 0.5. Moves: neither (fixes which exponent claims are legitimate).

### X2. F4 solving-degree vs N on the non-degenerate isogeny tower at m=4 (F4/Groebner step)
- Hypothesis: D stays at or below 7 as N grows for the isogeny tower (non-degenerate at infinity), while the Kummer tower grows (D >= 8 at N=20); bounded D would make gamma polylog and is the only exponent-moving signal available.
- Instrument: research/pkm_groebner_speedup_20261126 (PROTOCOL.md, examples/pkm_tower_pilot.rs, --engine tower) over src/cryptanalysis/f4_fp_tower.rs and f4_fp.rs; extend to the isogeny-tower family only if the example lacks a flag (smallest code: one family selector).
- Baseline arm: Kummer tower, same N, same p, same seeds. Controls: negative = Kummer (D expected to rise, matches the recorded NEGATIVE at N=20); positive = m=2 (known D=5 stable); A/A = two seed panels of the same arm (D must agree).
- Metric: solving degree D and counted field multiplications versus N = 8,12,16,20,24; slope of D with 95 percent interval under the preregistered rule (H0 slope lower bound > 0.25, H1 upper bound < 0.10).
- Expected effect: D within +-1 of 7 for isogeny; if D(N=24) >= 9 the family joins the negative result. Memory is the risk at N=24 (cap runs at 12 GiB, kill on OOM).
- Hours: 3. Moves: exponent (gamma), if bounded.

### X3. Query-rate probe: measured theta for pair-sumset membership with a sublinear candidate (relation collection)
- Hypothesis: replacing the full D-entry probe pass by a sorted/two-pointer or partitioned-by-hash membership test on a synthetic group (Z/n with random base, toy n of 2^20..2^28) cannot beat theta = 1 in counted operations, consistent with S T^2 >= r; any measured theta < 1 at fixed table size D is a lead.
- Instrument: smallest new code, a standalone Rust or Python-numpy bench in scratchpad, patterned on research/prime31_graph_ecdlp_20261123/native/mitm_four_fast.rs (the B677 fixture is fixed, so a parametrised synthetic base is needed; do not touch the registered curve).
- Baseline arm: the Prime31 probe (all D pair additions + hash/Bloom), theta = 1. Controls: negative = random targets outside the sumset (must show no false positives past the Bloom rate); positive = planted targets inside S2+S2 (must be found); A/A = same arm, different seeds.
- Metric: counted additions plus counted lookups per query versus D = 2^14..2^22 (fit slope = theta), wall time separately, priced at 0, 0.1, 1 GAE per op.
- Expected effect: theta = 1.00 +- 0.02 for the baseline; the sublinear candidate expected to land at 0.9 to 1.0 or worse at wall (cache). Constant-level information about K5, with a small chance of a real lead.
- Hours: 2.5. Moves: exponent only if theta < 1 is found; otherwise constant.

### X4. Pair-spectrum B ladder and prime ladder (relation collection constants and the first measured exponent)
- Hypothesis: choosing B near the constant-optimal 1200 at 2^31 (Q=2) cuts additions about 1.27x versus B=677; fitting log additions against log r over primes 2^21..2^31 with B = c r^(1/3) returns 2/3, which is tautological given the exact model and therefore only a regression check on the instrument.
- Instrument: same parametrised synthetic bench as X3 (shared code), counted additions, rows, queries.
- Baseline arm: B=677 pipeline (10,987,751 additions as reference at 2^31). Controls: negative = B too small (rank < columns, must fail to solve); positive = B=677 reproduces the reference count; A/A = rerun.
- Metric: counted additions to solve over a seeded panel of 30 targets per cell; fitted exponent with interval.
- Expected effect: 1.2x to 1.3x fewer additions at B about 1200; slope 0.667 +- 0.03.
- Hours: 2. Moves: constant only.

### X5. Matched rho and the 5a price band (denominator and unpriced work)
- Hypothesis: against a tuned rho (repository v5/v6 arm, research/prime31_graph_ecdlp_20261123/native/rho_control.rs is the weak control) the ratio stays above 100x at 0, 0.1 and 1 GAE per unpriced op; dense rank f^3/3 = 4.4e7 ring ops adds more than IC's own additions at 1 GAE.
- Instrument: rho_control.rs and bench_e2e.sh in the Prime31 native directory; add op counters for Bloom/hash lookups and the dense-rank ring ops (small patch).
- Baseline arm: IC pipeline as is. Controls: negative = rho on a target with unrelated order (should match theory sqrt(n)); positive = rho v5/v6 versus control (known speedup); A/A = same binary twice.
- Metric: counted GAE-weighted ops per solve at three prices, ratio to matched rho with interval.
- Expected effect: ratio 190x to 240x at price 0, larger at 1 GAE.
- Hours: 1.5. Moves: neither (accounting).

### X6. Root-finder inner step: schoolbook versus fast mulmod (generalized root finding)
- Hypothesis: replacing schoolbook powmod/gcd in tools/generalized-rootfinder/src/poly.rs by a Karatsuba or FLINT-backed multiply (rootfinder_qualify_20261128 has flint_helper) reduces counted multiplications 2x to 8x at degree 64..256 and does not alter the root sets.
- Instrument: tools/generalized-rootfinder (cargo test target) and research/rootfinder_qualify_20261128 (PROTOCOL.md, flint_helper).
- Baseline arm: current poly.rs. Controls: negative = polynomial with no roots (must return empty, exact); positive = planted roots (all recovered, equals baseline set); A/A = baseline twice.
- Metric: counted F_p multiplications and wall per all-roots call at degree 32, 64, 128, 256 and p = 2^31, 2^61.
- Expected effect: 2x to 8x constant at d >= 128; the cost is already polylog in r, so no exponent.
- Hours: 2. Moves: constant only.

Suggested order tonight: X1, then X3 and X4 sharing one bench, then X2 in the background (long, memory-bound), then X5, then X6. Total about 11.5 h; first three give most of the information.

## 3. Do NOT do tonight

- Any geometry-change experiment (Sidon, tower, interval or coset bases) aimed at fewer attempts: KN-FIND-007 makes the mean yield invariant, so at most the 1.58x coverage constant and rank-defect effects remain, no exponent.
- Any "faster LA" or near-linear graph elimination alone: setup and LA are both r^(2/5) at beta = 1/5 (K8), and the graph stage is about 7 of 46 ms.
- Coppersmith/lattice S4 (dim 455 did not finish in 5 h 10 min; reach 1/80 versus 1/5 needed).
- m=3 pair-table work aimed at e<1/2 (floor 1/2 for that design, K4).
- Anything on EKS or S3 (no credentials here), admitted runs, leaderboard or benchmarks/README rows (validation gate: no replay certificate, validator report or matched rho).
- Generic k-sum or APS-solver microbenchmarks: generic exponent is known (M^ceil(m/2)); the APS tau needs a new solver, not a measurement.
- Kaarelson route (galactic, unrefereed, never run); anything on a non-public target.
- Quoting any m>=6 gamma budget before X1 fixes the convention; quoting any exponent from a single-prime run.

## 4. Sources checked

- /home/user/crypto/research/fp_ic_p25_20261129/LEDGER.md (read in full); sweep/R1..R10 (grep and targeted reads of R2, R3, R4, R9; R1, R5-R8, R10 via the ledger's relay, not re-read).
- Instrument paths confirmed on disk: research/prime31_graph_ecdlp_20261123/native/{mitm_four_fast.rs, bench_e2e.sh, rho_control.rs, split_gate.rs}; research/pkm_groebner_speedup_20261126/PROTOCOL.md; research/rootfinder_qualify_20261128/{PROTOCOL.md, flint_helper}; tools/generalized-rootfinder/src/{poly.rs, solver.rs}; src/cryptanalysis/{f4_fp.rs, f4_fp_tower.rs}.
- research-kb MCP: not available in this runtime, so no kb_status/search_knowledge run and no source_id; no novelty claim made. KN-FIND-007 text not read (relayed). ecdb not queried.
- Not done here: no experiment executed, no docs/ACTIVE.md entry, PR, session-log entry or Conductor task (this step was plan-writing only); the owner's workflow rules still apply before any run.
