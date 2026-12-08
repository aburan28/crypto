# R7 sealed bounds: index-calculus arms vs matched rho (toy tier)

Reader R7, 2026-11-29. Read-only sweep of `crypto:docs/bounds/FRONTIER.md` (457 lines, frontier ECFR1h5bc82ad249c2, procedure 2, 182 bounds, line 3) and the 182 JSON records in `crypto:docs/bounds/records/`. No experiment was run, nothing modified except this note.
Convention: every lab number below is [pcc:unverified] (no pcc claim id is attached to any bound record; none was looked up). Labels: MEASURED = a number read from a record, CLAIMED = a statement in a record or doc, DERIVED = my arithmetic on record numbers, OPEN = not established.
Knowledge base: research-kb MCP server not reachable (ToolSearch "research-kb" returned no tool); swept by grep and direct JSON reads instead.
Units: the bound fit is `gae = C * r^alpha` (`crypto:docs/bounds/README.md:133`), r = group order, so rho and BSGS declare alpha = 0.5 (`README.md:268`). The target exponent p^(2/5) is alpha = 0.4 in this unit. `ops (x floor)` = S / S_floor with S = gae / sqrt(r) and S_floor = sqrt(pi/2A) (`FRONTIER.md:249`).

## 1. Which records are IC or decomposition arms

Grep of the JSON for ic, semaev, pkm, graph, mitm, aps, index, relation, decomp: only `method.family == "ic"` (entry `ic_framework::run_pipeline`, id `ic.pipeline`) is index calculus. 10 records, 5 methods x {v1, v2 fit}. Others that matched the grep are not IC:
- `claw.pair_table` (family claw, `ecbench::claw::pair_claw`; `pair-claw-koblitz-claw-c1*.json`, `...-pr*.json`): a meet-in-the-middle claw/table walk on Koblitz medium, no relation collection. MEASURED alpha 0.467 [0.426, 0.497], ops 2.390 x floor (bound ECBND1h308cafe94026, `pair-claw-koblitz-claw-c1-v2.json`; `FRONTIER.md:77`) and a low-table variant 35.596 x floor (ECBND1h782964654934, `FRONTIER.md:76`).
- `cheon.pminus1_*`, `cheon.pplus1_comb` (family cheon, static-DH oracle `n-1` / `n+1`): DLP with auxiliary-input oracle, a different domain (`FRONTIER.md:147,177,207`), not index calculus.
- No Semaev summation-polynomial, PKM tower, graph/APS, Groebner or F4 arm exists as a record. OPEN: nothing sealed for those arms.

## 2. The five IC bounds (all tier toy, one factor base, no medium tier)

Common params (`...-v2.json` lines 105-125 of method block): linalg=incremental-gauss, max_trials=100000000, solver="" (none), solver_budget_seconds=0, targets=walk. Stages: factor_base, oracle_setup, relations, linear_algebra, verify. Source session `research/ecbench_all_candidates_20261003/sessions/{prime,koblitz}`, commit 678d7e5fa67777b6791ebe7fa6fe9a275d0bcc2f, audits 12/12 replays reproduced (`prime-ic-mitm-v2.json` provenance).

| bound id | record (v2 / v1) | curve domain, size | factor base / oracle | status | log2 r (sizes) | ops x floor [95%] | alpha [95%] | declared alpha | pricing band S at 0 / 0.1 / 1 GAE (largest size) |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| ECBND1h93b7a9d5c187 | `prime-ic-mitm-v2.json` (alpha line 81) / v1 ECBND1hbab6d6dc37fc | prime, 4 curves, 18/20/22/24-bit fields, 96 runs, 96/96 verified | prime-abscissa size=32 / mitm negation_folded=1 | admissible, level exponent | 17.7, 19.1, 21.2, 24.0 | 22.686 [11.421, 40.107] | 0.841 [0.646, 0.953], R2 0.944 | none (null) | 43.74 / 52.31 / 129.42 |
| ECBND1h9879c0aa348f | `prime-ic-subtract-v2.json` / v1 ECBND1h9d3beb6852c6 | prime, same 4 curves, 96/96 verified | prime-abscissa size=32 / subtract | admissible, level exponent | 17.7, 19.1, 21.2, 24.0 | 1258.230 [395.647, 2482.904] | 1.005 [0.880, 1.077], R2 0.953 | none | 2775.04 / 3052.49 / 5549.60 |
| ECBND1hd63ea1f18273 | `koblitz-ic-frob-m2-v2.json` / v1 ECBND1h11f6a579f4ae | koblitz, 2 verified curves of 4 | koblitz-orbit divisor=0;1 / mitm-frobenius m=2 | INADMISSIBLE (48 of 96 runs error; fields 29 and 19 bit have 0 verified) | 15.4, 16.0, 17.0, 21.0 (only 16.0 and 21.0 verified) | 425.432 [79.328, 771.506] | 1.113 (no interval, 2 sizes), R2 1.000 | none | 142.56 / 143.19 / 148.79 |
| ECBND1h35598449c818 | `koblitz-ic-frob-m3-v2.json` / v1 ECBND1h18e0d9d32693 | koblitz, same | koblitz-orbit / mitm-frobenius m=3 | INADMISSIBLE, same cause | same | 425.9 [79.82, 771.94] | 1.111 (no interval) | none | 142.64 / 143.45 / 150.69 |
| ECBND1h0b4e1d5006f9 | `koblitz-ic-subtract-v2.json` / v1 ECBND1h242c8c9495a1 | koblitz, same | koblitz-orbit / subtract | INADMISSIBLE, same cause | same | 350.63 [100.8, 620.51] | 0.959 (no interval), R2 0.956 | none | 109.60 / 121.10 / 224.59 |

All values MEASURED [pcc:unverified], read from `fit.alpha`, `fit.alpha_ci95`, `constant.ratio_to_floor`, `sizes[].band` of the records named. Inadmissible rows are listed under "Inadmissible bounds" (`FRONTIER.md:451-456`), never on a frontier; the Koblitz fits use two verified sizes, so their alpha is "descriptive" and the bound is a constant bound (same lines).

Per-size ratio to floor (DERIVED reading of `sizes[].ratio_to_floor`): prime mitm 11.24, 11.83, 18.32, 49.35 at log2 r 17.7, 19.1, 21.2, 24.0; prime subtract 349.65, 506.30, 1045.67, 3131.29; Koblitz subtract 108.17 (log2 r 16.0) and 593.10 (21.0); Koblitz mitm-frobenius m2 79.39 and 771.48 (m3 79.88, 771.92). The mitm ratio to floor is rising, not flat.
Stage split of the prime mitm bound (MEASURED, `prime-ic-mitm-v2.json` stages block, lines ~400-445): relations 98 % of GAE with stage alpha 0.901, oracle_setup 2 % (1056 GAE mean), verify 0.1 %, factor_base and linear_algebra 0 GAE charged. CLAIMED/OPEN: linear algebra is charged at zero in this toy bound, so the 0.841 total hides any later LA cost.
Tail: prime mitm max/median 6.78 (not flagged large); unpriced work column 0.000 for both prime IC bounds (`FRONTIER.md:269-270`), but the Koblitz records list unpriced counters as_solves, canonicalisations, frobenius_maps, lookups, row_ops, target_guard_probes (`koblitz-ic-frob-m2-v2.json` admissibility.unpriced), so the Koblitz band (142.56 to 148.79) is the price-sensitive one. Memory: unknown for every IC bound (null), not zero.
v1 vs v2: v1 prime mitm interval [0.4996, 1.0236] contains 0.5 (`prime-ic-mitm.json`); v2 (fit version 2, 2000 cluster resamples, `README.md:185`) is [0.646, 0.953]. FRONTIER ranks v2 only, v1 is "historical" (`FRONTIER.md:291-292`). Cite v2.

## 3. Frontier standing of the IC bounds (prime toy, `FRONTIER.md:245-292`)

Both admissible prime IC rows are `no` on the frontier (`FRONTIER.md:269-270`). Dominance lines: ECBND1h93b7a9d5c187 is dominated by every rho and BSGS arm on ops over shared sizes, holding across the 0 / 0.1 / 1 GAE band, order flip "never at a non-negative price" (`FRONTIER.md:341-358`, e.g. rho.negation_v5 line 354, bsgs.negation line 347). Same for ECBND1h9879c0aa348f (`FRONTIER.md:359-376`). Memory unknown on the IC side, so memory is left out of those comparisons.

## 4. Matched rho and BSGS references at the toy tier (v2 bounds, all declared alpha 0.5)

Prime toy (domain ECDOM1ha1f283af3a5d, `FRONTIER.md:245-271`), same four curves as the IC bounds (log2 r 17.7, 19.1, 21.2, 24.0):

| method | bound id | record | ops x floor [95%] | alpha [95%] |
|:--|:--|:--|:--|:--|
| rho.negation (session incumbent) | ECBND1h68d37d3ce366 | `session-prime-toy-reference-e1-incumbent-v2.json:80` | 1.406 [1.270, 1.531] | 0.444 [0.374, 0.520] |
| rho.negation | ECBND1h9896c8176a62 | `prime-rho-neg-v2.json:80` | 1.466 [1.278, 1.653] | 0.454 [0.388, 0.593] |
| rho.negation (6 curves, log2 r 15.7 to 25.3) | ECBND1h67e22de83dca | `calibration-prime-rho-neg-v2.json` | 1.453 [1.184, 1.772] | 0.398 [0.315, 0.475] |
| rho.negation (44 curves, 19.1 to 32.0) | ECBND1haa3253d7c6dc | `prime-rho-neg-v5panels-toy-fp20-32.json:113` | 1.148 [1.101, 1.201] | 0.457 [0.442, 0.472] |
| rho.negation_v5 (same panel) | ECBND1h11f22b0448e7 | `prime-rho-neg-v5-toy-fp20-32.json:115` | 1.028 [0.993, 1.066] | 0.481 [0.466, 0.498] |
| bsgs.negation (session candidate) | ECBND1h04456c09d990 | `session-prime-toy-reference-e1-candidate-v2.json:81` | 1.160 [1.068, 1.248] | 0.460 [0.408, 0.495] |
| bsgs.negation | ECBND1ha346733048d7 | `prime-bsgs-neg-v2.json` | 1.154 [1.048, 1.254] | 0.458 [0.386, 0.500] |
| bsgs.negation (6 curves) | ECBND1h9d01a5c2ae56 | `calibration-prime-bsgs-neg-v2.json` | 1.100 [0.978, 1.225] | 0.529 [0.486, 0.595] |
| rho.plain | ECBND1h760ed0d9277e | `calibration-prime-rho-plain-v2.json` | 1.920 [1.633, 2.221] | 0.431 [0.384, 0.488] |

Koblitz toy (domain ECDOM1h080dd3dc639e, `FRONTIER.md:11-68`, log2 r 15.4, 16.0, 17.0, 21.0): rho.signed_frobenius ECBND1h9684d410eb0d (`session-koblitz-toy-reference-e1-candidate-v2.json:80`) ops 4.996 [2.985, 7.374], alpha 0.229 [0.054, 0.292], the memory leader (`FRONTIER.md:13`); rho.signed_frobenius ECBND1hee241ee86281 (`koblitz-rho-frob-v2.json:80`) ops 9.455, alpha 0.199 [-0.264, 0.286]; bsgs.negation ECBND1h3a17bf1d8dd4 (`koblitz-bsgs-neg-v2.json:81`) ops 5.877 [4.674, 7.188], alpha 0.515 [0.303, 0.586]; rho.negation ECBND1h32fa50bf778d ops 9.041, alpha 0.296 [0.211, 0.486]. (`FRONTIER.md:17-21`). All MEASURED [pcc:unverified].

Gap to matched rho (DERIVED from per-size ratios, not a pass/fail): prime mitm IC at log2 r 24.0 is 49.35 x floor against 1.29 x floor for the session rho.negation incumbent, about 38x; the subtract oracle is 3131 x floor, about 2400x. At the smallest size (17.7) the mitm gap is 11.24 / 1.47, about 7.6x. The gap widens with size. Pricing: rho.negation uncharged work is about 1.0 per sqrt r (`FRONTIER.md:249-256`); the IC band at 1 GAE per unpriced op is 129.42 for mitm, so the order holds across the band per the dominance lines in section 3.

## 5. Is there a sealed IC bound with alpha below 0.5?

No. The lowest sealed (admissible) IC exponent is alpha 0.841 [0.646, 0.953], ECBND1h93b7a9d5c187 (prime, mitm negation-folded, `prime-ic-mitm-v2.json:81-86`); the whole interval is above 0.5 and above 0.4. The next is 1.005 [0.880, 1.077], ECBND1h9879c0aa348f. The three Koblitz IC fits have alpha 0.959 to 1.113 but are inadmissible, interval-free, and from two sizes. DERIVED: the closest IC arm is 0.341 above the declared 0.5 and 0.441 above 0.4 (point estimates).

Caveats that matter to the p^(2/5) goal:
1. Toy sizes (fields 18 to 24 bits, `sizes[].field_bits`) with fixed factor base size 32: the exponent is a four-point fit at one factor base. CLAIMED/OPEN: a fixed-size factor base is expected to give a slope near 1 as the relation probability falls; a factor base that grows with p (the subexponential or p^(2/5)-style regime) is not what these records measure, so 0.841 is not an upper or lower bound on the best IC exponent.
2. Rho itself fits alpha 0.20 to 0.48 here, below its declared 0.5 (e.g. 0.444, 0.398 prime; 0.199, 0.229 Koblitz). DERIVED: toy fitted alphas below the true 0.5 show small-size bias, so a fitted alpha below 0.5 at toy size would not by itself demonstrate a sub-rho exponent; ranking in FRONTIER uses ops and the ratio to floor plus intervals, and "declared alpha" is null for every IC record (`fit.declared_alpha`), so `alpha_agrees_with_declared` is null.
3. Relation phase is 98 % of charged cost in the prime mitm bound; linear algebra is charged 0 (`stages` block), so a Groebner/F4 or sparse-LA arm would shift the exponent and is not yet represented.
4. Validation gate: AGENTS.md requires `VALIDATION.json` (replay certificate, validator report, matched rho with the section 5a band) before a row reaches a leaderboard; bound records carry audits (12/12 replays reproduced) but I did not check any `VALIDATION.json`. OPEN.

## 6. Spot-checks of an earlier note
None to verify: this file did not exist before this reader; sibling notes R1 to R5 in the same directory were not consulted for this scope.

## 7. Open items
- No IC record at tier medium or on any curve above 24-bit fields; no hyperelliptic, Semaev, PKM, graph or F4 bound.
- Koblitz IC runs: 48 of 96 error at the 29-bit and 19-bit fields; the cause is not in the bound record (`provenance.statuses` = {error 48, verified 48}). Look at `research/ecbench_all_candidates_20261003/sessions/koblitz` to classify.
- Memory for IC is null everywhere, so the memory axis cannot rank IC.
- Whether a growing factor base (size scaling with p) has any sealed bound: none found by grep.
