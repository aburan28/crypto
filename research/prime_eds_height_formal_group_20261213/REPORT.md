# REPORT: exact mod-p^7 check of Ward's EDS quasi-quadratic height (IDEA-20261109-65e19e) and closure of the formal-group interval lead L6

Run by a Claude Code session (Sonnet 5.5) for PR #8147, Conductor task T-699, 2026-12-14. Public synthetic toy curves only (`y^2 = x^3 + 3x + b`, `p <= 4001`, prime order `N != p`, `j != 0, 1728`). Every number below is `[pcc:unverified]`: no `PCC-*` claim is minted and no coordinate-input evaluator was built. No attack, no speed-up and no sub-rho claim is made; nothing here extrapolates to NIST sizes.

**Decision: closure. Negative for the attack, positive as exact mathematics.** `[pcc:unverified]`

## 1. Question
(a) On the exact `N`-torsion lift of a point, does Ward's EDS periodicity constant `b_R` define a height `Lambda(R) = -log_p(b_R^2)/(4N)` that obeys the quasi-quadratic laws, and does `Lambda([k]G)` expose `k` (so the discrete log) more cheaply than rho? (b) Is the formal-group lift discrepancy `delta_1(P) = (delta(P)/p) mod p` non-uniform on the x-interval base used by index calculus, or correlated with 3-fold-sum membership (`S_3`)?

## 2. Inputs and hashes (frozen before the run; `PROTOCOL.md`, `SEEDS.json`)
| artifact | SHA-256 (prefix) |
|---|---|
| `SEEDS.json` | `ee7523b4b87f3315…` |
| `PROTOCOL.md` | `908aeea7a074d45b…` (the ordered-pairs wording was edited before the first run, see session log) |
| `native/eds-height/src/{arith,curve,fp,lib,main,panel,rng,sha256}.rs` | `08cd6d52…`, `d003e6f5…`, `6b5339f8…`, `e92477af…`, `c9f93957…`, `7a296a9e…`, `a34dc5d2…`, `5b55f29f…` |
| `results-summary.json` (18421 bytes) | `19718efe73725767eb0f5b0aebaf13bbc3bdda14529302a8039ad2ef14f0c51a` |
| `lean/EdsHeight.lean` | `aa5a26349526b6b9…` |

Root `e2468e52…31c0` = SHA-256 of the UTF-8 string `isogeny-labs/crypto/prime-eds-height-formal-group/2026-12-13/v1`; the four stream keys in `SEEDS.json` equal `SHA256(name || root)` (asserted at start-up and in a unit test); PRNG `splitmix64` v1. Curves: `a = 3`, smallest `b` with prime order `!= p` (Part A: `b = 17, 7, 22, 8, 18, 29, 8, 9, 17, 22` for `p = 101 … 3001`, orders `N = 107, 173, 337, 499, 659, 1021, 1291, 1637, 2017, 2939`, exactly the orders predicted from the prototype log; Part B adds `p = 4001`, `b = 8`, `N = 3917`).

Command: `taskset -c 13 native/eds-height/target/release/eds-height --manifest SEEDS.json --out results-summary.json --svg figure-part-b.svg --replay-check`, one thread, 28 cells (20 Part A + 8 Part B), about 16 s per full pass. Raw receipts: `results-summary.json`, `results-summary-cells.jsonl` (one JSON object per cell), `results-summary-timing.txt` (wall times, not part of the replay), `results-summary-replay-receipt.json`, `run.log`.

## 3. Part A: Ward EDS height, exact mod p^7
Method: Hensel-lift `y`, compute `delta(P) = (1/N) log_E([N]P_naive)` with the exact truncated formal logarithm `t + (2A/5)t^5 + (3B/7)t^7`, take `P_tor = P_naive - exp_E(delta)`, assert `[N] P_tor = O` exactly, evaluate the Ward EDS by a memoised doubling recurrence (unit-tested equal to the linear table), `b_R = (W_{N+2}/W_2)/W_{N+1}`, `Lambda = -log_p(b_R^2)/(4N)`. Two lifts: naive `(a, b)` and shifted `(a+p, b+3p)`.

Raw successes (every cell passed every check; no failure, timeout or censored cell exists in this panel) `[pcc:unverified]`:
| check | result over all 20 Part A cells |
|---|---|
| H0: `W_N = 0` and `W_{N+j} = a_R b_R^j W_j`, `j = 1..5`, every nonzero scalar `s` | 21 340 / 21 340 |
| Independent cross-check: 20 points per cell re-lifted directly (Hensel + `[N]` + formal exp) equal the table torsion lift | 400 / 400 |
| H2 (P2'): `Lambda([k]R) = k^2 Lambda(R) + log_p(W_k(R_tor))`, `k = 2..10`, every scalar `s`, `+` sign | 192 060 / 192 060 (the `-` sign: 0; the naive law `Lambda([k]R) = k^2 Lambda(R)`: 0) |
| H2 on the fixed generator (the 9 checks per curve of the brief) | 9 / 9 per cell, naive 0 / 9 per cell |
| H2 direct re-derivation (scalar multiple by `proj_mul`, own EDS) on 20 `p2_points` scalars x 9 `k` per cell | 3 600 / 3 600 |
| H1 (P1'): `Lambda(P+Q) + Lambda(P-Q) - 2Lambda(P) - 2Lambda(Q) = + log_p(x(P_tor) - x(Q_tor))`, pairs `1 <= j < i <= 5` | 200 / 200 (10 per cell) |
| H1, 20 random pairs per cell from `pairs_random` | 400 / 400 |
| H1 exhaustive, all ordered pairs `(P,Q)` with `x(P) != x(Q)`, `p in {101,199,307,503}` | 399 496 / 399 496 per lift (798 992 over both lifts) |
| H1, 200 000 random pairs per cell, the six other primes | 2 400 000 / 2 400 000 |
| competing readings of P1': `-log_p(...)`, `+-(1/2) log_p(...)` | 0 successes in every cell |

`Lambda(G)` (generator `G`, naive / shifted lift, mod `p^7`, all with `v_p(Lambda) = 1` exactly) `[pcc:unverified]`:
`p=101: 62556754223594 / 33657720638194`; `199: 1108791019860049 / 2147013275480027`; `307: 194022835688335634 / 122930850565572489`; `503: 7598792276303914230 / 4619480023872267082`; `709: 49010469579246463511 / 12200664029953554597`; `1009: 53521444460611076866 / 964138461269770120580`; `1279: 1155188005618310478341 / 3616886615342847839861`; `1601: 16325281062008170794911 / 21874571642520454771165`; `2003: 46167706298444561122464 / 101209640831109172184521`; `3001: 1462415953735877195597578 / 661973029253710046893898`.

H3 (lift dependence): `Lambda(G)` differs between the naive and the shifted lift for 10 / 10 primes `[pcc:unverified]`, while H0, H1, H2 hold unchanged on both lifts. So `Lambda` is not an invariant of `E(F_p)`; only the laws are.

Reading. The height is quasi-quadratic in the exact sense `Lambda([k]G) - k^2 Lambda(G) = log_p W_k(G_tor)`, and the defect is not zero (naive P2: 0 successes), so `k^2 Lambda(G)` alone does not reveal `k`. For a target `Q = [d]G` the quantity `Lambda(Q)` is computable from the coordinates of `Q`, `N` and the lift, but turning `Lambda(Q) = d^2 Lambda(G) + log_p W_d(G_tor)` into `d` requires evaluating `W_d` for each candidate `d` (`O(log d)` field multiplications per candidate, about `N` candidates): no search cheaper than exhaustive. This paragraph is an argument about this one equation, not a theorem about all uses of the height. No matched-rho cost comparison is applicable because no solver was built; the only measured costs are arithmetic: multiplications in `Z/p^K` per cell are in `results-summary-cells.jsonl` (`mulmod`, `inv`; the largest Part A cell uses 2.1e7 mulmods).

## 4. Part B: L6 formal-group interval test and S_3 mutual information (`K = 3`, all affine points)
`delta_1(P)` for every affine point; `V_pos` = positive-`y` points of the x-interval base of `floor(sqrt(p))` points (`|V_pos| = 11, 15, 22, 31`); exact integer KS test `num^2 < 4 n p^2` against `D < 2/sqrt(n)`. `S_3` = ordered 3-fold sums of the first `floor(p^0.35)` (even, >= 12) points; MI is plug-in `I(1_{S_3}; bin16(delta_1))` in bits against a 200-shuffle null from `s3_null_permutations` (p99 = sorted index 197). `[pcc:unverified]`

| p | lift | KS V_pos (thr.) | KS all positive-y (thr.) | MI bits | null p50 | null p99 |
|---|---|---|---|---|---|---|
| 503 | naive | 0.2487 (0.6030) | 0.0658 (0.1267) | 0.02913 | 0.02044 | 0.04475 |
| 503 | shifted | 0.2075 (0.6030) | 0.0344 (0.1267) | 0.04249 | 0.02121 | 0.04570 |
| 1009 | naive | 0.1495 (0.5164) | 0.0290 (0.0886) | 0.00499 | 0.01017 | 0.02025 |
| 1009 | shifted | 0.2472 (0.5164) | 0.0383 (0.0886) | 0.01403 | 0.01085 | 0.02240 |
| 2003 | naive | 0.1559 (0.4264) | 0.0173 (0.0630) | 0.00151 | 0.00502 | 0.01095 |
| 2003 | shifted | 0.1222 (0.4264) | 0.0184 (0.0630) | 0.00694 | 0.00532 | 0.01055 |
| 4001 | naive | 0.1855 (0.3592) | 0.0145 (0.0452) | 0.00115 | 0.00282 | 0.00611 |
| 4001 | shifted | 0.1561 (0.3592) | 0.0209 (0.0452) | 0.00126 | 0.00270 | 0.00519 |

H4: 8 / 8 cells pass both KS thresholds; the interval KS values lie in `[0.122, 0.249]`, the pre-registered band `[0.12, 0.25]`. H5: 8 / 8 cells have MI below the permutation p99; the closest is `p = 503` shifted (0.0425 vs 0.0457). `S_3` fractions: 0.502, 0.251, 0.201, 0.227. Figure: `figure-part-b.svg` / `.png` / `.pdf` (ratios observed / threshold, all below 1).

![Part B ratios](figure-part-b.svg)

Power caveat: with `|V_pos| = 11..31` the interval KS threshold is loose (0.36..0.60), so a pass there only excludes gross non-uniformity; the all-positive-`y` KS (`n = 249..1958`, thresholds 0.045..0.127) is the sharper statement. Both are consistent with uniform `delta_1`, with the 16-bin plug-in MI having a positive finite-sample bias that the permutation null already includes.

## 5. Independent checks, controls, replay
- Replay: the whole panel was run twice in one process and compared byte for byte (`replay_identical: true`, both SHA-256 `19718efe…0c51a`); a separate earlier run of the same frozen manifest on the pre-SVG build produced the same hash. A replay of one seed tests repeatability, not independent replication; the manifest has a single root.
- Unit tests (12, `cargo test --release`; clippy `-D warnings` clean): SHA-256 vectors; splitmix64 reference vector; stream keys equal the manifest; mulmod vs double-and-add; `formal_log(formal_exp(z)) = z` and additivity mod `101^7`; `[N]P_tor = O`; `W_N = 0`; periodicity; P1' and P2' (`k = 2..10`, naive P2 fails at every `k`) on `p = 101`; memoised EDS equals the linear table for `n < 150`; planted-control tests that the KS check rejects a biased sample and the MI check exceeds the permutation p99 by 10x on a planted dependence; the `p = 101` cell is deterministic.
- Competing readings (`-` sign, half coefficient, naive P2) return 0 successes, so the checks discriminate.
- Not done: a second independent implementation of the arithmetic (the formal-group exactness rests on the unit tests above and on the self-consistency `[N] P_tor = O`, `W_N = 0`, which would fail if the logarithm truncation were wrong); an A/A seed panel.

## 6. Lean (`lean/EdsHeight.lean`, Lean 4.35.0, no dependencies)
`lake build` succeeds; `tools/lean/proof-gate.sh research/prime_eds_height_formal_group_20261213/lean` prints `PASS 9 thm 0 trusted`; no placeholders and no `native_decide`. Proved over `Int`, as polynomial identities: the truncation `w0 = t^3 + A t^7 + B t^9` solves `w = t^3 + A t w^2 + B w^3` with the explicit remainder `t^11 R1`; `t w0' = 3 w0 + t^4 u'`; `t u' = 2N`; `(1+u)(1 + 2A t^4 + 3B t^6) = (1+u) + N + t^8 (A+Bt^2)(2A+3Bt^2)`, which is the statement `omega/dt = 1 + 2A t^4 + 3B t^6 + O(t^8)`; the integrated form of the logarithm; the duplication numerator `x psi_2^2 - psi_1 psi_3 = x^4 - 2A x^2 - 8B x + A^2` on the curve; `psi_4^2` as a polynomial in `x` on the curve.
Recorded gaps (not formalised): uniqueness of the power-series solution `w` (a valuation/contraction argument); the EDS periodicity law, P1' and P2' themselves (established here only by exact computation on the 20 cells, not proved); the relation of `psi_4` to `x(3P)`.

## 7. Claim limits and decision
- Toy sizes (`p <= 4001`); curves `y^2 = x^3 + 3x + b` only; two lifts only; one generator per curve (Tier 2 covers all scalar multiples of it, i.e. every nonzero point).
- The exact laws were verified, not proved; the Lean file covers the formal-group expansion and the `psi_3, psi_4` identities only.
- `Lambda` and `delta` need `N`; the height never uses a target's discrete log, and no recovery of a logarithm was attempted or achieved.
- Closure of the two atlas leads is for this protocol only: IDEA-20261109-65e19e is verified as exact mathematics (laws hold, with a defect term `log_p W_k` that masks the `k^2` scaling) and does not give a cheaper route to `d`; L6's interval test finds `delta_1` consistent with uniform on all tested cells and `S_3` membership carries no detectable information in it. This says nothing about other bases, other lifts (for example a Serre–Tate or canonical lift), or larger primes.
- Related work (adjacent, not re-implemented): PR #8125 `research/prime-ic-novel-leads-20261213`.

## 8. Process notes (adherence)
- The S3 resume checkpoint (`scripts/checkpoint.sh push`) could not be made: no AWS profile, upload token or token file exists in this session. `.resume/RESUME.md` was filled and pushed to the PR branch instead, and the run launcher was started with `CHECKPOINT_SKIP=<reason>` stating this. The `benchrec` push hook refused a push because of unrelated pre-existing benchmark-record problems; pushes used `BENCHREC_SKIP=<reason>` because this study makes no timing claim.
- Route: the repository default for experiments is `isolab-eks`; this run followed the dispatching orchestrator's instruction (one thread, `taskset -c 13`, under 4 GB) because it is a 16-second exact-arithmetic computation. Not a `bench.record` benchmark, and no leaderboard row.
- Sources checked: `KB unavailable: no shared catalog at /home/adamburan/work/research-kb/data`; the lead atlas `crypto-autoresearcher:knowledge/leads/ecdlp/` was not available to this session, so a "not tried before" claim is NOT made; only the repository's own lead text (IDEA-20261109-65e19e, `research/smoothness_representation_leads_20261210/LEADS.md` L6) was used. `ecdb` MCP servers failed to connect (HTTP 403 / ECONNREFUSED) and no curve facts were taken from them; every curve count here is recomputed by the crate.
