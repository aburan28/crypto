# Durable ecbench re-expression — PKM Vélu-chain resgcd m=3 oracle cost

**Goal.** Re-express the PKM Vélu-chain resgcd m=3 decomposition-oracle cost
comparison (resgcd / +half-GCD / +NTT / +half+NTT vs the exhaustive grid, all
against the Pollard-rho floor) inside the `ecbench` harness, as a bounded,
verified, replay-audited **size sweep**, so the result no longer depends on a
single multi-hour `ic bench` cost-model run that cannot survive this
container's restart cadence or fit the 80-min isolab cap.

**Why a sweep, not a port of the t=14 point.** ecbench measures one *verified*
solve per row (`[k]G = Q` checked by the runner; exhausted rows are not
replayable). At t=14/18-bit a single resgcd oracle call is ~2937–5866 G field
mults (~4–6 h), so that point verifies on no ≤80-min host. At small `t`/field,
resgcd and grid both *verify* in seconds and replay bit-identically, so the
cost **exponent** — the lead's actual claim (resgcd ~ p^{2/3} vs rho p^{1/2}) —
is recovered from completing cells and extrapolated to t=14.

**Mechanism (validated, no Rust change).** ecbench `ic.pipeline` →
`solve_ic_prime` builds the same `ic_framework::pkm_semaev::PkmSemaevOracle`
the `ic bench` cost model uses. Arms:
- rho floor:   `rho.negation`
- resgcd:      `ic.pipeline` `oracle=pkm-semaev:m=3,engine=resgcd`
- resgcd+half: `…,engine=resgcd,gcd=half`
- resgcd+ntt:  `…,engine=resgcd,mul=ntt`
- resgcd+½+ntt:`…,engine=resgcd,gcd=half,mul=ntt`
- grid:        `…,engine=exhaustive`
factor base `prime-isogeny:t=T,seed=0,aux=ordinary`; bound by `max_trials`
with **no** wall budget (`solver_budget_seconds=0`) so rows are deterministic
and replay-audited. Per-call cost = relations-phase
`(pkm_resgcd_tree_fp_mults + pkm_resgcd_gcd_fp_mults)/targets_tried`
(grid: `pkm_grid_fp_mults_uncharged/targets_tried`).

**Ladder.** t = 4..(highest that verifies fast), each paired with the minimal
field; targets_per_curve ≥ 1 per cell. Fit per-call cost vs t (log-log) per
engine, locate the resgcd/grid crossover and distance to the rho floor,
extrapolate to t=14 and cross-check against the merged `ic bench` snapshot
(half+NTT 2937 G/call, grid 5866 G/call, ratio 0.50).

**Provenance.** ecbench binary built from crypto `53670cb7e6`
(origin/feat/sharp-knuth-dy6gjd); the same oracle surface exists on `main`.
Counted unit is ecbench's; **not** cross-comparable to GAE/wall across arms
(ns_per_add calibration differs per arm). Diagnostic sweep, not a `vs_rho`
claim.
