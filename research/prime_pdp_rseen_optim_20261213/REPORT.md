# r_seen hash-set optimization for both-lazy phase 1

Task T-668, 2026-12-13. PR #8082. Recursive follow-up of T-664 (PR #8059,
the uniform-winner budget selection). The 1M-budget both-lazy won every rung,
but its rung-3 worst-case target took 3202s wall: phase 1 scanned the
`r_seen` history linearly (`position`) for every generated left state, so
per-step cost grew with the scanned-right history.

## Change

The linear scan is replaced with a `HashMap<Pt, usize>` index alongside
`r_seen`. Wall-time only: no counted group addition changes, no found-set
change, no semantics change.

## Verification (declared before running) [pcc:unverified]

1. **Byte-identical JSON**: the 1M-budget raw-result.json is identical to
   the pre-optimization run (sha256 177df365..., both runs) -- the counted
   additions and the found set are untouched.
2. **Wall-time drop**: rung-3 targets went from {838s-class ... 3202s worst}
   to {15.2, 0.3, 16.1, 16.8, 15.6}s -- **the worst case dropped 191x**
   (3202s -> 16.8s). The overall worst target across the ladder went from
   3202s to 63.1s.
3. 20/20 tests.

## Decision

The optimization is checked wall-time-only and landed. Class: engineering
[pcc:unverified] -- no counted change to verify; the byte-identity is the proof. The 191x
wall drop removes the runtime bottleneck that capped the ladder's practical
depth: the next frontier is field size, not mechanism cost.

## Reproduction

```
cd research/prime_pdp_rseen_optim_20261213/native
PHASE1_BUDGET=1000000 cargo run --release   # byte-identical to PR #8059's run
```