# Rank closure and e2e descent: the lane's first full-rank cell

Task T-674, 2026-12-13. PR #8091. Closes the lane's oldest gap (PR #7876
and #7887 both recorded no full-rank cell).

**Full rank measured at two scales**: 248/248 at 2^24 (p=16777259, prime
order n=16773749) and 478/478 at 2^28 (p=268435459, n=268420639). Split-
table relations on [k]g targets, consistent solves, held-out descents
verified two ways (50/50 at both scales), matched rho reference 50/50,
e2e/rho ~ 4.3-4.7 (warm; rho wins cold). One relation miss at 2^28 did not
reduce the rank. 2^32 is launch-pending: order counting ~6h, beyond the
session cap -- a wall-time gap, not a pipeline gap.

- `REPORT.md` — design, declared falsification target, both rungs, decision.
- `native/` — Rust crate; `cargo test --release` 20/20; P_EXP-parameterized.
- `native/runs/` — raw JSON (2^28; 2^24 in the report).

All values group-addition units, `[pcc:unverified]`.
