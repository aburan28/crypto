# Post-panel degree and rank extension — frozen before execution

Date: 2026-11-29. This extension is selected after observing
`RESULTS_V1.md`. It is an adaptive diagnostic, not a preregistered holdout
or an independent confirmation of the original panel. [pcc:unverified]

The original cap `degree=5` is below the projective maximum input degree 6,
and all completed F4 calls were censored. The 32-target row panel reached
rank four of five base columns. These observations motivate two separately
reported additions:

1. Degree screen: on the public `(p,a,b,r)=(769,2,5,751)` curve, `t in {2,3}`,
   `m=4`, the same `cancel` and fixed `scalar` targets, both `projective` and
   `chain` arms, and degree caps in `{6,8,10,12}`. `max_nnz=1000000`, F4,
   descent, zero grid crossover, 250 ms solver budget, 30-second process
   deadline, one CPU and 4 GiB address-space cap remain unchanged. There are
   32 degree attempts. Report actual solver completion/censoring and all
   fallback work by degree; do not infer a trend from timed-out cells.
2. Rank extension: same `(p,t,m)=(769,3,4)`, projective mode and degree cap 5,
   scalar targets `[k]G` for `k=33..64`, 32 more fresh processes. Combine
   these rows with the original `k=1..32` using a separate replay that
   verifies every signed witness and coefficient row and computes base-column
   rank over `F_751`. Report both the original 32 and extended 64 target
   counts. These are fallback-assisted oracle relations, not completed F4
   relations.

One process handles one target/arm/degreed case, rebuilding the factor base
and prepared oracle. The native runner enforces the cells; a separate script
preserves every stdout, stderr, wall time, exit code, source/binary hash and
peak RSS when available. No rerolls or retries. Keep this extension's raw
records separate from the original 96 attempts. The independent group-law
reference and full cost boundaries from `PROTOCOL.md` still apply.
