# RESULT: B3 — CDCL scaling on the direct double-and-add CNF (prime field)

## Outcome
- status: ran. 12 panel cells (b in {4,5,6,7}, 3 seeds each), p = 127 Mersenne,
  cadical 2.1.3 primary + CryptoMiniSat 5.11.21 A/A arm, 120 s timeout per
  cell, single thread, inside the `exp compute` slice. Every solved cell's k
  extracted from the witness and re-checked against the ground-truth chain:
  12/12 verified, k_found == k_true in every cell (panel-VERIFY.json,
  all_verified=true). Hint controls (true k pinned): 12/12 solve in < 10 s.

## Statistic vs preregistered prediction
- Prediction (PROTOCOL.md s1/s4): H(B3): s ≈ 1 (the k-bit search space
  dominates). Falsifier: s ≤ 0.45. Decision rule: s < 0.45 -> science arm;
  s > 0.55 -> engineering baseline; else inconclusive.
- Measured (least-squares fit of log2(conflicts) vs b over solved cells):
  - cadical: **s = 2.724 (SE 0.612)** over 11 points (one cell, b=4 seed=4000,
    k=1 trivial instance Q=P, emitted no conflicts line — excluded).
  - CryptoMiniSat: **s = 1.810 (SE 0.405)** over 10 points (two b=7 cells
    censored at the 120 s timeout — excluded, recorded as lower bounds).
- Verdict: **s > 0.55 for both solvers** (95% intervals ≈ [1.5, 3.9] and
  ≈ [1.0, 2.6], wholly above 0.55) — CDCL stays an **engineering baseline**
  on the direct encoding; the H(B3) prediction s ≈ 1 is not confirmed either:
  the measured exponent is *steeper* than 2^b.

## Reading
The direct encoding is worse than exhaustive search over the k bits (s ≈ 2,
not s ≈ 1). The cause is the CNF's relation structure: it is a relation
between the k bits and ~10^5 internal circuit variables, so CDCL may branch
on internal state (the Jacobian coordinates) before the k bits are fixed, and
propagation only forces the circuit once the k bits are assigned. The pinned-k
diagnosis confirms the mechanism: with 5 of 6 k bits pinned at p = 65537 the
instance solves in ~1.5 s, while the free instance ran 90 s without a
solution — the solver wanders in point space (state space ~N) rather than
searching the 2^b k candidates. At p = 127 the state space (~139 points) is
comparable to the k space, so the measured s ≈ 2 reflects the branching
inefficiency of the bit-blasted circuit itself, not the field size.

Per-cell conflicts (cadical): b=4 ~10^3, b=5 10^3–10^5 (instance-dependent,
curve and point vary per seed), b=6 1.7×10^5–5.1×10^5, b=7 1.9×10^5–5.7×10^5.
The variance across seeds within a b is large (the instance curve/point/k
change the search), but the growth across b is unambiguous for both solvers.

## Bearing on the sub-sqrt(p) question
Closes B3: CDCL on the direct double-and-add encoding does not come in under
the generic 2^{b/2} cost at any size measured; it comes in *above* 2^b. The
encoding is an engineering baseline at best — consistent with the barrier
map's recorded verdict ("CDCL(T)/SAT at m = 3 as a scientific arm: bounded by
k-SUM; keep only as an engineering baseline", barrier map §closed-list) and
with the program's recorded IC negatives. A science arm would need a different
encoding (one that forces the k-bit search first, e.g. branching priorities or
a k-determined shadow encoding) or a different solver strategy; neither is
proposed here.

## Standing
[pcc:unverified], single-host run, no independent replay. Raw data:
panel-RESULT.json (per-cell solved/censored/conflicts/wall/hint),
panel-VERIFY.json (per-cell k_found/verified), panel-run.log, panel-verify.log.
CNFs are regenerable from the frozen seeds (seed = b*1000 + j) by
`b3cdcl panel` — not committed (each ~0.3–0.6 MB, over the data-file
threshold; S3 upload blocked on this host, no AWS credentials).