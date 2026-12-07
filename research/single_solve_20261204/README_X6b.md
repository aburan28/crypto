# X6b — single-solve density sweep: turn-on at a ≈ 0.19–0.20, k-recovery verified

Date: 2026-12-04. Lead F (X6 extensions), same harness as X6
(`single_solve_b.py`: m = 7, b = 31, certified curve p = 1512069187,
r = 1511997841, planted dlog, 3|4 MITM, on-curve verification, full-RREF
elimination over F_r with back-substitution).

**2026-12-05 correction:** the historical n=75 census below used overflowing
six-bit quad indices. See [the packing audit](packing_audit_20261205/README.md)
for the corrected counts and limitations. The historical files are retained;
the recovered scalar remains valid. The multiplicity decrease in finding 3
must not be attributed to increasing n from these affected counts.
The source now sizes the index fields from n. [pcc:unverified]

## The sweep (`sweep.log`, `single_solve_n{34,45,60,75}.json`)

| n | density a = ln n/ln r | raw sols/target | distinct patterns/target | rank after 5 targets (or 2) | k recovered |
|---|---|---|---|---|---|
| 34 | 0.167 (= 1/6, asymptotic) | 0–10 | 0–2 | 2/35 | no — regime OFF |
| 45 | 0.180 | 80–220 | 6–19 | 31/46 (still climbing) | not reached in 5 targets |
| 60 | 0.194 | ~1500 | 94–97 | 56/61 → **61/61 after 2** | **yes, [k]P=Q, matches secret** |
| 75 | 0.204 | ~3300–4900 | 358–587 | 75/76 → **76/76 after 2** | **yes, [k]P=Q, matches secret** |

## Findings

1. **Turn-on**: the single-solve regime switches on between a = 0.167 and
   a = 0.194 at b = 31. At the asymptotic density 1/(m−1) = 1/6 it is OFF
   (≤ 2 distinct patterns per target, rank 2/35) — exactly the counting
   prediction C(34,7)·2^7/r ≈ 0.46 relations/target. The turn-on condition
   is #distinct m-subsets per target ≳ n; at b = 31 the factorial constant
   (2^7/7! ≈ 0.025) pushes the required density to a ≈ 0.19–0.20 — which is
   precisely a4's "toy constant-absorbing value" a = 0.20. Asymptotically
   the threshold satisfies 6a ≥ 1, i.e. it converges to 1/(m−1) from
   above as b grows.
2. **k-recovery verified** at both working densities (full RREF +
   back-substitution; [k]P = Q and equality with the planted secret).
3. **Split multiplicity law**: raw solutions / distinct sorted-terms
   patterns = 15× (n=60), 9× (n=75) — each true 7-term relation matches
   through several 3|4 splits of the same index multiset (upper bound
   C(7,3)/2 = 17.5), and the factor decreases with n. Distinct patterns
   run ≈ 2–4× the iid subset count, so the pattern yield — not the raw
   collision count — is the right census for the regime.

## Verdict

X6's conclusion is strengthened: the single-solve regime (O(1)
all-solutions solves → full relation matrix → k) is real, verifiable
end-to-end, and its density threshold at b = 31 is a ≈ 0.19–0.20,
converging to the asymptotic 1/(m−1). The kill criteria (persistent ≥ 20%
rank defect; k-recovery failure) are not triggered at any density where
the regime is on.

## Reproduction

    cd research/single_solve_20261204
    for n in 34 45 60 75; do python3 single_solve_b.py $n; done   # ~40 min
