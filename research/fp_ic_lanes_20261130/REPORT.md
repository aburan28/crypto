# Prime-field ECDLP index calculus: four parallel lanes (2026-11-30)

All numbers are development evidence, `[pcc:unverified]`, from local single-thread runs on a shared 4-vCPU host (no EKS submission; no VALIDATION.json; no leaderboard row). Counted group/field operations are the primary metric; wall times are contended. Starting point: `research/fp_ic_p25_20261129/LEDGER.md` (Prime31 four-point pipeline, measured slope 2/3, binding sub-problem = per-query cost D^θ of the 4-sum query R ∈ S2 + S2, with e = 2/(5 − 2θ)).

## Headline

No lane moved the prime-field IC exponent. The best measured prime-field IC is still exponent 2/3 at 2^31 − 1, 252–320x matched rho in counted additions. Distance to the r^(2/5) target is unchanged: it needs a coordinate-based 4-sum membership test a factor r^(1/5) below the generic birthday floor, and none was found.

| Lane | Question | Result | Verdict |
|---|---|---|---|
| L1 `L1_fourSum/` | Sub-linear 4-sum query? | 6 mechanisms costed; best (parallel collision search over known-log shifts) θ = 0.469 [0.449, 0.487] at β = 1/5 vs full-probe 0.982; 0.707 at β = 1/4; 0.985 at β = 1/3. 37,396 relations verified, 0 failures; 155/155 completed runs recover d. | Negative: generic, sits on the birthday floor θ = 7/4 − 1/(4β); total ≥ r^(1/2), → rho as β → 0. |
| L2 `L2_retune/` | Re-tune B in the Prime31 pipeline | B1200: 8,638,133 additions vs B677 10,987,626 (1.27x fewer; model 8,635,200); 363 verified runs, A/A identical. Independently matched by Codex PR #5867 (ratio 1.272). | Not an improvement: CPU 2.3x worse, unpriced dense rank 4.4e7 → 3.7e8; loses under §5a above ~0.0074 GAE/op. IC/rho 320x → 252x. |
| L3 `L3_jv_q5/` | Where is Q^(2/5) real? Joux–Vitse n − 1 on E(F_{q^5}) | 16 primes q = 11..1021, 26 cells, 1,313 verified DP-negation rho runs. IC slope 0.370 [0.338, 0.401] in Q = q^5 (consistent with 2/5); rho 0.520 [0.480, 0.559]. Complete IC solves only q ≤ 101; above that IC cost is calibrated from measured attempts and per-trial F4 cost (κ = 0.99). | Exponent advantage real, constant gigantic: IC 2.6e7–2.6e9x rho; closed-form crossover q ≈ 2^58.7 (log2 Q ≈ 293), repeating the 2026-10-15 estimate. Not a new improvement. |
| L4 `L4_leads/` | Open fp_ic_p25 leads | (a) F4 N = 16: both towers capped at 5 GiB after degree 7 → only D ≥ 6. (b) FLINT root finder: identical roots 48/48 cells; median 0.047x (2^31 − 1) and 0.011x (2^61 − 1) baseline wall at d = 256. (c) Prime31 pin closure diagnosed; patched rebuild reproduces hash a3f1e8a9… at 1/2/4 threads; main 055fe322fd already carries an equivalent fix. | (a) inconclusive, needs ≥ 12 GiB host; (b) a constant-factor component speed-up, no exponent change; (c) resolved on main. |

## What would change the picture

1. A non-generic 4-sum membership oracle on x-coordinates with per-query cost below D^(1/2) at β = 1/5 (L1 shows every generic route stops at the birthday floor).
2. Pricing dense rank properly in the Prime31 pipeline (L2 and #5867 both show it dominates beyond B ≈ 1000); a sparse/structured LA would let the 1.27x addition saving count.
3. F4 N = 16 on a large-memory isolab node (L4a).
4. FLINT root finder wired into the pipelines that call that step (L4b), measured end to end.

## Sources checked

research-kb and the lead atlas were not reachable from this runtime. Prior failures were checked by reading `research/fp_ic_p25_20261129/LEDGER.md`, `research/fp_ic_p25_20261129/report/REPORT.md`, `research/m61_p25_ic_20261129/REPORT.md` §4–§6 and `research/fp_ic_p25_20261129/x34_pair_spectrum/PAIRED_RESULTS.md`.

Each lane's `NOTES.md` has the method, raw-data paths, seeds and open threads. `REPORT.pdf` collects this summary and the lane figures.
