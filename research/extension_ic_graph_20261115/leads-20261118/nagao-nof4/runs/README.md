# nagao-nof4 frozen run

Frozen protocol `PROTOCOL.md` (freeze commit 3045b96dc8), lane `nagao-nof4`. Every number here is
[pcc:unverified]. The question: can the F4 trace replay in the Nagao descent of the weak-cover
E(F_{p^6}) graph index calculus be made cheaper while returning the same F_p solution sets?

## Arms

- **A** — unpruned replay. Its counted det reproduces the frozen `l1c1-cost` det byte-for-byte (REPRO gate).
- **B** — row pruning (`F4_PRUNE=3`) with the sound randomized span check (k = 6, union bound 7.0e-12).
  The negative control: it measures what an exact certificate for dead-row pruning costs.
- **C** — the back-substitution skip alone (`F4_BACKSKIP=1`). No certificate is needed: the skipped rows
  pivot on discarded lcm columns and back-substitution reads only forward rows. **Primary arm.**

## Result

| metric | arm C (primary) | ci95 | arm B (control) | ci95 |
|---|---:|---|---:|---|
| R_nagao | 0.94456 REDUCES | [0.94344, 0.94656] | 1.02373 INCREASES | [1.02273, 1.02442] |
| R_descent_window | 0.95741 REDUCES | [0.95608, 0.95909] | 1.01823 INCREASES | [1.01739, 1.01891] |

Arm C reduces the Nagao step to 0.9446 and the descent window to 0.9574, holding across all six strata
(R_nagao_C: heldout-1009 0.9434, fresh-1009 0.9434, ladder-383 0.9443, ladder-661 0.9458, ladder-1009
0.9504, ladder-1511 0.9434). Arm B increases both: the span check that makes dead-row pruning exact costs
about 21% of the Nagao step, more than the pruning saves. So only the back-substitution skip pays off.

## Identity

All STOP-gates passed and there is no `stop.txt`: CUSTODY, REPRO, IDENT (27 det keys equal across A, B, C
except `counted`), HASH (per-replay basis hashes equal across arms), SHADOW (20-target subset, bases
compared on every replay including residuals with no F_p root), REDO, CAP, WALL, Exits. 525,339 counted
span checks with 0 span redos; 724 rank redos, all of which reached the recorded rank. Flagged but not
stopping (REDTEAM F1): 6 of 236 targets certified a live-row set other than the dev mask
`97 of 125, ranks [3, 17, 27, 23, 18, 9]`; this does not touch arm C, which uses no mask.

## End to end and distance to rho

The compose-based descent share on the held-out targets is 0.1641, so R_e2e_C is 0.9929 (about −0.7% end
to end), not the −4.7% the dev record predicted from a 31% share; that earlier figure does not survive. With
the two cited shares the e2e factor is 0.987 (31%, `../SUMMARY.md:316`) or 0.993 (15.9%,
`../e2e-l1c1/README.md`). Distance to rho (distance remaining; both sides lower bounds, not a ranking, §5a):
arm C reduces it slightly at every size — ladder-1511 rho_registered A 0.005509 / C 0.005450, ladder-1009
A 0.011563 / C 0.011401, heldout-1009 A 0.019488 / C 0.019350.

## Wall time (F3, indicative)

HOOKS=0 on a local, non-isolated host. The A/A ratio is 1.0077 (ci [0.986, 1.027]), so the A/A gate reads
NOISE and the wall A/B and A/C verdicts are NOT-RESOLVED. Point estimates: R_wall_C 0.983, R_wall_B 1.166.
A HOOKS=0 wall A/A and A/B on an isolated host is the open item.

## Block Wiedemann (REDTEAM F5)

Unresolved, not negative; not measured in this run.

## Files

- `results.tsv` — per-target counted bitops and CPU for A, B, C and the two shadow arms (236 targets).
- `analysis.json` — schema `nagao-nof4.analysis/v1`, bootstrap seed 20261204, 20,000 resamples.
- `controls.kv`, `seeds.kv`, `shadow.tsv`, `wall.tsv`, `sources.check`, `build.out`.
- `rows.tsv.gz` — per-target public keys and seeds (gzipped: over the 64 KiB in-Git data limit).
- `RAW.sha256.part0{0..5}` + `RAW.sha256.sha256` — the SHA-256 manifest of the raw det, log and custody
  files (2,936 files). The raw files themselves would go to S3 by hash; this session has no AWS, so only
  the manifest is in Git. Recorded blocker.
- `report/` — REPORT.md, REPORT.pdf and three figures.
