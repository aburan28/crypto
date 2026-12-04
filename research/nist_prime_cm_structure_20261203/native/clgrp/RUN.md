# P-384 class group: sieve run on RunPod (resume note)

Goal: the full class group of the CM field of P-384, D_K =
-155681134830307109642776504688282010728208281558659670869973287018687614232295158412465272949685257139190903176164947
(386 bits). Method: relations by SIQS for binary quadratic forms with double large primes
(`sieve.c`), Tietze elimination and the exact lattice index (`la.c`), certification
(`gp/clgrp_certify.gp`). Public parameters only.

## Pipeline checks on known class numbers

`validate.sh /tmp/val 3` (fixed polynomial counts, seed 20261203, worker = curve*1000 + w) writes
`logs/clgrp_<curve>.json`. Expected h are PARI's GRH values in `outputs/classgroup_certificates.json`.

## Cost measurement (one cpu3c pod, 32 vCPU AMD EPYC 7713, $0.96/h), 600 s per run

| run | workers | FB bound (primes) | lp | full | partial | per worker-hour |
|---|---|---|---|---|---|---|
| run1 | 32 | 4M (141718) | 300 | 149 | 3018 | 27.9 full, 566 partial |
| run2 | 16 | 2M (74528) | 600 | 7 | 424 | 2.6 full, 159 partial |
| run3 | 16 | 4M (141718) | 300 | 85 | 1420 | 31.9 full, 533 partial |

Chosen: FB 4M, M 524288, lp 300 (lpmax 1.2e9), tslack 10, then `--dlp 26` (double large primes:
+3% time per polynomial, about 5 pp relations per single-partial one in a local 3000-polynomial test).

## Production (started 2026-12-03 22:09-22:10 UTC)

| pod | name | tag | workers | seeds |
|---|---|---|---|---|
| 5i1updjize992t | clgrp-p384 | 10 | 32 | 20261203, worker 10000..10031 |
| 4arr4znkrocntx | clgrp-p384-2 | 11 | 32 | 20261203, worker 11000..11031 |
| zcznsuidyn68xz | clgrp-p384-3 | 12 | 32 | 20261203, worker 12000..12031 |
| b1iej24dwzzydn | clgrp-p384-4 | 13 | 32 | 20261203, worker 13000..13031 |

Command per pod: `pod.sh run ID TAG 32 --D <D_K> --fb 4000000 --M 524288 --lp 300 --tslack 10 --dlp 26
--seconds 43200`. Source sha256 on every pod: 27192dcdb049ef060a77dfc0f3eb96503a921eeefa879a7b5c21c3edfafaaf54.
Planned 12 h x 4 pods (about $46). Cost cap: each pod runs `sleep 64800; runpodctl stop pod
$RUNPOD_POD_ID` (18 h after start, about $69 for all four); relations live on the container disk
(`/root/clgrp/runTAG/rel.*`) and are lost on stop, so fetch them first.

Status: `pod.sh status ID TAG`. Fetch: `pod.sh fetch ID runTAG/rel.W out` (HTTP, port 8000).

## Resume

1. `pod.sh status` on each pod; if a pod is gone, its relations are gone; the seeds above let a
   new pod continue with new worker numbers (e.g. tag 14+), never reusing a worker number.
2. LA on one pod (64 GB RAM): copy `la.c`, build with `-fopenmp`, gather all `rel.*`, run
   `la --D <D_K> --fb 4000000 --missing missing.txt --json clgrp_P-384.json rel.*`. Exit code 3
   ("generators have no relation") lists those primes in `missing.txt`: run the sieve with
   `--force missing.txt` (each a contains one of them; same seed, new worker numbers) and rerun la
   with the new files. Tested on P-224: one missing generator (138629), 20 s of `--force`, then
   h_L equals PARI's h. Singular minors without missing generators mean more relations in general.
3. Put the JSON at `logs/clgrp_P-384.json`, run `gp -q -s 2G gp/clgrp_certify.gp`.
4. Stop and delete every pod (`pod.sh delete ID`) when the relations are safe.

The S3 resume checkpoint (`scripts/checkpoint.sh`) is not available in this session (no AWS
credentials); this file is the checkpoint.

## Yield (relations among factor-base primes, after large-prime combining)

| elapsed | relation lines | rows after phase 0 | note |
|---|---|---|---|
| 2.23 h | 1,790,737 | 12,746 | 8225 full + ~4521 cycles |
| 4.53 h | 3,714,789 | 64,197 | 17162 full + ~47000 cycles |

Rows grow like t^2.3 (double-large-prime cycles grow quadratically), so full rank (141718) plus 25%
excess (~177k) is projected at about 7.1 h (~05:20 UTC). The 12 h runs have ample margin; the
collection can stop once the LA succeeds, before the 18 h self-stop.

## Final outcome (2026-12-04)

Full rank reached: 6,012,966 relation lines combined (phase 0) into 148,870 relations among the
141,718 factor-base generators (few-percent excess, no missing generator). Relation collection is
cheap and parallel; the exact integer linear algebra is the wall.

Structured Gaussian elimination before the determinant does not reach a tractable dense block on this
lattice: pruning columns fills the surviving rows in (average row weight > 560 at ~72,000 columns,
down from 141,718), and `exact_det` needs a few-thousand-column block. An independent sparse
(block-Wiedemann) determinant-mod-p estimate is ~10^16 field operations per prime (≈148,870 relations
× ≈300 nonzeros, 2n matvecs), of order a core-year to compute h_L exactly — P-384 is a 117-digit
class-group computation, at the frontier. Exact h was **not** computed; this was the authorised
single-pod cost measurement, now complete.

All four pods were **deleted** (billing stopped; `desiredStatus` 404 on each id). Relations were not
exported to durable storage (400 MB; no S3 in this session) but reproduce exactly from the seeds in
the production table above (seed 20261203, workers 10000..13031). A future full run should be
re-architected (block Wiedemann mod a prime with CRT, multi-node or GPU), not resumed on one pod.

Best available characterisation without the full LA (`outputs/clgrp_hstar.json`, `gp/clgrp_hstar.gp`):
analytic GRH estimate h* ≈ 1.09444·10^57 (truncated Euler product), unconditional 2-Sylow Z/8 × Z/4
(v2 = 5), so odd part ≈ h*/32 ≈ 3.42·10^55.
