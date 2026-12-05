# The ladder panel at 44 and 48 bits (w-walk packing widened)

2026-12-01. Protocol: [`PROTOCOL.md`](PROTOCOL.md), frozen in `463178ac03` before any data.
Every figure **[pcc:unverified]**; no leaderboard row.

## Gate G0: the packing change leaves counted cost unchanged

Run locally with the new binary on the parent's committed 36-bit spec
(`specs/G0-P36.json`, a byte copy of `../ic_ladder_wwalk_ksum_20261115/results/test/P36/spec.json`),
`ecbench run --allow-legacy-spec --allow-busy`. Session `sessions/G0-P36` (out of Git;
`records.jsonl` SHA-256 `41e8a8cc38fa55c16678a6a7c093966a994e38e1fadf7467ad483877bed96cc1`,
792 lines). Evaluated with the parent's `analysis/evaluate.mjs` and compared with its
`results/analysis/results.json`.

| check | outcome |
|:--|:--|
| mean S at w = 0, all 11 arms (w-walk, k-sum, rho, A/A) | **identical** (largest difference 4e-15; wwalk-c2 1.826525048612 both) |
| mean S at w = 0.1 and 1, the 9 non-rho arms | **identical** |
| `rho-neg`, `rho-neg-aa` at w = 0.1 / 1 | differ: 1.426 / 4.356 now against 1.2105 / 2.1996 in the parent |
| the same rho rows with `ecbench band --no-price-table-work` | 1.211 / 2.200: the parent's values |

**Verdict: pass for counted cost.** The rho difference at w > 0 is not from this change (rho does
not use `WalkTable`): ecbench on current `main` prices rho's native table work by default, which
the 2026-11-15 binary did not. The 44/48-bit cells are therefore evaluated with the current
pricing for every arm, and rho's band is also reported with `--no-price-table-work` so the
ratios can be read against the parent's 36/40-bit rows.

**Deviation.** The protocol restricted G0 to the w-walk arms and rho; the full unchanged spec was
run instead (all 11 arms), a superset of the registered check.

## Cells P44, P48

Both cells ran to completion (P44 3248 s, P48 17034 s, one CPU lane each); `verify` passed
(`--replay-all` at 44 bits, `--replay 60` at 48 bits), every run verified. Evaluated with the
parent's `analysis/evaluate.mjs` (`SIZES="44 48"`): [`analysis/results.md`](analysis/results.md),
[`analysis/results.json`](analysis/results.json). Figure: [`figure.svg`](figure.svg). Every figure
**[pcc:unverified]**.

![w-walk distance to rho across the ladder](figure.svg)

Mean S (48 runs per arm), current ecbench pricing:

| bits | arm | S w=0 | S w=0.1 | S w=1 |
|--:|:--|--:|--:|--:|
| 44 | rho-neg | 1.10 | 1.43 | 4.38 |
| 44 | wwalk-c1 | 1.47 | 1.62 | 2.95 |
| 44 | wwalk-c2 | 1.85 | 2.08 | 4.08 |
| 44 | ksum5-sel / 6 / 7 | 10.05 / 8.14 / 7.95 | 11.60 / 9.30 / 8.98 | 25.47 / 19.79 / 18.26 |
| 48 | rho-neg | 0.97 | 1.26 | 3.85 |
| 48 | wwalk-c1 | 1.75 | 1.93 | 3.51 |
| 48 | wwalk-c2 | 1.76 | 1.98 | 3.95 |
| 48 | ksum5-sel / 6 / 7 | 11.34 / 9.09 / 8.35 | 13.08 / 10.46 / 9.55 | 28.79 / 22.77 / 20.35 |

rho-neg with `ecbench band --no-price-table-work` (the parent's reading, see G0): 44 bits
1.104 / 1.214 / 2.207, 48 bits 0.970 / 1.067 / 1.941 at w = 0 / 0.1 / 1.

### Distance to matched rho (paired ratio, 95% interval)

| bits | w | wwalk-c2 / rho-neg | wwalk-c1 / rho-neg | wwalk-c2 / rho, parent pricing of rho (ratio of means) |
|--:|--:|:--|--:|--:|
| 36 (parent) | 0 | 1.660 [1.358, 2.082] | 1.39 | — |
| 40 (parent) | 0 | 1.685 [1.386, 2.093] | 1.31 | — |
| 44 | 0 | 1.679 [1.413, 2.039] | 1.34 | 1.68 |
| 44 | 0.1 | 1.451 [1.221, 1.767] | 1.13 | 1.71 |
| 44 | 1 | 0.933 [0.780, 1.142] | 0.67 | 1.85 |
| 48 | 0 | 1.818 [1.480, 2.265] | 1.81 | 1.82 |
| 48 | 0.1 | 1.576 [1.283, 1.960] | 1.53 | 1.86 |
| 48 | 1 | 1.027 [0.836, 1.275] | 0.91 | 2.04 |

The w > 0 rows below 1 under current pricing come from rho now carrying its priced table work and
jump selections; that is an accounting change, not progress, and must not be cited as the w-walk
reaching rho. Under the parent's pricing of rho (last column) the w-walk stays 1.7–2.0x rho at
every weight. The distance remaining at w = 0 is 1.68x (44) and 1.82x (48); the best IC arm per
size is wwalk-c1 at 44 bits (1.34x) and wwalk-c1/c2 at 48 bits (1.81x).

### Predictions

| prediction | 44 bits | 48 bits | outcome |
|:--|:--|:--|:--|
| L1: c2/rho in [1.75, 2.15] at w = 0 | 1.679 | 1.818 | **falsified at 44** (just below band; the parent's 36/40 points, 1.66/1.69, were also below), held at 48 |
| L1: c2/rho in band at w = 0.1 | 1.451 | 1.576 | **falsified** as registered (current rho pricing); 1.71/1.86 under the parent's rho pricing |
| L1: c2/rho ≤ 2.45 at w = 1 | 0.933 | 1.027 | held |
| L1: wwalk-c2/ksum5 ≤ 0.25 | 0.184 / 0.179 / 0.160 | 0.156 / 0.152 / 0.137 | held |
| L1 kill: ratio > 2.5 or wwalk/ksum5 > 0.40 | no | no | not hit |
| L2: ksum6, ksum7 below ksum5 (upper end < 1 at w = 0.1) | 0.839, 0.808 | 0.833, 0.762 | held |
| N1: 48-bit c2/rho ≥ 0.9 × 1.66 = 1.494 | — | 1.818 | held: no downward trend (1.66, 1.69, 1.68, 1.82) |

**Reading [pcc:unverified].** The w-walk's distance to matched rho is flat across 36–48 bits at about 1.7x at
w = 0: a constant factor, not a closing trend. N1 confirms the plateau. No improvement over the
index-calculus baseline is claimed; this extends the measured ladder by two sizes.

Raw sessions out of Git (`sessions/pod/`, artifact policy): `test/P44/records.jsonl` SHA-256
`719d3d8c8f1f0e82c5b195799b508b9b515b7114f0c125e9bf3e286279387382`, `test/P48/records.jsonl`
SHA-256 `a5fcdb637e3370e7e049e9a393bde881aa847f9d8b79b92759098a90ef7e5d55` (792 lines each);
pod archive `results.tgz` SHA-256 `62be6608eb4ec5a64ff52ade1b68664002f3ab8210ae94282e24e0161481889f`
(matched the pod's own hash). `SHA256SUMS` in the archive checks every file except `runlog.tsv`,
to which the script appends its `done` line after writing the sums.

### Run log

- Pod `hrm0uyzvpdrxet` (cpu5m-4-32; 8-vCPU flavors had no stock): build failed, the source archive
  lacked files that `src/` reads by `#[path]` and `include_str!` outside the crate directories.
  Terminated after about 15 minutes.
- [`pod/mksrc.sh`](pod/mksrc.sh) now adds those files; an extract of its archive passes
  `cargo check --release --bin ecbench` locally. Archive of commit `c358681491`,
  SHA-256 `6f552c2246e0559883fe4149f266548a9c5d4eb01cd8dbe2f799ba92f7d302dd`.
- Pod `74wivlq3nzir2v` (cpu5m-4-32, $0.26/h), started 05:09Z: archive hash verified on the pod.
- P44 finished 06:09Z, P48 10:29Z, results fetched and hash-checked; pod terminated 10:35Z
  (about 5.4 h, roughly $1.40).
