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

Pending: RunPod CPU pod, see `pod/`.

### Run log

- Pod `hrm0uyzvpdrxet` (cpu5m-4-32; 8-vCPU flavors had no stock): build failed, the source archive
  lacked files that `src/` reads by `#[path]` and `include_str!` outside the crate directories.
  Terminated after about 15 minutes.
- [`pod/mksrc.sh`](pod/mksrc.sh) now adds those files; an extract of its archive passes
  `cargo check --release --bin ecbench` locally. Archive of commit `c358681491`,
  SHA-256 `6f552c2246e0559883fe4149f266548a9c5d4eb01cd8dbe2f799ba92f7d302dd`.
- Pod `74wivlq3nzir2v` (cpu5m-4-32, $0.26/h), started 05:09Z: archive hash verified on the pod.
