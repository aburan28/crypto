# Pre-execution amendment 1 to PROTOCOL.md

Written 2026-11-29 after the instrument's unit tests and smoke runs (`p25 info`, 200-target
and 16-planted smoke checks, one `solve` smoke check) and **before any protocol cell was
run**. No smoke-run number is used as a result. The frozen protocol text is unchanged; this
file records what the smoke runs showed and how the cells are run as a consequence.

## What the smoke runs showed

1. The family's group orders at K = 19 and K = 31 have small largest prime factors:
   `#E_19 = 525472 = 2^5·16421` and `#E_31 = 2147503912 = 2^3·13249·20261` (BSGS over the
   Hasse interval, three points, verified on three more; K = 19 also confirmed by a direct
   count). The protocol's rule "project by h = N/r whenever h > 1" would therefore run those
   cells in subgroups of order 16421 and 20261, where λ is 10³–10⁵ decompositions per target
   and the rare-hit regime the cells were designed for disappears.
2. Those two groups are not cyclic (a `Z/2` factor), so no point has order N; a generator
   has order N/2 at K = 31 and the targets [a]G range over a proper subgroup, while
   four-point sums of base points range over the whole group.
3. With weight-4 rows, B + 16 relations leave about B·e^(−4(B+16)/B) columns untouched, so
   "rank B" cannot hold literally; the smoke `solve` at K = 19 (B = 79) had rank 75 with
   exactly 4 untouched columns, i.e. full rank on the touched columns.
4. The root base at n = 12810 on E40 has B = 6502 lift-valid coordinates, not the ≈ 6405
   estimated in the protocol table (the protocol already said "measured B").

## How the cells are run

- **Yield cells at K = 19 and K = 31 run unprojected** (`--no-project`). The uniform model
  for an unprojected run is λ = 16·C(B,4)/N with N the **full** group order, because the
  signed four-sums of base points are not confined to the cyclic subgroup that holds the
  targets. The instrument reports both `lambda_model` (N_eff = order of G) and
  `lambda_full_group` (N); P1 is evaluated against `lambda_full_group` for unprojected runs
  and against `lambda_model` for projected runs. K = 17 runs both ways; K = 61 runs projected
  by h = 7 as frozen (its group is cyclic, `N = 7r`).
- **Paired targets across arms.** Within a cell every arm uses the same target stream
  (`--seed 1`), and random/ap bases take their own stream through `--base-seed`
  (101–104 random, 105 the A/A partner of 104, 101 for ap). Planted controls use seed 3,
  solves seed 5, as frozen.
- **P2 is evaluated as:** among the relations collected (all decompositions of successive
  targets, in target order), the rank modulo r equals the number of columns touched (no
  dependent relations), reported for the first B + 16 relations and for the full set used;
  secondary observable: the number of relations until every column is touched and the rank
  reaches B, against the coupon-collector expectation (B/4)(ln B + 0.577). Solves (P3) run
  **projected** to the order-r subgroup, where logarithms are defined, at every K ≤ 31.
- Base points with [h]P = O are excluded from a projected base (reported as dropped); no E40
  base point is affected. Pairs whose sum is the point at infinity (two working points with
  one x-coordinate) are skipped and counted; the charged cost stays 2B(B−1) per target.
- E40 budgets stay at 60 min on 4 threads per run; the measured rate (0.40 s per target per
  thread at B = 2447, 3.3 s at B = 6502) makes the expected hit counts about 2.5 and 16.

No prediction other than the literal form of P2 and the N_eff convention of P1 changes.
