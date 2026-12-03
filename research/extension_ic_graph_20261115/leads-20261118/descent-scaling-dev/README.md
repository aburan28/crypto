# descent-scaling-dev: how the descent grows with p (development exploration)

This is a dev record, 2026-12-03. Everything here is [pcc:unverified] and
discarded: there is no frozen protocol, the nonce is a dev nonce, and there
are 4–5 targets per size. A forked agent produced it, working in scratch only.
It is kept because it set the direction for round 7 (the ladder) and for its
amendment 1.

- [`REPORT.md`](REPORT.md): the agent's report, its summary table and the raw
  rows.
- `rows-a.jsonl` and `rows-b.jsonl`: one row per target. `summ.py` reproduces
  `summary.txt` from them, and `one.sh` is the per-target driver script.

## Reading

| Quantity | Exponent in l (least squares over 4 size means, no interval) |
|---|---:|
| base descent, counted | −0.05 |
| L1+C1 descent, counted | +0.08 |
| F_p products per residual (base / L1+C1) | 0.002 / −0.014 |
| relations (unoptimized build) | 0.29 |
| linear algebra (unoptimized build) | 0.32 |

The descent behaves like a large constant on p = 383–1511. Its per-residual
F_p work does not grow with p, and its residual count shows no trend at
n = 5. Growth comes from relations and linear algebra, both close to l^(1/3).
These are dev readings; the frozen ladder (`../ladder/`) measures the
non-descent phases with intervals.

## Caveats

- **Unit label.** Each row's `unit` string reads `b = bits(p) = 10` at every
  size. That string is hard-coded at `../l1c1-cost/l1c1_cost.rs:2121`. The
  pricing itself uses the real width: about 571, 693 and 827 bitops per F_p
  operation at 9, 10 and 11 bits.
- **Width term.** Every bitop exponent includes a width term of about +0.05
  over this ladder. This finding led to `../ladder/amendment-1/`.
- **Sample size.** n = 4–5 per size. One p383 target never reached rank.
