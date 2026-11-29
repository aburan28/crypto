# Known columns: three sizes, and the tail that keeps fooling single runs

Date: 2026-11-29. Rows from `ic bench` on the `prime-mixed-isogeny` base,
`subtract` oracle, `S` charged (the multiple search is in `ops.adds`).

## Medians

| `p` | base columns | plain `S` (seeds) | best `K` | known `S` (seeds) | ratio |
|:--|--:|:--|--:|:--|--:|
| 2^18 | 250 | 252.4 (10) | 20 000 | 103.6 (10) | **2.44×** |
| 2^24 | 2 048 | 1568.3 (4) | 1 000 000 | 330.0 (4) | **4.75×** |
| 2^26 | 4 072 | 2563.7 (3) | 500 000 | 846.1 (4) | **3.03×** |

## The tail

At `2^26`, `K = 500 000` gave `S = 147.6` with 92 known columns and a
56-relation pin — a **17.4×** result. The next three seeds:

| seed | known | rows at pin | S |
|--:|--:|--:|--:|
| 1 | 92 | 56 | **147.6** |
| 2 | 91 | 388 | 746.7 |
| 3 | 79 | 727 | 1145.5 |
| 4 | 60 | 814 | 1566.6 |

Identical known counts, wildly different pins. This is the third time a
single-run collapse of this kind appeared (18 rows at `2^24 / K=100k`, 56 rows
here) and the third time it failed to reproduce. **The construction's value is
the median, and the median says ~3× at `2^26`, not 17×.**

## What the three sizes say

The ratio is not monotone — 2.44× → 4.75× → 3.03× — and with 3–10 seeds per
arm and a heavy-tailed pin distribution, the honest statement is "a few×,
constant, roughly stable in `p`". The sharp threshold seen at `2^26` (37 known
columns do nothing, 92 collapse the pin) is the same connectivity phase
transition measured earlier; it explains both the leverage and the variance.

No exponent claim: the relation phase is `p¹` throughout and the known columns
change only its constant.
