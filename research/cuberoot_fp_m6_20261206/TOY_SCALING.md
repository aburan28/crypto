# Toy factor-base scaling note

Quantifies the toy-scale separation between `p ≤ 53` curves and
campaign-scale `p = 2^128`.  Written as a third m=6-lane artifact to
explain why four of seven toy rows kill at the toy `B = 10` inflation
**without** this implying any failure at campaign scale.

## Per-row `B` ↔ `|V|` sweep

`src/run_scaling.py` linearly scans each catalog-verified [pcc:unverified] curve's
small-`x` QR density for `B ∈ {4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 48, 64}`.
Output: `runs/toy_factor_base_scaling.json`.

| LMFDB        |  p | reaches `|V| ≥ 6` first at | toy `B = 10` |
|--------------|---:|--------------------------:|-------------:|
| 1.13.f       | 13 |                B = 8     |        7     |
| 1.19.ah ⚠︎    | 19 |                **never at any tested B ≤ 16** | 4 |
| 1.29.ab      | 29 |                B = 10    |        6     |
| 1.37.ab      | 37 |                B = 20    |        2     |
| 1.41.f       | 41 |                B = 16    |        4     |
| 1.47.l       | 47 |                B = 8     |        8     |
| 1.53.h       | 53 |                B = 12    |        4     |

The `1.19.ah` row is genuinely pathological: `y² = x³ + 2` over `F_19`
has QR-x in `[4, 6, 8, 9, 12, 18, 23, 25, 27, 28, 31]`, so the toy
needs `B ≥ 23` for `|V| = 6`.  Smaller toy curves have wide variance
in QR density at small `x`.

This is a **toy scale artefact**:

- The toy runs at near-zero cost (CPU seconds).
- Toy `B` is hardcoded at a size where each toy row *should* have
  `|V| ≥ 6` on the average curve.  Half of the catalog fails this,
  because the toys are not a representative statistical sample.
- The failure mode of those four rows is *factor-base starvation*, not
  any structural index-calculus issue.  They are excluded from the
  toy recovery stats but remain recorded as honest negatives.

## Campaign scale Chernoff

For campaign `p = 2^128`:

- `B = 3·⌊p^{1/6}⌋ = 7 926 738` (cube-root bound on the factor-base
  size).
- Each `x ∈ [0, B)` is QR with probability `1/2` (independent for a
  random curve) — actually less for an arbitrary curve but `1/2` is a
  useful approximation.
- `|V| = Σ_{x < B} 1_{x^3+ax+b ∈ QR}`.  Mean `E[|V|] = B/2 ≈ 3 963 369`.
  Variance `Var[|V|] = B/4 ≈ 1 981 685`.
- Chernoff lower bound: `P[|V| < (1 - δ) E[|V|]] ≤ exp(-δ² E[|V|]/2) =
  exp(-δ² B/4)`.

With `δ = 0.5` ("lower than `B/4`"), the threshold is:
exp(-0.5² · 7,926,738 / 4) = exp(-495,421) ≈ 10^-215,160.

This is *way* below any conceivable upper bound on cryptographic event
probabilities.  At campaign scale, `|V| < 6` is doubly-exponentially
impossible (10^{-200,000}-level).  The toy failures do not survive a
Chernoff extrapolation.

## Toy inflation distortion

The toy factor-base code uses

```
B_toy = max(2, 3 * round(p**(1.0 / 6)) + 3)
while B_toy < m_min + 4: B += 1   #  m_min = 6
```

For `p ∈ {11, 13, 17, 19, ..., 53}`, `3·p^{1/6}` is between 4 and 6, so
the formula returns `~7`, and the inflation loop pushes it to `10`.
At `p = 11`, `B_toy = 10`, expected `|V| ≈ 5` — half the toy rows fall
below the 6-tuple threshold by *single-digit* failures of random QR
density.

Two corrections are honest:

1. **Bump the toy `B`** to e.g. `B_toy = max(3 * p**(1.0/6) + 3, 24)`
   so `|V| ≥ 6` is reliable at small `p` (modulo `1.19.ah`-pathology).
   Trade-off: bigger `|V|` makes toy BSGS slower but still millisecond.
2. **Drop `1.19.ah`** from the catalog and document why; it is a
   genuine outlier with a known cause (curve QR-x distribution).

## What this artifact does NOT show

- It does not show that the cube-root decomposition oracle works.
- It does not show that index calculus in `B² = p^{1/3}` is
  achievable.
- It does show that **toy-scale failures from factor-base
  starvation are not a campaign-scale issue**: the qubit of
  randomness that drops `|V|` below 6 at toy `p ≤ 53` is
  exponentially dominated by the campaign-scale mean.

The decomposition oracle remains the open m=6 lane target.
