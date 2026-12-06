# Per-scale (prefix-cube) fibre excess — the dyadic-martingale premise verified

Date: 2026-12-05. HNC_ROADMAP §3 route 2, item (b) of the session plan
(NEXT.md). Same directory as the nocon verification.

## The measurement (`prefix_scale.py`, `prefix_scale.json`; 1000 rows)

Prefix cubes at every dyadic scale k (top k bits of both x and y frozen,
m = b−k free bits per operand, dimension d = 2m), exact enumeration for
d ≤ 22 and 20k-sample Monte-Carlo above; the low ℓ z-bits of (xy mod p);
6–20 random (A, B) prefixes per cell; b ∈ {12, 16, 20, 24, 28, 31},
ℓ ∈ {1, 2, 4, 8}, both prefix-parity families.

## Results (balanced regime d − ℓ ≥ b/2 — the refined lemma's regime)

| ℓ | mean excess | max excess | (pooled over b ≤ 31, 160–196 rows) |
|---|---|---|---|
| 1 | 0.018 | 0.170 | noise level |
| 2 | 0.040 | 0.833 | noise level (b = 12 small-size effect) |
| 4 | 0.096 | 0.539 | noise level |
| 8 | 0.500 | 1.547 | the max-over-2^8-patterns selection floor |

Per b at ℓ = 1: max excess 0.170 (b=12) declining monotonically to
0.030 (b=31) — **flat/noise in b, shrinking with b**, the same law lead
C measured on general random subcubes. At ℓ = 8 the max 1.547 occurs at
b=12 (small-size); at b ≥ 20 the max is ≤ 0.65.

## Outside the balanced regime (d − ℓ < b/2)

Excess jumps to 1.0–3.6 (full concentration at small d, e.g. d=2, ℓ=2:
e = 1.585) — **exactly the trivial-reasons regime the refined lemma
excludes** (a d-dimensional cube has patterns with e ≥ ℓ − d; the
restriction d − ℓ ≥ b/2 is necessary, as lead C's §1 established).

## An honest negative, corrected by the data

The script flagged prefix cubes with A or B even as "degenerate" (the D2
parity mechanism) — **the data refutes this**: in the balanced regime
the even and oddAB families are indistinguishable (means 0.151 vs
0.145; the difference is noise). The reason is structural: in a PREFIX
cube the LOW operand bits are free (only the top bits are frozen), so
the D2 parity mechanism (which freezes low bits) does not apply. The
prefix family has no parity degeneracy — the degenerate prefix cubes
would instead freeze low bits, which is the D2 family proper, already
dispatched in Lean (`D2Dispatch.lean`).

## Verdict for the martingale route

The per-scale uniformity premise holds: at every dyadic scale, in the
balanced regime, the prefix-cube fibre excess is noise-level and flat in
b — the empirical basis for the route-2 lemma chain
(per-scale approximate injectivity ⟹ Lipschitz ⟹ Azuma ⟹ (★)) is now
measured on the natural family for that route. What remains is the
proof: the per-scale approximate-injectivity statement itself.

## Reproduction

    python3 research/no_concentration_20261204/prefix_scale.py  # ~2 min
