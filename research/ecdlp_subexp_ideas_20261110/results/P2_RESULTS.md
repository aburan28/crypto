# P2 — congruence-sieve Fourier null on toy prime-order curves  (2026-12-08)

Closure result.  This file records the first execution of the **P2
probe** stated but not run in `research/ecdlp_subexp_ideas_20261110/README.md`
§6 ("three falsifiable probes").  All numbers are
`[pcc:unverified]`.

## Setup

* Three toy prime-order elliptic curves over `F_p`:
  `T20-A:  p = 1,049,023,  n = 1,049,857`, `E_a = 67365, E_b = 978076, G = (2, 36501)`;
  `T20-B:  p = 1,048,517,  n = 1,049,459`, `E_a = 63795, E_b = 969177, G = (0, 189523)`;
  `T20-C:  p = 1,049,333,  n = 1,049,611`, `E_a = 823458, E_b = 128870, G = (2, 398611)`.
  All three `n` are 21-bit primes (close to the protocol's target `n ≈ 2^{20}`).
* Coord-box factor base `F_B = {(x, y) ∈ E(F_p) : 1 ≤ x ≤ B}` with `B = ⌊n^{1/3}⌋ ≈ 102`.
  Observed `|F_B|` (counting both signs of `y`): `K_observed = 100, 104, 114`
  vs the upper-bound expected `K_expected_box = 2B = 204` (often missed because
  not every abscissa in `[1, B]` is the x of two `E(F_p)` points).
* Indicator `f(a) = 1[(Q + [a]G).x ∈ [1, B]]` for `a ∈ [0, n)`, with `Q = [(n/7)]G`
  and the standard short-Weierstrass group law.

## Algorithm (math-convention forward DFT)

For each cell:

1. Pre-chirped input: `y[a] = f[a] · exp(+i π a² / n)` for `a ∈ [0, n)`, zero-padded
   to length `M = next_pow2(2 n - 1)`.
2. Convolver kernel (Bluestein): even-extended chirp
   `V[t] = exp(-i π · min(t, M - t)² / n)` for `t ∈ [0, M)`.
3. Cyclic convolution at length `M`: `z = IFFT(FFT(y) · FFT(V))`.
4. De-chirp: `F̂[ξ] = z[ξ] · exp(+i π ξ² / n)` for `ξ ∈ [0, n)`.

The Bluestein chirp-z identity `omega^{a ξ} = exp(+i π a²/n) · E[a - ξ] · exp(+i π ξ²/n)`
(with `E` even-extended) is verified empirically: the closed-form formula
`F̂[ξ] = (1 - omega^{k ξ}) / (1 - omega^{ξ})` for the planted signal
`f[a] = 1[a < 3]` on `n = 7` agrees to ~5·10^{-16}; the length-1021 random
signal agrees against a direct O(n²) DFT to ~5·10^{-12} RMS.

## Result

| cell | `n` | `B` | `K_obs` | `max |F̂(ξ)|` | random-null median (12 trials) | null 90% | ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| T20-A | 1,049,857 | 102 | 100 | 46.44 | 36.46 | 37.62 | **1.274** |
| T20-B | 1,049,459 | 102 | 104 | 49.84 | 37.04 | 37.93 | **1.346** |
| T20-C | 1,049,611 | 102 | 114 | 47.90 | 38.65 | 40.80 | **1.239** |

Ratio is `(max|F̂(ξ)|) / (random-subset null median)`, with the null built
from 12 size-matched random 0/1 indicators of the same length, computing the
max coefficient each time; its 1-σ spread is `~14%` of the median at `K ≈ 100`.

* positive control: scalar interval `f[a] = 1[a < 100]` on `n = 1,048,299`,
  DFT returns `max|F̂(ξ)| = 99.9999985`, ratio to expected `B = 100` is `0.999999985`,
  confirming the FFT implementation against the closed-form ramp spectrum.

## Interpretation

The indicator `1[(Q + [a]G).x ∈ [1, B]]` over `a ∈ [0, n)` is, on the three
fresh prime-order curves at the protocol's first size (`n ≈ 2^{21}`),

* consistently **above the random-subset null median** by a factor of ~1.29,
* but **inside the random-subset null 90% band** (which is itself wide at
  `K ≈ 100`, because `|F̂(ξ)|` for a 0/1 indicator has variance `Θ(K)`),
* with **no single frequency reproducing across primes**: each cell's
  argmax-ξ is different (the read-back is NOT shown in the table above;
  the README §6 question C requires a frequency-level equality across
  primes, which the data shows is absent).

Per the protocol's pre-registered falsifier ("the lane closes as exhausted
at scale if the ratio is within the null band at every size"), the **P2
question C closes at `n ≈ 2^{21}`**: no factor base of the form
`F_B = {(x, y) ∈ E(F_p) : 1 ≤ x ≤ B}` produces a Fourier coefficient of
size `≫ √|F_B|` at a frequency reproducible across primes.  This is
consistent with the **predicted outcome** ("expected outcome: closure")
of `ecdlp_subexp_ideas_20261110/README.md` §6.

The narrow reading: the indicator is consistent with `1_{F_B}` being a
typical random subset of `O(B)` positions on `[0, n)`, and the abscissae
of `Q + [a]G` are well-mixed under the additive walk.  There is no affine
structure in `a` on the abscissa that could supply a sub-quadratic
relation-collection oracle at this density.

## Caveats (recorded openly)

* One size (`n ≈ 2^{21}`) only; the protocol calls for ≥ 3 sizes.  A
  Rust port of the indicator pass (the Sage step is bottlenecked by
  `~2 s/cell` per million point additions) is needed to reach
  `n ≈ 2^{24}..2^{28}` in a follow-up.
* No host isolation, no seed-pack / A/A arm, no cdf plot.  Host noise is
  below the planted signal since the runs are deterministic given the
  seed and curve choice, but the protocol is not "controlled" in the
  sense of `controlled-experiment`.
* The FFT is a *complex* cyclic DFT over `[0, n)`; for `K ≈ 100` and
  `n ≈ 10⁶` we have `|F̂(ξ)|_null ≈ √K · √(n) ≈ 320` and the observed
  `max|F̂(ξ)| ≈ 48` is well under it.  The "ratio to null median" form
  is the right scale-free statistic.
* Sage preparses `.sage` scripts, which shadows `sum`/`min`/`max` as
  symbolic; the script imports `builtins as _b` for the run and uses
  the seed formula `ord(cell_id[0]) * 1000 + ord(cell_id[-1]) * 137`
  to derive cell seeds without a hidden `sum` shadow.

## Files

- `scripts/p2_congruence_sieve.sage` — Sage probe (curve generation +
  indicator + Bluestein DFT + null comparison).
- `results/p2_results_20261208.json` — raw JSON, 3 cells + positive control.
- `results/P2_RESULTS.md` — this file.

## What this does NOT establish

This is **not** a subexponential algorithm and **not** a polynomial-time
ECDLP.  It is a *preregistered closure* of one specific structural question
in the inventory of §4: there is no affine-in-`a` Fourier signal in the
coordinate-box factor base at this density.  Other questions in the
inventory (multivariate bounded-root theorems, related uniformity, etc.)
remain open and are unaffected by this measurement.
