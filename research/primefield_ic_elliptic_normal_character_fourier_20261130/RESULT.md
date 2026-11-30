# All-coset character-Fourier locator result

Protocol: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-FOURIER-010`

Decision: `CHARACTER_FOURIER_DENSE_STOP`

Source and Lean freeze: `9992d39030`

## Construction

Every exact four-point witness is assigned to the cyclic bucket given by the
sum of its four root exponents. To remove unequal bucket-size effects, the
measured integer signal is

```text
M * witness_count(c) - W * signed_point_capacity(c),
```

where `M` is total signed-point capacity and `W` is the target's exact witness
count. The signal sums to zero, so its largest possible cyclic circulant rank
is `n-1`. That exact rational rank is also the number of nonzero complex
Fourier coefficients.

The native exponent labeling was compared with 32 frozen, unique, non-affine
permutations at each `n`. Those controls retain the same factor base, target,
witness set, total capacity, and witness count. An alternating character (or
the constant character at odd `n=5`) supplies an exact rank-one positive
control.

## Exact result

Both 22,896-byte outputs have SHA-256
`ae225649a2d859ede3b2397b250fe9453a15cdf90bc35bb253511f3371204940`.

| panel | p | n | arm | witnesses / capacity | native rank | maximum | control q10 |
|:---|---:|---:|:---|---:|---:|---:|---:|
| legacy | 31 | 5 | fresh | 3 / 80 | 4 | 4 | 4 |
| legacy | 31 | 5 | planted | 4 / 80 | 4 | 4 | 4 |
| legacy | 31 | 10 | fresh | 41 / 2,016 | 9 | 9 | 9 |
| legacy | 31 | 10 | planted | 55 / 2,016 | 9 | 9 | 9 |
| legacy | 61 | 5 | fresh | 0 / 80 | 0 | 4 | 0 |
| legacy | 61 | 5 | planted | 3 / 80 | 4 | 4 | 4 |
| legacy | 61 | 10 | fresh | 45 / 3,360 | 9 | 9 | 9 |
| legacy | 61 | 10 | planted | 45 / 3,360 | 9 | 9 | 9 |
| legacy | 101 | 5 | fresh | 0 / 80 | 0 | 4 | 0 |
| legacy | 101 | 5 | planted | 1 / 80 | 4 | 4 | 4 |
| legacy | 101 | 10 | fresh | 26 / 3,360 | 9 | 9 | 9 |
| legacy | 101 | 10 | planted | 32 / 3,360 | 9 | 9 | 9 |
| OOS | 41 | 20 | fresh | 6 / 240 | 19 | 19 | 19 |
| OOS | 41 | 20 | planted | 6 / 240 | 19 | 19 | 19 |
| OOS | 41 | 40 | fresh | 820 / 29,120 | 39 | 39 | 39 |
| OOS | 41 | 40 | planted | 820 / 29,120 | 39 | 39 | 39 |
| OOS | 181 | 20 | fresh | 105 / 21,840 | 19 | 19 | 19 |
| OOS | 181 | 20 | planted | 108 / 21,840 | 19 | 19 | 19 |
| OOS | 241 | 20 | fresh | 17 / 5,280 | 19 | 19 | 19 |
| OOS | 241 | 20 | planted | 25 / 5,280 | 19 | 19 | 19 |
| OOS | 241 | 40 | fresh | 112 / 25,480 | 39 | 39 | 39 |
| OOS | 241 | 40 | planted | 116 / 25,480 | 39 | 39 | 39 |

The two zero-witness legacy cells have the required zero residual and were
excluded by the frozen rule. Every other cell—20/20—has maximum possible
native support. In the OOS decision panel, all 10 native spectra are maximum,
the median normalized rank is exactly one, and the native rank is below the
control tenth percentile in 0/10 cells.

Of 320 OOS permutation-control spectra, 316 are maximum. The four lower
controls occur only at `p=41,n=20`: the fresh cell has ranks 16 once and 18
twice, and the planted cell has rank 18 once. Their fourth order statistic and
median remain 19. Across all eligible cells, 636/640 controls are maximum.
All 22 positive controls have rank one.

## Independent verification and Lean proof

The producer uses a pair table and a custom rational polynomial-gcd rank. The
separate verifier instead enumerates all distinct-abscissa four-point choices,
replays the elliptic group law, and uses SymPy's exact polynomial gcd. It
reconstructed 2,390 witnesses and all 22 cells. Its 199-byte receipt has
SHA-256 `228fac4b20f0907c382b5314f0cea6c1072efca6af80fff9f40cf9497884fad1`
and rejects all eight frozen mutations. [pcc:unverified]

Lean 4.34.1 with Mathlib `d13f23b...` checks bucket mass, the generic
bucket/character-transform identity, and zero total mass of the centered
residual. Its axiom report contains `propext`, `Classical.choice`, and
`Quot.sound`, and no `sorryAx`. These are bookkeeping theorems, not proofs of
the measured ranks. [pcc:unverified]

## Interpretation and scope

The exact native signal is not character-sparse on this panel: after removing
the forced DC component and exact capacity imbalance, every nontrivial native
frequency survives in every eligible cell. The matched label permutations are
similarly dense. This fails the necessary compression gate for reconstructing
the complete product-coset signal from a small set of ordinary character
moments. [pcc:unverified]

The experiment first enumerates exact witnesses and then measures their
spectrum. It does not provide a subenumerative moment oracle, and full support
does not lower-bound nonlinear locators, different coordinates, or other
algebraic representations. It establishes no complete descent, scalar
recovery, generic-prime-field algorithm, or subexponential runtime.

## Sources checked

- Frozen Protocols 003, 004, 005, 009, and 010 in this repository.
- Semaev, [ePrint 2004/031](https://eprint.iacr.org/2004/031).
- Faugere--Gaudry--Huot--Renault,
  [*Using Symmetries in the Index Calculus for Elliptic Curves Discrete Logarithm*](https://doi.org/10.1007/s00145-013-9158-5).
- Faugere--Huot--Joux--Renault--Vitse,
  [*Symmetrized Summation Polynomials*](https://www.iacr.org/archive/eurocrypt2014/84410158/84410158.pdf).

The research KB executable was unavailable. Exact fallback searches found no
prior all-product-coset witness transform; that absence is not a novelty claim.
