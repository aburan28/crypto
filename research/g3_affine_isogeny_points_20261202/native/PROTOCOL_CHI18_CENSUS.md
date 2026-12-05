# Protocol: larger-p twist-only fraction (goal item 3), frozen before census data

Frozen 2026-12-03, before any census row at `p > 47` exists. Standing `[pcc:unverified]`. Public toy
parameters only. Instrument: `native/chi18` (gates G1, G2, G4, G5 already passed on the recorded rows:
`data/chi18_g1.json`, count-check log). G3 (independent replay) runs in parallel by a validator agent.

## Question

For prime-order genus-3 hyperelliptic Jacobians over `F_p` with odd model `y^2 = f(x)` (`f` monic irreducible
septic), what fraction of the two Frobenius-stable affine-type `(2,2,2)` codomains is a plane-quartic Jacobian over
`F_p` (label `+1`), a twist (`-1`), or degenerate (`S_L = 0`), and what fraction of curves has at least one
usable kernel, at `p` above the earlier `p <= 47`? Earlier result: `r = 803/1556 = 0.516 [0.491, 0.541]`; at least
one usable kernel on `606/800 = 0.758 [0.727, 0.786]`.

## Design

- Label `s = kappa_p * chi_p(f(t)) * chi_p(S_L)` with `kappa_p = chi_p(-1)`. **The value `kappa_p = chi_p(-1)` is
  an extrapolation.** It was fitted after the fact on 8 primes (17 to 47) by the earlier study's Smith pair-type
  control and was not derived. It is untested at `p > 47` because the Smith solver is not ported. The census therefore
  reports the label under `kappa = chi_p(-1)` and under `kappa = +1` (all labels flipped for `p = 3 mod 4`), and any
  claim is limited to the `kappa`-independent quantities below.
- `kappa`-independent quantities: the degenerate fraction; for each curve whether its two kernels get equal or
  different labels (the agreement fraction); and the fraction of curves with at least one usable kernel only if the
  conclusion is the same under both `kappa` conventions.
- Primes: 53, 59, 61, 67, 71, 73, 79, 83, 89, 97. Curves: 100 prime-order curves per prime (the earlier census had
  100 per prime), drawn from random monic irreducible septics with `f(0) != 0`; one random `t` per curve, both stable
  kernels, `sigma` = first permutation in lexicographic order, formula `f_001000.json`.
- Seeds (frozen): main panel `seed = 20261203`; curve stream `SplitMix64(seed + 1000003 * p)`; tower and `t` stream
  `SplitMix64(seed + 7 * p + curve * 1000000007)`. A/A panel: `seed = 20261204` on `p in {53, 59}`, 50 curves each.
  Logical streams are per prime, so the thread schedule cannot change a result. Every row is retained.
- Gates on every curve: charpoly integral and inside the Weil bounds (hard stop otherwise); `#J` prime; `S_L` lies
  in `F_p` (G2); a second evaluation with new root choices equals the first (G4, recorded as `aa`).

## Decision rule

- The census is valid iff every row passes the gates (no `none` label, every `aa` true).
- Report per prime and pooled: Jacobian, twist and degenerate counts and Wilson 95% intervals under both `kappa`
  conventions, and the agreement fraction.
- A/A: the pooled Jacobian fractions of the main and A/A panels at the shared primes must have overlapping Wilson
  intervals; otherwise the instrument is flagged unstable and no fraction is reported as a result.
- "The 75.8% coverage persists" is reported only if the pooled at-least-one-usable fraction's interval overlaps
  `[0.727, 0.786]` under `kappa = chi_p(-1)` AND the `kappa`-independent agreement fraction is consistent with
  independent kernels. Otherwise the result is "not confirmed" with the numbers. No exponent or speed claim.

## Limits

Toy sizes (`p < 100`); `kappa` extrapolated; the earlier labels were cross-checked against point counts of the
explicit quartic model only on 311 kernels at `p <= 47`; one random `t` per curve (the label is independent of `t`
by construction and the earlier run checked this on 5 curves per prime).
