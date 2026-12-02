# Special Legendre parameters in the G4 Q representation (2026-12-02)

**Kind.** native counts at two primes; no solver. **Instrument.** `--q` in
`examples/semaev_full_counts.rs`, now with a Tonelli–Shanks square root so that primes
`p ≡ 1 (mod 4)` work (the previous `--q` asserted `p ≡ 3 (mod 4)`).

## Question

The FHJRV Q row is 3 / 6 / 32 / 396 for a generic Legendre parameter λ. The Q coefficients
are polynomials in the curve parameter, so special λ can kill coefficients. Which λ, and how
much?

## Result

At p = 10,009 (λ and 1−λ are squares in every row; p = 10,169 repeats the λ = −1 row):

| model | j | n = 3 | n = 4 | n = 5 | n = 6 |
|:--|--:|--:|--:|--:|--:|
| generic (λ = 2, 4) | 1728 / generic | 3 | 6 | 32 | 396 |
| λ = 1/2 | 1728 | — | 6 | 32 | — |
| **λ = −1** | 1728 | 3 | **4** | **29** | **184** |
| **λ = i** | 128 | — | 6 | **29** | **386** |
| λ = −i | 128 | — | 6 | **29** | — |

At p = 10,169, λ = −1 gives 3 / 4 / 29 / **184** again, and the n = 6 support is **identical
monomial for monomial** at the two primes. All e-collocation checks pass.

The n = 6 drop is the large one: **184 terms instead of 396** (−53.5 %), and the support is a
strict subset of the generic support (212 monomials vanish; no new monomials appear). The drop
is not a degree truncation: the 212 dropped monomials span w-degrees 0–7 and σ-weights 0–30,
and the top weight 48 survives. One coordinate does cap: the **σ_3 exponent is ≤ 2** at λ = −1
(generic: ≤ 4); the other per-coordinate maxima are unchanged.

Dropped monomials relative to the generic support, in the ordering
`(σ_1..σ_{n−2}, w_0, w_1)`:

- λ = −1, n = 4: `w_1`, `σ_1` — exactly the two coefficients proportional to `t⁴ + 1` in the
  printed Q_4 formula.
- λ = −1, n = 5: `w_0w_1`, `σ_3`, `σ_1w_0w_1`.
- λ = −1, n = 6: 212 of 396, across all w-degrees.
- λ = i, n = 5: `1`, `w_0`, `w_1` (all terms of w-degree ≤ 1); at n = 6 it drops only
  10 of 396 (386 terms), so the large n = 6 collapse is specific to λ = −1.

## Reading

- The paper's generic count is not the minimum over the model: at n = 6 the λ = −1 model has
  **184 terms instead of 396**.
- λ = 2 and λ = 1/2 are the **same j = 1728 curve** as λ = −1 (the anharmonic orbit is
  {−1, 2, 1/2}) but give the generic 6 / 32 / 396. The sparsity is therefore a **model
  choice**, not a j-class law. For a j = 1728 curve, the model `y² = x³ − x` (λ = −1) is the
  sparse one.
- This matters for the FHJRV odd-characteristic experiment, which uses the 6th symmetrized
  polynomial over F_{q⁵}: a j = 1728 curve in the λ = −1 model has 184 terms instead of 396.
- For context, FHJRV's P_{φ,6} has 4,125 terms (their Table 2, not recomputed natively here);
  184 is 22.4× fewer.
- No solver-cost claim follows. The gain is in the polynomial support and degree; whether it
  lowers a Gröbner/F4 degree of regularity is the open cost experiment.

## Reproduction

```text
target/debug/examples/semaev_full_counts --p 10009 --q 4 --lam 10008
target/debug/examples/semaev_full_counts --p 10009 --q 5 --lam 10008
target/debug/examples/semaev_full_counts --p 10009 --q 6 --lam 10008 --json q_lam-1_n6.json
target/debug/examples/semaev_full_counts --p 10169 --q 6 --lam 10168 --json q_lam-1_p10169_n6.json
target/debug/examples/semaev_full_counts --p 10009 --q 6 --lam 2     --json q_lam2_n6.json
```

The n = 6 solve is ~2.5 min per cell when the example is compiled with `-C opt-level=3`
(a plain debug example is several times slower). The weighted basis is the same as the Q row:
`wt(σ_i) = 2i`, `wt(w_0) = wt(w_1) = n`, bound `n·2^{n−3}` (7,146 candidates at n = 6).

## Files

`records/*.json` are `q-counts/v1` cells (p, n, λ, t, terms, candidates, bound, ok, support,
terms_list). The λ = −1 n = 3..5 cells are at both primes; the generic controls are λ = 2 and
λ = 1/2; λ = i is the second special model.
