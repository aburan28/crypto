# Special Legendre parameters in the G4 Q representation (2026-12-02)

**Kind.** native counts at two primes; no solver. **Instrument.** `--q` in
`examples/semaev_full_counts.rs`, now with a Tonelli–Shanks square root so that primes
`p ≡ 1 (mod 4)` work (the previous `--q` asserted `p ≡ 3 (mod 4)`); `--phi` uses the same
square root.

## Question

The FHJRV Q row is 3 / 6 / 32 / 396 for a generic Legendre parameter λ. The Q coefficients
are polynomials in the curve parameter, so special λ can kill coefficients. Which λ, and how
much?

## Result

At p = 10,009 (λ and 1−λ are squares in every row; p = 10,169 and 10,177 repeat the λ = −1 row):

| model | j | n = 3 | n = 4 | n = 5 | n = 6 |
|:--|--:|--:|--:|--:|--:|
| generic (λ = 2, 4) | 1728 / generic | 3 | 6 | 32 | 396 |
| λ = 1/2 | 1728 | — | 6 | 32 | — |
| **λ = −1** | 1728 | 3 | **4** | **29** | **184** |
| **λ = i** | 128 | — | 6 | **29** | **386** |
| λ = −i | 128 | — | 6 | **29** | — |

At p = 10,169 and p = 10,177, λ = −1 gives 3 / 4 / 29 / **184** again. The n = 6 support is
**identical monomial for monomial in all runs** — three primes and a reversed monomial order
at p = 10,009 — so 184 is not a free-variable or prime artifact. All e-collocation checks pass.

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

## Complete λ census at p = 10,009

There are 2,501 valid Legendre parameters (λ and 1−λ both squares). Scanning all of them:

| n | minimum | models at the minimum | sub-generic models |
|--:|--:|:--|:--|
| 4 | **4** | λ = −1 only | none (2,500 at 6) |
| 5 | **29** | λ = −1, i, −i (3) | λ = 1104, 8912 at 31 (both j = 3052); 2,496 at 32 |

The n = 6 special set is complete too: λ = −1 gives 184, λ = ±i give 386, λ = 1104 and
8912 give 396, and the generic models give 396. So among all 2,501 models, λ = −1 is the
unique n = 4 minimizer and the only n = 6 collapse found; the n = 5 minimum is shared by
three models.

Special-λ sparsity is therefore rare (5 of 2,501 models are below generic at n = 5) and
mostly small. The one large gain is λ = −1 at n = 6. The census is exhaustive at p = 10,009;
the λ = −1 cells are repeated at p = 10,169 and 10,177, with the identical n = 6 support.

## The P row at λ = −1

| n | P generic | P at λ = −1 | Q generic | Q at λ = −1 |
|--:|--:|--:|--:|--:|
| 3 | 5 | 5 | 3 | 3 |
| 4 | 13 | **9** | 6 | **4** |
| 5 | 182 | 182 | 32 | **29** |
| 6 | 4,125 (paper) | not computed | 396 | **184** |

At n = 4 the 9-term P is exactly the printed P_{φ,4} formula with `t⁴ + 1 = 0` (the second
bracket vanishes), and the 4-term Q is the printed Q_4 with the same substitution. At n = 5
the P count is unchanged while Q drops three terms; at n = 6 Q's drop is much larger
(212 terms), with P_6 not computed natively (136,028 collocation candidates).

So the special-λ vanishings are coefficient-factor effects present in both P and Q, but the
large n = 6 Q collapse has no observed P_5 counterpart.

## Shape of the polynomials

The weighted bound is not the total degree. Recorded supports give:

| n | P total degree | Q total degree |
|--:|--:|--:|
| 3 | 2 | 1 |
| 4 | 3 | 2 |
| 5 | 8 | 4 |
| 6 | not computed | **8** |

So Q_6 is a degree-8 polynomial in the six generators `(σ_1..σ_4, w_0, w_1)`, not a
degree-48 one; the 48 is the weighted degree with `wt(w) = 6`. The same holds for the generic
396-term Q_6 and the λ = i 386-term cell.

The Q_6 polynomial is **irreducible** over F_p at λ = −1, λ = 2 and λ = i (Sage `factor()`;
one factor of degree 8 each), so there is no factorization saving. The irreducibility is a
CAS check, not a native count; the native statement is the support and the total degree.

## Does the 184-term Q_6 lower the solver's degree of regularity?

**No, and the reason is an identity, not a measurement gap.** By definition
`Q_{φ,n} = P_{φ,n}/(X_1...X_n)^{2^{n−3}}`. On the factor base the `X_i = a_i` are nonzero,
so `Q_{φ,n}(a) = 0` iff `P_{φ,n}(a) = 0`, and multiplying by `e_n^{2^{n−3}}` recovers
`P_{φ,n}`. The FHJRV system (their Eq. 4) is

```text
P_{φ,n+1}(a_1, ..., a_n, φ(−R)) = 0,   a_i ∈ F_q,
```

and the scalar restriction to `F_q` of the Q form is the same ideal: the two generators
differ by the unit `e_n^{2^{n−3}}` on the torus `a_i ≠ 0`. The degree of regularity is a
property of that ideal, so it cannot change between P and Q.

What changes is the **size of the object being computed and evaluated**:

| quantity | generic Q_6 | λ = −1 Q_6 | P_6 |
|:--|--:|--:|--:|
| terms | 396 | **184** | 4,125 (FHJRV) |
| total degree in its own generators | 8 | 8 | — |
| degree after substituting the factor base (a_i) | 16 | 16 | 16 |
| weighted degree | 48 | 48 | — |

The 184-term Q_6 is a 22.4× more compact encoding of the same equation; the solver's
degree of regularity is unchanged because the solver works with `P_6 = Q_6·e_6^8`.

A solver-side gain would require solving **in the invariant coordinates** `(σ_1..σ_4, w_0, w_1)`
and adding the factor-base splitting condition (`a_i ∈ F_q`) as equations. That is a
different system from the paper's Eq. (4): the invariants determine the `a_i` only up to
the roots of a degree-6 polynomial, and the splitting condition is not a low-degree
polynomial in `(σ,w)`. No sparsity or DRL claim follows without building and measuring
that system; it is not implemented here.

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

`scan_n4_p10009.tsv` and `scan_n5_p10009.tsv` are the exhaustive `(λ, terms)` scans;
`records/p_lam-1_*.json` are the P-row cells; `records/p_generic_n{3,4,5}.json` carry the generic P supports; `records/*.json` are `q-counts/v1` cells (p, n, λ, t, terms, candidates, bound, ok, support,
terms_list). The λ = −1 n = 3..5 cells are at both primes; the generic controls are λ = 2 and
λ = 1/2; λ = i is the second special model.
