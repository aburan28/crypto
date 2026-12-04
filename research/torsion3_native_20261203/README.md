# Native 3-torsion (Kummer cube-root) symmetrisation (2026-12-03)

**Kind.** native tool + first cells. **Example.** `examples/torsion3_semaev.rs` (self-contained;
no crate imports). **Scope.** `research/next_leads_20261202/notes/torsion3_scope.md`.

## Construction

`E : y² = x³ + x² + 2a x + a²`, `T = (0,a)` of order 3, `s² = 3`, `i² = −1`,
`ω = (−1 + i s)/2` a primitive cube root, and

```text
φ(P) = (s y + i(x + 3a)) / (−s y + i(x + 3a)).
```

`φ(P+T) = ω φ(P)` — the degree-3 Kummer cube root of the slide family. The group is
`G₃ = (Z/3)^{n−1} ⋊ Sₙ` and its invariant ring is `K[s₁,…,s_{n−1}, eₙ]` with `s_j` elementary in
`X_i³` and `eₙ = ∏X_i` (generator degrees `3, 6, …, 3(n−1), n`).

## Algorithm

Sample decompositions `P₁ + P₂ + P₃ = O` by choosing random `P₁,P₂` and setting
`P₃ = −(P₁+P₂)`; put `a_i = φ(P_i)`. The invariants `s₁ = a₁³+a₂³+a₃³`,
`s₂ = a₁³a₂³+a₁³a₃³+a₂³a₃³`, `e₃ = a₁a₂a₃` evaluate the 50 monomials with
`3α + 6β + 3γ ≤ 18`. The coefficient vector of `P_{φ,3}` is the nullspace of the 90×50
evaluation matrix. The nullspace is 1-dimensional, so the polynomial is recovered up to scale.

## Results

| p | a | equivariance | nullity | P_{φ,3} terms |
|--:|--:|:--|--:|--:|
| 1009 | 1 | 50 ok / 0 bad | 1 | **22** |
| 1009 | 2 | 50 / 0 | 1 | **22** |
| 1009 | 3 | 50 / 0 | 1 | **22** |
| 10009 | 1 | 50 / 0 | 1 | **22** |
| 2147483629 | 1 | 50 / 0 | 1 | **22** |

The large-prime cell uses **p = 2147483629 = 2³¹−18**, not 2³¹−1: p = 2³¹−1 is 3 (mod 4), so
`i = √−1` does not exist in F_p and the slide's φ is not F_p-rational. 2147483629 is the largest
prime below 2³¹ that is 1 (mod 12), so i, √3 and ω all exist and the same construction applies.

At p = 2³¹−1 a **canonical-coset matrix construction** does exist (`examples/torsion3_matrix.rs`):
on `L(O+T+2T)` with basis `{1, 1/x, y/x}`, the τ_T matrix satisfies M³ = I and its ω-eigenvector
gives φ with equivariance 50/0. But that φ has pole divisor `O+T+2T`, while the slide's φ has a
different (Galois-orbit) coset; the two are **not proportional** (at p = 1009 the ratio varies),
so the matrix φ defines a different summation polynomial. The 22-term and 1,300-term results are
the slide φ at p = 2³¹−18.

At n = 3 the count is **coset-independent** in this family: the canonical-coset matrix φ also
gives **22 terms** (nullity 1, held-out 20/20) at p = 1009 and at **p = 2³¹−1**
(`examples/torsion3_matrix_n3.rs`). The n = 4 matrix-φ run at p = 2³¹−1 is in progress; if it
also gives 1,300, the Mersenne prime is covered by the canonical coset.

Support (22 monomials, `(α,β,γ)` for `s₁^α s₂^β e₃^γ`):

```text
(0,0,3) (0,0,4) (0,0,5) (0,0,6)
(0,1,2) (0,1,3) (0,1,4) (0,2,0) (0,2,1) (0,2,2) (0,3,0)
(1,0,2) (1,0,3) (1,0,4) (1,1,1) (1,1,2) (1,2,0)
(2,0,1) (2,0,2) (2,0,3) (2,1,0)
(3,0,0)
```

This is the slide's 22-term `P_{φ,3}` (the scope note records the 22/22 support match in Sage at
the same four cells). The native code reproduces it from the cube-root construction.

## n = 4 at p = 2³¹−18: 1,300 terms, held-out 20/20

`examples/torsion3_n4.rs` extends the construction to four points (invariants `s1,s2,s3,e4`,
weights 3,6,9,4, per-variable degree 27). The weight-bound scan at p = 2147483629 is:

| weight bound | monomials | rank | nullity |
|--:|--:|--:|--:|
| 95 | 8,196 | 8,196 | 0 |
| 99 | 9,543 | 9,543 | 0 |
| **108** | 13,063 | 13,062 | **1** |

The first extraction had a back-substitution bug (forward elimination with `v = row[f]` then a
sum over `k > pc` double-counts the free column `f`); the held-out check caught it at 0/20. With
`v = 0` the corrected run gives **nullity 1, 1,300 terms, held-out 20/20**.

Support: weight range 0–108; maximum exponents `s1^9 s2^4 s3^9 e4^27` (per-variable degree 27);
the full table is `n4_p31_support.tsv` (1,300 rows with the coefficients at p = 2147483629,
a = 1). The n = 3 tool uses a full RREF and was unaffected; its 22-term result stands.

Corrected reruns confirm the count on a second curve and a second prime:

| p | a | terms | held-out |
|--:|--:|--:|:--|
| 2147483629 | 1 | 1,300 | 20/20 |
| 2147483629 | 2 | 1,300 | 20/20 |
| 2147483497 | 1 | 1,300 | 20/20 |

The monomial support is **identical** across all three runs; only the coefficients change with
the curve and the prime.

### Canonical coset at p = 2³¹−1: 1,241 terms

At the exact Mersenne prime the slide φ does not exist (3 mod 4), but the canonical-coset matrix
φ on `L(O+T+2T)` (`examples/torsion3_n4_matrix.rs`) is a valid F_p map. Its n = 4 polynomial:

| bound | monomials | nullity | terms | max weight | held-out |
|--:|--:|--:|--:|--:|:--|
| 81 | 4,677 | **1** | **1,241** | 81 | 20/20 |
| 108 | 13,063 | 136 | (minimal 1,241) | 81 | 20/20 |

So the coset **matters at n = 4**: the slide φ at p = 2³¹−18 gives **1,300 terms, max weight
108**, while the canonical coset gives **1,241 terms, max weight 81**. At n = 3 both cosets give
22 terms, so the coset-independence observed there does not persist to n = 4.

The canonical-coset count is confirmed on a second curve and a second prime:

| p | a | terms | max weight | nullity | held-out |
|--:|--:|--:|--:|--:|:--|
| 2147483647 | 1 | 1,241 | 81 | 1 | 20/20 |
| 2147483647 | 2 | 1,241 | 81 | 1 | 20/20 |
| 2147483587 | 1 | 1,241 | 81 | 1 | 20/20 |

The canonical-coset support is `n4_mersenne_support.tsv` (1,241 rows). Its shape differs from
the slide's too: max exponents `s1^6 s2^9 s3^9 e4^19`, weight 81, 77 distinct weights; the slide
support is `s1^9 s2^4 s3^9 e4^27`, weight 108, 103 distinct weights.

## n = 5 scope: dense and resultant no-go

Full note: `torsion3_n5_scope.md`. The classical Semaev recursion
`P_{m+n} = Res_X(P_{m+1}(...,X), P_{n+1}(...,X))` does **not** apply at m = 3: FHJRV's
`P_8 = Res_X(P_6,P_4)` relies on φ being even, while the Kummer φ satisfies
`φ(−P) = 1/φ(P)` and its fibres are full ⟨T⟩-cosets. The (2,3) split for P_5 is
`Res_X(P_3(X1,X2,X), P_4(X3,X4,X5,X))`; a numeric probe shows the classical resultant has
20/20 zeros on splits `P1+P2=P3+P4` but 1/20 on four-sums, and the reciprocal variant is an
orbit product (degree 81 = 3·27, gcd(Q,Q') 0/11, 58 rational roots), not P_4³.

The n=5 invariant basis is **11,598,909** monomials at weight 405; a dense matrix would be
1.08 PB with a cubic-scaled runtime of ~10⁴ years. Term estimate 77k–1.15M.

**Verdict.** NO-GO dense and NO-GO resultant. GO for one bounded cell: a 2-variable slice
`P_5(X1,X2,a3,a4,a5)` via the product-formula oracle. The full P_5 would need sparse
interpolation in the FHJRV n=8 regime.

### The n = 5 slice, measured

`P_5(X1,X2,2,3,5)` at p = 2147483629, a = 1:

| quantity | value |
|:--|:--|
| bidegree | (81, 81) |
| nonzero coefficients | **2,242** |
| support law | exactly `k ≡ l (mod 3)`; 2,242 = 28²+27²+27², every allowed coefficient nonzero |
| symmetry | `P(X1,X2) = P(X2,X1)` |
| identity `P = oracle·L` on held-out | 0/10 mismatches |
| leading coefficient `L` | bidegree (81,81), 784 terms |
| decomposition zero tests | 2/2 (P(a1)=0, P(a1+1)≠0) |
| univariate slice | degree 81, 82 coefficients, residual 0/201 |

Two normalization corrections came out of the slice: the fibre product over the 81 preimages is
**monic** in `X5`, while `P5` is not, so the oracle returns `P5/L` (rational interpolation, not
direct polynomial interpolation); and the preimages need **GF(p⁶)**, not GF(p³) (over F_p the
fibre cubic factors 1+2, so GF(p³) holds only one of the three preimages). The `k ≡ l (mod 3)`
support is the invariant-ring prediction, so the slice is 100% dense on its allowed support.

Confirmed on a second prime and a second triple:

| run | p | (a3,a4,a5) | bidegree | P terms | L terms | support |
|:--|--:|:--|:--|--:|--:|:--|
| A | 2147483629 | (2,3,5) | (81,81) | 2,242 | 784 | — |
| B | **2147483497** | (2,3,5) | (81,81) | 2,242 | 784 | identical to A |
| C | 2147483629 | **(1,2,3)** | (81,81) | 2,242 | 784 | identical to A |

All three runs have zero `k ≡ l` violations, symmetry true, `P = oracle·L` 0/10, and the
2/2 decomposition zero tests. The second triple includes `a3 = 1`, the 2-torsion fibre, so it
also covers a degenerate preimage branch. The remaining gap is that only the support (not the
coefficients) was compared across primes; no CRT/rational reconstruction was done.

### Canonical-coset slice at p = 2³¹−1

The canonical-coset matrix φ (`canon_setup.sage`) gives the same slice at the exact Mersenne
prime: (2,3,5) and (1,2,3) both **2,242 P terms / 784 L terms**, zero `k ≡ l` violations,
symmetric, held-out 0/10, zero tests 2/2. The canonical φ at p = 2³¹−18 (where the slide φ also
exists) gives 2,242/784 as well.

Across all six runs — slide A/B/C and canonical D/E/F — the sorted support is **identical**
(same md5), while **all 2,242 coefficients differ**. So the n=5 two-variable slice has a
**φ-independent Newton polygon**: the coset changes every coefficient but not the slice term
count. The n=4 coset effect (1,241 vs 1,300, weight 81 vs 108) is a weight-support phenomenon
that a fixed-triple slice cannot see; by the n=4 analogy the full n=5 supports likely differ.

Scripts and coefficient dumps are in this directory (`n5_slice_P_coeffs.json`, 2,242 entries;
`n5_slice_L_coeffs.json`, 784; plus the p2/123 runs).

## Novelty and verdict

- The construction exists only in Vitse's DLP 2014 invited talk; the scoping note's search found
  no extended, journal or arXiv version and no later paper on higher-torsion symmetrisation.
- Degree `3^{n−1}` per variable, against the classical `2^{n−2}`: strictly worse, matching
  Vitse's "no gain except possibly 3-torsion in char. 3". This closes a literature gap and
  provides a working cube-root algorithm; it is **not** an ECDLP cost win.
- n = 4 is the next cell (the scope note counts 13,063 monomials at weight ≤108); not attempted.

## Build

```text
rustc -O examples/torsion3_semaev.rs -o t3 && ./t3 1009 1
cargo run --example torsion3_semaev -- 1009 1
```
