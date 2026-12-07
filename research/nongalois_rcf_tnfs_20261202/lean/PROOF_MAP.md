# Proof map: `SplitPrimeNotInert`

Lean project `research/nongalois_rcf_tnfs_20261202/lean/`, module `SplitPrimeNotInert.lean`.
Toolchain `leanprover/lean4:v4.34.1` and Mathlib `d13f23b723b8a846827a245b89c10fc7d3f11612`,
the same pins as `research/g3_affine_isogeny_points_20261202/lean/`. Gate receipt: `RECEIPT.md`.
Standing: kernel-checked here. The pcc standing is in the claim cited by `README.md`.

## Source statement

README "Why it fails" (gate G2 of `PROTOCOL.md`): every ray class field of K = Q(√−3)
contains K. Both primes are ≡ 1 (mod 3), so p splits in K, and no field containing K is
inert at p. Such a field therefore cannot be a TNFS base field.

## Lean-instance-gate fields

1. **Structure above.** Mathlib `NumberField L`, its ring of integers `𝓞 L`
   (`NumberField.RingOfIntegers`), the ideal `Ideal.span {(p : 𝓞 L)}` and `Ideal.IsPrime`.
   "p is inert in L" means exactly `(Ideal.span {(p : 𝓞 L)}).IsPrime`. Also `(ZMod p)ˣ`
   as a finite group.
2. **Theorems used as stated.**
   - `exists_prime_orderOf_dvd_card` (Cauchy), `ZMod.card_units_eq_totient`, `Nat.totient_prime`.
   - `Ideal.IsPrime.mem_or_mem`, `Ideal.mem_span_singleton'`.
   - `minpoly.eq_of_irreducible_of_monic`, `minpoly.isIntegrallyClosed_eq_field_fractions'`
     (ℤ is integrally closed, so the ℚ-minimal polynomial of an algebraic integer has
     integer coefficients).
   - `Polynomial.irreducible_of_degree_le_three_of_not_isRoot`, `NumberField.RingOfIntegers.isIntegral_coe`.
   No Mathlib theorem says "a prime split in a subfield is not inert". That law is the task,
   stated generically: `not_isPrime_span`.
3. **The object as an instance.** L is any number field with `ω : 𝓞 L` and `ω² + ω + 1 = 0`.
   Every field containing Q(√−3) qualifies, so H_39 and every ray class field of Q(√−3) do.
   The BN254 and BLS12-381 primes are instances of `p % 3 = 1`.
4. **Assembly probe.** `not_isPrime_span_of_mod_three` is `not_isPrime_span` applied to
   `exists_root_of_mod_three`. `bn254_not_inert` and `bls12381_not_inert` are that endpoint at
   `pBN254_mod_three` and `pBLS12381_mod_three`. Sanity probes (scratch, not in the module):
   `(2 : ZMod 7)^2 + 2 + 1 = 0` and `¬ ∃ a : ZMod 5, a^2 + a + 1 = 0` both by `decide`, so the
   root hypothesis holds for p = 7 and fails for p = 5. It is a real restriction.
5. **Missing components.** `dvd_two_mul_add_one` (the integrality step) and
   `not_isPrime_span` (the law). Both are generic, and neither re-derives a Mathlib bound.
6. **Inheritance table.** Every operation (ideal membership, primality, minimal polynomial,
   integrality, `ZMod` arithmetic) is Mathlib's, used through the lemmas in field 2.
   Nothing is redefined.

## Proof chain (`not_isPrime_span`)

1. Assume (p) is prime in 𝓞_L. Take a root a of X²+X+1 in ZMod p and set c = a.val, so p ∣ c²+c+1.
2. (ω − c)(ω − (−1−c)) = (ω²+ω+1) − (c²+c+1) = −p·k ∈ (p).
3. Because (p) is prime, ω − d ∈ (p) for d = c or d = −1−c. Both satisfy p ∣ d²+d+1.
4. `dvd_two_mul_add_one`: write ω = d + p·s with s ∈ 𝓞_L. In L, x = s is a root of the monic
   q = X² + ((2d+1)/p)X + (d²+d+1)/p². q is irreducible: a rational root r would make
   t = d + p·r a rational root of t²+t+1, which is impossible. So minpoly_ℚ x = q. Since x is
   integral over ℤ, the coefficient (2d+1)/p is an integer, i.e. p ∣ 2d+1.
5. Then (2d+1)² − 4(d²+d+1) = −3 gives p ∣ 3, so p = 3. This contradicts p ≠ 3.

## Statement table

| statement | kind | owner | quantified over | hypotheses |
|:--|:--|:--|:--|:--|
| `exists_root_of_mod_three` | law | study (upstream candidate) | prime `p` | `p % 3 = 1` |
| `no_rat_root` | law | study | `t : ℚ` | none |
| `dvd_two_mul_add_one` | law | study (upstream candidate) | number field `L`, `ω s : 𝓞 L`, prime `p`, `d : ℤ` | `ω²+ω+1 = 0`, `ω − d = s·p` |
| `not_isPrime_span` | law | study (upstream candidate) | number field `L`, `ω`, prime `p` | `ω²+ω+1 = 0`, `p ≠ 3`, root of X²+X+1 in ZMod p |
| `not_isPrime_span_of_mod_three` | endpoint | study | `L`, `ω`, prime `p` | `p % 3 = 1` |
| `pBN254_mod_three`, `pBLS12381_mod_three` | instance obligation | study | none | none (`norm_num`) |
| `bn254_not_inert`, `bls12381_not_inert` | endpoint | study | `L`, `ω` | `Fact p.Prime` (input) |

Upstream candidates for crypto-lean: `exists_root_of_mod_three` and `not_isPrime_span`. The
latter could be generalized to any prime split in a subfield, which would be the
decomposition-group statement.

## Fidelity table (formal vs claim)

| Claim as written | Lean theorem | Weaker or different in Lean | Receipt |
|:--|:--|:--|:--|
| A prime p ≡ 1 (mod 3), p ≠ 3, is inert in no field containing Q(√−3) | `not_isPrime_span_of_mod_three` | "contains Q(√−3)" is stated as "𝓞_L has a root ω of X²+X+1" (equivalent: ω = (−1+√−3)/2). Stronger than the README: L is any number field, not only ray class fields | `RECEIPT.md` |
| Same for the BN254 and BLS12-381 primes | `bn254_not_inert`, `bls12381_not_inert` | **Primality is a hypothesis** (`Fact pX.Prime`), proved outside Lean (`research/bn254_alt_bn128_20261202/`, Brillhart–Lehmer–Selfridge; BPSW). The residues mod 3 are proved in Lean (`norm_num`) | `RECEIPT.md` |
| Hence no such field is an admissible TNFS base field (h irreducible mod p) | not formalized | The bridge "h irreducible mod p ⇒ p inert in Q[t]/h" (Dedekind–Kummer when p does not divide the index of ℤ[α]) is **not** in Lean. The contrapositive direction used is classical. G2's per-field mod-p factorizations stay PARI/GP outputs (`gp/admissible.out`) | none |
| The 7 subfields of H_39's closure that omit K also fail | not formalized | Outside this theorem, which only covers fields containing K. Those cases rest on `gp/admissible.out` | none |
