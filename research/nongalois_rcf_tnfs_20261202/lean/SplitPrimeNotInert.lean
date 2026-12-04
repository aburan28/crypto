/-
# A prime that splits in Q(√−3) is inert in no number field containing a cube root of unity

Source: `research/nongalois_rcf_tnfs_20261202/README.md`, section "Why it fails"
(gate G2 of `PROTOCOL.md`): every ray class field of K = Q(√−3) contains K; for
p ≡ 1 (mod 3) the prime p splits in K, so p is not inert in any field containing K,
and no such field can serve as a TNFS base field (h irreducible mod p ⇔ p inert,
when p does not divide the index of Z[α]).

This module states the obstruction generically over Mathlib (`NumberField`,
`NumberField.RingOfIntegers`, `Ideal.IsPrime`). The link "h irreducible mod p ⇒ p
inert" (Dedekind–Kummer) is not formalized here; see `PROOF_MAP.md`.
-/
import Mathlib

open Polynomial NumberField

namespace SplitPrimeNotInert

/-- For a prime `p ≡ 1 (mod 3)`, `X² + X + 1` has a root in `ZMod p`
(an element of order 3 in `(ZMod p)ˣ`, by Cauchy's theorem). -/
theorem exists_root_of_mod_three (p : ℕ) [hp : Fact p.Prime] (h : p % 3 = 1) :
    ∃ a : ZMod p, a ^ 2 + a + 1 = 0 := by
  have h3 : 3 ∣ Fintype.card (ZMod p)ˣ := by
    rw [ZMod.card_units_eq_totient, Nat.totient_prime hp.out]
    omega
  have : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  obtain ⟨g, hg⟩ := exists_prime_orderOf_dvd_card 3 h3
  refine ⟨(g : ZMod p), ?_⟩
  have hg3 : (g : ZMod p) ^ 3 = 1 := by
    rw [← Units.val_pow_eq_pow_val, ← hg, pow_orderOf_eq_one, Units.val_one]
  have hg1 : (g : ZMod p) ≠ 1 := by
    intro h1
    have : g = 1 := Units.ext (by simpa using h1)
    rw [this, orderOf_one] at hg
    norm_num at hg
  have hfac : ((g : ZMod p) - 1) * ((g : ZMod p) ^ 2 + (g : ZMod p) + 1) = 0 := by
    linear_combination hg3
  rcases mul_eq_zero.mp hfac with h0 | h0
  · exact absurd (sub_eq_zero.mp h0) hg1
  · exact h0

/-- `t² + t + 1` has no rational root. -/
theorem no_rat_root (t : ℚ) : t ^ 2 + t + 1 ≠ 0 := by
  intro h
  nlinarith [sq_nonneg (2 * t + 1)]

/-- Key step. If `ω = d + p·s` with `ω² + ω + 1 = 0`, `s` an algebraic integer and
`p ∣ d² + d + 1`, then `p ∣ 2d + 1`. -/
theorem dvd_two_mul_add_one {L : Type*} [Field L] [NumberField L]
    (ω s : 𝓞 L) (hω : ω ^ 2 + ω + 1 = 0) (p : ℕ) (hp : p.Prime)
    (d : ℤ) (hs : ω - (d : 𝓞 L) = s * (p : 𝓞 L)) : (p : ℤ) ∣ 2 * d + 1 := by
  set x : L := (s : L) with hxdef
  have hp0 : (p : ℚ) ≠ 0 := by exact_mod_cast hp.ne_zero
  -- the relation in `L`
  have hωL : ((ω : L)) ^ 2 + (ω : L) + 1 = 0 := by
    have := congrArg (fun y : 𝓞 L => (y : L)) hω
    simpa using this
  have hsL : (ω : L) = (d : L) + x * (p : L) := by
    have := congrArg (fun y : 𝓞 L => (y : L)) hs
    simp only [map_sub, map_intCast, map_mul, map_natCast] at this
    simpa [hxdef] using (sub_eq_iff_eq_add'.mp this)
  -- the monic rational quadratic killing `x`
  set q : ℚ[X] := X ^ 2 + C ((2 * d + 1 : ℚ) / p) * X + C (((d : ℚ) ^ 2 + d + 1) / (p : ℚ) ^ 2)
    with hqdef
  have hqx : aeval x q = 0 := by
    have hpL : (p : L) ≠ 0 := by exact_mod_cast hp.ne_zero
    simp only [hqdef, map_add, map_mul, aeval_X, aeval_C, map_pow, eq_ratCast]
    rw [hsL] at hωL
    push_cast
    field_simp
    linear_combination hωL
  have hqmonic : q.Monic := by
    rw [hqdef]; monicity!
  have hqdeg : q.natDegree = 2 := by
    rw [hqdef]; compute_degree!
  have hqirr : Irreducible q := by
    refine Polynomial.irreducible_of_degree_le_three_of_not_isRoot ?_ ?_
    · rw [Polynomial.natDegree_eq_of_degree_eq_some (Polynomial.degree_eq_natDegree hqmonic.ne_zero)]
      simp [hqdeg]
    · intro r hr
      simp only [hqdef, IsRoot, eval_add, eval_mul, eval_pow, eval_X, eval_C] at hr
      apply no_rat_root ((d : ℚ) + p * r)
      field_simp at hr
      linear_combination hr
  -- `x` is integral over `ℤ`, so its minimal polynomial over `ℚ` has integer coefficients
  have hxint : IsIntegral ℤ x := s.isIntegral_coe
  have hmin : minpoly ℚ x = q := (minpoly.eq_of_irreducible_of_monic hqirr hqx hqmonic).symm
  have hmap := minpoly.isIntegrallyClosed_eq_field_fractions' ℚ hxint
  rw [hmin] at hmap
  have hc1 : q.coeff 1 = (2 * d + 1 : ℚ) / p := by
    rw [hqdef]; simp [coeff_C]
  obtain ⟨m, hm⟩ : ∃ m : ℤ, (m : ℚ) = (2 * d + 1 : ℚ) / p :=
    ⟨(minpoly ℤ x).coeff 1, by rw [← hc1, hmap, coeff_map, eq_intCast]⟩
  refine ⟨m, ?_⟩
  have : ((2 * d + 1 : ℤ) : ℚ) = ((p * m : ℤ) : ℚ) := by
    push_cast; rw [hm]; field_simp
  exact_mod_cast this

/-- **Main theorem.** Let `L` be a number field containing a root `ω` of `X² + X + 1`
(equivalently `Q(√−3) ⊆ L`), and `p ≠ 3` a prime for which `X² + X + 1` has a root
mod `p`. Then `p` is not inert in `L`: the ideal `p·𝓞_L` is not prime. -/
theorem not_isPrime_span {L : Type*} [Field L] [NumberField L]
    (ω : 𝓞 L) (hω : ω ^ 2 + ω + 1 = 0) (p : ℕ) [hp : Fact p.Prime] (hp3 : p ≠ 3)
    (hroot : ∃ a : ZMod p, a ^ 2 + a + 1 = 0) :
    ¬ (Ideal.span {(p : 𝓞 L)}).IsPrime := by
  intro hP
  obtain ⟨a, ha⟩ := hroot
  set c : ℤ := (a.val : ℤ)
  have hc : (p : ℤ) ∣ c ^ 2 + c + 1 := by
    rw [← ZMod.intCast_zmod_eq_zero_iff_dvd]
    push_cast [c, ZMod.natCast_val, ZMod.cast_id', id]
    exact ha
  obtain ⟨k, hk⟩ := hc
  -- (ω - c)(ω - (-1 - c)) = -(c² + c + 1) = -p·k ∈ (p)
  have hprod : (ω - (c : 𝓞 L)) * (ω - ((-1 - c : ℤ) : 𝓞 L)) ∈ Ideal.span {(p : 𝓞 L)} := by
    rw [Ideal.mem_span_singleton']
    refine ⟨-(k : 𝓞 L), ?_⟩
    have hk' : ((c ^ 2 + c + 1 : ℤ) : 𝓞 L) = ((p * k : ℤ) : 𝓞 L) := by rw [hk]
    push_cast at hk' ⊢
    linear_combination hk' - hω
  -- p ∤ 2d + 1 for any d with p ∣ d² + d + 1 (else p ∣ 3)
  have hno : ∀ d : ℤ, (p : ℤ) ∣ d ^ 2 + d + 1 → ¬ (p : ℤ) ∣ 2 * d + 1 := by
    intro d hd h2
    have h3 : (p : ℤ) ∣ 3 := by
      have := dvd_sub (dvd_mul_of_dvd_left h2 (2 * d + 1)) (dvd_mul_of_dvd_right hd 4)
      have e : (2 * d + 1) * (2 * d + 1) - 4 * (d ^ 2 + d + 1) = -3 := by ring
      rw [e] at this
      exact (dvd_neg).mp this
    have : p ∣ 3 := by exact_mod_cast h3
    exact hp3 ((Nat.prime_dvd_prime_iff_eq hp.out Nat.prime_three).mp this)
  rcases hP.mem_or_mem hprod with h1 | h1
  · obtain ⟨s, hs⟩ := Ideal.mem_span_singleton'.mp h1
    exact hno c ⟨k, hk⟩ (dvd_two_mul_add_one ω s hω p hp.out c hs.symm)
  · obtain ⟨s, hs⟩ := Ideal.mem_span_singleton'.mp h1
    refine hno (-1 - c) ⟨k, by rw [← hk]; ring⟩ (dvd_two_mul_add_one ω s hω p hp.out _ hs.symm)

/-- Endpoint: `p ≡ 1 (mod 3)`, prime, gives the hypotheses of `not_isPrime_span`. -/
theorem not_isPrime_span_of_mod_three {L : Type*} [Field L] [NumberField L]
    (ω : 𝓞 L) (hω : ω ^ 2 + ω + 1 = 0) (p : ℕ) [Fact p.Prime] (h : p % 3 = 1) :
    ¬ (Ideal.span {(p : 𝓞 L)}).IsPrime :=
  not_isPrime_span ω hω p (by omega) (exists_root_of_mod_three p h)

/-- The BN254 (EIP-197 `alt_bn128`) base-field prime, `36u⁴+36u³+24u²+6u+1` at
`u = 4965661367192848881`. -/
def pBN254 : ℕ :=
  21888242871839275222246405745257275088696311157297823662689037894645226208583

/-- The BLS12-381 base-field prime. -/
def pBLS12381 : ℕ :=
  4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787

theorem pBN254_mod_three : pBN254 % 3 = 1 := by unfold pBN254; norm_num
theorem pBLS12381_mod_three : pBLS12381 % 3 = 1 := by unfold pBLS12381; norm_num

/-- BN254 instance. Primality of `pBN254` is an input (proved outside Lean in
`research/bn254_alt_bn128_20261202/`). -/
theorem bn254_not_inert {L : Type*} [Field L] [NumberField L]
    (ω : 𝓞 L) (hω : ω ^ 2 + ω + 1 = 0) [Fact pBN254.Prime] :
    ¬ (Ideal.span {(pBN254 : 𝓞 L)}).IsPrime :=
  not_isPrime_span_of_mod_three ω hω pBN254 pBN254_mod_three

/-- BLS12-381 instance. Primality of `pBLS12381` is an input. -/
theorem bls12381_not_inert {L : Type*} [Field L] [NumberField L]
    (ω : 𝓞 L) (hω : ω ^ 2 + ω + 1 = 0) [Fact pBLS12381.Prime] :
    ¬ (Ideal.span {(pBLS12381 : 𝓞 L)}).IsPrime :=
  not_isPrime_span_of_mod_three ω hω pBLS12381 pBLS12381_mod_three

end SplitPrimeNotInert
