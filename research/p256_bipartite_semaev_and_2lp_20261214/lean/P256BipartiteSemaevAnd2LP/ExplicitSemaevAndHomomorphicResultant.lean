/-!
# Explicit Semaev `S_3 / S_4` Equivalence, Unconditional `A ≠ 0` `S_3` DilationNondeg, & Homomorphic/Chunked Resultants

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization for Pure Index Calculus on
strictly ordinary non-special elliptic curves (`A ≠ 0`, `j(E) ∉ {0, 1728}`):

1. **Explicit Biquadratic Semaev `S_3` Symmetry, Chord-Product Identity, & Integral-Domain Equivalence:**
   - `semaev_s3_full_symmetry_and_biquadratic_degree`: constructive `S_3(x_1, x_2, x_3; A, B)` over
     any `CommRing R` plus its univariate representation `semaevS3Poly` in `R[X_3]` of degree `≤ 2`,
     proving exact invariance under all 6 permutations of `(x_1, x_2, x_3)` and coordinate degree `≤ 2`.
   - `semaev_s3_chord_product_universal_identity`: over any `CommRing R`, whenever
     `y_1^2 = x_1^3 + A x_1 + B` and `y_2^2 = x_2^3 + A x_2 + B`, the signed chord-abscissa factors
     `C_-` and `C_+` satisfy `C_- * C_+ = (x_1 - x_2)^2 * S_3(x_1, x_2, x_3; A, B)`.
   - `semaev_s3_iff_signed_chord_addition_integral_domain`: over any `IntegralDomain R`, for any
     Weierstrass points `(x_1, y_1), (x_2, y_2)` with `x_1 ≠ x_2`,
     `S_3(x_1, x_2, x_3; A, B) = 0 ↔ C_- = 0 ∨ C_+ = 0`.

2. **Unconditional `A ≠ 0` `m = 3` `DilationNondeg` & Explicit `S_4` Bezout/Sylvester Resultant:**
   - `semaev_s3_unconditional_dilation_nondeg_a_ne_zero`: over any `IntegralDomain R` with `A ≠ 0`,
     for EVERY triple `(x_1, x_2, x_3) ∈ R^3` (with zero distinctness, torsion, or Galois hypotheses),
     `P(u) = S_3(u^2 x_1, u^2 x_2, u^2 x_3; A, B)` has `P(0) = S_3(0, 0, 0; A, B) = A^2 ≠ 0`, degree
     `≤ 12` (in fact `≤ 8 ≤ 12`), and vanishes on at most `12` (and at most `8`) pairwise-distinct
     dilations `u ∈ U ⊆ R`.
   - `semaev_s4_sylvester_resultant_soundness_and_symmetry`: constructive `2 × 2` Bezout/Sylvester
     resultant `R_2` and `S_4(x_1, x_2, x_3, x_4; A, B)`, explicit linear Bezout polynomial
     multipliers proving common-root soundness over any `CommRing R`, and `(x_1 ↔ x_2)`,
     `(x_3 ↔ x_4)`, `((x_1, x_2) ↔ (x_3, x_4))` symmetries.

3. **Direct-Leaf Homomorphic Zero-Scan, Streamed Chunked Multiplicativity, & Modulus-Capped Top-Fold:**
   - `homomorphic_leaf_zero_scan_iff_common_factor`: over any `IntegralDomain R`, for `PairwiseDistinct`
     nodes `σ_0, ..., σ_{D-1}`, `M(S) = ∏ (S - σ_ℓ)`, and `c_ℓ = eval C σ_ℓ`, `(S - σ_ℓ)` divides both
     `M` and `C` iff `c_ℓ = 0`, and `{r ∈ R : eval M r = 0 ∧ eval C r = 0} = {σ_ℓ : c_ℓ = 0}`.
   - `chunked_product_remainder_multiplicativity`: over any `CommRing R`, for any monic `F(U)` and
     chunk polynomials `[G_1, ..., G_B]`, `rem(∏ G_c, F)` and `rem(∏ rem(G_c, F), F)` are `PolyEq`,
     evaluate identically everywhere, and have identical scalar Bezout resultants when `deg F ∈ {1, 2}`.
   - `modulus_capped_top_fold_preserves_leaf_remainders`: over any `CommRing R`, whenever monic leaf
     `F_leaf` divides monic `M_root`, reducing `A, B` modulo `M_root` before multiplying and reducing
     modulo `M_root` preserves the exact remainder modulo `F_leaf` while capping operand length at
     `deg M_root` (`4 D_3 < 8 D_3` at `m = 6`).
-/

namespace P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant

/-! ## Section 0. Self-Contained `IntegralDomain`, `PairwiseDistinct`, `sumList`, & `UniPoly` Core -/

/-- Minimal integral-domain typeclass extending Lean 4.36's core `Lean.Grind.CommRing`. -/
class IntegralDomain (R : Type u) extends Lean.Grind.CommRing R where
  mul_eq_zero_iff : ∀ {a b : R}, a * b = 0 → a = 0 ∨ b = 0

/-- Standard `Int` instance of `IntegralDomain`. -/
instance : IntegralDomain Int where
  mul_eq_zero_iff h := Int.mul_eq_zero.mp h

/-- Standard `Rat` instance of `IntegralDomain`. -/
instance : IntegralDomain Rat where
  mul_eq_zero_iff {a b} h := by
    cases Classical.em (a = 0) with
    | inl ha => exact Or.inl ha
    | inr ha =>
      right
      have h1 : a⁻¹ * (a * b) = 0 := by rw [h]; grind
      have h2 : a⁻¹ * a = 1 := Rat.inv_mul_cancel a ha
      have h3 : (a⁻¹ * a) * b = 0 := by grind
      rw [h2] at h3
      grind

section DomainLemmas

variable {R : Type u} [IntegralDomain R]

theorem mul_ne_zero {a b : R} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro hab
  rcases IntegralDomain.mul_eq_zero_iff hab with ha0 | hb0
  · exact ha ha0
  · exact hb hb0

theorem one_ne_zero_of_ne_zero {a : R} (ha : a ≠ 0) : (1 : R) ≠ 0 := by
  intro h10
  have ha0 : a = 0 := by
    calc
      a = a * (1 : R) := by grind only
      _ = a * 0 := by rw [h10]
      _ = 0 := by grind only
  exact ha ha0

theorem pow_ne_zero {a : R} (ha : a ≠ 0) : ∀ n : Nat, a ^ n ≠ 0
  | 0 => by
    have h0 : a ^ 0 = (1 : R) := by grind only
    rw [h0]
    exact one_ne_zero_of_ne_zero ha
  | n + 1 => by
    have hstep : a ^ (n + 1) = a ^ n * a := by grind only
    rw [hstep]
    exact mul_ne_zero (pow_ne_zero ha n) ha

theorem sq_ne_zero {a : R} (ha : a ≠ 0) : a ^ 2 ≠ 0 :=
  pow_ne_zero ha 2

theorem eq_of_sub_eq_zero {a b : R} (h : a - b = 0) : a = b := by
  grind only

theorem domain_sub_ne_zero {a b : R} (hab : a ≠ b) : a - b ≠ 0 := by
  intro h0
  apply hab
  grind only

end DomainLemmas

/-- Self-contained duplicate-free list predicate. -/
inductive PairwiseDistinct {α : Type u} : List α → Prop
  | nil : PairwiseDistinct []
  | cons {x : α} {xs : List α} :
      (∀ y ∈ xs, x ≠ y) → PairwiseDistinct xs → PairwiseDistinct (x :: xs)

theorem pairwiseDistinct_filter {α : Type u} (pred : α → Bool) :
    ∀ {xs : List α}, PairwiseDistinct xs → PairwiseDistinct (xs.filter pred)
  | [], _ => PairwiseDistinct.nil
  | x :: xs, PairwiseDistinct.cons hhead htail => by
    simp only [List.filter]
    cases pred x with
    | false => exact pairwiseDistinct_filter pred htail
    | true =>
      refine PairwiseDistinct.cons ?_ (pairwiseDistinct_filter pred htail)
      intro y hy
      exact hhead y (List.mem_filter.mp hy).1

theorem filter_partition_length {α : Type u} (pred : α → Bool) :
    ∀ xs : List α, (xs.filter pred).length + (xs.filter (fun x => !pred x)).length = xs.length
  | [] => rfl
  | x :: xs => by
    have ih := filter_partition_length pred xs
    simp only [List.filter]
    cases pred x <;> simp <;> omega

theorem map_eq_of_mem_eq {α : Type u} {β : Type v} {f g : α → β} :
    ∀ (xs : List α), (∀ x ∈ xs, f x = g x) → xs.map f = xs.map g
  | [], _ => rfl
  | x :: xs, h => by
    simp only [List.map, h x (by simp),
      map_eq_of_mem_eq xs (fun y hy => h y (by simp [hy]))]

theorem pairwiseDistinct_snoc {α : Type u} :
    ∀ {xs : List α} {z : α},
      PairwiseDistinct xs → (∀ x ∈ xs, x ≠ z) → PairwiseDistinct (xs ++ [z])
  | [], _, _, _ => PairwiseDistinct.cons (fun _ hy => by simp at hy) PairwiseDistinct.nil
  | x :: xs, z, PairwiseDistinct.cons hh ht, hall => by
    simp only [List.cons_append]
    refine PairwiseDistinct.cons ?_ (pairwiseDistinct_snoc ht (fun y hy => hall y (by simp [hy])))
    intro y hy
    rcases List.mem_append.mp hy with hyl | hyr
    · exact hh y hyl
    · simp at hyr; subst hyr; exact hall x (by simp)

theorem pairwiseDistinct_range : ∀ n : Nat, PairwiseDistinct (List.range n)
  | 0 => PairwiseDistinct.nil
  | m + 1 => by
    rw [List.range_succ]
    exact pairwiseDistinct_snoc (pairwiseDistinct_range m)
      (fun x hx => by have := List.mem_range.mp hx; omega)

theorem range_succ_eq_zero_cons_map :
    ∀ n : Nat, List.range (n + 1) = 0 :: (List.range n).map (· + 1)
  | 0 => rfl
  | m + 1 => by
    have ih := range_succ_eq_zero_cons_map m
    calc
      List.range (m + 1 + 1)
        = List.range (m + 1) ++ [m + 1] := List.range_succ
      _ = (0 :: (List.range m).map (· + 1)) ++ [m + 1] := by rw [ih]
      _ = 0 :: ((List.range m ++ [m]).map (· + 1)) := by simp [List.map_append]
      _ = 0 :: (List.range (m + 1)).map (· + 1) := by rw [← List.range_succ]

theorem pairwiseDistinct_getElem_ne {α : Type u} :
    ∀ {xs : List α}, PairwiseDistinct xs →
      ∀ (i j : Nat) (hi : i < xs.length) (hj : j < xs.length), i ≠ j → xs[i] ≠ xs[j]
  | [], _, i, _, hi, _, _ => by simp at hi
  | _ :: _, PairwiseDistinct.cons _ _, 0, 0, _, _, hij => False.elim (hij rfl)
  | _ :: xs, PairwiseDistinct.cons hhead _, 0, j + 1, _, hj, _ => by
    simp only [List.getElem_cons_zero, List.getElem_cons_succ]
    have hmem : xs[j]'(by simp at hj; omega) ∈ xs := List.getElem_mem (by simp at hj; omega)
    exact hhead _ hmem
  | _ :: xs, PairwiseDistinct.cons hhead _, i + 1, 0, hi, _, _ => by
    simp only [List.getElem_cons_zero, List.getElem_cons_succ]
    have hmem : xs[i]'(by simp at hi; omega) ∈ xs := List.getElem_mem (by simp at hi; omega)
    exact fun h => hhead _ hmem h.symm
  | _ :: xs, PairwiseDistinct.cons _ htail, i + 1, j + 1, hi, hj, hij => by
    simp only [List.getElem_cons_succ]
    exact pairwiseDistinct_getElem_ne htail i j (by simp at hi; omega) (by simp at hj; omega)
      (by omega)

/-- Sum of elements in a list over a commutative ring `R`. -/
def sumList {R : Type u} [Lean.Grind.CommRing R] : List R → R
  | [] => 0
  | x :: xs => x + sumList xs

/-- Standard inner product of two `List R` vectors. -/
def dotProd {R : Type u} [Lean.Grind.CommRing R] : List R → List R → R
  | x :: xs, y :: ys => x * y + dotProd xs ys
  | _, _ => 0

section SumListLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem sumList_append :
    ∀ (as bs : List R), sumList (as ++ bs) = sumList as + sumList bs
  | [], bs => by simp [sumList]; grind only
  | a :: as, bs => by
    simp only [List.cons_append, sumList, sumList_append as bs]
    grind only

theorem sumList_map_zero {α : Type v} (xs : List α) (f : α → R)
    (hz : ∀ x ∈ xs, f x = 0) :
    sumList (xs.map f) = 0 := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    simp only [List.map, sumList, hz x (by simp),
      ih (fun y hy => hz y (by simp [hy]))]
    grind only

theorem sumList_add_fn {α : Type v} (xs : List α) (f g : α → R) :
    sumList (xs.map (fun x => f x + g x)) = sumList (xs.map f) + sumList (xs.map g) := by
  induction xs with
  | nil => simp [sumList]; grind only
  | cons x rest ih =>
    simp only [List.map, sumList, ih]
    grind only

theorem sumList_map_smul {α : Type v} (c : R) (f : α → R) :
    ∀ xs : List α, sumList (xs.map (fun x => c * f x)) = c * sumList (xs.map f)
  | [] => by simp [sumList]; grind only
  | x :: rest => by
    simp only [List.map, sumList, sumList_map_smul c f rest]
    grind only

theorem sumList_indicator_mem {α : Type v} [DecidableEq α] (val : R) :
    ∀ {xs : List α} {target : α},
      PairwiseDistinct xs →
      target ∈ xs →
      sumList (xs.map (fun x => if x = target then val else 0)) = val
  | [], _, _, hmem => by simp at hmem
  | x :: rest, target, PairwiseDistinct.cons hhead htail, hmem => by
    simp only [List.map, sumList]
    by_cases hxt : x = target
    · subst hxt
      simp only [↓reduceIte]
      have hz : sumList (rest.map (fun y => if y = x then val else 0)) = 0 := by
        apply sumList_map_zero
        intro y hy
        have hne : y ≠ x := fun h => hhead y hy h.symm
        simp [hne]
      rw [hz]
      grind only
    · simp only [hxt, ↓reduceIte]
      rcases List.mem_cons.mp hmem with hxeq | hrest
      · exact False.elim (hxt hxeq.symm)
      · rw [sumList_indicator_mem val htail hrest]
        grind only

end SumListLemmas

/-! ### Univariate Polynomial Algebra (`UniPoly R`) & Monic Euclidean Division -/

/-- Univariate polynomial in ascending Horner coefficient order `[c_0, c_1, ..., c_d]`. -/
abbrev UniPoly (R : Type u) := List R

section UniPolyCore

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Horner evaluation of `p = [c_0, ..., c_d]` at `x : R`. -/
def eval : UniPoly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * eval cs x

/-- Monic polynomial `fLow ++ [1]` of degree `fLow.length`. -/
def monicPoly (fLow : List R) : UniPoly R :=
  fLow ++ [1]

/-- Monic evaluation of `fLow ++ [1]` at `x : R`. -/
def evalMonic (fLow : List R) (x : R) : R :=
  eval (monicPoly fLow) x

/-- Coefficient `p_i` at degree `i` (with implicit zero padding beyond `p.length`). -/
def coeff : UniPoly R → Nat → R
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, i + 1 => coeff cs i

/-- Coefficient-wise polynomial equality in `R[X]` (invariant under trailing zeros). -/
def PolyEq (p q : UniPoly R) : Prop :=
  ∀ i : Nat, coeff p i = coeff q i

/-- Exact polynomial degree predicate: `coeff p d ≠ 0` and `coeff p i = 0` for all `i > d`. -/
def HasExactDeg (p : UniPoly R) (d : Nat) : Prop :=
  coeff p d ≠ 0 ∧ ∀ i : Nat, d < i → coeff p i = 0

/-- Coefficient-wise addition on `UniPoly R`. -/
def addPoly : UniPoly R → UniPoly R → UniPoly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: addPoly as bs

/-- Coefficient-wise subtraction on `UniPoly R`. -/
def subPoly : UniPoly R → UniPoly R → UniPoly R
  | [], q => q.map (fun c => -c)
  | p, [] => p
  | a :: as, b :: bs => (a - b) :: subPoly as bs

/-- Scalar multiplication `s * p` on `UniPoly R`. -/
def smulPoly (s : R) (p : UniPoly R) : UniPoly R :=
  p.map (fun c => s * c)

/-- Cauchy polynomial multiplication on `UniPoly R`. -/
def mulPoly : UniPoly R → UniPoly R → UniPoly R
  | [], _ => []
  | a :: as, q => addPoly (smulPoly a q) (0 :: mulPoly as q)

/-- Product of a list of univariate polynomials `∏_{G ∈ gs} G`. -/
def prodPoly : List (UniPoly R) → UniPoly R
  | [] => [1]
  | g :: gs => mulPoly g (prodPoly gs)

/-- Polynomial divisibility up to trailing-zero `PolyEq`: `∃ Q, P ≡ F * Q`. -/
def PolyDvd (F P : UniPoly R) : Prop :=
  ∃ Q : UniPoly R, PolyEq P (mulPoly F Q)

/-- Pads or truncates `P` to exact length `d` (`[coeff P 0, ..., coeff P (d - 1)]`). -/
def takePadZero : UniPoly R → Nat → List R
  | _, 0 => []
  | [], k + 1 => 0 :: takePadZero [] k
  | c :: cs, k + 1 => c :: takePadZero cs k

theorem polyEq_refl (p : UniPoly R) : PolyEq p p :=
  fun _ => rfl

theorem polyEq_symm {p q : UniPoly R} (h : PolyEq p q) : PolyEq q p :=
  fun i => (h i).symm

theorem polyEq_trans {p q r : UniPoly R} (h1 : PolyEq p q) (h2 : PolyEq q r) : PolyEq p r :=
  fun i => (h1 i).trans (h2 i)

theorem eval_addPoly (p q : UniPoly R) (x : R) :
    eval (addPoly p q) x = eval p x + eval q x := by
  induction p generalizing q with
  | nil => simp [addPoly, eval]; grind only
  | cons a as ih =>
    cases q with
    | nil => simp [addPoly, eval]; grind only
    | cons b bs =>
      simp only [addPoly, eval, ih bs]
      grind only

theorem eval_neg_map :
    ∀ (q : UniPoly R) (z : R), eval (q.map (fun c => -c)) z = - eval q z
  | [], _ => by simp [eval]; grind only
  | c :: cs, z => by
    simp only [List.map, eval, eval_neg_map cs z]
    grind only

theorem eval_subPoly :
    ∀ (p q : UniPoly R) (z : R), eval (subPoly p q) z = eval p z - eval q z
  | [], q, z => by simp [subPoly, eval, eval_neg_map]; grind only
  | _ :: _, [], _ => by simp [subPoly, eval]; grind only
  | a :: as, b :: bs, z => by
    simp only [subPoly, eval, eval_subPoly as bs z]
    grind only

theorem eval_smulPoly (s : R) (p : UniPoly R) (x : R) :
    eval (smulPoly s p) x = s * eval p x := by
  induction p with
  | nil => simp [smulPoly, eval]; grind only
  | cons c cs ih =>
    simp [smulPoly, eval] at ih ⊢
    rw [ih]
    grind only

theorem eval_mulPoly (p q : UniPoly R) (x : R) :
    eval (mulPoly p q) x = eval p x * eval q x := by
  induction p with
  | nil => simp [mulPoly, eval]; grind only
  | cons a as ih =>
    simp only [mulPoly, eval_addPoly, eval_smulPoly, eval, ih]
    grind only

theorem coeff_addPoly :
    ∀ (p q : UniPoly R) (i : Nat), coeff (addPoly p q) i = coeff p i + coeff q i
  | [], _, _ => by simp [addPoly, coeff]; grind only
  | _ :: _, [], i => by cases i <;> simp [addPoly, coeff] <;> grind only
  | _ :: _, _ :: _, 0 => by simp [addPoly, coeff]
  | _ :: as, _ :: bs, i + 1 => by simp [addPoly, coeff, coeff_addPoly as bs i]

theorem coeff_neg_map :
    ∀ (q : UniPoly R) (i : Nat), coeff (q.map (fun c => -c)) i = - coeff q i
  | [], _ => by simp [coeff]; grind only
  | _ :: _, 0 => by simp [coeff]
  | _ :: cs, i + 1 => by
    simp only [List.map, coeff]
    exact coeff_neg_map cs i

theorem coeff_subPoly :
    ∀ (p q : UniPoly R) (i : Nat), coeff (subPoly p q) i = coeff p i - coeff q i
  | [], q, i => by simp [subPoly, coeff, coeff_neg_map]; grind only
  | _ :: _, [], i => by cases i <;> simp [subPoly, coeff] <;> grind only
  | _ :: _, _ :: _, 0 => by simp [subPoly, coeff]
  | _ :: as, _ :: bs, i + 1 => by simp [subPoly, coeff, coeff_subPoly as bs i]

theorem coeff_smulPoly (s : R) :
    ∀ (p : UniPoly R) (i : Nat), coeff (smulPoly s p) i = s * coeff p i
  | [], _ => by simp [smulPoly, coeff]; grind only
  | _ :: _, 0 => by simp [smulPoly, coeff]
  | _ :: cs, i + 1 => by
    simp only [smulPoly, List.map, coeff]
    exact coeff_smulPoly s cs i

theorem coeff_eq_zero_of_length_le :
    ∀ (p : UniPoly R) (i : Nat), p.length ≤ i → coeff p i = 0
  | [], _, _ => rfl
  | _ :: _, 0, h => by simp at h
  | _ :: cs, i + 1, h => by
    simp only [coeff]
    exact coeff_eq_zero_of_length_le cs i (by simp at h; omega)

theorem eval_zero_of_all_coeff_zero :
    ∀ (P : UniPoly R) (x : R), (∀ i : Nat, coeff P i = 0) → eval P x = 0
  | [], _, _ => rfl
  | c :: cs, x, hall => by
    have hc0 : c = 0 := hall 0
    have hcs0 : ∀ j : Nat, coeff cs j = 0 := fun j => hall (j + 1)
    simp only [eval, hc0, eval_zero_of_all_coeff_zero cs x hcs0]
    grind only

theorem eval_eq_of_polyEq {p q : UniPoly R} (heq : PolyEq p q) (x : R) :
    eval p x = eval q x := by
  have hdiff0 : eval (subPoly p q) x = 0 := by
    apply eval_zero_of_all_coeff_zero
    intro i
    rw [coeff_subPoly, heq i]
    grind only
  rw [eval_subPoly] at hdiff0
  grind only

/-- Cauchy convolution sum `∑_{j=0}^n coeff p j * coeff q (n - j)`. -/
def cauchyCoeff (p q : UniPoly R) (n : Nat) : R :=
  sumList ((List.range (n + 1)).map (fun j => coeff p j * coeff q (n - j)))

theorem coeff_mulPoly_eq_cauchy :
    ∀ (p q : UniPoly R) (n : Nat), coeff (mulPoly p q) n = cauchyCoeff p q n
  | [], q, n => by
    unfold cauchyCoeff
    simp only [mulPoly, coeff]
    symm
    apply sumList_map_zero
    intro j _
    change (0 : R) * coeff q (n - j) = 0
    grind only
  | a :: _, q, 0 => by
    have hr1 : List.range 1 = [0] := rfl
    simp [mulPoly, coeff_addPoly, coeff_smulPoly, coeff, cauchyCoeff, hr1, sumList]
  | a :: as, q, n + 1 => by
    simp only [mulPoly, coeff_addPoly, coeff_smulPoly, coeff]
    rw [coeff_mulPoly_eq_cauchy as q n]
    unfold cauchyCoeff
    rw [range_succ_eq_zero_cons_map (n + 1)]
    simp only [List.map, sumList, coeff, Nat.sub_zero, List.map_map]
    have htail :
        (List.range (n + 1)).map
          ((fun j => coeff (a :: as) j * coeff q (n + 1 - j)) ∘ (· + 1)) =
        (List.range (n + 1)).map (fun j => coeff as j * coeff q (n - j)) := by
      apply map_eq_of_mem_eq
      intro j _
      dsimp [Function.comp]
      simp [coeff]
    rw [htail]

theorem polyEq_mul {p1 p2 q1 q2 : UniPoly R}
    (hp : PolyEq p1 p2) (hq : PolyEq q1 q2) :
    PolyEq (mulPoly p1 q1) (mulPoly p2 q2) := by
  intro n
  rw [coeff_mulPoly_eq_cauchy, coeff_mulPoly_eq_cauchy]
  unfold cauchyCoeff
  apply congrArg sumList
  apply map_eq_of_mem_eq
  intro j _
  rw [hp j, hq (n - j)]

theorem polyEq_mul_comm (p q : UniPoly R) :
    PolyEq (mulPoly p q) (mulPoly q p) := by
  intro n
  rw [coeff_mulPoly_eq_cauchy, coeff_mulPoly_eq_cauchy]
  unfold cauchyCoeff
  have hrev_sum :
      ∀ (N : Nat) (F : Nat → R),
        sumList ((List.range (N + 1)).map F) =
        sumList ((List.range (N + 1)).map (fun j => F (N - j))) := by
    intro N
    induction N with
    | zero => intro F; have hr : List.range 1 = [0] := rfl; simp [hr, sumList]
    | succ M ih =>
      intro F
      conv => lhs; rw [List.range_succ, List.map_append, sumList_append]
      conv => rhs; rw [range_succ_eq_zero_cons_map (M + 1)]
      simp only [List.map, sumList, Nat.sub_zero, List.map_map]
      have htail :
          (List.range (M + 1)).map ((fun j => F (M + 1 - j)) ∘ (· + 1)) =
          (List.range (M + 1)).map (fun j => F (M - j)) := by
        apply map_eq_of_mem_eq
        intro j _
        dsimp [Function.comp]
        have hs : M + 1 - (j + 1) = M - j := by omega
        rw [hs]
      rw [htail, ← ih F]
      grind only
  rw [hrev_sum n (fun j => coeff p j * coeff q (n - j))]
  apply congrArg sumList
  apply map_eq_of_mem_eq
  intro j hj
  have hj_le : j ≤ n := by have := List.mem_range.mp hj; omega
  have hsub : n - (n - j) = j := by omega
  rw [hsub]
  grind only

theorem polyEq_mul_assoc_add_distr :
    (∀ (a b c : UniPoly R), PolyEq (mulPoly a (addPoly b c)) (addPoly (mulPoly a b) (mulPoly a c))) ∧
    (∀ (a b c : UniPoly R), PolyEq (mulPoly a (subPoly b c)) (subPoly (mulPoly a b) (mulPoly a c))) ∧
    (∀ (a b c : UniPoly R), PolyEq (mulPoly (mulPoly a b) c) (mulPoly a (mulPoly b c))) := by
  have hadd_r :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly a (addPoly b c)) (addPoly (mulPoly a b) (mulPoly a c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, addPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly, coeff_addPoly]
      cases i with
      | zero => simp [coeff_smulPoly, coeff_addPoly, coeff]; grind only
      | succ j => simp only [coeff_smulPoly, coeff_addPoly, coeff, ih j]; grind only
  have hsub_r :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly a (subPoly b c)) (subPoly (mulPoly a b) (mulPoly a c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, subPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly, coeff_addPoly, coeff_subPoly]
      cases i with
      | zero => simp [coeff_smulPoly, coeff_subPoly, coeff]; grind only
      | succ j => simp only [coeff_smulPoly, coeff_subPoly, coeff, ih j]; grind only
  have hadd_l :
      ∀ (a b c : UniPoly R) (i : Nat),
        coeff (mulPoly (addPoly a b) c) i = coeff (addPoly (mulPoly a c) (mulPoly b c)) i := by
    intro a b c i
    rw [polyEq_mul_comm (addPoly a b) c i, hadd_r c a b i, coeff_addPoly, coeff_addPoly,
        polyEq_mul_comm c a i, polyEq_mul_comm c b i]
  have hsmul_l :
      ∀ (s : R) (a b : UniPoly R) (i : Nat),
        coeff (mulPoly (smulPoly s a) b) i = s * coeff (mulPoly a b) i := by
    intro s a b
    induction a with
    | nil => intro i; simp [smulPoly, mulPoly, coeff]; grind only
    | cons x xs ih =>
      intro i
      change coeff (addPoly (smulPoly (s * x) b) (0 :: mulPoly (smulPoly s xs) b)) i =
        s * coeff (addPoly (smulPoly x b) (0 :: mulPoly xs b)) i
      rw [coeff_addPoly, coeff_addPoly, coeff_smulPoly, coeff_smulPoly]
      cases i with
      | zero => simp [coeff]; grind only
      | succ j => simp only [coeff, ih j]; grind only
  have hassoc :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly (mulPoly a b) c) (mulPoly a (mulPoly b c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly]
      rw [hadd_l (smulPoly x b) (0 :: mulPoly xs b) c i, coeff_addPoly, coeff_addPoly,
          hsmul_l x b c i, ← coeff_smulPoly x (mulPoly b c) i]
      simp only [mulPoly]
      cases i with
      | zero => simp [coeff_addPoly, coeff_smulPoly, coeff]; grind only
      | succ j => simp only [coeff_addPoly, coeff_smulPoly, coeff, ih j]; grind only
  exact ⟨hadd_r, hsub_r, hassoc⟩

theorem takePadZero_length :
    ∀ (P : UniPoly R) (d : Nat), (takePadZero P d).length = d
  | _, 0 => rfl
  | [], k + 1 => by simp [takePadZero, takePadZero_length [] k]
  | _ :: cs, k + 1 => by simp [takePadZero, takePadZero_length cs k]

theorem coeff_takePadZero :
    ∀ (P : UniPoly R) (B i : Nat),
      coeff (takePadZero P B) i = if i < B then coeff P i else 0
  | _, 0, _ => by simp [takePadZero, coeff]
  | [], _ + 1, 0 => by simp [takePadZero, coeff]
  | _ :: _, _ + 1, 0 => by simp [takePadZero, coeff]
  | [], k + 1, i + 1 => by
    simp only [takePadZero, coeff, coeff_takePadZero [] k i]
    by_cases hlt : i < k
    · have hlt1 : i + 1 < k + 1 := by omega
      simp [hlt, hlt1]
    · have hlt1 : ¬ (i + 1 < k + 1) := by omega
      simp [hlt, hlt1]
  | _ :: cs, k + 1, i + 1 => by
    simp only [takePadZero, coeff, coeff_takePadZero cs k i]
    by_cases hlt : i < k
    · have hlt1 : i + 1 < k + 1 := by omega
      simp [hlt, hlt1]
    · have hlt1 : ¬ (i + 1 < k + 1) := by omega
      simp [hlt, hlt1]

theorem takePadZero_eq_of_polyEq :
    ∀ (d : Nat) {p q : UniPoly R}, PolyEq p q → takePadZero p d = takePadZero q d
  | 0, _, _, _ => rfl
  | k + 1, [], [], _ => rfl
  | k + 1, [], c :: cs, heq => by
    have hc0 : (0 : R) = c := heq 0
    have ih := takePadZero_eq_of_polyEq k (p := []) (q := cs) (fun j => heq (j + 1))
    simp [takePadZero, hc0, ih]
  | k + 1, c :: cs, [], heq => by
    have hc0 : c = 0 := heq 0
    have ih := takePadZero_eq_of_polyEq k (p := cs) (q := []) (fun j => heq (j + 1))
    simp [takePadZero, hc0, ih]
  | k + 1, a :: as, b :: bs, heq => by
    have hab : a = b := heq 0
    have ih := takePadZero_eq_of_polyEq k (p := as) (q := bs) (fun j => heq (j + 1))
    simp [takePadZero, hab, ih]

theorem eval_takePadZero_append_lead :
    ∀ (d : Nat) (P : UniPoly R) (x : R),
      (∀ i : Nat, d < i → coeff P i = 0) →
      eval (takePadZero P d ++ [coeff P d]) x = eval P x
  | 0, [], _, _ => by simp [takePadZero, coeff, eval]; grind only
  | 0, _ :: cs, x, hhi => by
    have hcs0 : ∀ j : Nat, coeff cs j = 0 := fun j => hhi (j + 1) (by omega)
    simp only [takePadZero, List.nil_append, coeff, eval, eval_zero_of_all_coeff_zero cs x hcs0]
  | k + 1, [], x, _ => by
    have ih := eval_takePadZero_append_lead k ([] : UniPoly R) x (fun _ _ => rfl)
    change (0 : R) + x * eval (takePadZero ([] : UniPoly R) k ++ [coeff ([] : UniPoly R) k]) x = 0
    rw [ih]
    change (0 : R) + x * 0 = 0
    grind only
  | k + 1, _ :: cs, x, hhi => by
    have ih := eval_takePadZero_append_lead k cs x (fun j hj => hhi (j + 1) (by omega))
    simp only [takePadZero, List.cons_append, coeff, eval]
    rw [ih]

theorem zero_or_hasExactDeg :
    ∀ p : UniPoly R, (∀ i : Nat, coeff p i = 0) ∨ (∃ d : Nat, HasExactDeg p d)
  | [] => Or.inl (fun _ => rfl)
  | a :: as => by
    rcases zero_or_hasExactDeg as with hall0 | ⟨d, hd_ne, hd_gt⟩
    · cases Classical.em (a = 0) with
      | inl ha0 =>
        left
        intro i
        cases i with
        | zero => simp [coeff, ha0]
        | succ j => simp [coeff, hall0 j]
      | inr ha_ne =>
        right
        refine ⟨0, by simp [coeff, ha_ne], ?_⟩
        intro i hi
        cases i with
        | zero => omega
        | succ j => simp [coeff, hall0 j]
    · right
      refine ⟨d + 1, by simp [coeff, hd_ne], ?_⟩
      intro i hi
      cases i with
      | zero => omega
      | succ j => simp only [coeff]; exact hd_gt j (by omega)

/-- Leading-coefficient-preserving synthetic division of `coeffs ++ [lead]` by `(X - a)`. -/
def divLeadCoeffs (lead a : R) : List R → List R
  | [] => []
  | [_] => []
  | _ :: c1 :: cs => eval ((c1 :: cs) ++ [lead]) a :: divLeadCoeffs lead a (c1 :: cs)

theorem divLeadCoeffs_spec (lead a : R) :
    ∀ (c0 : R) (cs : List R) (x : R),
      eval ((c0 :: cs) ++ [lead]) x =
        eval (divLeadCoeffs lead a (c0 :: cs) ++ [lead]) x * (x - a) +
          eval ((c0 :: cs) ++ [lead]) a ∧
      (divLeadCoeffs lead a (c0 :: cs)).length = cs.length
  | c0, [], x => by
    simp [divLeadCoeffs, eval]
    grind only
  | c0, c1 :: cs, x => by
    have ⟨ih_eval, ih_len⟩ := divLeadCoeffs_spec lead a c1 cs x
    constructor
    · change c0 + x * eval ((c1 :: cs) ++ [lead]) x =
        (eval ((c1 :: cs) ++ [lead]) a +
          x * eval (divLeadCoeffs lead a (c1 :: cs) ++ [lead]) x) * (x - a) +
        (c0 + a * eval ((c1 :: cs) ++ [lead]) a)
      rw [ih_eval]
      grind only
    · simp [divLeadCoeffs, ih_len]

theorem coeff_append_singleton_self :
    ∀ (low : List R) (a : R), coeff (low ++ [a]) low.length = a
  | [], a => by simp [coeff]
  | _ :: ls, a => by simp [coeff, coeff_append_singleton_self ls a]

theorem coeff_append_singleton_gt :
    ∀ (low : List R) (a : R) (i : Nat), low.length < i → coeff (low ++ [a]) i = 0
  | low, a, i, hgt =>
    coeff_eq_zero_of_length_le (low ++ [a]) i (by simp; omega)

/-- Structural-recursion monic Euclidean polynomial division `P = F * Q + R_rem`
    for `F = monicPoly fLow = fLow ++ [1]` over ANY `CommRing R`. -/
def divRemMonic (fLow : List R) : UniPoly R → UniPoly R × UniPoly R
  | [] => ([], [])
  | c :: cs =>
      let qr := divRemMonic fLow cs
      let sPoly : UniPoly R := c :: qr.2
      let leadS : R := coeff sPoly fLow.length
      let rNew : UniPoly R :=
        takePadZero (subPoly sPoly (smulPoly leadS (monicPoly fLow))) fLow.length
      let qNew : UniPoly R := addPoly [leadS] (0 :: qr.1)
      (qNew, rNew)

/-- Monic Euclidean quotient `(divRemMonic fLow P).1`. -/
def quotMonic (fLow : List R) (P : UniPoly R) : UniPoly R :=
  (divRemMonic fLow P).1

/-- Monic Euclidean remainder `(divRemMonic fLow P).2` (length `≤ fLow.length`). -/
def remMonic (fLow : List R) (P : UniPoly R) : UniPoly R :=
  (divRemMonic fLow P).2

theorem coeff_mulPoly_const_right (F : UniPoly R) (s : R) (i : Nat) :
    coeff (mulPoly F [s]) i = s * coeff F i := by
  rw [polyEq_mul_comm F [s] i]
  simp only [mulPoly, coeff_addPoly, coeff_smulPoly]
  cases i with
  | zero => simp [coeff]; grind only
  | succ _ => simp [coeff]; grind only

theorem coeff_mulPoly_shift_right (F Q : UniPoly R) (i : Nat) :
    coeff (mulPoly F (0 :: Q)) i = match i with | 0 => 0 | j + 1 => coeff (mulPoly F Q) j := by
  rw [polyEq_mul_comm F (0 :: Q) i]
  simp only [mulPoly, coeff_addPoly, coeff_smulPoly]
  cases i with
  | zero => simp [coeff]; grind only
  | succ j =>
    simp only [coeff, polyEq_mul_comm Q F j]
    grind only

theorem divRemMonic_spec (fLow : List R) :
    ∀ P : UniPoly R,
      (remMonic fLow P).length ≤ fLow.length ∧
      (∀ i : Nat, fLow.length ≤ i → coeff (remMonic fLow P) i = 0) ∧
      PolyEq P (addPoly (mulPoly (monicPoly fLow) (quotMonic fLow P)) (remMonic fLow P))
  | [] => by
    refine ⟨by simp [remMonic, divRemMonic], fun i _ => by simp [remMonic, divRemMonic, coeff], ?_⟩
    intro i
    simp only [quotMonic, remMonic, divRemMonic, coeff_addPoly]
    rw [polyEq_mul_comm (monicPoly fLow) [] i]
    simp [mulPoly, coeff]
    grind only
  | c :: cs => by
    rcases divRemMonic_spec fLow cs with ⟨ih_len, ih_hi, ih_eq⟩
    let qr := divRemMonic fLow cs
    let sPoly : UniPoly R := c :: qr.2
    let leadS : R := coeff sPoly fLow.length
    let rNew : UniPoly R :=
      takePadZero (subPoly sPoly (smulPoly leadS (monicPoly fLow))) fLow.length
    let qNew : UniPoly R := addPoly [leadS] (0 :: qr.1)
    have hr_len : rNew.length ≤ fLow.length := by
      dsimp [rNew]; rw [takePadZero_length]; omega
    have hr_hi : ∀ i : Nat, fLow.length ≤ i → coeff rNew i = 0 :=
      fun i hi => coeff_eq_zero_of_length_le rNew i (Nat.le_trans hr_len hi)
    have hr_polyEq : PolyEq rNew (subPoly sPoly (smulPoly leadS (monicPoly fLow))) := by
      intro i
      dsimp [rNew]
      rw [coeff_takePadZero]
      by_cases hlt : i < fLow.length
      · simp [hlt]
      · simp only [hlt, ↓reduceIte]
        by_cases heq_d : i = fLow.length
        · subst heq_d
          rw [coeff_subPoly, coeff_smulPoly]
          dsimp [monicPoly, leadS]
          rw [coeff_append_singleton_self]
          grind only
        · have hgt : fLow.length < i := by omega
          rw [coeff_subPoly, coeff_smulPoly]
          have hs0 : coeff sPoly i = 0 := by
            cases i with
            | zero => omega
            | succ j =>
              dsimp [sPoly]
              simp only [coeff]
              exact ih_hi j (by omega)
          have hf0 : coeff (monicPoly fLow) i = 0 :=
            coeff_append_singleton_gt fLow 1 i hgt
          rw [hs0, hf0]
          grind only
    refine ⟨hr_len, hr_hi, ?_⟩
    intro i
    change coeff (c :: cs) i = coeff (addPoly (mulPoly (monicPoly fLow) qNew) rNew) i
    rw [coeff_addPoly, hr_polyEq i, coeff_subPoly, coeff_smulPoly]
    dsimp [qNew]
    rw [polyEq_mul_assoc_add_distr.1 (monicPoly fLow) [leadS] (0 :: qr.1) i,
        coeff_addPoly, coeff_mulPoly_const_right, coeff_mulPoly_shift_right]
    cases i with
    | zero =>
      dsimp [sPoly]
      simp only [coeff]
      grind only
    | succ j =>
      dsimp [sPoly]
      simp only [coeff]
      have hij := ih_eq j
      rw [coeff_addPoly] at hij
      dsimp [quotMonic, remMonic] at hij
      change coeff cs j = coeff (mulPoly (monicPoly fLow) qr.1) j + coeff qr.2 j at hij
      rw [hij]
      grind only

theorem monic_mul_zero_of_deg_lt (fLow : List R) (ΔQ : UniPoly R)
    (hvan : ∀ i : Nat, fLow.length ≤ i → coeff (mulPoly (monicPoly fLow) ΔQ) i = 0) :
    ∀ k : Nat, coeff ΔQ k = 0 := by
  have hstep :
      ∀ (bound : Nat), (∀ k : Nat, bound < k → coeff ΔQ k = 0) → ∀ k : Nat, coeff ΔQ k = 0 := by
    intro bound
    induction bound with
    | zero =>
      intro hhi
      have hd0 : coeff (mulPoly (monicPoly fLow) ΔQ) fLow.length = coeff ΔQ 0 := by
        rw [coeff_mulPoly_eq_cauchy]
        unfold cauchyCoeff
        have hrew :
            (List.range (fLow.length + 1)).map
              (fun j => coeff (monicPoly fLow) j * coeff ΔQ (fLow.length - j)) =
            (List.range (fLow.length + 1)).map
              (fun j => if j = fLow.length then coeff ΔQ 0 else 0) := by
          apply map_eq_of_mem_eq
          intro j _
          by_cases hj : j = fLow.length
          · subst hj
            simp only [↓reduceIte, Nat.sub_self]
            dsimp [monicPoly]
            rw [coeff_append_singleton_self]
            grind only
          · simp only [hj, ↓reduceIte]
            by_cases hlt : j < fLow.length
            · rw [hhi (fLow.length - j) (by omega)]; grind only
            · dsimp [monicPoly]
              rw [coeff_append_singleton_gt fLow 1 j (by omega)]; grind only
        rw [hrew]
        exact sumList_indicator_mem (coeff ΔQ 0) (pairwiseDistinct_range (fLow.length + 1))
          (List.mem_range.mpr (by omega))
      have h0 : coeff ΔQ 0 = 0 := by
        rw [← hd0]
        exact hvan fLow.length (Nat.le_refl _)
      intro k
      cases k with
      | zero => exact h0
      | succ m => exact hhi (m + 1) (by omega)
    | succ m ih =>
      intro hhi
      have hdm : coeff (mulPoly (monicPoly fLow) ΔQ) (fLow.length + (m + 1)) = coeff ΔQ (m + 1) := by
        rw [coeff_mulPoly_eq_cauchy]
        unfold cauchyCoeff
        have hrew :
            (List.range (fLow.length + (m + 1) + 1)).map
              (fun j => coeff (monicPoly fLow) j * coeff ΔQ (fLow.length + (m + 1) - j)) =
            (List.range (fLow.length + (m + 1) + 1)).map
              (fun j => if j = fLow.length then coeff ΔQ (m + 1) else 0) := by
          apply map_eq_of_mem_eq
          intro j _
          by_cases hj : j = fLow.length
          · have hsub : fLow.length + (m + 1) - fLow.length = m + 1 := by omega
            simp only [hj, ↓reduceIte, hsub]
            dsimp [monicPoly]
            rw [coeff_append_singleton_self]
            grind only
          · simp only [hj, ↓reduceIte]
            by_cases hlt : j < fLow.length
            · rw [hhi (fLow.length + (m + 1) - j) (by omega)]; grind only
            · dsimp [monicPoly]
              rw [coeff_append_singleton_gt fLow 1 j (by omega)]; grind only
        rw [hrew]
        exact sumList_indicator_mem (coeff ΔQ (m + 1))
          (pairwiseDistinct_range (fLow.length + (m + 1) + 1))
          (List.mem_range.mpr (by omega))
      have hm1 : coeff ΔQ (m + 1) = 0 := by
        rw [← hdm]
        exact hvan (fLow.length + (m + 1)) (by omega)
      apply ih
      intro k hk
      by_cases heq : k = m + 1
      · subst heq; exact hm1
      · exact hhi k (by omega)
  apply hstep ΔQ.length
  intro k hk
  exact coeff_eq_zero_of_length_le ΔQ k (by omega)

theorem remMonic_unique (fLow : List R) {Q1 R1 Q2 R2 : UniPoly R}
    (hdeg1 : ∀ i : Nat, fLow.length ≤ i → coeff R1 i = 0)
    (hdeg2 : ∀ i : Nat, fLow.length ≤ i → coeff R2 i = 0)
    (heq : PolyEq (addPoly (mulPoly (monicPoly fLow) Q1) R1)
                  (addPoly (mulPoly (monicPoly fLow) Q2) R2)) :
    PolyEq Q1 Q2 ∧ PolyEq R1 R2 := by
  let ΔQ := subPoly Q1 Q2
  have hvan : ∀ i : Nat, fLow.length ≤ i → coeff (mulPoly (monicPoly fLow) ΔQ) i = 0 := by
    intro i hi
    dsimp [ΔQ]
    rw [polyEq_mul_assoc_add_distr.2.1 (monicPoly fLow) Q1 Q2 i, coeff_subPoly]
    have hi_eq := heq i
    rw [coeff_addPoly, coeff_addPoly, hdeg1 i hi, hdeg2 i hi] at hi_eq
    grind only
  have hΔQ0 := monic_mul_zero_of_deg_lt fLow ΔQ hvan
  have hQ : PolyEq Q1 Q2 := by
    intro k
    have hk := hΔQ0 k
    dsimp [ΔQ] at hk
    rw [coeff_subPoly] at hk
    grind only
  have hFQ : PolyEq (mulPoly (monicPoly fLow) Q1) (mulPoly (monicPoly fLow) Q2) :=
    polyEq_mul (polyEq_refl _) hQ
  refine ⟨hQ, ?_⟩
  intro i
  have hi_eq := heq i
  rw [coeff_addPoly, coeff_addPoly, hFQ i] at hi_eq
  grind only

theorem polyDvd_self_sub_remMonic (fLow : List R) (P : UniPoly R) :
    PolyDvd (monicPoly fLow) (subPoly P (remMonic fLow P)) := by
  refine ⟨quotMonic fLow P, ?_⟩
  intro i
  have hi := (divRemMonic_spec fLow P).2.2 i
  rw [coeff_addPoly] at hi
  rw [coeff_subPoly, hi]
  grind only

theorem remMonic_eq_of_dvd_sub (fLow : List R) {A B : UniPoly R}
    (hdvd : PolyDvd (monicPoly fLow) (subPoly A B)) :
    PolyEq (remMonic fLow A) (remMonic fLow B) := by
  rcases hdvd with ⟨Qd, hQd⟩
  rcases divRemMonic_spec fLow A with ⟨_, hdegA, heqA⟩
  rcases divRemMonic_spec fLow B with ⟨_, hdegB, heqB⟩
  have hcomb :
      PolyEq (addPoly (mulPoly (monicPoly fLow) (quotMonic fLow A)) (remMonic fLow A))
             (addPoly (mulPoly (monicPoly fLow) (addPoly (quotMonic fLow B) Qd)) (remMonic fLow B)) := by
    intro i
    have hAi := heqA i
    have hBi := heqB i
    have hQi := hQd i
    rw [coeff_subPoly] at hQi
    rw [coeff_addPoly, coeff_addPoly,
        polyEq_mul_assoc_add_distr.1 (monicPoly fLow) (quotMonic fLow B) Qd i,
        coeff_addPoly]
    rw [coeff_addPoly] at hAi
    rw [coeff_addPoly] at hBi
    grind only
  exact (remMonic_unique fLow hdegA hdegB hcomb).2

end UniPolyCore

section DomainRootBound

variable {R : Type u} [IntegralDomain R]

theorem leading_ne_zero_root_bound {lead : R} (hlead : lead ≠ 0) :
    ∀ (f : Nat) (coeffs : List R) (roots : List R),
      coeffs.length = f →
      PairwiseDistinct roots →
      (∀ r ∈ roots, eval (coeffs ++ [lead]) r = 0) →
      roots.length ≤ f
  | 0, coeffs, roots, hlen, _, hroots => by
    cases coeffs with
    | cons _ _ => simp at hlen
    | nil =>
      cases roots with
      | nil => simp
      | cons r _ =>
        have hr0 : eval [lead] r = 0 := hroots r (by simp)
        simp [eval] at hr0
        exact False.elim (hlead (by grind only))
  | f + 1, coeffs, roots, hlen, hpw, hroots => by
    cases coeffs with
    | nil => simp at hlen
    | cons c0 cs =>
      have hcs : cs.length = f := by simp at hlen; omega
      cases roots with
      | nil => simp
      | cons r rs =>
        cases hpw with
        | cons hhead htail =>
          have hr0 : eval ((c0 :: cs) ++ [lead]) r = 0 := hroots r (by simp)
          let qCoeffs := divLeadCoeffs lead r (c0 :: cs)
          have hq_len : qCoeffs.length = f := by
            have ⟨_, hl⟩ := divLeadCoeffs_spec lead r c0 cs r
            rw [hl, hcs]
          have hq_roots : ∀ s ∈ rs, eval (qCoeffs ++ [lead]) s = 0 := by
            intro s hs
            have hs0 : eval ((c0 :: cs) ++ [lead]) s = 0 := hroots s (by simp [hs])
            have ⟨hspec, _⟩ := divLeadCoeffs_spec lead r c0 cs s
            change eval ((c0 :: cs) ++ [lead]) s =
              eval (qCoeffs ++ [lead]) s * (s - r) + eval ((c0 :: cs) ++ [lead]) r at hspec
            rw [hs0, hr0] at hspec
            have hmul : eval (qCoeffs ++ [lead]) s * (s - r) = 0 := by grind only
            have hsr : s - r ≠ 0 := domain_sub_ne_zero (fun h => hhead s hs h.symm)
            rcases IntegralDomain.mul_eq_zero_iff hmul with hq0 | hsr0
            · exact hq0
            · exact False.elim (hsr hsr0)
          have ih := leading_ne_zero_root_bound hlead f qCoeffs rs hq_len htail hq_roots
          simp
          omega

theorem bounded_nonzero_poly_root_count_le
    {P : UniPoly R} {B_deg : Nat}
    (hcap : ∀ i : Nat, B_deg < i → coeff P i = 0)
    (hnz : (∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff P i ≠ 0))
    (roots : List R) (hpw : PairwiseDistinct roots)
    (hroots : ∀ u ∈ roots, eval P u = 0) :
    roots.length ≤ B_deg := by
  rcases zero_or_hasExactDeg P with hall0 | ⟨d, hd_ne, hd_gt⟩
  · rcases hnz with ⟨w₀, hw₀⟩ | ⟨i, _, hi_ne⟩
    · exact False.elim (hw₀ (eval_zero_of_all_coeff_zero P w₀ hall0))
    · exact False.elim (hi_ne (hall0 i))
  · by_cases hle : d ≤ B_deg
    · have hrep : ∀ u ∈ roots, eval (takePadZero P d ++ [coeff P d]) u = 0 := by
        intro u hu
        rw [eval_takePadZero_append_lead d P u hd_gt]
        exact hroots u hu
      have hle_d : roots.length ≤ d :=
        leading_ne_zero_root_bound hd_ne d (takePadZero P d) roots (takePadZero_length P d) hpw hrep
      omega
    · exact False.elim (hd_ne (hcap d (by omega)))

end DomainRootBound

/-! ## Section 1. Explicit Biquadratic Semaev `S_3`, Chord-Product Identity, & `IntegralDomain` Equivalence -/

/-- Explicit Semaev 3-summation polynomial on `y^2 = x^3 + A x + B`:
    `S_3(x_1, x_2, x_3; A, B) = (x_1 - x_2)^2 x_3^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2 B) x_3 + ((x_1 x_2 - A)^2 - 4 B (x_1 + x_2))`. -/
def semaevS3 {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 x3 : R) : R :=
  (x1 - x2) ^ 2 * x3 ^ 2 -
  2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3 +
  ((x1 * x2 - A) ^ 2 - 4 * B * (x1 + x2))

/-- Univariate representation of `S_3(x_1, x_2, X_3; A, B)` in `R[X_3]` (length `3`, degree `≤ 2`). -/
def semaevS3Poly {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 : R) : UniPoly R :=
  [(x1 * x2 - A) ^ 2 - 4 * B * (x1 + x2),
   -(2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B)),
   (x1 - x2) ^ 2]

/-- Signed chord-addition abscissa residual `C_-(x_1, x_2, x_3, y_1, y_2)` for `(x_1, y_1) + (x_2, y_2) + (x_3, y_3) = O`:
    `(x_1 - x_2)^2 x_3 + (x_1 + x_2)(x_1 - x_2)^2 - (y_1 - y_2)^2`. -/
def semaevCMinus {R : Type u} [Lean.Grind.CommRing R] (x1 x2 x3 y1 y2 : R) : R :=
  (x1 - x2) ^ 2 * x3 + (x1 + x2) * (x1 - x2) ^ 2 - (y1 - y2) ^ 2

/-- Opposite-sign chord-addition abscissa residual `C_+(x_1, x_2, x_3, y_1, y_2)` for `(x_1, y_1) + (x_2, -y_2) + (x_3, y_3) = O`:
    `(x_1 - x_2)^2 x_3 + (x_1 + x_2)(x_1 - x_2)^2 - (y_1 + y_2)^2`. -/
def semaevCPlus {R : Type u} [Lean.Grind.CommRing R] (x1 x2 x3 y1 y2 : R) : R :=
  (x1 - x2) ^ 2 * x3 + (x1 + x2) * (x1 - x2) ^ 2 - (y1 + y2) ^ 2

/-- **Theorem 1 (`semaev_s3_full_symmetry_and_biquadratic_degree`):**
    Over ANY commutative ring `R`:
    (1) **Univariate Representation & Coordinate Degree `≤ 2^(3-2) = 2`:**
        `eval (semaevS3Poly A B x1 x2) x3 = semaevS3 A B x1 x2 x3`,
        `(semaevS3Poly A B x1 x2).length = 3`, `coeff (semaevS3Poly A B x1 x2) 2 = (x1 - x2)^2`,
        and `∀ i > 2 ^ (3 - 2), coeff (semaevS3Poly A B x1 x2) i = 0`;
    (2) **Full `S_3` Permutation Invariance (All 6 Permutations of `(x_1, x_2, x_3)`):**
        `S_3(x_2, x_1, x_3) = S_3(x_1, x_2, x_3)`, `S_3(x_1, x_3, x_2) = S_3(x_1, x_2, x_3)`,
        `S_3(x_3, x_2, x_1) = S_3(x_1, x_2, x_3)`, `S_3(x_2, x_3, x_1) = S_3(x_1, x_2, x_3)`, and
        `S_3(x_3, x_1, x_2) = S_3(x_1, x_2, x_3)`. -/
theorem semaev_s3_full_symmetry_and_biquadratic_degree
    {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 x3 : R) :
    (eval (semaevS3Poly A B x1 x2) x3 = semaevS3 A B x1 x2 x3 ∧
     (semaevS3Poly A B x1 x2).length = 3 ∧
     coeff (semaevS3Poly A B x1 x2) 2 = (x1 - x2) ^ 2 ∧
     (∀ i : Nat, 2 ^ (3 - 2) < i → coeff (semaevS3Poly A B x1 x2) i = 0)) ∧
    (semaevS3 A B x2 x1 x3 = semaevS3 A B x1 x2 x3 ∧
     semaevS3 A B x1 x3 x2 = semaevS3 A B x1 x2 x3 ∧
     semaevS3 A B x3 x2 x1 = semaevS3 A B x1 x2 x3 ∧
     semaevS3 A B x2 x3 x1 = semaevS3 A B x1 x2 x3 ∧
     semaevS3 A B x3 x1 x2 = semaevS3 A B x1 x2 x3) := by
  refine ⟨⟨?_, rfl, rfl, ?_⟩, ⟨?_, ?_, ?_, ?_, ?_⟩⟩
  · simp [semaevS3Poly, semaevS3, eval]
    grind only
  · intro i hi
    exact coeff_eq_zero_of_length_le (semaevS3Poly A B x1 x2) i (by simp [semaevS3Poly]; omega)
  · unfold semaevS3; grind only
  · unfold semaevS3; grind only
  · unfold semaevS3; grind only
  · unfold semaevS3; grind only
  · unfold semaevS3; grind only

/-- **Theorem 2 (`semaev_s3_chord_product_universal_identity`):**
    Over ANY commutative ring `R`, whenever `(x_1, y_1)` and `(x_2, y_2)` satisfy the short
    Weierstrass equation `y_1^2 = x_1^3 + A x_1 + B` and `y_2^2 = x_2^3 + A x_2 + B`, the signed
    chord-abscissa factors `C_-` and `C_+` satisfy the exact identity
    `semaevCMinus x1 x2 x3 y1 y2 * semaevCPlus x1 x2 x3 y1 y2 = (x1 - x2)^2 * semaevS3 A B x1 x2 x3`. -/
theorem semaev_s3_chord_product_universal_identity
    {R : Type u} [Lean.Grind.CommRing R]
    (A B x1 x2 x3 y1 y2 : R)
    (hy1 : y1 ^ 2 = x1 ^ 3 + A * x1 + B)
    (hy2 : y2 ^ 2 = x2 ^ 3 + A * x2 + B) :
    semaevCMinus x1 x2 x3 y1 y2 * semaevCPlus x1 x2 x3 y1 y2 =
      (x1 - x2) ^ 2 * semaevS3 A B x1 x2 x3 := by
  unfold semaevCMinus semaevCPlus semaevS3
  have hprod :
      ((x1 - x2) ^ 2 * x3 + (x1 + x2) * (x1 - x2) ^ 2 - (y1 - y2) ^ 2) *
        ((x1 - x2) ^ 2 * x3 + (x1 + x2) * (x1 - x2) ^ 2 - (y1 + y2) ^ 2) =
      ((x1 - x2) ^ 2 * x3 + (x1 + x2) * (x1 - x2) ^ 2 - y1 ^ 2 - y2 ^ 2) ^ 2 -
        4 * (y1 ^ 2) * (y2 ^ 2) := by
    grind only
  rw [hprod, hy1, hy2]
  grind only

/-- **Theorem 3 (`semaev_s3_iff_signed_chord_addition_integral_domain`):**
    Over ANY `IntegralDomain R`, for any Weierstrass curve points `(x_1, y_1), (x_2, y_2)`
    (`y_1^2 = x_1^3 + A x_1 + B`, `y_2^2 = x_2^3 + A x_2 + B`) with distinct abscissae `x_1 ≠ x_2`:
    `semaevS3 A B x1 x2 x3 = 0 ↔ semaevCMinus x1 x2 x3 y1 y2 = 0 ∨ semaevCPlus x1 x2 x3 y1 y2 = 0`,
    and whenever the chord slope `lam` satisfies `(x1 - x2) * lam = y1 - y2` with
    `x3 = lam^2 - x1 - x2` and `y3 = -(lam * (x3 - x1) + y1)`, both `C_- = 0` and
    `y3^2 = x3^3 + A * x3 + B` hold automatically. -/
theorem semaev_s3_iff_signed_chord_addition_integral_domain
    {R : Type u} [IntegralDomain R]
    (A B x1 x2 x3 y1 y2 : R)
    (hy1 : y1 ^ 2 = x1 ^ 3 + A * x1 + B)
    (hy2 : y2 ^ 2 = x2 ^ 3 + A * x2 + B)
    (hne : x1 ≠ x2) :
    (semaevS3 A B x1 x2 x3 = 0 ↔
      semaevCMinus x1 x2 x3 y1 y2 = 0 ∨ semaevCPlus x1 x2 x3 y1 y2 = 0) ∧
    (∀ lam : R, (x1 - x2) * lam = y1 - y2 → x3 = lam ^ 2 - x1 - x2 →
      let y3 := -(lam * (x3 - x1) + y1)
      semaevCMinus x1 x2 x3 y1 y2 = 0 ∧ y3 ^ 2 = x3 ^ 3 + A * x3 + B) := by
  have hid := semaev_s3_chord_product_universal_identity A B x1 x2 x3 y1 y2 hy1 hy2
  have hdiff_sq : (x1 - x2) ^ 2 ≠ 0 := sq_ne_zero (domain_sub_ne_zero hne)
  refine ⟨?_, ?_⟩
  · constructor
    · intro hs3
      rw [hs3] at hid
      have h0 : semaevCMinus x1 x2 x3 y1 y2 * semaevCPlus x1 x2 x3 y1 y2 = 0 := by grind only
      exact IntegralDomain.mul_eq_zero_iff h0
    · intro hchord
      have h0 : semaevCMinus x1 x2 x3 y1 y2 * semaevCPlus x1 x2 x3 y1 y2 = 0 := by
        rcases hchord with hm | hp <;> grind only
      rw [hid] at h0
      rcases IntegralDomain.mul_eq_zero_iff h0 with hsq0 | hs3
      · exact False.elim (hdiff_sq hsq0)
      · exact hs3
  · intro lam hlam hx3
    dsimp only
    have hcm : semaevCMinus x1 x2 x3 y1 y2 = 0 := by
      unfold semaevCMinus
      rw [hx3, ← hlam]
      grind only
    have hy3_curve : (-(lam * (x3 - x1) + y1)) ^ 2 = x3 ^ 3 + A * x3 + B := by
      have hscale :
          (x1 - x2) * ((-(lam * (x3 - x1) + y1)) ^ 2 - (x3 ^ 3 + A * x3 + B)) = 0 := by
        have hy_diff : (y1 - y2) * (y1 + y2) = (x1 - x2) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A) := by
          calc
            (y1 - y2) * (y1 + y2) = y1 ^ 2 - y2 ^ 2 := by grind only
            _ = (x1 ^ 3 + A * x1 + B) - (x2 ^ 3 + A * x2 + B) := by rw [hy1, hy2]
            _ = (x1 - x2) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A) := by grind only
        have hlam_sum : lam * (y1 + y2) = x1 ^ 2 + x1 * x2 + x2 ^ 2 + A := by
          have hm : (x1 - x2) * (lam * (y1 + y2) - (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A)) = 0 := by
            calc
              (x1 - x2) * (lam * (y1 + y2) - (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A))
                = ((x1 - x2) * lam) * (y1 + y2) - (x1 - x2) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A) := by grind only
              _ = (y1 - y2) * (y1 + y2) - (x1 - x2) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A) := by rw [hlam]
              _ = 0 := by rw [hy_diff]; grind only
          rcases IntegralDomain.mul_eq_zero_iff hm with hdx0 | h0
          · exact False.elim (domain_sub_ne_zero hne hdx0)
          · grind only
        have expand_sq :
            (-(lam * (x3 - x1) + y1)) ^ 2 - (x3 ^ 3 + A * x3 + B) =
              lam ^ 2 * (x3 - x1) ^ 2 + 2 * lam * y1 * (x3 - x1) + (y1 ^ 2 - x1 ^ 3 - A * x1 - B) +
              (x1 ^ 3 - x3 ^ 3 + A * (x1 - x3)) := by
          grind only
        rw [expand_sq, hy1]
        have h2y1 : 2 * lam * y1 = lam * (y1 + y2) + lam * (y1 - y2) := by grind only
        have hlamsq : (x1 - x2) * (lam * (y1 - y2)) = (x1 - x2) ^ 2 * lam ^ 2 := by
          calc
            (x1 - x2) * (lam * (y1 - y2)) = ((x1 - x2) * lam) * (y1 - y2) := by grind only
            _ = (y1 - y2) * (y1 - y2) := by rw [hlam]
            _ = ((x1 - x2) * lam) * ((x1 - x2) * lam) := by rw [← hlam]
            _ = (x1 - x2) ^ 2 * lam ^ 2 := by grind only
        calc
          (x1 - x2) * (lam ^ 2 * (x3 - x1) ^ 2 + 2 * lam * y1 * (x3 - x1) +
              (x1 ^ 3 + A * x1 + B - x1 ^ 3 - A * x1 - B) + (x1 ^ 3 - x3 ^ 3 + A * (x1 - x3)))
            = (x1 - x2) * lam ^ 2 * (x3 - x1) ^ 2 +
              (x1 - x2) * (lam * (y1 + y2)) * (x3 - x1) +
              ((x1 - x2) * (lam * (y1 - y2))) * (x3 - x1) +
              (x1 - x2) * (x1 ^ 3 - x3 ^ 3 + A * (x1 - x3)) := by rw [h2y1]; grind only
          _ = (x1 - x2) * lam ^ 2 * (x3 - x1) ^ 2 +
              (x1 - x2) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + A) * (x3 - x1) +
              ((x1 - x2) ^ 2 * lam ^ 2) * (x3 - x1) +
              (x1 - x2) * (x1 ^ 3 - x3 ^ 3 + A * (x1 - x3)) := by rw [hlam_sum, hlamsq]
          _ = 0 := by rw [hx3]; grind only
      rcases IntegralDomain.mul_eq_zero_iff hscale with hdx0 | hcurve0
      · exact False.elim (domain_sub_ne_zero hne hdx0)
      · exact eq_of_sub_eq_zero hcurve0
    exact ⟨hcm, hy3_curve⟩

/-! ## Section 2. Unconditional `A ≠ 0` `S_3` DilationNondeg & `S_4` Bezout/Sylvester Resultant -/

/-- Explicit dilated univariate polynomial `P(u) = S_3(u^2 x_1, u^2 x_2, u^2 x_3; A, B) ∈ R[u]`
    (length `9 ≤ 13`, degree `≤ 8 ≤ 12`, constant term `P(0) = A^2`). -/
def semaevS3DilatedPoly {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 x3 : R) : UniPoly R :=
  [A ^ 2,
   0,
   -(4 * B * (x1 + x2 + x3)),
   0,
   -(2 * A * (x1 * x2 + x1 * x3 + x2 * x3)),
   0,
   0,
   0,
   (x1 - x2) ^ 2 * x3 ^ 2 - 2 * (x1 + x2) * x1 * x2 * x3 + (x1 * x2) ^ 2]

/-- **Theorem 4 (`semaev_s3_unconditional_dilation_nondeg_a_ne_zero`):**
    Over ANY `IntegralDomain R` with `A ≠ 0` (`[DecidableEq R]` for pool filtering), for EVERY
    triple `(x_1, x_2, x_3) ∈ R^3` — with ZERO distinctness, torsion, or Kummer/Galois hypotheses:
    (1) `eval (semaevS3DilatedPoly A B x1 x2 x3) u = semaevS3 A B (u^2 * x1) (u^2 * x2) (u^2 * x3)`
        for all `u ∈ R`, with `(semaevS3DilatedPoly A B x1 x2 x3).length ≤ 13` and
        `∀ i > 12, coeff (semaevS3DilatedPoly A B x1 x2 x3) i = 0` (in fact `∀ i > 8, coeff ... i = 0`);
    (2) `eval (semaevS3DilatedPoly A B x1 x2 x3) 0 = semaevS3 A B 0 0 0 = A^2 ≠ 0` and
        `coeff (semaevS3DilatedPoly A B x1 x2 x3) 0 = A^2 ≠ 0` (unconditionally nonzero in `R[u]`);
    (3) Across ANY `PairwiseDistinct` dilation pool `U : List R`, at most `12` (and at most `8`)
        dilations `u ∈ U` satisfy `semaevS3 A B (u^2 * x1) (u^2 * x2) (u^2 * x3) = 0`. -/
theorem semaev_s3_unconditional_dilation_nondeg_a_ne_zero
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (A B x1 x2 x3 : R) (hA : A ≠ 0) :
    (∀ u : R,
      eval (semaevS3DilatedPoly A B x1 x2 x3) u =
        semaevS3 A B (u ^ 2 * x1) (u ^ 2 * x2) (u ^ 2 * x3)) ∧
    ((semaevS3DilatedPoly A B x1 x2 x3).length ≤ 13 ∧
     (∀ i : Nat, 12 < i → coeff (semaevS3DilatedPoly A B x1 x2 x3) i = 0) ∧
     (∀ i : Nat, 8 < i → coeff (semaevS3DilatedPoly A B x1 x2 x3) i = 0)) ∧
    (eval (semaevS3DilatedPoly A B x1 x2 x3) 0 = semaevS3 A B 0 0 0 ∧
     semaevS3 A B 0 0 0 = A ^ 2 ∧
     coeff (semaevS3DilatedPoly A B x1 x2 x3) 0 = A ^ 2 ∧
     A ^ 2 ≠ 0) ∧
    (∀ U : List R, PairwiseDistinct U →
      let bad := U.filter (fun u => decide (semaevS3 A B (u ^ 2 * x1) (u ^ 2 * x2) (u ^ 2 * x3) = 0))
      bad.length ≤ 12 ∧ bad.length ≤ 8 ∧ U.length - 12 ≤ (U.filter (fun u => !decide (semaevS3 A B (u ^ 2 * x1) (u ^ 2 * x2) (u ^ 2 * x3) = 0))).length) := by
  have heval :
      ∀ u : R,
        eval (semaevS3DilatedPoly A B x1 x2 x3) u =
          semaevS3 A B (u ^ 2 * x1) (u ^ 2 * x2) (u ^ 2 * x3) := by
    intro u
    simp [semaevS3DilatedPoly, semaevS3, eval]
    grind only
  have hcap8 : ∀ i : Nat, 8 < i → coeff (semaevS3DilatedPoly A B x1 x2 x3) i = 0 := by
    intro i hi
    exact coeff_eq_zero_of_length_le (semaevS3DilatedPoly A B x1 x2 x3) i
      (by simp [semaevS3DilatedPoly]; omega)
  have hcap12 : ∀ i : Nat, 12 < i → coeff (semaevS3DilatedPoly A B x1 x2 x3) i = 0 :=
    fun i hi => hcap8 i (by omega)
  have hA2 : A ^ 2 ≠ 0 := sq_ne_zero hA
  have h0_s3 : semaevS3 A B 0 0 0 = A ^ 2 := by
    unfold semaevS3; grind only
  have h0_eval : eval (semaevS3DilatedPoly A B x1 x2 x3) 0 = semaevS3 A B 0 0 0 := by
    rw [heval 0]
    have hz1 : (0 : R) ^ 2 * x1 = 0 := by grind only
    have hz2 : (0 : R) ^ 2 * x2 = 0 := by grind only
    have hz3 : (0 : R) ^ 2 * x3 = 0 := by grind only
    rw [hz1, hz2, hz3]
  refine ⟨heval, ⟨by simp [semaevS3DilatedPoly], hcap12, hcap8⟩,
    ⟨h0_eval, h0_s3, rfl, hA2⟩, ?_⟩
  intro U hpw
  dsimp only
  let pred : R → Bool := fun u => decide (semaevS3 A B (u ^ 2 * x1) (u ^ 2 * x2) (u ^ 2 * x3) = 0)
  have hpw_bad : PairwiseDistinct (U.filter pred) := pairwiseDistinct_filter pred hpw
  have hroots : ∀ u ∈ U.filter pred, eval (semaevS3DilatedPoly A B x1 x2 x3) u = 0 := by
    intro u hu
    rw [heval u]
    exact of_decide_eq_true (List.mem_filter.mp hu).2
  have hnz : (∃ w₀ : R, eval (semaevS3DilatedPoly A B x1 x2 x3) w₀ ≠ 0) ∨
             (∃ i ≤ 8, coeff (semaevS3DilatedPoly A B x1 x2 x3) i ≠ 0) :=
    Or.inl ⟨0, by rw [h0_eval, h0_s3]; exact hA2⟩
  have hle8 : (U.filter pred).length ≤ 8 :=
    bounded_nonzero_poly_root_count_le hcap8 hnz (U.filter pred) hpw_bad hroots
  have hpart := filter_partition_length pred U
  dsimp [pred] at hle8 hpart
  exact ⟨by omega, hle8, by omega⟩

/-- Constructive `2 × 2` Bezout/Sylvester resultant eliminating `U` between
    `a_2 U^2 + a_1 U + a_0` and `b_2 U^2 + b_1 U + b_0`:
    `R_2(a_0, a_1, a_2; b_0, b_1, b_2) = (a_2 b_0 - a_0 b_2)^2 - (a_2 b_1 - a_1 b_2)(a_1 b_0 - a_0 b_1)`. -/
def bezoutRes2 {R : Type u} [Lean.Grind.CommRing R] (a0 a1 a2 b0 b1 b2 : R) : R :=
  (a2 * b0 - a0 * b2) ^ 2 - (a2 * b1 - a1 * b2) * (a1 * b0 - a0 * b1)

/-- Explicit degree-`≤ 1` left Bezout multiplier polynomial `M_F(U)` in `UniPoly R`. -/
def bezoutMulLeftPoly {R : Type u} [Lean.Grind.CommRing R] (a0 a1 a2 b0 b1 b2 : R) : UniPoly R :=
  let p := a2 * b1 - a1 * b2
  let q := a2 * b0 - a0 * b2
  [p * b1 - q * b2, p * b2]

/-- Explicit degree-`≤ 1` right Bezout multiplier polynomial `M_G(U)` in `UniPoly R`. -/
def bezoutMulRightPoly {R : Type u} [Lean.Grind.CommRing R] (a0 a1 a2 b0 b1 b2 : R) : UniPoly R :=
  let p := a2 * b1 - a1 * b2
  let q := a2 * b0 - a0 * b2
  [q * a2 - p * a1, -(p * a2)]

/-- Constructive Semaev 4-summation polynomial `S_4(x_1, x_2, x_3, x_4; A, B)` defined as the
    `2 × 2` Bezout/Sylvester resultant `Res_U(S_3(x_1, x_2, U), S_3(x_3, x_4, U))`. -/
def semaevS4 {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 x3 x4 : R) : R :=
  bezoutRes2
    ((x1 * x2 - A) ^ 2 - 4 * B * (x1 + x2))
    (-(2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B)))
    ((x1 - x2) ^ 2)
    ((x3 * x4 - A) ^ 2 - 4 * B * (x3 + x4))
    (-(2 * ((x3 + x4) * (x3 * x4 + A) + 2 * B)))
    ((x3 - x4) ^ 2)

/-- **Theorem 5 (`semaev_s4_sylvester_resultant_soundness_and_symmetry`):**
    Over ANY commutative ring `R`:
    (1) **Universal Polynomial Bezout Identity (`R_2`):** For all `a_0, a_1, a_2, b_0, b_1, b_2, u : R`,
        `eval (bezoutMulLeftPoly ...) u * (a2 * u^2 + a1 * u + a0) + eval (bezoutMulRightPoly ...) u * (b2 * u^2 + b1 * u + b0) = bezoutRes2 a0 a1 a2 b0 b1 b2`,
        and `bezoutRes2 b0 b1 b2 a0 a1 a2 = bezoutRes2 a0 a1 a2 b0 b1 b2`;
    (2) **`S_4` Common-Root Elimination Soundness:** Whenever there exists `u ∈ R` with
        `semaevS3 A B x1 x2 u = 0` and `semaevS3 A B x3 x4 u = 0`, necessarily
        `semaevS4 A B x1 x2 x3 x4 = 0` (witnessed by explicit linear Bezout multipliers);
    (3) **`S_4` Split-Tree Symmetries:**
        `semaevS4 A B x2 x1 x3 x4 = semaevS4 A B x1 x2 x3 x4` (`x_1 ↔ x_2`),
        `semaevS4 A B x1 x2 x4 x3 = semaevS4 A B x1 x2 x3 x4` (`x_3 ↔ x_4`), and
        `semaevS4 A B x3 x4 x1 x2 = semaevS4 A B x1 x2 x3 x4` (`(x_1, x_2) ↔ (x_3, x_4)`). -/
theorem semaev_s4_sylvester_resultant_soundness_and_symmetry
    {R : Type u} [Lean.Grind.CommRing R] :
    (∀ a0 a1 a2 b0 b1 b2 u : R,
      eval (bezoutMulLeftPoly a0 a1 a2 b0 b1 b2) u * (a2 * u ^ 2 + a1 * u + a0) +
        eval (bezoutMulRightPoly a0 a1 a2 b0 b1 b2) u * (b2 * u ^ 2 + b1 * u + b0) =
      bezoutRes2 a0 a1 a2 b0 b1 b2 ∧
      bezoutRes2 b0 b1 b2 a0 a1 a2 = bezoutRes2 a0 a1 a2 b0 b1 b2) ∧
    (∀ A B x1 x2 x3 x4 u : R,
      semaevS3 A B x1 x2 u = 0 →
      semaevS3 A B x3 x4 u = 0 →
      semaevS4 A B x1 x2 x3 x4 = 0) ∧
    (∀ A B x1 x2 x3 x4 : R,
      semaevS4 A B x2 x1 x3 x4 = semaevS4 A B x1 x2 x3 x4 ∧
      semaevS4 A B x1 x2 x4 x3 = semaevS4 A B x1 x2 x3 x4 ∧
      semaevS4 A B x3 x4 x1 x2 = semaevS4 A B x1 x2 x3 x4) := by
  have hbez :
      ∀ a0 a1 a2 b0 b1 b2 u : R,
        eval (bezoutMulLeftPoly a0 a1 a2 b0 b1 b2) u * (a2 * u ^ 2 + a1 * u + a0) +
          eval (bezoutMulRightPoly a0 a1 a2 b0 b1 b2) u * (b2 * u ^ 2 + b1 * u + b0) =
        bezoutRes2 a0 a1 a2 b0 b1 b2 ∧
        bezoutRes2 b0 b1 b2 a0 a1 a2 = bezoutRes2 a0 a1 a2 b0 b1 b2 := by
    intro a0 a1 a2 b0 b1 b2 u
    constructor
    · simp [bezoutMulLeftPoly, bezoutMulRightPoly, bezoutRes2, eval]
      grind only
    · unfold bezoutRes2
      grind only
  refine ⟨hbez, ?_, ?_⟩
  · intro A B x1 x2 x3 x4 u h12 h34
    let a0 := (x1 * x2 - A) ^ 2 - 4 * B * (x1 + x2)
    let a1 := -(2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B))
    let a2 := (x1 - x2) ^ 2
    let b0 := (x3 * x4 - A) ^ 2 - 4 * B * (x3 + x4)
    let b1 := -(2 * ((x3 + x4) * (x3 * x4 + A) + 2 * B))
    let b2 := (x3 - x4) ^ 2
    have ha_eq : a2 * u ^ 2 + a1 * u + a0 = semaevS3 A B x1 x2 u := by
      dsimp [a0, a1, a2]; unfold semaevS3; grind only
    have hb_eq : b2 * u ^ 2 + b1 * u + b0 = semaevS3 A B x3 x4 u := by
      dsimp [b0, b1, b2]; unfold semaevS3; grind only
    have hid := (hbez a0 a1 a2 b0 b1 b2 u).1
    rw [ha_eq, hb_eq, h12, h34] at hid
    change bezoutRes2 a0 a1 a2 b0 b1 b2 = 0
    grind only
  · intro A B x1 x2 x3 x4
    have hc0_12 : (x2 * x1 - A) ^ 2 - 4 * B * (x2 + x1) = (x1 * x2 - A) ^ 2 - 4 * B * (x1 + x2) := by
      grind only
    have hc1_12 : -(2 * ((x2 + x1) * (x2 * x1 + A) + 2 * B)) = -(2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B)) := by
      grind only
    have hc2_12 : (x2 - x1) ^ 2 = (x1 - x2) ^ 2 := by
      grind only
    have hc0_34 : (x4 * x3 - A) ^ 2 - 4 * B * (x4 + x3) = (x3 * x4 - A) ^ 2 - 4 * B * (x3 + x4) := by
      grind only
    have hc1_34 : -(2 * ((x4 + x3) * (x4 * x3 + A) + 2 * B)) = -(2 * ((x3 + x4) * (x3 * x4 + A) + 2 * B)) := by
      grind only
    have hc2_34 : (x4 - x3) ^ 2 = (x3 - x4) ^ 2 := by
      grind only
    refine ⟨?_, ?_, ?_⟩
    · unfold semaevS4
      rw [hc0_12, hc1_12, hc2_12]
    · unfold semaevS4
      rw [hc0_34, hc1_34, hc2_34]
    · unfold semaevS4
      exact (hbez _ _ _ _ _ _ 0).2

/-! ## Section 3. Direct-Leaf Homomorphic Zero-Scan, Streamed Chunked Multiplicativity, & Modulus-Capped Top-Fold -/

/-- Monic linear root factor `(S - σ) = [-σ, 1]` in `UniPoly R`. -/
def linearRootPoly {R : Type u} [Lean.Grind.CommRing R] (σ : R) : UniPoly R :=
  [-σ, 1]

/-- Nodal evaluation modulus `M(S) = ∏_{σ ∈ nodes} (S - σ)`. -/
def nodalModulus {R : Type u} [Lean.Grind.CommRing R] : List R → UniPoly R
  | [] => [1]
  | σ :: σs => mulPoly (linearRootPoly σ) (nodalModulus σs)

section NodalAndChunkLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem eval_linearRootPoly (σ r : R) :
    eval (linearRootPoly σ) r = r - σ := by
  simp [linearRootPoly, eval]
  grind only

theorem polyDvd_linearRootPoly_iff (σ : R) (P : UniPoly R) :
    PolyDvd (linearRootPoly σ) P ↔ eval P σ = 0 := by
  constructor
  · rintro ⟨Q, hQ⟩
    have he := eval_eq_of_polyEq hQ σ
    rw [eval_mulPoly, eval_linearRootPoly] at he
    rw [he]
    grind only
  · intro he0
    have hrem_spec := (divRemMonic_spec [-σ] P).2.2
    have hrem_len := (divRemMonic_spec [-σ] P).1
    have hrem_hi := (divRemMonic_spec [-σ] P).2.1
    have heval_div := eval_eq_of_polyEq hrem_spec σ
    rw [eval_addPoly, eval_mulPoly] at heval_div
    have hlin : monicPoly [-σ] = linearRootPoly σ := rfl
    rw [hlin, eval_linearRootPoly] at heval_div
    have hrem_eval : eval (remMonic [-σ] P) σ = coeff (remMonic [-σ] P) 0 := by
      cases hr : remMonic [-σ] P with
      | nil => simp [eval, coeff]
      | cons r0 rs =>
        have hrs_nil : rs = [] := by
          rw [hr] at hrem_len
          cases rs with
          | nil => rfl
          | cons _ _ => simp at hrem_len
        subst hrs_nil
        simp [eval, coeff]
        grind only
    rw [he0, hrem_eval] at heval_div
    have hr0 : coeff (remMonic [-σ] P) 0 = 0 := by grind only
    refine ⟨quotMonic [-σ] P, ?_⟩
    intro i
    have hi := hrem_spec i
    rw [coeff_addPoly, hlin] at hi
    have hri0 : coeff (remMonic [-σ] P) i = 0 := by
      cases i with
      | zero => exact hr0
      | succ j => exact hrem_hi (j + 1) (by simp)
    rw [hri0] at hi
    grind only

theorem eval_nodalModulus_zero_of_mem {σ : R} :
    ∀ (nodes : List R), σ ∈ nodes → eval (nodalModulus nodes) σ = 0
  | [], hmem => by simp at hmem
  | a :: as, hmem => by
    simp only [nodalModulus, eval_mulPoly, eval_linearRootPoly]
    rcases List.mem_cons.mp hmem with rfl | htail
    · grind only
    · rw [eval_nodalModulus_zero_of_mem as htail]
      grind only

theorem polyDvd_trans {A B C : UniPoly R} (h1 : PolyDvd A B) (h2 : PolyDvd B C) :
    PolyDvd A C := by
  rcases h1 with ⟨Q1, hQ1⟩
  rcases h2 with ⟨Q2, hQ2⟩
  refine ⟨mulPoly Q1 Q2, ?_⟩
  apply polyEq_trans hQ2
  apply polyEq_trans (polyEq_mul hQ1 (polyEq_refl Q2))
  exact polyEq_mul_assoc_add_distr.2.2 A Q1 Q2

theorem polyDvd_add {F P1 P2 : UniPoly R} (h1 : PolyDvd F P1) (h2 : PolyDvd F P2) :
    PolyDvd F (addPoly P1 P2) := by
  rcases h1 with ⟨Q1, hQ1⟩
  rcases h2 with ⟨Q2, hQ2⟩
  refine ⟨addPoly Q1 Q2, ?_⟩
  intro i
  rw [coeff_addPoly, hQ1 i, hQ2 i, ← coeff_addPoly,
      ← polyEq_mul_assoc_add_distr.1 F Q1 Q2 i]

theorem polyDvd_mul_right {F P : UniPoly R} (h : PolyDvd F P) (W : UniPoly R) :
    PolyDvd F (mulPoly P W) := by
  rcases h with ⟨Q, hQ⟩
  refine ⟨mulPoly Q W, ?_⟩
  apply polyEq_trans (polyEq_mul hQ (polyEq_refl W))
  exact polyEq_mul_assoc_add_distr.2.2 F Q W

theorem polyDvd_mul_left {F P : UniPoly R} (W : UniPoly R) (h : PolyDvd F P) :
    PolyDvd F (mulPoly W P) := by
  rcases polyDvd_mul_right h W with ⟨Q, hQ⟩
  exact ⟨Q, polyEq_trans (polyEq_mul_comm W P) hQ⟩

theorem polyDvd_prodPoly_sub_map_remMonic (fLow : List R) :
    ∀ chunks : List (UniPoly R),
      PolyDvd (monicPoly fLow) (subPoly (prodPoly chunks) (prodPoly (chunks.map (remMonic fLow))))
  | [] => by
    refine ⟨[], ?_⟩
    intro i
    rw [polyEq_mul_comm (monicPoly fLow) [] i]
    simp [prodPoly, coeff_subPoly, mulPoly, coeff]
    grind only
  | G :: Gs => by
    have ih := polyDvd_prodPoly_sub_map_remMonic fLow Gs
    have hG := polyDvd_self_sub_remMonic fLow G
    let RG := remMonic fLow G
    let P1 := prodPoly Gs
    let P2 := prodPoly (Gs.map (remMonic fLow))
    have h1 : PolyDvd (monicPoly fLow) (mulPoly (subPoly G RG) P1) :=
      polyDvd_mul_right hG P1
    have h2 : PolyDvd (monicPoly fLow) (mulPoly RG (subPoly P1 P2)) :=
      polyDvd_mul_left RG ih
    rcases polyDvd_add h1 h2 with ⟨Q, hQ⟩
    refine ⟨Q, ?_⟩
    intro i
    have hi := hQ i
    simp only [List.map, prodPoly]
    change coeff (subPoly (mulPoly G P1) (mulPoly RG P2)) i = coeff (mulPoly (monicPoly fLow) Q) i
    rw [← hi, coeff_addPoly, coeff_subPoly]
    have hl : coeff (mulPoly (subPoly G RG) P1) i = coeff (mulPoly G P1) i - coeff (mulPoly RG P1) i := by
      rw [polyEq_mul_comm (subPoly G RG) P1 i,
          polyEq_mul_assoc_add_distr.2.1 P1 G RG i, coeff_subPoly,
          polyEq_mul_comm P1 G i, polyEq_mul_comm P1 RG i]
    have hr : coeff (mulPoly RG (subPoly P1 P2)) i = coeff (mulPoly RG P1) i - coeff (mulPoly RG P2) i := by
      rw [polyEq_mul_assoc_add_distr.2.1 RG P1 P2 i, coeff_subPoly]
    rw [hl, hr]
    grind only

theorem polyDvd_mul_sub_remMonic_pair (mLow : List R) (A B : UniPoly R) :
    PolyDvd (monicPoly mLow)
      (subPoly (mulPoly A B) (remMonic mLow (mulPoly (remMonic mLow A) (remMonic mLow B)))) := by
  let Ac := remMonic mLow A
  let Bc := remMonic mLow B
  have hA := polyDvd_self_sub_remMonic mLow A
  have hB := polyDvd_self_sub_remMonic mLow B
  have htop := polyDvd_self_sub_remMonic mLow (mulPoly Ac Bc)
  have h1 : PolyDvd (monicPoly mLow) (mulPoly (subPoly A Ac) B) := polyDvd_mul_right hA B
  have h2 : PolyDvd (monicPoly mLow) (mulPoly Ac (subPoly B Bc)) := polyDvd_mul_left Ac hB
  rcases polyDvd_add (polyDvd_add h1 h2) htop with ⟨Q, hQ⟩
  refine ⟨Q, ?_⟩
  intro i
  have hi := hQ i
  rw [← hi, coeff_addPoly, coeff_addPoly, coeff_subPoly, coeff_subPoly]
  have hl : coeff (mulPoly (subPoly A Ac) B) i = coeff (mulPoly A B) i - coeff (mulPoly Ac B) i := by
    rw [polyEq_mul_comm (subPoly A Ac) B i,
        polyEq_mul_assoc_add_distr.2.1 B A Ac i, coeff_subPoly,
        polyEq_mul_comm B A i, polyEq_mul_comm B Ac i]
  have hr : coeff (mulPoly Ac (subPoly B Bc)) i = coeff (mulPoly Ac B) i - coeff (mulPoly Ac Bc) i := by
    rw [polyEq_mul_assoc_add_distr.2.1 Ac B Bc i, coeff_subPoly]
  rw [hl, hr]
  grind only

end NodalAndChunkLemmas

section DomainNodalLemmas

variable {R : Type u} [IntegralDomain R]

theorem eval_nodalModulus_eq_zero_iff (hone : (1 : R) ≠ 0) :
    ∀ (nodes : List R) (r : R), eval (nodalModulus nodes) r = 0 ↔ r ∈ nodes
  | [], r => by
    simp only [nodalModulus, eval]
    have h1 : (1 : R) + r * 0 = 1 := by grind only
    rw [h1]
    exact ⟨fun h => False.elim (hone h), fun h => by simp at h⟩
  | σ :: σs, r => by
    simp only [nodalModulus, eval_mulPoly, eval_linearRootPoly, List.mem_cons]
    constructor
    · intro h0
      rcases IntegralDomain.mul_eq_zero_iff h0 with hrσ | htail
      · exact Or.inl (by grind only)
      · exact Or.inr ((eval_nodalModulus_eq_zero_iff hone σs r).mp htail)
    · rintro (rfl | hmem)
      · grind only
      · rw [(eval_nodalModulus_eq_zero_iff hone σs r).mpr hmem]
        grind only

end DomainNodalLemmas

/-- **Theorem 6 (`homomorphic_leaf_zero_scan_iff_common_factor`):**
    Certifies `R5_1`'s `DirectLeaf_ModCapped_NTT_Resultant` (`0` Lagrange interpolation, `0` Half-GCD):
    Over ANY `IntegralDomain R` (`(1 : R) ≠ 0`, `[DecidableEq R]` for zero-scan filtering), given
    `PairwiseDistinct` evaluation nodes `nodes = [σ_0, ..., σ_{D-1}]`, `M(S) = nodalModulus nodes`,
    and any `C : UniPoly R` with point-value vector `cVals = nodes.map (eval C)`:
    (1) For every `ℓ < nodes.length`, `(S - σ_ℓ)` divides both `M` and `C`
        (`PolyDvd (linearRootPoly nodes[ℓ]) M ∧ PolyDvd (linearRootPoly nodes[ℓ]) C`)
        **iff** `(eval C nodes[ℓ] = 0 ∧ eval M nodes[ℓ] = 0)` **iff** `cVals[ℓ] = 0`;
    (2) Exact common-root set equality: for every `r : R`,
        `(eval M r = 0 ∧ eval C r = 0) ↔ r ∈ nodes.filter (fun σ => decide (eval C σ = 0))`
        **iff** `∃ (ℓ : Nat) (hℓ : ℓ < nodes.length), r = nodes[ℓ] ∧ cVals[ℓ] = 0`,
        and `nodes.filter (fun σ => decide (eval C σ = 0))` is `PairwiseDistinct`. -/
theorem homomorphic_leaf_zero_scan_iff_common_factor
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (hone : (1 : R) ≠ 0)
    (nodes : List R) (hpw : PairwiseDistinct nodes) (C : UniPoly R) :
    let M := nodalModulus nodes
    let cVals := nodes.map (eval C)
    let zeroScan := nodes.filter (fun σ => decide (eval C σ = 0))
    (∀ (ℓ : Nat) (hℓ : ℓ < nodes.length),
      ((PolyDvd (linearRootPoly (nodes[ℓ])) M ∧ PolyDvd (linearRootPoly (nodes[ℓ])) C) ↔
        (eval C (nodes[ℓ]) = 0 ∧ eval M (nodes[ℓ]) = 0)) ∧
      ((eval C (nodes[ℓ]) = 0 ∧ eval M (nodes[ℓ]) = 0) ↔
        cVals[ℓ]'(by simp [cVals]; exact hℓ) = 0)) ∧
    PairwiseDistinct zeroScan ∧
    (∀ r : R,
      ((eval M r = 0 ∧ eval C r = 0) ↔ r ∈ zeroScan) ∧
      (r ∈ zeroScan ↔
        ∃ (ℓ : Nat) (hℓ : ℓ < nodes.length),
          r = nodes[ℓ] ∧ cVals[ℓ]'(by simp [cVals]; exact hℓ) = 0)) := by
  dsimp only
  refine ⟨?_, pairwiseDistinct_filter _ hpw, ?_⟩
  · intro ℓ hℓ
    have hM0 : eval (nodalModulus nodes) (nodes[ℓ]) = 0 :=
      eval_nodalModulus_zero_of_mem nodes (List.getElem_mem hℓ)
    have hdvdM : PolyDvd (linearRootPoly (nodes[ℓ])) (nodalModulus nodes) :=
      (polyDvd_linearRootPoly_iff (nodes[ℓ]) (nodalModulus nodes)).mpr hM0
    constructor
    · constructor
      · rintro ⟨_, hdvdC⟩
        exact ⟨(polyDvd_linearRootPoly_iff (nodes[ℓ]) C).mp hdvdC, hM0⟩
      · rintro ⟨hC0, _⟩
        exact ⟨hdvdM, (polyDvd_linearRootPoly_iff (nodes[ℓ]) C).mpr hC0⟩
    · simp only [List.getElem_map]
      exact ⟨fun h => h.1, fun h => ⟨h, hM0⟩⟩
  · intro r
    constructor
    · constructor
      · rintro ⟨hMr, hCr⟩
        have hmem : r ∈ nodes := (eval_nodalModulus_eq_zero_iff hone nodes r).mp hMr
        exact List.mem_filter.mpr ⟨hmem, decide_eq_true hCr⟩
      · intro hzf
        rcases List.mem_filter.mp hzf with ⟨hmem, hdec⟩
        exact ⟨(eval_nodalModulus_eq_zero_iff hone nodes r).mpr hmem, of_decide_eq_true hdec⟩
    · constructor
      · intro hzf
        rcases List.mem_filter.mp hzf with ⟨hmem, hdec⟩
        rcases List.getElem_of_mem hmem with ⟨ℓ, hℓ, heq⟩
        refine ⟨ℓ, hℓ, heq.symm, ?_⟩
        simp only [List.getElem_map, heq]
        exact of_decide_eq_true hdec
      · rintro ⟨ℓ, hℓ, rfl, hc0⟩
        simp only [List.getElem_map] at hc0
        exact List.mem_filter.mpr ⟨List.getElem_mem hℓ, decide_eq_true hc0⟩

/-- **Theorem 7 (`chunked_product_remainder_multiplicativity`):**
    Certifies `R5_2`'s `StreamedChunk_DirectLeaf_NTT`: over ANY commutative ring `R`, for any
    monic polynomial `F(U) = monicPoly fLow` and list of chunk polynomials `chunks = [G_1, ..., G_B]`:
    (1) **Exact `PolyEq` &Coefficient-List Equality:**
        `PolyEq (remMonic fLow (prodPoly chunks)) (remMonic fLow (prodPoly (chunks.map (remMonic fLow))))`
        and `takePadZero (remMonic fLow (prodPoly chunks)) fLow.length = takePadZero (remMonic fLow (prodPoly (chunks.map (remMonic fLow)))) fLow.length`;
    (2) **Identical Pointwise Evaluation:** For every `u : R`, both remainders evaluate identically;
    (3) **Scalar Bezout Resultant Preservation (`deg F ∈ {1, 2}`):**
        - When `deg F = 1` (`fLow = [f0]`, `F(U) = U + f0`), both remainders have identical degree-0
          scalar resultant `coeff _ 0 = eval (prodPoly chunks) (-f0)`;
        - When `deg F = 2` (`fLow = [f0, f1]`, `F(U) = U^2 + f1 U + f0`), both remainders have
          identical `2 × 2` Bezout resultant `bezoutRes2 f0 f1 1 (coeff _ 0) (coeff _ 1) 0` (which
          equals `eval (prodPoly chunks) r1 * eval (prodPoly chunks) r2` whenever
          `f0 = r1 * r2` and `f1 = -(r1 + r2)`). -/
theorem chunked_product_remainder_multiplicativity
    {R : Type u} [Lean.Grind.CommRing R] :
    (∀ (fLow : List R) (chunks : List (UniPoly R)),
      let remFull := remMonic fLow (prodPoly chunks)
      let remChunked := remMonic fLow (prodPoly (chunks.map (remMonic fLow)))
      PolyEq remFull remChunked ∧
      takePadZero remFull fLow.length = takePadZero remChunked fLow.length ∧
      (∀ u : R, eval remFull u = eval remChunked u)) ∧
    (∀ (f0 : R) (chunks : List (UniPoly R)),
      let remFull := remMonic [f0] (prodPoly chunks)
      let remChunked := remMonic [f0] (prodPoly (chunks.map (remMonic [f0])))
      coeff remFull 0 = coeff remChunked 0 ∧
      coeff remChunked 0 = eval (prodPoly chunks) (-f0)) ∧
    (∀ (f0 f1 : R) (chunks : List (UniPoly R)),
      let remFull := remMonic [f0, f1] (prodPoly chunks)
      let remChunked := remMonic [f0, f1] (prodPoly (chunks.map (remMonic [f0, f1])))
      bezoutRes2 f0 f1 1 (coeff remFull 0) (coeff remFull 1) 0 =
        bezoutRes2 f0 f1 1 (coeff remChunked 0) (coeff remChunked 1) 0 ∧
      (∀ r1 r2 : R, f0 = r1 * r2 → f1 = -(r1 + r2) →
        bezoutRes2 f0 f1 1 (coeff remChunked 0) (coeff remChunked 1) 0 =
          eval (prodPoly chunks) r1 * eval (prodPoly chunks) r2)) := by
  have hmain :
      ∀ (fLow : List R) (chunks : List (UniPoly R)),
        let remFull := remMonic fLow (prodPoly chunks)
        let remChunked := remMonic fLow (prodPoly (chunks.map (remMonic fLow)))
        PolyEq remFull remChunked ∧
        takePadZero remFull fLow.length = takePadZero remChunked fLow.length ∧
        (∀ u : R, eval remFull u = eval remChunked u) := by
    intro fLow chunks
    dsimp only
    have hpeq :
        PolyEq (remMonic fLow (prodPoly chunks))
               (remMonic fLow (prodPoly (chunks.map (remMonic fLow)))) :=
      remMonic_eq_of_dvd_sub fLow (polyDvd_prodPoly_sub_map_remMonic fLow chunks)
    exact ⟨hpeq, takePadZero_eq_of_polyEq fLow.length hpeq, fun u => eval_eq_of_polyEq hpeq u⟩
  refine ⟨hmain, ?_, ?_⟩
  · intro f0 chunks
    dsimp only
    have hpeq := (hmain [f0] chunks).1
    refine ⟨hpeq 0, ?_⟩
    rw [← hpeq 0]
    have hspec := (divRemMonic_spec [f0] (prodPoly chunks)).2.2
    have hhi := (divRemMonic_spec [f0] (prodPoly chunks)).2.1
    have hev := eval_eq_of_polyEq hspec (-f0)
    rw [eval_addPoly, eval_mulPoly] at hev
    have hmon0 : eval (monicPoly [f0]) (-f0) = 0 := by
      simp [monicPoly, eval]; grind only
    have hrem_ev : eval (remMonic [f0] (prodPoly chunks)) (-f0) = coeff (remMonic [f0] (prodPoly chunks)) 0 := by
      have ht := eval_takePadZero_append_lead 0 (remMonic [f0] (prodPoly chunks)) (-f0)
        (fun i hi => hhi i (by simp; omega))
      simp [takePadZero, eval] at ht
      have h1 : coeff (remMonic [f0] (prodPoly chunks)) 0 + (-f0) * 0 =
          coeff (remMonic [f0] (prodPoly chunks)) 0 := by grind only
      rw [h1] at ht
      exact ht.symm
    rw [hmon0, hrem_ev] at hev
    grind only
  · intro f0 f1 chunks
    dsimp only
    have hpeq := (hmain [f0, f1] chunks).1
    refine ⟨by rw [hpeq 0, hpeq 1], ?_⟩
    intro r1 r2 hf0 hf1
    rw [← hpeq 0, ← hpeq 1]
    let P := prodPoly chunks
    let Rrem := remMonic [f0, f1] P
    have hspec := (divRemMonic_spec [f0, f1] P).2.2
    have hhi := (divRemMonic_spec [f0, f1] P).2.1
    have hev_root : ∀ r : R, eval (monicPoly [f0, f1]) r = 0 → eval P r = coeff Rrem 0 + r * coeff Rrem 1 := by
      intro r hr0
      have hev := eval_eq_of_polyEq hspec r
      rw [eval_addPoly, eval_mulPoly, hr0] at hev
      have ht := eval_takePadZero_append_lead 1 Rrem r (fun i hi => hhi i (by simp; omega))
      have hc1 : takePadZero Rrem 1 = [coeff Rrem 0] := by
        cases Rrem with
        | nil => rfl
        | cons c0 _ => rfl
      rw [hc1] at ht
      simp [eval] at ht
      dsimp [Rrem] at ht ⊢
      rw [hev]
      rw [← ht]
      grind only
    have hr1_0 : eval (monicPoly [f0, f1]) r1 = 0 := by
      simp [monicPoly, eval, hf0, hf1]; grind only
    have hr2_0 : eval (monicPoly [f0, f1]) r2 = 0 := by
      simp [monicPoly, eval, hf0, hf1]; grind only
    rw [hev_root r1 hr1_0, hev_root r2 hr2_0]
    unfold bezoutRes2
    rw [hf0, hf1]
    grind only

/-- **Theorem 8 (`modulus_capped_top_fold_preserves_leaf_remainders`):**
    Certifies `R5_1`'s modulus-capped subproduct-tree top-fold (`u_tree_l.root` cap):
    Over ANY commutative ring `R`, whenever a monic leaf polynomial `F_leaf = monicPoly fLow`
    divides the monic subproduct-tree root `M_root = monicPoly mLow`
    (`PolyDvd (monicPoly fLow) (monicPoly mLow)`):
    (1) **Exact Leaf-Remainder Invariance:** For ANY half-products `A, B : UniPoly R`,
        setting `A_cap := remMonic mLow A`, `B_cap := remMonic mLow B`, and
        `topFold := remMonic mLow (mulPoly A_cap B_cap)` yields
        `PolyEq (remMonic fLow topFold) (remMonic fLow (mulPoly A B))` and
        `takePadZero (remMonic fLow topFold) fLow.length = takePadZero (remMonic fLow (mulPoly A B)) fLow.length`;
    (2) **Strict Top-Fold Operand Degree Cap (`m = 6` Split-Tree):**
        `A_cap.length ≤ mLow.length`, `B_cap.length ≤ mLow.length`, `topFold.length ≤ mLow.length`,
        and whenever `mLow.length = 4 * D3` with `1 ≤ D3`, every capped top-fold operand has length
        `≤ 4 * D3 < 8 * D3` (`2×` smaller top-level NTT aperture than uncapped `8 * D3` half-products). -/
theorem modulus_capped_top_fold_preserves_leaf_remainders
    {R : Type u} [Lean.Grind.CommRing R]
    (mLow fLow : List R)
    (hdvd_leaf : PolyDvd (monicPoly fLow) (monicPoly mLow))
    (A B : UniPoly R) :
    let A_cap := remMonic mLow A
    let B_cap := remMonic mLow B
    let topFold := remMonic mLow (mulPoly A_cap B_cap)
    PolyEq (remMonic fLow topFold) (remMonic fLow (mulPoly A B)) ∧
    takePadZero (remMonic fLow topFold) fLow.length =
      takePadZero (remMonic fLow (mulPoly A B)) fLow.length ∧
    (∀ u : R, eval (remMonic fLow topFold) u = eval (remMonic fLow (mulPoly A B)) u) ∧
    (A_cap.length ≤ mLow.length ∧
     B_cap.length ≤ mLow.length ∧
     topFold.length ≤ mLow.length) ∧
    (∀ D3 : Nat, 1 ≤ D3 → mLow.length = 4 * D3 →
      A_cap.length ≤ 4 * D3 ∧ B_cap.length ≤ 4 * D3 ∧ topFold.length ≤ 4 * D3 ∧ 4 * D3 < 8 * D3) := by
  dsimp only
  have hdvd_root :
      PolyDvd (monicPoly mLow)
        (subPoly (mulPoly A B) (remMonic mLow (mulPoly (remMonic mLow A) (remMonic mLow B)))) :=
    polyDvd_mul_sub_remMonic_pair mLow A B
  have hdvd_f :
      PolyDvd (monicPoly fLow)
        (subPoly (mulPoly A B) (remMonic mLow (mulPoly (remMonic mLow A) (remMonic mLow B)))) :=
    polyDvd_trans hdvd_leaf hdvd_root
  have hpeq_sym :
      PolyEq (remMonic fLow (mulPoly A B))
             (remMonic fLow (remMonic mLow (mulPoly (remMonic mLow A) (remMonic mLow B)))) :=
    remMonic_eq_of_dvd_sub fLow hdvd_f
  have hpeq := polyEq_symm hpeq_sym
  have hlenA := (divRemMonic_spec mLow A).1
  have hlenB := (divRemMonic_spec mLow B).1
  have hlenTop := (divRemMonic_spec mLow (mulPoly (remMonic mLow A) (remMonic mLow B))).1
  refine ⟨hpeq, takePadZero_eq_of_polyEq fLow.length hpeq, fun u => eval_eq_of_polyEq hpeq u,
    ⟨hlenA, hlenB, hlenTop⟩, ?_⟩
  intro D3 hD3 hm_eq
  rw [hm_eq] at hlenA hlenB hlenTop
  exact ⟨hlenA, hlenB, hlenTop, by omega⟩

end P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant
