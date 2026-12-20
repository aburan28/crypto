/-!
# Sign-Hypercube Kummer-Walsh Projectors & `A ≠ 0` Multi-Abscissa Square-Class Separation

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization for strictly ordinary
non-special elliptic curves (`A ≠ 0, B ≠ 0`, `j(E) ∉ {0, 1728}`) in Pure Index Calculus:

1. **Sign-Hypercube & Walsh/Kummer Character Orthogonality:**
   - `signHypercube_card_and_mem`: duplicate-free enumeration `signHypercube k : List (List Bool)`
     (`false ↦ +1, true ↦ -1`) of exact cardinality `2^k` and membership `σ ∈ signHypercube k ↔ σ.length = k`.
   - `sign_hypercube_character_orthogonality`: over any `CommRing R`, for length-`k` subset masks `I, J`,
     `∑_{σ ∈ signHypercube k} χ_I(σ) χ_J(σ) = (2 : R)^k` if `I = J` and `0` if `I ≠ J`.

2. **Multilinear & Affine-Linear Radical Projector Isolation:**
   - `radical_projector_isolates_multilinear_coeff`: projecting `F(σ) = ∑_I c_I χ_I(σ)` against `χ_J`
     isolates `(2 : R)^k * c_J`; over any `IntegralDomain R` with `(2 : R) ≠ 0`, vanishing of `F(σ)`
     across `signHypercube k` forces `c_J = 0` for every subset mask `J`.
   - `linear_radical_sum_zero_forces_all_coeffs_zero`: affine-linear radical vanishing
     `c_const + ∑_{j=0}^{k-1} c_j s_j(σ) = 0` across `signHypercube k` forces `c_const = 0` and
     `c_j = 0` for all `j < k`.

3. **`A ≠ 0, B ≠ 0` Single & Pairwise Weierstrass Square-Class Separation:**
   - `cubic_weierstrass_single_radicand_never_scalar_square`: degree-parity proof on `UniPoly R`
     that `g_x(w) = x^3 w^3 + A x w + B` (`x ≠ 0`) has exact odd degree `3` and is never `c * h(w)^2`.
   - `a_ne_zero_multi_abscissa_square_class_separation`: self-contained composition of odd-degree
     single non-squareness with `A ≠ 0, B ≠ 0, (2 : R) ≠ 0` degree-6 square-product rigidity
     (`g_{x_1}(w) g_{x_2}(w) = c * h(w)^2 ⟹ x_1 = x_2` for arbitrary `h : UniPoly R`), certifying
     that any `PairwiseDistinct` list of nonzero abscissae defines pairwise distinct non-trivial
     quadratic square classes.

4. **Transcendental Scaling vs Constant Torsion & Odd-Multiplicity Generic Cores:**
   - `transcendental_scaling_excludes_constant_abscissa`: over `UniPoly R`, `[0, x_i]` (`x_i ≠ 0`)
     has exact degree `1`, never equals any constant `[x_const]`, and evaluates differently on `{0, 1}`.
   - `odd_multiplicity_core_nonempty_of_generic_tuple`: duplicate-free odd-multiplicity core
     `oddMultSupport xs` is nonempty whenever any element occurs with odd multiplicity, and has
     `oddMultSupport xs = xs` (`length = xs.length ≥ 1`) on every nonempty `PairwiseDistinct` tuple.
-/

namespace P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence

/-! ## Section 0. Self-Contained `IntegralDomain`, `PairwiseDistinct`, & List Helpers -/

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

theorem cube_ne_zero {a : R} (ha : a ≠ 0) : a ^ 3 ≠ 0 :=
  pow_ne_zero ha 3

theorem eq_zero_of_sq_eq_zero {a : R} (h : a ^ 2 = 0) : a = 0 := by
  have hmul : a * a = 0 := by grind only
  rcases IntegralDomain.mul_eq_zero_iff hmul with ha | ha <;> exact ha

theorem mul_left_cancel {a b c : R} (ha : a ≠ 0) (h : a * b = a * c) : b = c := by
  have hdiff : a * (b - c) = 0 := by grind only
  rcases IntegralDomain.mul_eq_zero_iff hdiff with ha0 | hbc
  · exact False.elim (ha ha0)
  · grind only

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

theorem filter_eq_self {α : Type u} (pred : α → Bool) :
    ∀ (xs : List α), (∀ x ∈ xs, pred x = true) → xs.filter pred = xs
  | [], _ => rfl
  | x :: xs, hall => by
    simp [List.filter, hall x (by simp),
      filter_eq_self pred xs (fun y hy => hall y (by simp [hy]))]

theorem filter_eq_nil {α : Type u} (pred : α → Bool) :
    ∀ (xs : List α), (∀ x ∈ xs, pred x = false) → xs.filter pred = []
  | [], _ => rfl
  | x :: xs, hall => by
    simp [List.filter, hall x (by simp),
      filter_eq_nil pred xs (fun y hy => hall y (by simp [hy]))]

theorem map_eq_of_mem_eq {α : Type u} {β : Type v} {f g : α → β} :
    ∀ (xs : List α), (∀ x ∈ xs, f x = g x) → xs.map f = xs.map g
  | [], _ => rfl
  | x :: xs, h => by
    simp only [List.map, h x (by simp),
      map_eq_of_mem_eq xs (fun y hy => h y (by simp [hy]))]

theorem pairwiseDistinct_append {α : Type u} :
    ∀ {as bs : List α},
      PairwiseDistinct as →
      PairwiseDistinct bs →
      (∀ a ∈ as, ∀ b ∈ bs, a ≠ b) →
      PairwiseDistinct (as ++ bs)
  | [], _, _, hpb, _ => hpb
  | a :: as, bs, PairwiseDistinct.cons hhead htail, hpb, hdisj => by
    simp only [List.cons_append]
    refine PairwiseDistinct.cons ?_ (pairwiseDistinct_append htail hpb ?_)
    · intro y hy
      rcases List.mem_append.mp hy with hy_as | hy_bs
      · exact hhead y hy_as
      · exact hdisj a (by simp) y hy_bs
    · intro x hx y hy
      exact hdisj x (by simp [hx]) y hy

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

/-! ## Section 1. Sign-Hypercube `signHypercube k` & Walsh/Kummer Character Orthogonality -/

/-- Constructive `2^k` Boolean sign hypercube (`false ↦ +1, true ↦ -1`). -/
def signHypercube : Nat → List (List Bool)
  | 0 => [[]]
  | k + 1 => (signHypercube k).map (fun σ => false :: σ) ++
             (signHypercube k).map (fun σ => true :: σ)

/-- Maps a Boolean sign bit to `{+1, -1} ⊆ R` (`false ↦ 1`, `true ↦ -1`). -/
def boolToSign (R : Type u) [Lean.Grind.CommRing R] (b : Bool) : R :=
  if b then -1 else 1

/-- Sum of elements in a list over a commutative ring `R`. -/
def sumList {R : Type u} [Lean.Grind.CommRing R] : List R → R
  | [] => 0
  | x :: xs => x + sumList xs

/-- Standard inner product of two `List R` vectors. -/
def dotProd {R : Type u} [Lean.Grind.CommRing R] : List R → List R → R
  | x :: xs, y :: ys => x * y + dotProd xs ys
  | _, _ => 0

/-- Walsh/Kummer character `χ_I(σ) = ∏_{j : I[j]=true} (if σ[j] then -1 else 1)`. -/
def chiMask (R : Type u) [Lean.Grind.CommRing R] : List Bool → List Bool → R
  | bI :: Is, bS :: Ss => (if bI then boolToSign R bS else 1) * chiMask R Is Ss
  | _, _ => 1

/-- Bitwise XOR of two Boolean subset masks. -/
def xorMask : List Bool → List Bool → List Bool
  | a :: as, b :: bs => (bne a b) :: xorMask as bs
  | _, _ => []

theorem pairwiseDistinct_prepend_bool (b : Bool) :
    ∀ {xs : List (List Bool)},
      PairwiseDistinct xs → PairwiseDistinct (xs.map (fun σ => b :: σ))
  | [], _ => PairwiseDistinct.nil
  | σ :: _, PairwiseDistinct.cons hhead htail => by
    simp only [List.map]
    refine PairwiseDistinct.cons ?_ (pairwiseDistinct_prepend_bool b htail)
    intro τ hτ
    rcases List.mem_map.mp hτ with ⟨σ', hσ', rfl⟩
    intro heq
    have hss : σ = σ' := by injection heq
    exact hhead σ' hσ' hss

/-- **Theorem 1 (`signHypercube_card_and_mem`):**
    For every dimension `k : Nat`:
    (1) `(signHypercube k).length = 2 ^ k`;
    (2) `PairwiseDistinct (signHypercube k)`;
    (3) `∀ σ : List Bool, σ ∈ signHypercube k ↔ σ.length = k`. -/
theorem signHypercube_card_and_mem (k : Nat) :
    (signHypercube k).length = 2 ^ k ∧
    PairwiseDistinct (signHypercube k) ∧
    (∀ σ : List Bool, σ ∈ signHypercube k ↔ σ.length = k) := by
  induction k with
  | zero =>
    refine ⟨by simp [signHypercube], ?_, ?_⟩
    · exact PairwiseDistinct.cons (fun _ hy => by simp at hy) PairwiseDistinct.nil
    · intro σ
      simp only [signHypercube, List.mem_singleton]
      constructor
      · rintro rfl; rfl
      · intro hlen; cases σ with | nil => rfl | cons _ _ => simp at hlen
  | succ k ih =>
    rcases ih with ⟨hlen, hpw, hmem⟩
    refine ⟨?_, ?_, ?_⟩
    · simp only [signHypercube, List.length_append, List.length_map, hlen, Nat.pow_succ]
      omega
    · simp only [signHypercube]
      refine pairwiseDistinct_append (pairwiseDistinct_prepend_bool false hpw)
        (pairwiseDistinct_prepend_bool true hpw) ?_
      intro a ha b hb heq
      rcases List.mem_map.mp ha with ⟨_, _, rfl⟩
      rcases List.mem_map.mp hb with ⟨_, _, rfl⟩
      injection heq with hbf _
      cases hbf
    · intro σ
      simp only [signHypercube, List.mem_append, List.mem_map]
      constructor
      · rintro (⟨τ, hτ, rfl⟩ | ⟨τ, hτ, rfl⟩) <;>
        · simp [(hmem τ).mp hτ]
      · intro hσ
        cases σ with
        | nil => simp at hσ
        | cons b τ =>
          have hτ : τ ∈ signHypercube k := (hmem τ).mpr (by simp at hσ; omega)
          cases b with
          | false => exact Or.inl ⟨τ, hτ, rfl⟩
          | true => exact Or.inr ⟨τ, hτ, rfl⟩

section CharacterProjectorLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem sumList_append :
    ∀ (xs ys : List R), sumList (xs ++ ys) = sumList xs + sumList ys
  | [], _ => by simp [sumList]; grind only
  | x :: xs, ys => by
    simp only [List.cons_append, sumList, sumList_append xs ys]
    grind only

theorem sumList_smul (c : R) :
    ∀ (xs : List R), sumList (xs.map (fun x => c * x)) = c * sumList xs
  | [] => by simp [sumList]; grind only
  | x :: xs => by
    simp only [List.map, sumList, sumList_smul c xs]
    grind only

theorem sumList_map_smul {α : Type v} (c : R) (f : α → R) :
    ∀ (xs : List α), sumList (xs.map (fun x => c * f x)) = c * sumList (xs.map f)
  | [] => by simp [sumList]; grind only
  | x :: xs => by
    simp only [List.map, sumList, sumList_map_smul c f xs]
    grind only

theorem sumList_add_fn {α : Type v} (f g : α → R) :
    ∀ (xs : List α),
      sumList (xs.map (fun x => f x + g x)) = sumList (xs.map f) + sumList (xs.map g)
  | [] => by simp [sumList]; grind only
  | x :: xs => by
    simp only [List.map, sumList, sumList_add_fn f g xs]
    grind only

theorem sumList_eq_zero_of_mem_zero :
    ∀ (xs : List R), (∀ x ∈ xs, x = 0) → sumList xs = 0
  | [], _ => rfl
  | x :: xs, hzero => by
    simp only [sumList, hzero x (by simp),
      sumList_eq_zero_of_mem_zero xs (fun y hy => hzero y (by simp [hy]))]
    grind only

theorem sumList_map_zero {α : Type v} (f : α → R) (xs : List α)
    (hzero : ∀ x ∈ xs, f x = 0) :
    sumList (xs.map f) = 0 := by
  apply sumList_eq_zero_of_mem_zero
  intro v hv
  rcases List.mem_map.mp hv with ⟨x, hx, rfl⟩
  exact hzero x hx

theorem sumList_swap {α : Type v} {β : Type w} (xs : List α) (ys : List β) (F : α → β → R) :
    sumList (xs.map (fun x => sumList (ys.map (fun y => F x y)))) =
      sumList (ys.map (fun y => sumList (xs.map (fun x => F x y)))) := by
  induction xs with
  | nil =>
    simp only [List.map, sumList]
    symm
    exact sumList_map_zero (fun _ => (0 : R)) ys (fun _ _ => rfl)
  | cons x xs ih =>
    simp only [List.map, sumList, ih]
    symm
    exact sumList_add_fn (fun y => F x y) (fun y => sumList (xs.map (fun x' => F x' y))) ys

theorem sumList_indicator_mem {α : Type v} [DecidableEq α] (val : R) :
    ∀ {xs : List α} {target : α},
      PairwiseDistinct xs →
      target ∈ xs →
      sumList (xs.map (fun x => if x = target then val else 0)) = val
  | [], _, _, hmem => by simp at hmem
  | x :: xs, target, PairwiseDistinct.cons hhead htail, hmem => by
    simp only [List.map, sumList]
    rcases List.mem_cons.mp hmem with htx | hrest
    · rw [← htx]
      simp only [↓reduceIte]
      have hzero : sumList (xs.map (fun y => if y = target then val else 0)) = 0 := by
        apply sumList_map_zero
        intro y hy
        have hne : y ≠ target := fun h => hhead y hy (htx.symm.trans h.symm)
        simp [hne]
      rw [hzero]
      grind only
    · have hne : x ≠ target := fun h => hhead target hrest h
      simp only [hne, ↓reduceIte]
      rw [sumList_indicator_mem val htail hrest]
      grind only

theorem chiMask_mul_eq_xor :
    ∀ (I J σ : List Bool),
      I.length = σ.length →
      J.length = σ.length →
      chiMask R I σ * chiMask R J σ = chiMask R (xorMask I J) σ
  | [], [], [], _, _ => by simp [chiMask, xorMask]; grind only
  | bI :: Is, bJ :: Js, bS :: Ss, hI, hJ => by
    have ih := chiMask_mul_eq_xor Is Js Ss (by simp at hI; omega) (by simp at hJ; omega)
    simp only [chiMask, xorMask]
    have hhead :
        (if bI then boolToSign R bS else 1) * (if bJ then boolToSign R bS else 1) =
        (if bne bI bJ then boolToSign R bS else 1) := by
      cases bI <;> cases bJ <;> cases bS <;> simp [boolToSign] <;> grind only
    calc
      ((if bI then boolToSign R bS else 1) * chiMask R Is Ss) *
          ((if bJ then boolToSign R bS else 1) * chiMask R Js Ss)
        = ((if bI then boolToSign R bS else 1) * (if bJ then boolToSign R bS else 1)) *
            (chiMask R Is Ss * chiMask R Js Ss) := by grind only
      _ = (if bne bI bJ then boolToSign R bS else 1) * chiMask R (xorMask Is Js) Ss := by
            rw [hhead, ih]
  | _ :: _, [], _ :: _, _, hJ => by simp at hJ
  | [], _ :: _, _ :: _, hI, _ => by simp at hI
  | _ :: _, _ :: _, [], hI, _ => by simp at hI
  | [], [], _ :: _, hI, _ => by simp at hI
  | _ :: _, [], [], hI, _ => by simp at hI
  | [], _ :: _, [], _, hJ => by simp at hJ

/-- **Theorem 2 (`sign_hypercube_character_orthogonality`):**
    Over ANY commutative ring `R`, for any dimension `k : Nat` and subset masks `I J : List Bool`
    with `I.length = k` and `J.length = k`:
    (1) `∑_{σ ∈ signHypercube k} χ_I(σ) * χ_J(σ) = if I = J then (2 : R)^k else 0`;
    (2) Explicitly, `I = J ⟹ sum = (2 : R)^k` and `I ≠ J ⟹ sum = 0`, and for every
        `σ ∈ signHypercube k`, `χ_I(σ) * χ_J(σ) = χ_{xorMask I J}(σ)`. -/
theorem sign_hypercube_character_orthogonality
    (k : Nat) (I J : List Bool) (hI : I.length = k) (hJ : J.length = k) :
    (sumList ((signHypercube k).map (fun σ => chiMask R I σ * chiMask R J σ)) =
      if I = J then (2 : R) ^ k else 0) ∧
    (I = J → sumList ((signHypercube k).map (fun σ => chiMask R I σ * chiMask R J σ)) = (2 : R) ^ k) ∧
    (I ≠ J → sumList ((signHypercube k).map (fun σ => chiMask R I σ * chiMask R J σ)) = 0) ∧
    (∀ σ ∈ signHypercube k, chiMask R I σ * chiMask R J σ = chiMask R (xorMask I J) σ) := by
  have hmain :
      sumList ((signHypercube k).map (fun σ => chiMask R I σ * chiMask R J σ)) =
        if I = J then (2 : R) ^ k else 0 := by
    induction k generalizing I J with
    | zero =>
      cases I with
      | cons _ _ => simp at hI
      | nil =>
        cases J with
        | cons _ _ => simp at hJ
        | nil =>
          simp [signHypercube, chiMask, sumList]
          grind only
    | succ k ih =>
      cases I with
      | nil => simp at hI
      | cons bI Is =>
        cases J with
        | nil => simp at hJ
        | cons bJ Js =>
          have hIs : Is.length = k := by simp at hI; omega
          have hJs : Js.length = k := by simp at hJ; omega
          have ih_sub := ih Is Js hIs hJs
          simp only [signHypercube, List.map_append, List.map_map, sumList_append]
          let S_sub : R := sumList ((signHypercube k).map (fun σ => chiMask R Is σ * chiMask R Js σ))
          have hfalse :
              sumList ((signHypercube k).map
                ((fun σ => chiMask R (bI :: Is) σ * chiMask R (bJ :: Js) σ) ∘ (fun σ => false :: σ))) =
              1 * S_sub := by
            dsimp [S_sub]
            rw [← sumList_map_smul 1 (fun σ => chiMask R Is σ * chiMask R Js σ)]
            apply congrArg sumList
            apply map_eq_of_mem_eq
            intro σ _
            dsimp [Function.comp]
            cases bI <;> cases bJ <;> simp [chiMask, boolToSign] <;> grind only
          have htrue :
              sumList ((signHypercube k).map
                ((fun σ => chiMask R (bI :: Is) σ * chiMask R (bJ :: Js) σ) ∘ (fun σ => true :: σ))) =
              ((if bI then (-1 : R) else 1) * (if bJ then (-1 : R) else 1)) * S_sub := by
            dsimp [S_sub]
            rw [← sumList_map_smul ((if bI then (-1 : R) else 1) * (if bJ then (-1 : R) else 1))
                  (fun σ => chiMask R Is σ * chiMask R Js σ)]
            apply congrArg sumList
            apply map_eq_of_mem_eq
            intro σ _
            dsimp [Function.comp]
            cases bI <;> cases bJ <;> simp [chiMask, boolToSign] <;> grind only
          rw [hfalse, htrue]
          dsimp [S_sub]
          rw [ih_sub]
          have hpow : (2 : R) ^ (k + 1) = (2 : R) ^ k + (2 : R) ^ k := by grind
          cases bI <;> cases bJ
          · by_cases hEq : Is = Js
            · subst hEq; simp; rw [hpow]; grind only
            · simp [hEq]; grind only
          · simp; grind only
          · simp; grind only
          · by_cases hEq : Is = Js
            · subst hEq; simp; rw [hpow]; grind only
            · simp [hEq]; grind only
  refine ⟨hmain, ?_, ?_, ?_⟩
  · intro hEq; rw [hmain]; simp [hEq]
  · intro hNe; rw [hmain]; simp [hNe]
  · intro σ hσ
    have hσ_len : σ.length = k := ((signHypercube_card_and_mem k).2.2 σ).mp hσ
    exact chiMask_mul_eq_xor I J σ (by omega) (by omega)

end CharacterProjectorLemmas

/-! ## Section 2. Multilinear & Affine-Linear Radical Projector Coefficient Isolation -/

/-- Full `2^k`-term multilinear Walsh/Kummer radical combination
    `F(σ) = ∑_{I ∈ signHypercube k} c_I * χ_I(σ)`. -/
def multilinearRadicalForm {R : Type u} [Lean.Grind.CommRing R]
    (k : Nat) (coeffFn : List Bool → R) (σ : List Bool) : R :=
  sumList ((signHypercube k).map (fun I => coeffFn I * chiMask R I σ))

/-- **Theorem 3 (`radical_projector_isolates_multilinear_coeff`):**
    (1) **Universal Projector Identity (`CommRing R`):** For every `k : Nat`, coefficient table
        `coeffFn : List Bool → R`, and target mask `J : List Bool` with `J.length = k`,
        `∑_{σ ∈ signHypercube k} χ_J(σ) * multilinearRadicalForm k coeffFn σ = (2 : R)^k * coeffFn J`.
    (2) **Kummer-Galois Vanishing Forces All `2^k` Coefficients Zero (`IntegralDomain R`, `(2 : R) ≠ 0`):**
        If `(2 : R) ≠ 0` and `multilinearRadicalForm k coeffFn σ = 0` for all `σ ∈ signHypercube k`,
        then `(2 : R)^k ≠ 0` and `coeffFn J = 0` for EVERY subset mask `J` of length `k`
        (equivalently every `J ∈ signHypercube k`). -/
theorem radical_projector_isolates_multilinear_coeff :
    (∀ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (coeffFn : List Bool → R) (J : List Bool),
      J.length = k →
      sumList ((signHypercube k).map
        (fun σ => chiMask R J σ * multilinearRadicalForm k coeffFn σ)) =
      (2 : R) ^ k * coeffFn J) ∧
    (∀ {R : Type u} [IntegralDomain R], (2 : R) ≠ 0 →
      ∀ (k : Nat) (coeffFn : List Bool → R),
        (∀ σ ∈ signHypercube k, multilinearRadicalForm k coeffFn σ = 0) →
        (2 : R) ^ k ≠ 0 ∧ ∀ J : List Bool, J.length = k → coeffFn J = 0) := by
  have hproj :
      ∀ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (coeffFn : List Bool → R) (J : List Bool),
        J.length = k →
        sumList ((signHypercube k).map
          (fun σ => chiMask R J σ * multilinearRadicalForm k coeffFn σ)) =
        (2 : R) ^ k * coeffFn J := by
    intro R _ k coeffFn J hJ
    have hrewrite :
        (signHypercube k).map (fun σ => chiMask R J σ * multilinearRadicalForm k coeffFn σ) =
        (signHypercube k).map (fun σ =>
          sumList ((signHypercube k).map (fun I => coeffFn I * (chiMask R I σ * chiMask R J σ)))) := by
      apply map_eq_of_mem_eq
      intro σ _
      unfold multilinearRadicalForm
      rw [← sumList_map_smul (chiMask R J σ) (fun I => coeffFn I * chiMask R I σ)]
      apply congrArg sumList
      apply map_eq_of_mem_eq
      intro I _
      grind only
    rw [hrewrite]
    rw [sumList_swap (signHypercube k) (signHypercube k)
          (fun σ I => coeffFn I * (chiMask R I σ * chiMask R J σ))]
    have hinner :
        (signHypercube k).map
          (fun I => sumList ((signHypercube k).map (fun σ => coeffFn I * (chiMask R I σ * chiMask R J σ)))) =
        (signHypercube k).map
          (fun I => if I = J then (2 : R) ^ k * coeffFn J else 0) := by
      apply map_eq_of_mem_eq
      intro I hI_mem
      have hI_len : I.length = k := ((signHypercube_card_and_mem k).2.2 I).mp hI_mem
      rw [sumList_map_smul (coeffFn I) (fun σ => chiMask R I σ * chiMask R J σ)]
      rw [(sign_hypercube_character_orthogonality (R := R) k I J hI_len hJ).1]
      by_cases hEq : I = J
      · subst hEq; simp; grind only
      · simp [hEq]; grind only
    rw [hinner]
    rcases signHypercube_card_and_mem k with ⟨_, hpw, hmem⟩
    exact sumList_indicator_mem ((2 : R) ^ k * coeffFn J) hpw ((hmem J).mpr hJ)
  refine ⟨hproj, ?_⟩
  intro R _ htwo k coeffFn hzero
  have hpow2 : (2 : R) ^ k ≠ 0 := pow_ne_zero htwo k
  refine ⟨hpow2, ?_⟩
  intro J hJ
  have hp := hproj k coeffFn J hJ
  have hlhs0 :
      sumList ((signHypercube k).map
        (fun σ => chiMask R J σ * multilinearRadicalForm k coeffFn σ)) = 0 := by
    apply sumList_map_zero
    intro σ hσ
    rw [hzero σ hσ]
    grind only
  rw [hlhs0] at hp
  rcases IntegralDomain.mul_eq_zero_iff hp.symm with h20 | hc0
  · exact False.elim (hpow2 h20)
  · exact hc0

/-- Length-`k` all-false mask (`χ_{zeroMask k}(σ) = 1`). -/
def zeroMask : Nat → List Bool
  | 0 => []
  | k + 1 => false :: zeroMask k

/-- Length-`k` singleton mask with `true` solely at index `j < k` (`χ_{unitMask k j}(σ) = s_j(σ)`). -/
def unitMask : Nat → Nat → List Bool
  | 0, _ => []
  | k + 1, 0 => true :: zeroMask k
  | k + 1, j + 1 => false :: unitMask k j

/-- Affine-linear signed radical combination `c_const + ∑_{j=0}^{k-1} coeffs[j] * s_j(σ)`. -/
def affineLinearRadical {R : Type u} [Lean.Grind.CommRing R]
    (c_const : R) (coeffs : List R) (σ : List Bool) : R :=
  c_const + dotProd coeffs (σ.map (boolToSign R))

theorem zeroMask_length : ∀ k : Nat, (zeroMask k).length = k
  | 0 => rfl
  | k + 1 => by simp [zeroMask, zeroMask_length k]

theorem unitMask_length : ∀ (k j : Nat), (unitMask k j).length = k
  | 0, _ => rfl
  | k + 1, 0 => by simp [unitMask, zeroMask_length k]
  | k + 1, j + 1 => by simp [unitMask, unitMask_length k j]

theorem unitMask_ne_zeroMask : ∀ (k j : Nat), j < k → unitMask k j ≠ zeroMask k
  | 0, _, hj => by omega
  | _ + 1, 0, _ => by simp [unitMask, zeroMask]
  | k + 1, j + 1, hj => by
    simp only [unitMask, zeroMask, ne_eq, List.cons.injEq, true_and]
    exact unitMask_ne_zeroMask k j (by omega)

theorem unitMask_inj :
    ∀ (k i j : Nat), i < k → j < k → unitMask k i = unitMask k j → i = j
  | 0, _, _, hi, _, _ => by omega
  | _ + 1, 0, 0, _, _, _ => rfl
  | _ + 1, 0, _ + 1, _, _, heq => by simp [unitMask] at heq
  | _ + 1, _ + 1, 0, _, _, heq => by simp [unitMask] at heq
  | k + 1, i + 1, j + 1, hi, hj, heq => by
    simp only [unitMask, List.cons.injEq, true_and] at heq
    have := unitMask_inj k i j (by omega) (by omega) heq
    omega

theorem chiMask_zeroMask {R : Type u} [Lean.Grind.CommRing R] :
    ∀ (k : Nat) (σ : List Bool), chiMask R (zeroMask k) σ = 1
  | 0, _ => rfl
  | _ + 1, [] => rfl
  | k + 1, _ :: Ss => by
    simp only [zeroMask, chiMask, chiMask_zeroMask k Ss]
    grind only

theorem dotProd_eq_sum_unitMask {R : Type u} [Lean.Grind.CommRing R] :
    ∀ (k : Nat) (coeffs : List R) (σ : List Bool),
      coeffs.length = k →
      σ.length = k →
      dotProd coeffs (σ.map (boolToSign R)) =
        sumList ((List.range k).map (fun j =>
          (match coeffs[j]? with | some c => c | none => 0) * chiMask R (unitMask k j) σ))
  | 0, [], [], _, _ => by simp [dotProd, sumList]
  | k + 1, c :: cs, b :: bs, hc, hσ => by
    have hcs : cs.length = k := by simp at hc; omega
    have hbs : bs.length = k := by simp at hσ; omega
    have ih := dotProd_eq_sum_unitMask k cs bs hcs hbs
    rw [range_succ_eq_zero_cons_map k]
    simp only [List.map, sumList, dotProd, unitMask, chiMask, chiMask_zeroMask]
    rw [ih, List.map_map]
    have htail :
        (List.range k).map
          ((fun j =>
            (match (c :: cs)[j]? with | some c => c | none => 0) *
              chiMask R (unitMask (k + 1) j) (b :: bs)) ∘ (· + 1)) =
        (List.range k).map (fun j =>
          (match cs[j]? with | some c => c | none => 0) * chiMask R (unitMask k j) bs) := by
      apply map_eq_of_mem_eq
      intro j _
      dsimp [Function.comp]
      simp [unitMask, chiMask]
      grind only
    rw [htail]
    simp
    grind only
  | 0, _ :: _, _, hc, _ => by simp at hc
  | 0, [], _ :: _, _, hσ => by simp at hσ
  | _ + 1, [], _, hc, _ => by simp at hc
  | _ + 1, _ :: _, [], _, hσ => by simp at hσ

/-- **Theorem 4 (`linear_radical_sum_zero_forces_all_coeffs_zero`):**
    Specializing Walsh/Kummer sign-hypercube character projection to affine-linear radical forms
    `affineLinearRadical c_const coeffs σ = c_const + ∑_{j=0}^{k-1} coeffs[j] * s_j(σ)`
    (`coeffs.length = k`):
    (1) **Projector Formulas (`CommRing R`):**
        - `∑_{σ ∈ signHypercube k} affineLinearRadical c_const coeffs σ = (2 : R)^k * c_const`;
        - For every `j < k`,
          `∑_{σ ∈ signHypercube k} χ_{unitMask k j}(σ) * affineLinearRadical c_const coeffs σ = (2 : R)^k * coeffs[j]`.
    (2) **Complete Coefficient Vanishing (`IntegralDomain R`, `(2 : R) ≠ 0`):**
        If `affineLinearRadical c_const coeffs σ = 0` for all `σ ∈ signHypercube k`, then
        `c_const = 0`, `∀ (j : Nat) (hj : j < coeffs.length), coeffs[j] = 0`, and `∀ c ∈ coeffs, c = 0`. -/
theorem linear_radical_sum_zero_forces_all_coeffs_zero :
    (∀ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (c_const : R) (coeffs : List R),
      coeffs.length = k →
      sumList ((signHypercube k).map (fun σ => affineLinearRadical c_const coeffs σ)) =
        (2 : R) ^ k * c_const ∧
      ∀ (j : Nat) (hj : j < coeffs.length),
        sumList ((signHypercube k).map
          (fun σ => chiMask R (unitMask k j) σ * affineLinearRadical c_const coeffs σ)) =
        (2 : R) ^ k * coeffs[j]) ∧
    (∀ {R : Type u} [IntegralDomain R], (2 : R) ≠ 0 →
      ∀ (k : Nat) (c_const : R) (coeffs : List R),
        coeffs.length = k →
        (∀ σ ∈ signHypercube k, affineLinearRadical c_const coeffs σ = 0) →
        c_const = 0 ∧
        (∀ (j : Nat) (hj : j < coeffs.length), coeffs[j] = 0) ∧
        (∀ c ∈ coeffs, c = 0)) := by
  have hproj_const :
      ∀ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (c_const : R) (coeffs : List R),
        coeffs.length = k →
        sumList ((signHypercube k).map (fun σ => affineLinearRadical c_const coeffs σ)) =
          (2 : R) ^ k * c_const := by
    intro R _ k c_const coeffs hlen
    have hrew :
        (signHypercube k).map (fun σ => affineLinearRadical c_const coeffs σ) =
        (signHypercube k).map (fun σ =>
          c_const * (chiMask R (zeroMask k) σ * chiMask R (zeroMask k) σ) +
          sumList ((List.range k).map (fun j =>
            (match coeffs[j]? with | some c => c | none => 0) *
              (chiMask R (unitMask k j) σ * chiMask R (zeroMask k) σ)))) := by
      apply map_eq_of_mem_eq
      intro σ hσ
      have hσ_len : σ.length = k := ((signHypercube_card_and_mem k).2.2 σ).mp hσ
      unfold affineLinearRadical
      rw [dotProd_eq_sum_unitMask k coeffs σ hlen hσ_len, chiMask_zeroMask]
      have hm :
          (List.range k).map (fun j =>
            (match coeffs[j]? with | some c => c | none => 0) * chiMask R (unitMask k j) σ) =
          (List.range k).map (fun j =>
            (match coeffs[j]? with | some c => c | none => 0) *
              (chiMask R (unitMask k j) σ * chiMask R (zeroMask k) σ)) := by
        apply map_eq_of_mem_eq
        intro j _
        rw [chiMask_zeroMask]
        grind only
      rw [hm]
      grind only
    rw [hrew, sumList_add_fn]
    rw [sumList_map_smul c_const (fun σ => chiMask R (zeroMask k) σ * chiMask R (zeroMask k) σ)]
    rw [(sign_hypercube_character_orthogonality (R := R) k (zeroMask k) (zeroMask k)
          (zeroMask_length k) (zeroMask_length k)).2.1 rfl]
    rw [sumList_swap (signHypercube k) (List.range k)
          (fun σ j => (match coeffs[j]? with | some c => c | none => 0) *
            (chiMask R (unitMask k j) σ * chiMask R (zeroMask k) σ))]
    have hrest0 :
        sumList ((List.range k).map (fun j =>
          sumList ((signHypercube k).map (fun σ =>
            (match coeffs[j]? with | some c => c | none => 0) *
              (chiMask R (unitMask k j) σ * chiMask R (zeroMask k) σ))))) = 0 := by
      apply sumList_map_zero
      intro j hj
      have hj_lt : j < k := List.mem_range.mp hj
      rw [sumList_map_smul _ (fun σ => chiMask R (unitMask k j) σ * chiMask R (zeroMask k) σ)]
      rw [(sign_hypercube_character_orthogonality (R := R) k (unitMask k j) (zeroMask k)
            (unitMask_length k j) (zeroMask_length k)).2.2.1 (unitMask_ne_zeroMask k j hj_lt)]
      grind only
    rw [hrest0]
    grind only
  have hproj_idx :
      ∀ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (c_const : R) (coeffs : List R),
        coeffs.length = k →
        ∀ (j : Nat) (hj : j < coeffs.length),
          sumList ((signHypercube k).map
            (fun σ => chiMask R (unitMask k j) σ * affineLinearRadical c_const coeffs σ)) =
          (2 : R) ^ k * coeffs[j] := by
    intro R _ k c_const coeffs hlen j hj
    have hj_k : j < k := by omega
    have hrew :
        (signHypercube k).map
          (fun σ => chiMask R (unitMask k j) σ * affineLinearRadical c_const coeffs σ) =
        (signHypercube k).map (fun σ =>
          c_const * (chiMask R (zeroMask k) σ * chiMask R (unitMask k j) σ) +
          sumList ((List.range k).map (fun i =>
            (match coeffs[i]? with | some c => c | none => 0) *
              (chiMask R (unitMask k i) σ * chiMask R (unitMask k j) σ)))) := by
      apply map_eq_of_mem_eq
      intro σ hσ
      have hσ_len : σ.length = k := ((signHypercube_card_and_mem k).2.2 σ).mp hσ
      unfold affineLinearRadical
      rw [dotProd_eq_sum_unitMask k coeffs σ hlen hσ_len, chiMask_zeroMask]
      have hdist :
          chiMask R (unitMask k j) σ *
            sumList ((List.range k).map (fun i =>
              (match coeffs[i]? with | some c => c | none => 0) * chiMask R (unitMask k i) σ)) =
          sumList ((List.range k).map (fun i =>
            (match coeffs[i]? with | some c => c | none => 0) *
              (chiMask R (unitMask k i) σ * chiMask R (unitMask k j) σ))) := by
        rw [← sumList_map_smul (chiMask R (unitMask k j) σ)
              (fun i => (match coeffs[i]? with | some c => c | none => 0) * chiMask R (unitMask k i) σ)]
        apply congrArg sumList
        apply map_eq_of_mem_eq
        intro i _
        grind only
      have hlin :
          chiMask R (unitMask k j) σ *
            (c_const + sumList ((List.range k).map (fun i =>
              (match coeffs[i]? with | some c => c | none => 0) * chiMask R (unitMask k i) σ))) =
          c_const * (1 * chiMask R (unitMask k j) σ) +
            chiMask R (unitMask k j) σ *
              sumList ((List.range k).map (fun i =>
                (match coeffs[i]? with | some c => c | none => 0) * chiMask R (unitMask k i) σ)) := by
        grind only
      rw [hlin, hdist]
    rw [hrew, sumList_add_fn]
    rw [sumList_map_smul c_const (fun σ => chiMask R (zeroMask k) σ * chiMask R (unitMask k j) σ)]
    rw [(sign_hypercube_character_orthogonality (R := R) k (zeroMask k) (unitMask k j)
          (zeroMask_length k) (unitMask_length k j)).2.2.1
          (fun h => unitMask_ne_zeroMask k j hj_k h.symm)]
    rw [sumList_swap (signHypercube k) (List.range k)
          (fun σ i => (match coeffs[i]? with | some c => c | none => 0) *
            (chiMask R (unitMask k i) σ * chiMask R (unitMask k j) σ))]
    have hinner :
        (List.range k).map (fun i =>
          sumList ((signHypercube k).map (fun σ =>
            (match coeffs[i]? with | some c => c | none => 0) *
              (chiMask R (unitMask k i) σ * chiMask R (unitMask k j) σ)))) =
        (List.range k).map (fun i =>
          if i = j then (2 : R) ^ k * coeffs[j] else 0) := by
      apply map_eq_of_mem_eq
      intro i hi
      have hi_k : i < k := List.mem_range.mp hi
      rw [sumList_map_smul _ (fun σ => chiMask R (unitMask k i) σ * chiMask R (unitMask k j) σ)]
      by_cases hij : i = j
      · subst hij
        rw [(sign_hypercube_character_orthogonality (R := R) k (unitMask k i) (unitMask k i)
              (unitMask_length k i) (unitMask_length k i)).2.1 rfl]
        have hget : coeffs[i]? = some (coeffs[i]'hj) := List.getElem?_eq_getElem hj
        rw [hget]
        simp
        grind only
      · have hne_mask : unitMask k i ≠ unitMask k j :=
          fun hm => hij (unitMask_inj k i j hi_k hj_k hm)
        rw [(sign_hypercube_character_orthogonality (R := R) k (unitMask k i) (unitMask k j)
              (unitMask_length k i) (unitMask_length k j)).2.2.1 hne_mask]
        simp [hij]
        grind only
    rw [hinner]
    rw [sumList_indicator_mem ((2 : R) ^ k * coeffs[j]) (pairwiseDistinct_range k)
          (List.mem_range.mpr hj_k)]
    grind only
  refine ⟨fun k c_const coeffs hlen => ⟨hproj_const k c_const coeffs hlen,
    hproj_idx k c_const coeffs hlen⟩, ?_⟩
  intro R _ htwo k c_const coeffs hlen hzero
  have hpow2 : (2 : R) ^ k ≠ 0 := pow_ne_zero htwo k
  have hc0 : c_const = 0 := by
    have hp := hproj_const k c_const coeffs hlen
    have hz : sumList ((signHypercube k).map (fun σ => affineLinearRadical c_const coeffs σ)) = 0 :=
      sumList_map_zero _ _ hzero
    rw [hz] at hp
    rcases IntegralDomain.mul_eq_zero_iff hp.symm with h20 | hc
    · exact False.elim (hpow2 h20)
    · exact hc
  have hj0 : ∀ (j : Nat) (hj : j < coeffs.length), coeffs[j] = 0 := by
    intro j hj
    have hp := hproj_idx k c_const coeffs hlen j hj
    have hz :
        sumList ((signHypercube k).map
          (fun σ => chiMask R (unitMask k j) σ * affineLinearRadical c_const coeffs σ)) = 0 := by
      apply sumList_map_zero
      intro σ hσ
      rw [hzero σ hσ]
      grind only
    rw [hz] at hp
    rcases IntegralDomain.mul_eq_zero_iff hp.symm with h20 | hc
    · exact False.elim (hpow2 h20)
    · exact hc
  refine ⟨hc0, hj0, ?_⟩
  intro c hc
  rcases List.getElem_of_mem hc with ⟨j, hj, rfl⟩
  exact hj0 j hj

/-! ## Section 3. Univariate Polynomials `UniPoly R`, Exact Degree Parity, & `A ≠ 0` Square Separation -/

/-- Univariate polynomial in ascending Horner coefficient order `[c_0, c_1, ..., c_d]`. -/
abbrev UniPoly (R : Type u) := List R

section UniPolyAlgebra

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Horner evaluation of `p = [c_0, ..., c_d]` at `x : R`. -/
def eval : UniPoly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * eval cs x

/-- Monic evaluation of `coeffs ++ [1]` at `x : R`. -/
def evalMonic (coeffs : List R) (x : R) : R :=
  eval (coeffs ++ [1]) x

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

/-- Scalar multiplication `s * p` on `UniPoly R`. -/
def smulPoly (s : R) (p : UniPoly R) : UniPoly R :=
  p.map (fun c => s * c)

/-- Cauchy polynomial multiplication on `UniPoly R`. -/
def mulPoly : UniPoly R → UniPoly R → UniPoly R
  | [], _ => []
  | a :: as, q => addPoly (smulPoly a q) (0 :: mulPoly as q)

/-- Dilated short-Weierstrass cubic radicand `g_x(w) = B + (A x) w + 0 w^2 + x^3 w^3` (`w = u^{-2}`). -/
def weierstrassRadicandPoly (A B x : R) : UniPoly R :=
  [B, A * x, 0, x ^ 3]

theorem polyEq_of_eq {p q : UniPoly R} (h : p = q) : PolyEq p q := by
  subst h; intro _; rfl

theorem eval_weierstrassRadicandPoly (A B x w : R) :
    eval (weierstrassRadicandPoly A B x) w = x ^ 3 * w ^ 3 + A * x * w + B := by
  simp [weierstrassRadicandPoly, eval]
  grind only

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

theorem coeff_smulPoly (s : R) :
    ∀ (p : UniPoly R) (i : Nat), coeff (smulPoly s p) i = s * coeff p i
  | [], _ => by simp [smulPoly, coeff]; grind only
  | _ :: _, 0 => by simp [smulPoly, coeff]
  | _ :: cs, i + 1 => by
    simp only [smulPoly, List.map, coeff]
    exact coeff_smulPoly s cs i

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
  | a :: as, q, 0 => by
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

theorem hasExactDeg_unique {p q : UniPoly R} {d1 d2 : Nat}
    (h1 : HasExactDeg p d1) (h2 : HasExactDeg q d2) (heq : PolyEq p q) :
    d1 = d2 := by
  by_cases hlt : d1 < d2
  · have hz : coeff p d2 = 0 := h1.2 d2 hlt
    rw [heq d2] at hz
    exact False.elim (h2.1 hz)
  · by_cases hgt : d2 < d1
    · have hz : coeff q d1 = 0 := h2.2 d1 hgt
      rw [← heq d1] at hz
      exact False.elim (h1.1 hz)
    · omega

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
      | succ j =>
        simp only [coeff]
        exact hd_gt j (by omega)

end UniPolyAlgebra

section UniPolyDomainDegree

variable {R : Type u} [IntegralDomain R]

theorem hasExactDeg_smul {c : R} {p : UniPoly R} {d : Nat}
    (hc : c ≠ 0) (hp : HasExactDeg p d) :
    HasExactDeg (smulPoly c p) d := by
  refine ⟨?_, ?_⟩
  · rw [coeff_smulPoly]
    exact mul_ne_zero hc hp.1
  · intro i hi
    rw [coeff_smulPoly, hp.2 i hi]
    grind only

theorem hasExactDeg_mul {p q : UniPoly R} {dp dq : Nat}
    (hp : HasExactDeg p dp) (hq : HasExactDeg q dq) :
    HasExactDeg (mulPoly p q) (dp + dq) := by
  refine ⟨?_, ?_⟩
  · rw [coeff_mulPoly_eq_cauchy]
    unfold cauchyCoeff
    have hrewrite :
        (List.range (dp + dq + 1)).map (fun j => coeff p j * coeff q (dp + dq - j)) =
        (List.range (dp + dq + 1)).map (fun j =>
          if j = dp then coeff p dp * coeff q dq else 0) := by
      apply map_eq_of_mem_eq
      intro j _
      by_cases hEq : j = dp
      · subst hEq
        have hsub : j + dq - j = dq := by omega
        simp [hsub]
      · simp only [hEq, ↓reduceIte]
        by_cases hlt : j < dp
        · have hq0 : coeff q (dp + dq - j) = 0 := hq.2 (dp + dq - j) (by omega)
          rw [hq0]; grind only
        · have hp0 : coeff p j = 0 := hp.2 j (by omega)
          rw [hp0]; grind only
    rw [hrewrite]
    have hmem : dp ∈ List.range (dp + dq + 1) := List.mem_range.mpr (by omega)
    rw [sumList_indicator_mem (coeff p dp * coeff q dq) (pairwiseDistinct_range (dp + dq + 1)) hmem]
    exact mul_ne_zero hp.1 hq.1
  · intro i hi
    rw [coeff_mulPoly_eq_cauchy]
    unfold cauchyCoeff
    apply sumList_map_zero
    intro j _
    by_cases hlt : dp < j
    · rw [hp.2 j hlt]; grind only
    · rw [hq.2 (i - j) (by omega)]; grind only

theorem odd_exact_deg_never_scalar_square
    {g : UniPoly R} {k : Nat} (hg : HasExactDeg g (2 * k + 1))
    (c : R) (h : UniPoly R) :
    ¬ PolyEq g (smulPoly c (mulPoly h h)) := by
  intro heq
  cases Classical.em (c = 0) with
  | inl hc0 =>
    have hz : coeff g (2 * k + 1) = 0 := by
      rw [heq (2 * k + 1), coeff_smulPoly, hc0]
      grind only
    exact hg.1 hz
  | inr hc_ne =>
    rcases zero_or_hasExactDeg h with hall0 | ⟨dh, hdh⟩
    · have hz : coeff g (2 * k + 1) = 0 := by
        rw [heq (2 * k + 1), coeff_smulPoly, coeff_mulPoly_eq_cauchy]
        unfold cauchyCoeff
        have hs0 :
            sumList ((List.range (2 * k + 1 + 1)).map
              (fun j => coeff h j * coeff h (2 * k + 1 - j))) = 0 := by
          apply sumList_map_zero
          intro j _
          rw [hall0 j]
          grind only
        rw [hs0]
        grind only
      exact hg.1 hz
    · have hsq_deg : HasExactDeg (smulPoly c (mulPoly h h)) (dh + dh) :=
        hasExactDeg_smul hc_ne (hasExactDeg_mul hdh hdh)
      have hdeg_eq : 2 * k + 1 = dh + dh := hasExactDeg_unique hg hsq_deg heq
      omega

theorem hasExactDeg_weierstrassRadicandPoly (A B x : R) (hx : x ≠ 0) :
    HasExactDeg (weierstrassRadicandPoly A B x) 3 := by
  refine ⟨?_, ?_⟩
  · simp [weierstrassRadicandPoly, coeff]
    exact cube_ne_zero hx
  · intro i hi
    match i with
    | 0 | 1 | 2 | 3 => omega
    | n + 4 => simp [weierstrassRadicandPoly, coeff]

/-- **Theorem 5 (`cubic_weierstrass_single_radicand_never_scalar_square`):**
    Over ANY `IntegralDomain R`, for any Weierstrass parameters `A B : R` and nonzero abscissa
    `x ≠ 0`, the dilated cubic radicand `g_x(w) = weierstrassRadicandPoly A B x` (`x^3 w^3 + A x w + B`)
    has exact odd degree `3` and NEVER equals `c * h(w)^2` (`smulPoly c (mulPoly h h)`) for ANY
    scalar `c : R` (nonzero or zero) and ANY polynomial `h : UniPoly R` — neither up to trailing
    zeros (`PolyEq`) nor as coefficient lists (`=`). -/
theorem cubic_weierstrass_single_radicand_never_scalar_square
    (A B x : R) (hx : x ≠ 0) :
    HasExactDeg (weierstrassRadicandPoly A B x) 3 ∧
    (∀ (c : R) (h : UniPoly R),
      ¬ PolyEq (weierstrassRadicandPoly A B x) (smulPoly c (mulPoly h h))) ∧
    (∀ (c : R) (h : UniPoly R),
      weierstrassRadicandPoly A B x ≠ smulPoly c (mulPoly h h)) := by
  have hdeg := hasExactDeg_weierstrassRadicandPoly A B x hx
  have hno_poly :
      ∀ (c : R) (h : UniPoly R),
        ¬ PolyEq (weierstrassRadicandPoly A B x) (smulPoly c (mulPoly h h)) :=
    fun c h => odd_exact_deg_never_scalar_square (k := 1) hdeg c h
  refine ⟨hdeg, hno_poly, ?_⟩
  intro c h hlist
  exact hno_poly c h (polyEq_of_eq hlist)

/-- Self-contained `UniPoly R` degree-6 square-product rigidity (`Lemma 5.4` over arbitrary `h : UniPoly R`):
    When `(2 : R) ≠ 0, A ≠ 0, B ≠ 0, x1 ≠ 0, x2 ≠ 0`, if `g_{x1}(w) * g_{x2}(w) = c * h(w)^2`
    (`PolyEq`), then `c ≠ 0`, `HasExactDeg h 3`, `coeff h 2 = 0`, and `x1 = x2`. -/
theorem weierstrass_pair_product_sq_implies_eq
    (htwo : (2 : R) ≠ 0) (A B x1 x2 c : R) (h : UniPoly R)
    (hA : A ≠ 0) (hB : B ≠ 0) (hx1 : x1 ≠ 0) (hx2 : x2 ≠ 0)
    (hsq : PolyEq (mulPoly (weierstrassRadicandPoly A B x1) (weierstrassRadicandPoly A B x2))
                  (smulPoly c (mulPoly h h))) :
    c ≠ 0 ∧ HasExactDeg h 3 ∧ coeff h 2 = 0 ∧ x1 = x2 := by
  let g1 := weierstrassRadicandPoly A B x1
  let g2 := weierstrassRadicandPoly A B x2
  have hg1 : HasExactDeg g1 3 := hasExactDeg_weierstrassRadicandPoly A B x1 hx1
  have hg2 : HasExactDeg g2 3 := hasExactDeg_weierstrassRadicandPoly A B x2 hx2
  have hprod_deg : HasExactDeg (mulPoly g1 g2) 6 := hasExactDeg_mul hg1 hg2
  have hc_ne : c ≠ 0 := by
    intro hc0
    have hz : coeff (mulPoly g1 g2) 6 = 0 := by
      rw [hsq 6, coeff_smulPoly, hc0]; grind only
    exact hprod_deg.1 hz
  have hdh3 : HasExactDeg h 3 := by
    rcases zero_or_hasExactDeg h with hall0 | ⟨dh, hdh⟩
    · have hz : coeff (mulPoly g1 g2) 6 = 0 := by
        rw [hsq 6, coeff_smulPoly, coeff_mulPoly_eq_cauchy]
        unfold cauchyCoeff
        have hs0 :
            sumList ((List.range 7).map (fun j => coeff h j * coeff h (6 - j))) = 0 := by
          apply sumList_map_zero
          intro j _
          rw [hall0 j]; grind only
        rw [hs0]; grind only
      exact False.elim (hprod_deg.1 hz)
    · have hsq_deg : HasExactDeg (smulPoly c (mulPoly h h)) (dh + dh) :=
        hasExactDeg_smul hc_ne (hasExactDeg_mul hdh hdh)
      have heq6 : 6 = dh + dh := hasExactDeg_unique hprod_deg hsq_deg hsq
      have hdh_eq : dh = 3 := by omega
      subst hdh_eq
      exact hdh
  have hh4 : coeff h 4 = 0 := hdh3.2 4 (by omega)
  have hh5 : coeff h 5 = 0 := hdh3.2 5 (by omega)
  have hh6 : coeff h 6 = 0 := hdh3.2 6 (by omega)
  have hd6 : x1 ^ 3 * x2 ^ 3 = c * (coeff h 3 * coeff h 3) := by
    have e := hsq 6
    clear hsq hg1 hg2 hprod_deg hdh3
    simp [weierstrassRadicandPoly, coeff_smulPoly, coeff_mulPoly_eq_cauchy,
      cauchyCoeff, List.range_succ, sumList, coeff, hh4, hh5, hh6] at e
    grind only
  have hd5 : (0 : R) = c * (coeff h 2 * coeff h 3 + coeff h 3 * coeff h 2) := by
    have e := hsq 5
    clear hsq hg1 hg2 hprod_deg hdh3 hd6
    simp [weierstrassRadicandPoly, coeff_smulPoly, coeff_mulPoly_eq_cauchy,
      cauchyCoeff, List.range_succ, sumList, coeff, hh4, hh5] at e
    grind only
  have hd2 : (A * x1) * (A * x2) =
      c * (coeff h 0 * coeff h 2 + coeff h 1 * coeff h 1 + coeff h 2 * coeff h 0) := by
    have e := hsq 2
    clear hsq hg1 hg2 hprod_deg hdh3 hd6 hd5
    simp [weierstrassRadicandPoly, coeff_smulPoly, coeff_mulPoly_eq_cauchy,
      cauchyCoeff, List.range_succ, sumList, coeff] at e
    grind only
  have hd1 : B * (A * x2) + (A * x1) * B =
      c * (coeff h 0 * coeff h 1 + coeff h 1 * coeff h 0) := by
    have e := hsq 1
    clear hsq hg1 hg2 hprod_deg hdh3 hd6 hd5 hd2
    simp [weierstrassRadicandPoly, coeff_smulPoly, coeff_mulPoly_eq_cauchy,
      cauchyCoeff, List.range_succ, sumList, coeff] at e
    grind only
  have hd0 : B * B = c * (coeff h 0 * coeff h 0) := by
    have e := hsq 0
    clear hsq hg1 hg2 hprod_deg hdh3 hd6 hd5 hd2 hd1
    simp [weierstrassRadicandPoly, coeff_smulPoly, coeff_mulPoly_eq_cauchy,
      cauchyCoeff, List.range_succ, sumList, coeff] at e
    grind only
  have h2ch3_ne : 2 * (c * coeff h 3) ≠ 0 :=
    mul_ne_zero htwo (mul_ne_zero hc_ne hdh3.1)
  have hh2 : coeff h 2 = 0 := by
    have hm : (2 * (c * coeff h 3)) * coeff h 2 = 0 := by
      clear hsq hg1 hg2 hprod_deg hdh3 hh4 hh5 hh6 hd6 hd2 hd1 hd0
      grind only
    rcases IntegralDomain.mul_eq_zero_iff hm with hl | hr
    · exact False.elim (h2ch3_ne hl)
    · exact hr
  have hid : (A * B) ^ 2 * (x1 - x2) ^ 2 = 0 := by
    clear hsq hg1 hg2 hprod_deg hdh3 hh4 hh5 hh6 hd6 hd5
    grind only
  have hAB2 : (A * B) ^ 2 ≠ 0 := sq_ne_zero (mul_ne_zero hA hB)
  have hdiff2 : (x1 - x2) ^ 2 = 0 := by
    rcases IntegralDomain.mul_eq_zero_iff hid with hl | hr
    · exact False.elim (hAB2 hl)
    · exact hr
  have hdiff : x1 - x2 = 0 := eq_zero_of_sq_eq_zero hdiff2
  have hx_eq : x1 = x2 := by
    clear hsq hg1 hg2 hprod_deg hdh3 hh4 hh5 hh6 hd6 hd5 hd2 hd1 hd0 hid hdiff2
    grind only
  exact ⟨hc_ne, hdh3, hh2, hx_eq⟩

/-- **Theorem 6 (`a_ne_zero_multi_abscissa_square_class_separation`):**
    Over ANY `IntegralDomain R` with `(2 : R) ≠ 0`, on any strictly non-special Weierstrass curve
    with `A ≠ 0` and `B ≠ 0` (`j ∉ {0, 1728}` when nonsingular), for ANY `PairwiseDistinct` list
    `xs : List R` of nonzero abscissae (`∀ x ∈ xs, x ≠ 0`):
    (1) **Single Non-Squareness:** For every `i < xs.length` (and every `x ∈ xs`),
        `g_{xs[i]}(w)` is never `c * h(w)^2` (`¬ PolyEq` and `≠`) for any `c : R, h : UniPoly R`;
    (2) **Pairwise Square-Class Separation:** For every `i < xs.length`, `j < xs.length` with `i ≠ j`,
        `xs[i] ≠ xs[j]` and `g_{xs[i]}(w) * g_{xs[j]}(w)` is never `c * h(w)^2` (`¬ PolyEq` and `≠`)
        for any `c : R, h : UniPoly R`! -/
theorem a_ne_zero_multi_abscissa_square_class_separation
    (htwo : (2 : R) ≠ 0) (A B : R) (hA : A ≠ 0) (hB : B ≠ 0)
    (xs : List R) (hpw : PairwiseDistinct xs) (hnz : ∀ x ∈ xs, x ≠ 0) :
    (∀ (i : Nat) (hi : i < xs.length) (c : R) (h : UniPoly R),
      ¬ PolyEq (weierstrassRadicandPoly A B xs[i]) (smulPoly c (mulPoly h h)) ∧
      weierstrassRadicandPoly A B xs[i] ≠ smulPoly c (mulPoly h h)) ∧
    (∀ (i j : Nat) (hi : i < xs.length) (hj : j < xs.length),
      i ≠ j →
      xs[i] ≠ xs[j] ∧
      ∀ (c : R) (h : UniPoly R),
        ¬ PolyEq (mulPoly (weierstrassRadicandPoly A B xs[i])
                          (weierstrassRadicandPoly A B xs[j]))
                 (smulPoly c (mulPoly h h)) ∧
        mulPoly (weierstrassRadicandPoly A B xs[i])
                (weierstrassRadicandPoly A B xs[j]) ≠
          smulPoly c (mulPoly h h)) := by
  constructor
  · intro i hi c h
    have hxi_ne : xs[i] ≠ 0 := hnz xs[i] (List.getElem_mem hi)
    have hsingle := cubic_weierstrass_single_radicand_never_scalar_square A B xs[i] hxi_ne
    exact ⟨hsingle.2.1 c h, hsingle.2.2 c h⟩
  · intro i j hi hj hij
    have hne : xs[i] ≠ xs[j] := pairwiseDistinct_getElem_ne hpw i j hi hj hij
    have hxi_ne : xs[i] ≠ 0 := hnz xs[i] (List.getElem_mem hi)
    have hxj_ne : xs[j] ≠ 0 := hnz xs[j] (List.getElem_mem hj)
    refine ⟨hne, ?_⟩
    intro c h
    have hno_poly :
        ¬ PolyEq (mulPoly (weierstrassRadicandPoly A B xs[i])
                          (weierstrassRadicandPoly A B xs[j]))
                 (smulPoly c (mulPoly h h)) := by
      intro hsq
      have ⟨_, _, _, heq⟩ :=
        weierstrass_pair_product_sq_implies_eq htwo A B xs[i] xs[j] c h hA hB hxi_ne hxj_ne hsq
      exact hne heq
    exact ⟨hno_poly, fun hlist => hno_poly (polyEq_of_eq hlist)⟩

end UniPolyDomainDegree

/-! ## Section 4. Transcendental Scaling vs Constant Torsion & Odd-Multiplicity Generic Cores -/

/-- Degree-1 scaled transcendental abscissa `x_i * W ∈ R[W]` (`[0, x_i]`). -/
def scaledTranscendentalPoly {R : Type u} [Lean.Grind.CommRing R] (x_i : R) : UniPoly R :=
  [0, x_i]

/-- Constant abscissa polynomial `x_const ∈ R ⊆ R[W]` (`[x_const]`). -/
def constAbscissaPoly {R : Type u} [Lean.Grind.CommRing R] (x_const : R) : UniPoly R :=
  [x_const]

/-- **Theorem 7 (`transcendental_scaling_excludes_constant_abscissa`):**
    Discharges the algebraic contradiction step of the `Constant torsion` row in
    `KAARELSON_FULL_CHAIN_COMPLETION_AUDIT.md`: over ANY `IntegralDomain R`, for any nonzero
    abscissa `x_i ≠ 0` (and any nonzero scalar factor `s ≠ 0`):
    (1) `scaledTranscendentalPoly x_i = [0, x_i]` has `HasExactDeg [0, x_i] 1`;
    (2) For EVERY constant `x_const : R`, `¬ PolyEq [x_const] [0, x_i]`, `[x_const] ≠ [0, x_i]`,
        and `[x_const]` differs from `[0, x_i]` upon evaluation at `0` or `1` in `R`:
        `eval [x_const] 0 ≠ eval [0, x_i] 0 ∨ eval [x_const] 1 ≠ eval [0, x_i] 1`;
    (3) For any nonzero factor `s ≠ 0` and any finite pool `torsionConsts : List R` of constant
        torsion abscissae (such as `2`-torsion abscissae solving `x^3 + A x + B = 0`),
        every `x_const ∈ torsionConsts` satisfies `¬ PolyEq [x_const] [0, s * x_i]`. -/
theorem transcendental_scaling_excludes_constant_abscissa
    {R : Type u} [IntegralDomain R] (x_i : R) (hx : x_i ≠ 0) :
    HasExactDeg (scaledTranscendentalPoly x_i) 1 ∧
    (∀ x_const : R,
      ¬ PolyEq (constAbscissaPoly x_const) (scaledTranscendentalPoly x_i) ∧
      constAbscissaPoly x_const ≠ scaledTranscendentalPoly x_i ∧
      (eval (constAbscissaPoly x_const) 0 ≠ eval (scaledTranscendentalPoly x_i) 0 ∨
       eval (constAbscissaPoly x_const) 1 ≠ eval (scaledTranscendentalPoly x_i) 1)) ∧
    (∀ (s : R), s ≠ 0 → ∀ (torsionConsts : List R),
      ∀ x_const ∈ torsionConsts,
        ¬ PolyEq (constAbscissaPoly x_const) (scaledTranscendentalPoly (s * x_i))) := by
  have hdeg : HasExactDeg (scaledTranscendentalPoly x_i) 1 := by
    refine ⟨by simp [scaledTranscendentalPoly, coeff, hx], ?_⟩
    intro k hk
    match k with
    | 0 | 1 => omega
    | n + 2 => simp [scaledTranscendentalPoly, coeff]
  have hconst :
      ∀ (y : R), y ≠ 0 → ∀ x_const : R,
        ¬ PolyEq (constAbscissaPoly x_const) (scaledTranscendentalPoly y) := by
    intro y hy x_const heq
    have h1 := heq 1
    simp [constAbscissaPoly, scaledTranscendentalPoly, coeff] at h1
    exact hy h1.symm
  refine ⟨hdeg, ?_, ?_⟩
  · intro x_const
    have hnp := hconst x_i hx x_const
    refine ⟨hnp, fun hlist => hnp (polyEq_of_eq hlist), ?_⟩
    cases Classical.em (x_const = 0) with
    | inl hc0 =>
      right
      subst hc0
      simp only [constAbscissaPoly, scaledTranscendentalPoly, eval]
      intro h0
      apply hx
      grind only
    | inr hc_ne =>
      left
      simp only [constAbscissaPoly, scaledTranscendentalPoly, eval]
      intro h0
      apply hc_ne
      grind only
  · intro s hs torsionConsts x_const _
    exact hconst (s * x_i) (mul_ne_zero hs hx) x_const

/-- Occurrence count (multiplicity) of `x` in `xs`. -/
def elemMultiplicity {α : Type u} [DecidableEq α] (x : α) (xs : List α) : Nat :=
  (xs.filter (fun y => decide (y = x))).length

/-- First-occurrence deduplication preserving order and `PairwiseDistinct`. -/
def dedupList {α : Type u} [DecidableEq α] : List α → List α
  | [] => []
  | x :: xs => x :: (dedupList xs).filter (fun y => !decide (y = x))

/-- Duplicate-free list of all elements occurring an odd number of times in `xs`. -/
def oddMultSupport {α : Type u} [DecidableEq α] (xs : List α) : List α :=
  (dedupList xs).filter (fun x => decide (elemMultiplicity x xs % 2 = 1))

theorem mem_dedupList_iff {α : Type u} [DecidableEq α] :
    ∀ (xs : List α) (z : α), z ∈ dedupList xs ↔ z ∈ xs
  | [], z => by simp [dedupList]
  | x :: xs, z => by
    simp only [dedupList, List.mem_cons, List.mem_filter]
    rw [mem_dedupList_iff xs z]
    constructor
    · rintro (rfl | ⟨hz, _⟩)
      · exact Or.inl rfl
      · exact Or.inr hz
    · rintro (rfl | hz)
      · exact Or.inl rfl
      · by_cases hzx : z = x
        · subst hzx; exact Or.inl rfl
        · exact Or.inr ⟨hz, by simp [hzx]⟩

theorem pairwiseDistinct_dedupList {α : Type u} [DecidableEq α] :
    ∀ xs : List α, PairwiseDistinct (dedupList xs)
  | [] => PairwiseDistinct.nil
  | x :: xs => by
    simp only [dedupList]
    refine PairwiseDistinct.cons ?_
      (pairwiseDistinct_filter (fun y => !decide (y = x)) (pairwiseDistinct_dedupList xs))
    intro y hy
    have hneq : (!decide (y = x)) = true := (List.mem_filter.mp hy).2
    intro hxy
    subst hxy
    simp at hneq

theorem dedupList_eq_self_of_pairwiseDistinct {α : Type u} [DecidableEq α] :
    ∀ {xs : List α}, PairwiseDistinct xs → dedupList xs = xs
  | [], _ => rfl
  | x :: xs, PairwiseDistinct.cons hhead htail => by
    simp only [dedupList, dedupList_eq_self_of_pairwiseDistinct htail]
    have hfilt : xs.filter (fun y => !decide (y = x)) = xs := by
      apply filter_eq_self
      intro y hy
      have hyx : y ≠ x := fun h => hhead y hy h.symm
      simp [hyx]
    rw [hfilt]

theorem elemMultiplicity_eq_one_of_pairwiseDistinct {α : Type u} [DecidableEq α] :
    ∀ {xs : List α} {x : α}, PairwiseDistinct xs → x ∈ xs → elemMultiplicity x xs = 1
  | [], _, _, hmem => by simp at hmem
  | y :: ys, x, PairwiseDistinct.cons hhead htail, hmem => by
    unfold elemMultiplicity
    simp only [List.filter]
    rcases List.mem_cons.mp hmem with hxy | hrest
    · rw [hxy]
      simp only [decide_true, List.length_cons]
      have hnil : ys.filter (fun z => decide (z = y)) = [] := by
        apply filter_eq_nil
        intro z hz
        have hzy : z ≠ y := fun h => hhead z hz h.symm
        simp [hzy]
      rw [hnil]
      rfl
    · have hyx : y ≠ x := fun h => hhead x hrest h
      simp only [decide_eq_false hyx]
      exact elemMultiplicity_eq_one_of_pairwiseDistinct htail hrest

/-- **Theorem 8 (`odd_multiplicity_core_nonempty_of_generic_tuple`):**
    For any tuple `xs : List α` (`[DecidableEq α]`):
    (1) `PairwiseDistinct (oddMultSupport xs)` and
        `∀ x : α, x ∈ oddMultSupport xs ↔ (x ∈ xs ∧ elemMultiplicity x xs % 2 = 1)`;
    (2) Whenever `xs` contains at least one element of odd multiplicity
        (`∃ x ∈ xs, elemMultiplicity x xs % 2 = 1`), `oddMultSupport xs ≠ []` and
        `1 ≤ (oddMultSupport xs).length`;
    (3) On any `PairwiseDistinct` tuple `xs` (such as Kaarelson's `GenericF` `6`-tuples),
        `oddMultSupport xs = xs`, `(oddMultSupport xs).length = xs.length`, and
        `xs ≠ [] → 1 ≤ (oddMultSupport xs).length`. -/
theorem odd_multiplicity_core_nonempty_of_generic_tuple {α : Type u} [DecidableEq α]
    (xs : List α) :
    (PairwiseDistinct (oddMultSupport xs) ∧
     ∀ x : α, x ∈ oddMultSupport xs ↔ (x ∈ xs ∧ elemMultiplicity x xs % 2 = 1)) ∧
    ((∃ x ∈ xs, elemMultiplicity x xs % 2 = 1) →
      oddMultSupport xs ≠ [] ∧ 1 ≤ (oddMultSupport xs).length) ∧
    (PairwiseDistinct xs →
      oddMultSupport xs = xs ∧
      (oddMultSupport xs).length = xs.length ∧
      (xs ≠ [] → 1 ≤ (oddMultSupport xs).length)) := by
  have hpw_odd : PairwiseDistinct (oddMultSupport xs) :=
    pairwiseDistinct_filter _ (pairwiseDistinct_dedupList xs)
  have hmem_odd : ∀ x : α, x ∈ oddMultSupport xs ↔ (x ∈ xs ∧ elemMultiplicity x xs % 2 = 1) := by
    intro x
    unfold oddMultSupport
    rw [List.mem_filter, mem_dedupList_iff]
    simp
  refine ⟨⟨hpw_odd, hmem_odd⟩, ?_, ?_⟩
  · rintro ⟨x, hx_mem, hodd⟩
    have hx_in : x ∈ oddMultSupport xs := (hmem_odd x).mpr ⟨hx_mem, hodd⟩
    cases hlist : oddMultSupport xs with
    | nil => rw [hlist] at hx_in; simp at hx_in
    | cons _ _ => simp
  · intro hpw
    have heq : oddMultSupport xs = xs := by
      unfold oddMultSupport
      rw [dedupList_eq_self_of_pairwiseDistinct hpw]
      apply filter_eq_self
      intro x hx
      rw [elemMultiplicity_eq_one_of_pairwiseDistinct hpw hx]
      rfl
    refine ⟨heq, by rw [heq], ?_⟩
    intro hne
    rw [heq]
    cases xs with
    | nil => exact False.elim (hne rfl)
    | cons _ _ => simp

end P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence
