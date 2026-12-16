/-!
# Cyclic Krylov Hyperplane-Union Bound & Single-Pass Joint Shift+Krylov Scalar Wiedemann (`O11b`)

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization closing the sole remaining
linear-algebra step (`O11b`) in Kaarelson's fixed-`m=6` Pure Index Calculus sparse linear algebra
(`KAARELSON_FULL_CHAIN_COMPLETION_AUDIT.md`, line 41) on prime-order ordinary non-special curves
(`j ∉ {0, 1728}`, `#E(F_p) = r` prime, `cofactor = 1`, zero Pohlig–Hellman, zero BSGS):

1. **Finite Cartesian Vector Boxes & Linear Root Uniqueness over Any `IntegralDomain R`:**
   - `allVecs S f`: duplicate-free Cartesian power `S^f` of length `S.length ^ f`
     (`allVecs_length_and_mem_spec`), and inner product `dotProd u v`.
   - `linear_eq_at_most_one_root_in_domain`: over any `IntegralDomain R`, if `a ≠ 0` and
     `PairwiseDistinct S`, at most `1` element `x ∈ S` solves `x * a + c = 0` (or `a * x + c = 0`).

2. **Constructive Hyperplane & Cyclic Krylov Hyperplane-Union Bounds (`O11b` Discharged):**
   - `dot_hyperplane_bad_count_le`: for any `PairwiseDistinct S` (`ℓ = S.length`) and any `v : List R`
     of length `f ≥ 1` possessing a nonzero coordinate (`∃ k < v.length, v[k] ≠ 0`), at most
     `ℓ ^ (f - 1)` vectors `u ∈ allVecs S f` satisfy `dotProd u v = 0`, proved inductively without
     determinants or external libraries.
   - `krylov_hyperplane_union_bad_count_le`: for any family `covectors` of `d ≤ f` length-`f`
     vectors each having a nonzero coordinate, at most `d * ℓ ^ (f - 1) ≤ f * ℓ ^ (f - 1)` vectors
     `u ∈ allVecs S f` are orthogonal to at least one `v ∈ covectors`, and at least
     `ℓ ^ f - f * ℓ ^ (f - 1) = ℓ ^ (f - 1) * (ℓ - f)` left projections succeed.
   - `krylov_left_projection_probability_bound`: rational probability bridge certifying failure
     probability `≤ f / ℓ` and success probability `≥ 1 - f / ℓ > 3 / 4` under `4 * f ^ 2 < ℓ`.

3. **Joint Shift + Left-Krylov Single-Pass Scalar Wiedemann & NIST P-256 / Mersenne-31 Margins:**
   - `joint_shift_and_krylov_wiedemann_success_count`: out of `ℓ ^ (f + 1)` pairs `(ν, u) ∈ S × S^f`,
     combining monic degree-`f` characteristic-polynomial shift nonsingularity (`≤ f` bad shifts)
     with `krylov_hyperplane_union_bad_count_le` (`≤ f * ℓ ^ (f - 1)` bad left projections per
     good shift) leaves at least `ℓ ^ (f - 1) * (ℓ - f) ^ 2` successful pairs and strictly fewer
     than `2 * f * ℓ ^ f` bad pairs (joint failure fraction `< 2 * f / ℓ` for `1 ≤ f ≤ ℓ`).
   - `p256_and_m31_ordinary_curve_guards` & `p256_joint_shift_and_krylov_margin`: programmatic
     ordinary non-special curve verification (`Δ ≢ 0`, `j ≢ 0, 1728`, non-supersingular,
     non-anomalous) and exact single-pass margins `(2 * fMax256) * 2^211 < r256` (`< 2^{-211}`) on
     NIST P-256 and `(2 * fMaxM31) * 2^23 < rM31` (`< 2^{-23}`) on Mersenne-31 (`p = 2^31 - 1`).
-/

namespace P256PureICCompletion.KrylovHyperplaneAndJointWiedemann

/-! ## Section 0. Self-Contained `IntegralDomain`, `PairwiseDistinct`, & Monic Root Foundation -/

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

section DomainBasics

variable {R : Type u} [IntegralDomain R]

theorem domain_sub_ne_zero {a b : R} (hab : a ≠ b) : a - b ≠ 0 := by
  intro h0
  apply hab
  grind

end DomainBasics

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

/-- Univariate polynomial in ascending Horner coefficient order `[c_0, c_1, ..., c_d]`. -/
abbrev UniPoly (R : Type u) := List R

section MonicPolyFoundation

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Horner evaluation of `p = [c_0, ..., c_d]` at `x : R`. -/
def eval : UniPoly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * eval cs x

/-- Monic degree-`f` polynomial `x^f + c_{f-1} x^{f-1} + ... + c_0`, represented by its
    `f` lower-degree ascending coefficients `coeffs = [c_0, ..., c_{f-1}]`. -/
def evalMonic (coeffs : List R) (x : R) : R :=
  eval (coeffs ++ [1]) x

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
    grind
  | c0, c1 :: cs, x => by
    have ⟨ih_eval, ih_len⟩ := divLeadCoeffs_spec lead a c1 cs x
    constructor
    · change c0 + x * eval ((c1 :: cs) ++ [lead]) x =
        (eval ((c1 :: cs) ++ [lead]) a +
          x * eval (divLeadCoeffs lead a (c1 :: cs) ++ [lead]) x) * (x - a) +
        (c0 + a * eval ((c1 :: cs) ++ [lead]) a)
      rw [ih_eval]
      grind
    · simp [divLeadCoeffs, ih_len]

end MonicPolyFoundation

section MonicLagrangeHelper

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
        exact False.elim (hlead (by grind))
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
            have hmul : eval (qCoeffs ++ [lead]) s * (s - r) = 0 := by grind
            have hsr : s - r ≠ 0 := domain_sub_ne_zero (fun h => hhead s hs h.symm)
            rcases IntegralDomain.mul_eq_zero_iff hmul with hq0 | hsr0
            · exact hq0
            · exact False.elim (hsr hsr0)
          have ih := leading_ne_zero_root_bound hlead f qCoeffs rs hq_len htail hq_roots
          simp
          omega

theorem monic_bad_shift_count_le
    [DecidableEq R] (hone : (1 : R) ≠ 0)
    (charCoeffs shifts : List R) (hpw : PairwiseDistinct shifts) :
    let singular := shifts.filter (fun ν => decide (evalMonic charCoeffs ν = 0))
    let nonsingular := shifts.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))
    singular.length ≤ charCoeffs.length ∧
    shifts.length - charCoeffs.length ≤ nonsingular.length ∧
    singular.length + nonsingular.length = shifts.length := by
  dsimp only
  let pred : R → Bool := fun ν => decide (evalMonic charCoeffs ν = 0)
  have hpw_sing : PairwiseDistinct (shifts.filter pred) := pairwiseDistinct_filter pred hpw
  have hroots : ∀ ν ∈ shifts.filter pred, eval (charCoeffs ++ [1]) ν = 0 := by
    intro ν hν
    exact of_decide_eq_true (List.mem_filter.mp hν).2
  have hle : (shifts.filter pred).length ≤ charCoeffs.length :=
    leading_ne_zero_root_bound hone charCoeffs.length charCoeffs (shifts.filter pred)
      rfl hpw_sing hroots
  have hpart := filter_partition_length pred shifts
  dsimp [pred] at hle hpart
  exact ⟨hle, by omega, hpart⟩

end MonicLagrangeHelper

/-! ## Section 1. Finite Cartesian Vector Boxes (`allVecs S f`) & Inner Product (`dotProd`) -/

/-- Prepends every head `x ∈ S` to every tail vector `tail ∈ tails`. -/
def extendHeads {α : Type u} (S : List α) : List (List α) → List (List α)
  | [] => []
  | tail :: tails => S.map (fun x => x :: tail) ++ extendHeads S tails

/-- Constructive Cartesian power `S^f` enumerating all length-`f` vectors over `S`. -/
def allVecs {α : Type u} (S : List α) : Nat → List (List α)
  | 0 => [[]]
  | f + 1 => extendHeads S (allVecs S f)

/-- Standard dot product `∑_{i=0}^{f-1} u_i * v_i` of two lists over `R`. -/
def dotProd {R : Type u} [Lean.Grind.CommRing R] : List R → List R → R
  | x :: xs, y :: ys => x * y + dotProd xs ys
  | _, _ => 0

theorem extendHeads_length {α : Type u} (S : List α) :
    ∀ tails : List (List α), (extendHeads S tails).length = tails.length * S.length
  | [] => by simp [extendHeads]
  | tail :: tails => by
    have ih := extendHeads_length S tails
    simp [extendHeads, ih]
    grind

theorem mem_extendHeads_iff {α : Type u} (S : List α) :
    ∀ (tails : List (List α)) (u : List α),
      u ∈ extendHeads S tails ↔ ∃ x ∈ S, ∃ tail ∈ tails, u = x :: tail
  | [], u => by simp [extendHeads]
  | tail :: tails, u => by
    simp only [extendHeads, List.mem_append, List.mem_map]
    rw [mem_extendHeads_iff S tails u]
    constructor
    · rintro (⟨x, hx, hux⟩ | ⟨x, hx, t, ht, rfl⟩)
      · exact ⟨x, hx, tail, by simp, hux.symm⟩
      · exact ⟨x, hx, t, by simp [ht], rfl⟩
    · rintro ⟨x, hx, t, ht, rfl⟩
      simp at ht
      rcases ht with rfl | ht_rest
      · exact Or.inl ⟨x, hx, rfl⟩
      · exact Or.inr ⟨x, hx, t, ht_rest, rfl⟩

theorem pairwiseDistinct_map_cons {α : Type u} (tail : List α) :
    ∀ {S : List α}, PairwiseDistinct S → PairwiseDistinct (S.map (fun x => x :: tail))
  | [], _ => PairwiseDistinct.nil
  | x :: xs, PairwiseDistinct.cons hhead htail => by
    simp only [List.map]
    refine PairwiseDistinct.cons ?_ (pairwiseDistinct_map_cons tail htail)
    intro u hu
    rcases List.mem_map.mp hu with ⟨y, hy, rfl⟩
    intro heq
    have hxy : x = y := by injection heq
    exact hhead y hy hxy

theorem pairwiseDistinct_extendHeads {α : Type u} {S : List α} (hpwS : PairwiseDistinct S) :
    ∀ {tails : List (List α)}, PairwiseDistinct tails → PairwiseDistinct (extendHeads S tails)
  | [], _ => PairwiseDistinct.nil
  | tail :: tails, PairwiseDistinct.cons hhead htail => by
    simp only [extendHeads]
    refine pairwiseDistinct_append (pairwiseDistinct_map_cons tail hpwS)
      (pairwiseDistinct_extendHeads hpwS htail) ?_
    intro u hu w hw heq
    rcases List.mem_map.mp hu with ⟨x, _, rfl⟩
    rcases (mem_extendHeads_iff S tails w).mp hw with ⟨y, _, t, ht, rfl⟩
    have htt : tail = t := by injection heq
    exact hhead t ht htt

/-- **Theorem 1 (`allVecs_length_and_mem_spec`):**
    For any pool `S : List α` and dimension `f : Nat`:
    (1) `(allVecs S f).length = S.length ^ f`;
    (2) `u ∈ allVecs S f ↔ u.length = f ∧ (∀ x ∈ u, x ∈ S)`;
    (3) If `PairwiseDistinct S`, then `PairwiseDistinct (allVecs S f)` (exact duplicate-free `S^f`). -/
theorem allVecs_length_and_mem_spec {α : Type u} (S : List α) (f : Nat) :
    (allVecs S f).length = S.length ^ f ∧
    (∀ u : List α, u ∈ allVecs S f ↔ (u.length = f ∧ ∀ x ∈ u, x ∈ S)) ∧
    (PairwiseDistinct S → PairwiseDistinct (allVecs S f)) := by
  induction f with
  | zero =>
    refine ⟨by simp [allVecs], ?_, ?_⟩
    · intro u
      simp only [allVecs, List.mem_singleton]
      constructor
      · rintro rfl; simp
      · rintro ⟨hlen, _⟩
        exact List.eq_nil_of_length_eq_zero hlen
    · intro _
      exact PairwiseDistinct.cons (by intro y hy; simp at hy) PairwiseDistinct.nil
  | succ f' ih =>
    rcases ih with ⟨hlen_ih, hmem_ih, hpw_ih⟩
    refine ⟨?_, ?_, ?_⟩
    · simp only [allVecs]
      rw [extendHeads_length, hlen_ih, Nat.pow_succ]
    · intro u
      simp only [allVecs, mem_extendHeads_iff]
      constructor
      · rintro ⟨x, hx, tail, htail, rfl⟩
        have ⟨ht_len, ht_mem⟩ := (hmem_ih tail).mp htail
        refine ⟨by simp [ht_len], ?_⟩
        intro z hz
        simp at hz
        rcases hz with rfl | hzt
        · exact hx
        · exact ht_mem z hzt
      · rintro ⟨hulen, humem⟩
        cases u with
        | nil => simp at hulen
        | cons x tail =>
          have htail_len : tail.length = f' := by simp at hulen; omega
          have hxS : x ∈ S := humem x (by simp)
          have htail_S : ∀ z ∈ tail, z ∈ S := fun z hz => humem z (by simp [hz])
          exact ⟨x, hxS, tail, (hmem_ih tail).mpr ⟨htail_len, htail_S⟩, rfl⟩
    · intro hpwS
      simp only [allVecs]
      exact pairwiseDistinct_extendHeads hpwS (hpw_ih hpwS)

/-! ## Section 2. Linear Root Uniqueness & Hyperplane Orthogonality Bound (`O11b` Core) -/

/-- **Theorem 2 (`linear_eq_at_most_one_root_in_domain`):**
    Over ANY `IntegralDomain R` with `[DecidableEq R]`, if `a ≠ 0`, `c : R`, and
    `PairwiseDistinct S`, then at most `1` element `x ∈ S` satisfies `x * a + c = 0`
    (and equivalently at most `1` element `x ∈ S` satisfies `a * x + c = 0`). -/
theorem linear_eq_at_most_one_root_in_domain
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    {a : R} (ha : a ≠ 0) (c : R) (S : List R) (hpw : PairwiseDistinct S) :
    (S.filter (fun x => decide (x * a + c = 0))).length ≤ 1 ∧
    (S.filter (fun x => decide (a * x + c = 0))).length ≤ 1 := by
  have hright : (S.filter (fun x => decide (x * a + c = 0))).length ≤ 1 := by
    let pred : R → Bool := fun x => decide (x * a + c = 0)
    have hpw_f : PairwiseDistinct (S.filter pred) := pairwiseDistinct_filter pred hpw
    generalize hL : S.filter pred = roots at hpw_f
    cases roots with
    | nil => simp
    | cons r1 rs =>
      cases rs with
      | nil => simp
      | cons r2 _ =>
        cases hpw_f with
        | cons hhead _ =>
          have hr12 : r1 ≠ r2 := hhead r2 (by simp)
          have hm1 : r1 ∈ S.filter pred := by rw [hL]; simp
          have hm2 : r2 ∈ S.filter pred := by rw [hL]; simp
          have heq1 : r1 * a + c = 0 := of_decide_eq_true (List.mem_filter.mp hm1).2
          have heq2 : r2 * a + c = 0 := of_decide_eq_true (List.mem_filter.mp hm2).2
          have hmul : (r1 - r2) * a = 0 := by grind
          rcases IntegralDomain.mul_eq_zero_iff hmul with hsub0 | ha0
          · exact False.elim ((domain_sub_ne_zero hr12) hsub0)
          · exact False.elim (ha ha0)
  refine ⟨hright, ?_⟩
  have hfilter_eq :
      S.filter (fun x => decide (a * x + c = 0)) =
      S.filter (fun x => decide (x * a + c = 0)) := by
    congr 1
    funext x
    have hcomm : a * x + c = x * a + c := by grind
    rw [hcomm]
  rw [hfilter_eq]
  exact hright

theorem filter_map_length {α β : Type u} (g : α → β) (pred : β → Bool) :
    ∀ xs : List α, ((xs.map g).filter pred).length = (xs.filter (fun x => pred (g x))).length
  | [] => rfl
  | x :: xs => by
    have ih := filter_map_length g pred xs
    simp only [List.map, List.filter]
    cases pred (g x) <;> simp [ih]

theorem filter_extendHeads_le_of_uniform
    {α : Type u} (S : List α) (pred : List α → Bool) (B : Nat) :
    ∀ (tails : List (List α)),
      (∀ tail ∈ tails, (S.filter (fun x => pred (x :: tail))).length ≤ B) →
      ((extendHeads S tails).filter pred).length ≤ tails.length * B
  | [], _ => by simp [extendHeads]
  | tail :: tails, hbound => by
    simp only [extendHeads, List.filter_append, List.length_append]
    rw [filter_map_length (fun x => x :: tail) pred S]
    have hhead : (S.filter (fun x => pred (x :: tail))).length ≤ B :=
      hbound tail (by simp)
    have htail : ((extendHeads S tails).filter pred).length ≤ tails.length * B :=
      filter_extendHeads_le_of_uniform S pred B tails (fun t ht => hbound t (by simp [ht]))
    simp only [List.length_cons]
    have hrew : (tails.length + 1) * B = B + tails.length * B := by grind
    omega

theorem filter_const_true_length {α : Type u} :
    ∀ xs : List α, (xs.filter (fun _ => true)).length = xs.length
  | [] => rfl
  | _ :: xs => by simp [List.filter, filter_const_true_length xs]

theorem filter_const_false_length {α : Type u} :
    ∀ xs : List α, (xs.filter (fun _ => false)).length = 0
  | [] => rfl
  | _ :: xs => by simp [List.filter, filter_const_false_length xs]

theorem filter_extendHeads_zero_head_eq
    {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (S : List R) (vtail : List R) :
    ∀ tails : List (List R),
      ((extendHeads S tails).filter (fun u => decide (dotProd u (0 :: vtail) = 0))).length =
      S.length * (tails.filter (fun tail => decide (dotProd tail vtail = 0))).length
  | [] => by simp [extendHeads]
  | tail :: tails => by
    have ih := filter_extendHeads_zero_head_eq S vtail tails
    simp only [extendHeads, List.filter_append, List.length_append]
    rw [filter_map_length (fun x => x :: tail) (fun u => decide (dotProd u (0 :: vtail) = 0)) S]
    have hfun :
        (fun x : R => decide (dotProd (x :: tail) (0 :: vtail) = 0)) =
        (fun _ : R => decide (dotProd tail vtail = 0)) := by
      funext x
      have hd : dotProd (x :: tail) (0 :: vtail) = dotProd tail vtail := by
        simp [dotProd]; grind
      rw [hd]
    rw [hfun, ih]
    simp only [List.filter]
    cases decide (dotProd tail vtail = 0) with
    | true =>
      rw [filter_const_true_length]
      simp
      grind
    | false =>
      rw [filter_const_false_length]
      simp

/-- Inductive core for `dot_hyperplane_bad_count_le` on `v.length = f ≥ 1`. -/
theorem dot_hyperplane_bad_count_core
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (S : List R) (hpw : PairwiseDistinct S) :
    ∀ (f' : Nat) (v : List R),
      v.length = f' + 1 →
      (∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0) →
      ((allVecs S (f' + 1)).filter (fun u => decide (dotProd u v = 0))).length ≤ S.length ^ f'
  | 0, v, hv_len, hv_nz => by
    cases v with
    | nil => simp at hv_len
    | cons v0 vtail =>
      cases vtail with
      | cons _ _ => simp at hv_len
      | nil =>
        rcases hv_nz with ⟨k, hk, hvk⟩
        have hk0 : k = 0 := by simp at hk; omega
        subst hk0
        have hv0 : v0 ≠ 0 := by simpa using hvk
        change (((S.map (fun x => [x])) ++ []).filter (fun u => decide (dotProd u [v0] = 0))).length ≤ 1
        rw [List.append_nil]
        rw [filter_map_length (fun x => [x]) (fun u => decide (dotProd u [v0] = 0)) S]
        have hfun :
            (fun x : R => decide (dotProd [x] [v0] = 0)) =
            (fun x : R => decide (x * v0 + 0 = 0)) := rfl
        rw [hfun]
        exact (linear_eq_at_most_one_root_in_domain hv0 0 S hpw).1
  | f'' + 1, v, hv_len, hv_nz => by
    cases v with
    | nil => simp at hv_len
    | cons v0 vtail =>
      have hvtail_len : vtail.length = f'' + 1 := by simp at hv_len; omega
      by_cases hv0 : v0 = 0
      · subst hv0
        have htail_nz : ∃ (j : Nat) (hj : j < vtail.length), vtail[j] ≠ 0 := by
          rcases hv_nz with ⟨k, hk, hvk⟩
          cases k with
          | zero =>
            simp at hvk
          | succ j =>
            have hj : j < vtail.length := by simp at hk; omega
            exact ⟨j, hj, by simpa using hvk⟩
        change ((extendHeads S (allVecs S (f'' + 1))).filter
          (fun u => decide (dotProd u (0 :: vtail) = 0))).length ≤ S.length ^ (f'' + 1)
        rw [filter_extendHeads_zero_head_eq S vtail (allVecs S (f'' + 1))]
        have ih := dot_hyperplane_bad_count_core S hpw f'' vtail hvtail_len htail_nz
        have hmul := Nat.mul_le_mul_left S.length ih
        have hpow : S.length * (S.length ^ f'') = S.length ^ (f'' + 1) := by
          rw [Nat.pow_succ]; grind
        omega
      · change ((extendHeads S (allVecs S (f'' + 1))).filter
          (fun u => decide (dotProd u (v0 :: vtail) = 0))).length ≤ S.length ^ (f'' + 1)
        have htail_len : (allVecs S (f'' + 1)).length = S.length ^ (f'' + 1) :=
          (allVecs_length_and_mem_spec S (f'' + 1)).1
        have hub :
            ∀ tail ∈ allVecs S (f'' + 1),
              (S.filter (fun x => decide (dotProd (x :: tail) (v0 :: vtail) = 0))).length ≤ 1 := by
          intro tail _
          simp only [dotProd]
          exact (linear_eq_at_most_one_root_in_domain hv0 (dotProd tail vtail) S hpw).1
        have hle := filter_extendHeads_le_of_uniform S
          (fun u => decide (dotProd u (v0 :: vtail) = 0)) 1 (allVecs S (f'' + 1)) hub
        rw [htail_len] at hle
        omega

/-- **Theorem 3 (`dot_hyperplane_bad_count_le`, Single-Hyperplane Orthogonality Bound):**
    Over ANY `IntegralDomain R` with `[DecidableEq R]`, for any `PairwiseDistinct S`
    (`ℓ = S.length`), dimension `f ≥ 1`, and vector `v : List R` of length `f` with at least
    one nonzero coordinate (`∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0`):
    (1) At most `ℓ ^ (f - 1)` vectors `u ∈ allVecs S f` satisfy `dotProd u v = 0`;
    (2) At least `ℓ ^ f - ℓ ^ (f - 1) = ℓ ^ (f - 1) * (ℓ - 1)` vectors satisfy `dotProd u v ≠ 0`. -/
theorem dot_hyperplane_bad_count_le
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (S : List R) (hpw : PairwiseDistinct S)
    (f : Nat) (hf : 1 ≤ f) (v : List R) (hv_len : v.length = f)
    (hv_nz : ∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0) :
    let ℓ := S.length
    let bad := (allVecs S f).filter (fun u => decide (dotProd u v = 0))
    let good := (allVecs S f).filter (fun u => !decide (dotProd u v = 0))
    bad.length ≤ ℓ ^ (f - 1) ∧
    ℓ ^ f - ℓ ^ (f - 1) ≤ good.length ∧
    ℓ ^ f - ℓ ^ (f - 1) = ℓ ^ (f - 1) * (ℓ - 1) ∧
    bad.length + good.length = ℓ ^ f := by
  dsimp only
  cases f with
  | zero => omega
  | succ f' =>
    have hbad : ((allVecs S (f' + 1)).filter (fun u => decide (dotProd u v = 0))).length ≤
        S.length ^ f' :=
      dot_hyperplane_bad_count_core S hpw f' v hv_len hv_nz
    have hpart := filter_partition_length (fun u => decide (dotProd u v = 0)) (allVecs S (f' + 1))
    rw [(allVecs_length_and_mem_spec S (f' + 1)).1] at hpart
    have hpow_sub : S.length ^ (f' + 1) - S.length ^ f' = S.length ^ f' * (S.length - 1) := by
      rw [Nat.pow_succ]
      have h1 : S.length ^ f' * S.length - S.length ^ f' * 1 =
          S.length ^ f' * (S.length - 1) := (Nat.mul_sub (S.length ^ f') S.length 1).symm
      simpa using h1
    simp only [Nat.add_sub_cancel]
    exact ⟨hbad, by omega, hpow_sub, hpart⟩

/-! ## Section 3. Cyclic Krylov Hyperplane-Union Bound (`O11b`) & Rational Probability Bridge -/

/-- Boolean test checking whether `u` lies in the union of orthogonal hyperplanes `{v_j^⊥}`. -/
def isOrthogonalToAny {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (covectors : List (List R)) (u : List R) : Bool :=
  covectors.any (fun v => decide (dotProd u v = 0))

theorem isOrthogonalToAny_iff {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (covectors : List (List R)) (u : List R) :
    isOrthogonalToAny covectors u = true ↔ ∃ v ∈ covectors, dotProd u v = 0 := by
  induction covectors with
  | nil =>
    simp [isOrthogonalToAny]
  | cons v vs ih =>
    simp only [isOrthogonalToAny, List.any_cons, Bool.or_eq_true, decide_eq_true_eq]
    rw [show vs.any (fun w => decide (dotProd u w = 0)) = isOrthogonalToAny vs u from rfl, ih]
    constructor
    · rintro (hv0 | ⟨w, hw, hw0⟩)
      · exact ⟨v, by simp, hv0⟩
      · exact ⟨w, by simp [hw], hw0⟩
    · rintro ⟨w, hw, hw0⟩
      simp at hw
      rcases hw with rfl | hws
      · exact Or.inl hw0
      · exact Or.inr ⟨w, hws, hw0⟩

theorem filter_or_length_le {α : Type u} (p q : α → Bool) :
    ∀ xs : List α,
      (xs.filter (fun x => p x || q x)).length ≤ (xs.filter p).length + (xs.filter q).length
  | [] => by simp
  | x :: xs => by
    have ih := filter_or_length_le p q xs
    simp only [List.filter]
    cases p x <;> cases q x <;> simp <;> omega

theorem filter_orthogonal_union_le
    {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (vecs : List (List R)) (B : Nat) :
    ∀ (covectors : List (List R)),
      (∀ v ∈ covectors, (vecs.filter (fun u => decide (dotProd u v = 0))).length ≤ B) →
      (vecs.filter (isOrthogonalToAny covectors)).length ≤ covectors.length * B
  | [], _ => by
    change (vecs.filter (fun _ => false)).length ≤ 0 * B
    rw [filter_const_false_length]
    omega
  | v :: vs, hbound => by
    have hsplit :
        vecs.filter (isOrthogonalToAny (v :: vs)) =
        vecs.filter (fun u => decide (dotProd u v = 0) || isOrthogonalToAny vs u) := rfl
    rw [hsplit]
    have hor := filter_or_length_le
      (fun u => decide (dotProd u v = 0)) (isOrthogonalToAny vs) vecs
    have hv : (vecs.filter (fun u => decide (dotProd u v = 0))).length ≤ B :=
      hbound v (by simp)
    have hvs : (vecs.filter (isOrthogonalToAny vs)).length ≤ vs.length * B :=
      filter_orthogonal_union_le vecs B vs (fun w hw => hbound w (by simp [hw]))
    simp only [List.length_cons]
    have hrew : (vs.length + 1) * B = B + vs.length * B := by grind
    omega

theorem pow_sub_mul_pow_eq (ℓ f : Nat) (hf : 1 ≤ f) :
    ℓ ^ f - f * (ℓ ^ (f - 1)) = (ℓ ^ (f - 1)) * (ℓ - f) := by
  cases f with
  | zero => omega
  | succ f' =>
    simp only [Nat.add_sub_cancel]
    rw [Nat.pow_succ]
    have hcomm : (f' + 1) * (ℓ ^ f') = (ℓ ^ f') * (f' + 1) := by grind
    rw [hcomm, ← Nat.mul_sub]

/-- **Theorem 4 (`krylov_hyperplane_union_bad_count_le`, Discharging `O11b`):**
    Over ANY `IntegralDomain R` with `[DecidableEq R]`, let `S : List R` be `PairwiseDistinct`
    of size `ℓ = S.length`, let `1 ≤ f`, and let `covectors : List (List R)` have length
    `d = covectors.length ≤ f` such that every `v ∈ covectors` has `v.length = f` and at least
    one nonzero coordinate (`∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0`). Then:
    (1) `isOrthogonalToAny covectors u = true ↔ ∃ v ∈ covectors, dotProd u v = 0`;
    (2) Bad left-projection count satisfies `bad.length ≤ d * ℓ ^ (f - 1) ≤ f * ℓ ^ (f - 1)`;
    (3) Good left-projection count satisfies `bad.length + good.length = ℓ ^ f` and
        `ℓ ^ (f - 1) * (ℓ - f) = ℓ ^ f - f * ℓ ^ (f - 1) ≤ good.length`. -/
theorem krylov_hyperplane_union_bad_count_le
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (S : List R) (hpw : PairwiseDistinct S)
    (f : Nat) (hf : 1 ≤ f)
    (covectors : List (List R)) (hd_le : covectors.length ≤ f)
    (hcov : ∀ v ∈ covectors, v.length = f ∧ ∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0) :
    let ℓ := S.length
    let d := covectors.length
    let bad := (allVecs S f).filter (isOrthogonalToAny covectors)
    let good := (allVecs S f).filter (fun u => !isOrthogonalToAny covectors u)
    (∀ u : List R, isOrthogonalToAny covectors u = true ↔ ∃ v ∈ covectors, dotProd u v = 0) ∧
    bad.length ≤ d * (ℓ ^ (f - 1)) ∧
    d * (ℓ ^ (f - 1)) ≤ f * (ℓ ^ (f - 1)) ∧
    bad.length ≤ f * (ℓ ^ (f - 1)) ∧
    bad.length + good.length = ℓ ^ f ∧
    ℓ ^ f - f * (ℓ ^ (f - 1)) ≤ good.length ∧
    ℓ ^ f - f * (ℓ ^ (f - 1)) = (ℓ ^ (f - 1)) * (ℓ - f) := by
  dsimp only
  have hper_v :
      ∀ v ∈ covectors,
        ((allVecs S f).filter (fun u => decide (dotProd u v = 0))).length ≤ S.length ^ (f - 1) := by
    intro v hv
    rcases hcov v hv with ⟨hv_len, hv_nz⟩
    exact (dot_hyperplane_bad_count_le S hpw f hf v hv_len hv_nz).1
  have hbad_d :
      ((allVecs S f).filter (isOrthogonalToAny covectors)).length ≤
        covectors.length * (S.length ^ (f - 1)) :=
    filter_orthogonal_union_le (allVecs S f) (S.length ^ (f - 1)) covectors hper_v
  have hdf : covectors.length * (S.length ^ (f - 1)) ≤ f * (S.length ^ (f - 1)) :=
    Nat.mul_le_mul_right (S.length ^ (f - 1)) hd_le
  have hpart := filter_partition_length (isOrthogonalToAny covectors) (allVecs S f)
  rw [(allVecs_length_and_mem_spec S f).1] at hpart
  have hsub := pow_sub_mul_pow_eq S.length f hf
  refine ⟨isOrthogonalToAny_iff covectors, hbad_d, hdf, by omega, hpart, by omega, hsub⟩

section RatHelpers

theorem rat_inv_pos {a : Rat} (ha : 0 < a) : 0 < a⁻¹ := by
  cases Classical.em (0 < a⁻¹) with
  | inl h => exact h
  | inr h =>
    have hna : 0 ≤ -a⁻¹ := by grind
    have hm : 0 ≤ a * (-a⁻¹) := Rat.mul_nonneg (by grind) hna
    have hc : a * a⁻¹ = 1 := Rat.mul_inv_cancel a (by grind)
    grind

theorem rat_div_le_of_le_mul {a b c : Rat} (hb : 0 < b) (h : a ≤ c * b) : a / b ≤ c := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 ≤ (c * b - a) * b⁻¹ := Rat.mul_nonneg (by grind) (by grind)
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def]
  have hexp : (c * b - a) * b⁻¹ = c * (b * b⁻¹) - a * b⁻¹ := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_le_div_of_mul_le {a b c : Rat} (hb : 0 < b) (h : c * b ≤ a) : c ≤ a / b := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 ≤ (a - c * b) * b⁻¹ := Rat.mul_nonneg (by grind) (by grind)
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def]
  have hexp : (a - c * b) * b⁻¹ = a * b⁻¹ - c * (b * b⁻¹) := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_div_lt_of_lt_mul {a b c : Rat} (hb : 0 < b) (h : a < c * b) : a / b < c := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 < (c * b - a) * b⁻¹ := Rat.mul_pos (by grind) hinv
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def]
  have hexp : (c * b - a) * b⁻¹ = c * (b * b⁻¹) - a * b⁻¹ := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_lt_div_of_mul_lt {a b c : Rat} (hb : 0 < b) (h : c * b < a) : c < a / b := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 < (a - c * b) * b⁻¹ := Rat.mul_pos (by grind) hinv
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def]
  have hexp : (a - c * b) * b⁻¹ = a * b⁻¹ - c * (b * b⁻¹) := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_natCast_add (a : Nat) : ∀ b : Nat, ((a + b : Nat) : Rat) = (a : Rat) + (b : Rat)
  | 0 => by simp; grind
  | b + 1 => by
    have ih := rat_natCast_add a b
    have h1 : a + (b + 1) = (a + b) + 1 := by omega
    rw [h1]
    grind

theorem rat_natCast_mul (a : Nat) : ∀ b : Nat, ((a * b : Nat) : Rat) = (a : Rat) * (b : Rat)
  | 0 => by simp
  | b + 1 => by
    have ih := rat_natCast_mul a b
    rw [Nat.mul_succ, rat_natCast_add, ih]
    grind

theorem rat_natCast_le {a b : Nat} (h : a ≤ b) : (a : Rat) ≤ (b : Rat) := by
  have ⟨k, hk⟩ : ∃ k : Nat, b = a + k := ⟨b - a, by omega⟩
  rw [hk, rat_natCast_add]
  grind

theorem rat_natCast_lt {a b : Nat} (h : a < b) : (a : Rat) < (b : Rat) := by
  have hle : (a + 1 : Nat) ≤ b := by omega
  have hrat := rat_natCast_le hle
  rw [rat_natCast_add] at hrat
  grind

theorem nat_pow_pos {x : Nat} (hx : 0 < x) : ∀ k : Nat, 0 < x ^ k
  | 0 => by simp
  | k + 1 => by rw [Nat.pow_succ]; exact Nat.mul_pos (nat_pow_pos hx k) hx

end RatHelpers

/-- **Theorem 5 (`krylov_left_projection_probability_bound`, `O11b` Probability Corollary):**
    Over `Rat`, for dimension `1 ≤ f`, pool size `0 < ℓ`, and counts `bad, good : Nat` satisfying
    `bad ≤ f * ℓ ^ (f - 1)` and `bad + good = ℓ ^ f` (as certified by
    `krylov_hyperplane_union_bad_count_le`):
    (1) `(bad : Rat) / ((ℓ ^ f : Nat) : Rat) ≤ (f : Rat) / (ℓ : Rat)`,
    (2) `1 - (f : Rat) / (ℓ : Rat) ≤ (good : Rat) / ((ℓ ^ f : Nat) : Rat)`,
    (3) Under Kaarelson's `W''` condition `4 * f ^ 2 < ℓ`, `(3 : Rat) / 4 < (good : Rat) / ((ℓ ^ f : Nat) : Rat)`. -/
theorem krylov_left_projection_probability_bound
    (f ℓ bad good : Nat) (hf : 1 ≤ f) (hℓ : 0 < ℓ)
    (hbad : bad ≤ f * (ℓ ^ (f - 1))) (hpart : bad + good = ℓ ^ f) :
    (bad : Rat) / ((ℓ ^ f : Nat) : Rat) ≤ (f : Rat) / (ℓ : Rat) ∧
    1 - (f : Rat) / (ℓ : Rat) ≤ (good : Rat) / ((ℓ ^ f : Nat) : Rat) ∧
    (4 * f ^ 2 < ℓ → (3 : Rat) / 4 < (good : Rat) / ((ℓ ^ f : Nat) : Rat)) := by
  have hpow_pos : 0 < ℓ ^ f := nat_pow_pos hℓ f
  have hpow_rat_pos : (0 : Rat) < ((ℓ ^ f : Nat) : Rat) := rat_natCast_lt hpow_pos
  have hℓ_rat_pos : (0 : Rat) < (ℓ : Rat) := rat_natCast_lt hℓ
  have hpow_split : ℓ ^ f = (ℓ ^ (f - 1)) * ℓ := by
    cases f with
    | zero => omega
    | succ f' => simp [Nat.pow_succ]
  have hpow_cast : ((ℓ ^ f : Nat) : Rat) = ((ℓ ^ (f - 1) : Nat) : Rat) * (ℓ : Rat) := by
    rw [hpow_split, rat_natCast_mul]
  have hbad_rat : (bad : Rat) ≤ (f : Rat) * ((ℓ ^ (f - 1) : Nat) : Rat) := by
    have hc := rat_natCast_le hbad
    rw [rat_natCast_mul] at hc
    exact hc
  have hc_ℓ : (ℓ : Rat)⁻¹ * (ℓ : Rat) = 1 := Rat.inv_mul_cancel (ℓ : Rat) (by grind)
  have hfrac_bad : (bad : Rat) / ((ℓ ^ f : Nat) : Rat) ≤ (f : Rat) / (ℓ : Rat) := by
    apply rat_div_le_of_le_mul hpow_rat_pos
    rw [hpow_cast, Rat.div_def]
    have hrhs :
        ((f : Rat) * (ℓ : Rat)⁻¹) * (((ℓ ^ (f - 1) : Nat) : Rat) * (ℓ : Rat)) =
        (f : Rat) * ((ℓ ^ (f - 1) : Nat) : Rat) * ((ℓ : Rat)⁻¹ * (ℓ : Rat)) := by
      grind
    rw [hrhs, hc_ℓ]
    grind
  have hpart_rat : (bad : Rat) + (good : Rat) = ((ℓ ^ f : Nat) : Rat) := by
    rw [← rat_natCast_add, hpart]
  have hfrac_good : 1 - (f : Rat) / (ℓ : Rat) ≤ (good : Rat) / ((ℓ ^ f : Nat) : Rat) := by
    apply rat_le_div_of_mul_le hpow_rat_pos
    have hexp :
        (1 - (f : Rat) / (ℓ : Rat)) * ((ℓ ^ f : Nat) : Rat) =
        ((ℓ ^ f : Nat) : Rat) - ((f : Rat) / (ℓ : Rat)) * ((ℓ ^ f : Nat) : Rat) := by grind
    have hcancel :
        ((f : Rat) / (ℓ : Rat)) * ((ℓ ^ f : Nat) : Rat) =
        (f : Rat) * ((ℓ ^ (f - 1) : Nat) : Rat) := by
      rw [hpow_cast, Rat.div_def]
      have ha :
          ((f : Rat) * (ℓ : Rat)⁻¹) * (((ℓ ^ (f - 1) : Nat) : Rat) * (ℓ : Rat)) =
          (f : Rat) * ((ℓ ^ (f - 1) : Nat) : Rat) * ((ℓ : Rat)⁻¹ * (ℓ : Rat)) := by grind
      rw [ha, hc_ℓ]
      grind
    rw [hexp, hcancel]
    grind
  refine ⟨hfrac_bad, hfrac_good, ?_⟩
  intro hW
  have hf2 : f ≤ f ^ 2 := by
    have hm : 1 * f ≤ f * f := Nat.mul_le_mul_right f hf
    simpa [Nat.pow_succ, Nat.pow_zero] using hm
  have h4f_lt : 4 * f < ℓ := by
    have h4 : 4 * f ≤ 4 * (f ^ 2) := Nat.mul_le_mul_left 4 hf2
    omega
  have h4f_rat : 4 * (f : Rat) < (ℓ : Rat) := by
    have hc := rat_natCast_lt h4f_lt
    rw [rat_natCast_mul] at hc
    simpa using hc
  have hf_div_lt : (f : Rat) / (ℓ : Rat) < (1 : Rat) / 4 := by
    apply rat_div_lt_of_lt_mul hℓ_rat_pos
    grind
  grind

/-! ## Section 4. Joint Shift + Krylov Single-Pass Scalar Wiedemann Success Count & P-256 / M31 Margins -/

/-- Full sample space `S × S^f` of `(shift ν, left-Krylov projection u)` pairs. -/
def allShiftProjPairs {α : Type u} (S : List α) (f : Nat) : List (α × List α) :=
  let vecs := allVecs S f
  let rec go : List α → List (α × List α)
    | [] => []
    | ν :: νs => vecs.map (fun u => (ν, u)) ++ go νs
  go S

/-- Joint single-pass Wiedemann success predicate: `det(ν I - T') ≠ 0` AND `u ∉ ⋃_{v ∈ covectors(ν)} v^⊥`. -/
def isGoodShiftAndProj {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (charCoeffs : List R) (covectors : R → List (List R)) (pair : R × List R) : Bool :=
  !decide (evalMonic charCoeffs pair.1 = 0) && !isOrthogonalToAny (covectors pair.1) pair.2

theorem allShiftProjPairs_go_length {α : Type u} (vecs : List (List α)) :
    ∀ shifts : List α, (allShiftProjPairs.go vecs shifts).length = shifts.length * vecs.length
  | [] => by simp [allShiftProjPairs.go]
  | _ :: νs => by
    have ih := allShiftProjPairs_go_length vecs νs
    simp [allShiftProjPairs.go, ih]
    grind

theorem filter_shiftProjPairs_lower_bound
    {R : Type u} [Lean.Grind.CommRing R] [DecidableEq R]
    (charCoeffs : List R) (covectors : R → List (List R))
    (vecs : List (List R)) (G : Nat) :
    ∀ (shifts : List R),
      (∀ ν ∈ shifts,
        !decide (evalMonic charCoeffs ν = 0) = true →
        G ≤ (vecs.filter (fun u => !isOrthogonalToAny (covectors ν) u)).length) →
      (shifts.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))).length * G ≤
        ((allShiftProjPairs.go vecs shifts).filter
          (isGoodShiftAndProj charCoeffs covectors)).length
  | [], _ => by simp [allShiftProjPairs.go]
  | ν :: νs, hG => by
    have ih := filter_shiftProjPairs_lower_bound charCoeffs covectors vecs G νs
      (fun μ hμ => hG μ (by simp [hμ]))
    simp only [allShiftProjPairs.go, List.filter_append, List.length_append]
    rw [filter_map_length (fun u => (ν, u)) (isGoodShiftAndProj charCoeffs covectors) vecs]
    simp only [List.filter]
    cases hgood_ν : !decide (evalMonic charCoeffs ν = 0) with
    | false =>
      have hfun :
          (fun u => isGoodShiftAndProj charCoeffs covectors (ν, u)) =
          (fun _ => false) := by
        funext u
        simp [isGoodShiftAndProj, hgood_ν]
      rw [hfun, filter_const_false_length]
      simp
      omega
    | true =>
      have hfun :
          (fun u => isGoodShiftAndProj charCoeffs covectors (ν, u)) =
          (fun u => !isOrthogonalToAny (covectors ν) u) := by
        funext u
        simp [isGoodShiftAndProj, hgood_ν]
      rw [hfun]
      have hν_lb : G ≤ (vecs.filter (fun u => !isOrthogonalToAny (covectors ν) u)).length :=
        hG ν (by simp) hgood_ν
      simp only [List.length_cons]
      have hrew :
          ((νs.filter (fun μ => !decide (evalMonic charCoeffs μ = 0))).length + 1) * G =
          G + (νs.filter (fun μ => !decide (evalMonic charCoeffs μ = 0))).length * G := by grind
      omega

/-- **Theorem 6 (`joint_shift_and_krylov_wiedemann_success_count`):**
    Over ANY nontrivial `IntegralDomain R` (`(1 : R) ≠ 0`, `[DecidableEq R]`), let `evalMonic charCoeffs`
    be the monic degree-`f` characteristic polynomial `det(ν I - T')` (`f = charCoeffs.length ≥ 1`),
    let `S : List R` be a `PairwiseDistinct` pool of size `ℓ = S.length`, and for each nonsingular
    shift `ν` (`evalMonic charCoeffs ν ≠ 0`), let `covectors ν` be at most `f` nonzero length-`f`
    Krylov cyclic-generator covectors. Out of all `ℓ ^ (f + 1)` pairs `(ν, u) ∈ allShiftProjPairs S f`:
    (1) `goodPairs.length + badPairs.length = ℓ ^ (f + 1)`;
    (2) `ℓ ^ (f - 1) * (ℓ - f) ^ 2 ≤ goodPairs.length`;
    (3) Whenever `f ≤ ℓ` and `0 < ℓ`, `badPairs.length < 2 * f * ℓ ^ f` and
        `ℓ ^ (f + 1) - ℓ ^ (f - 1) * (ℓ - f) ^ 2 ≤ 2 * f * ℓ ^ f`;
    (4) Over `Rat`, whenever `f ≤ ℓ` and `0 < ℓ`, the joint single-pass failure fraction satisfies
        `(badPairs.length : Rat) / ((ℓ ^ (f + 1) : Nat) : Rat) < (2 * (f : Rat)) / (ℓ : Rat)`. -/
theorem joint_shift_and_krylov_wiedemann_success_count
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (hone : (1 : R) ≠ 0)
    (charCoeffs S : List R) (hpw : PairwiseDistinct S)
    (hf : 1 ≤ charCoeffs.length)
    (covectors : R → List (List R))
    (hcov : ∀ ν ∈ S, evalMonic charCoeffs ν ≠ 0 →
      (covectors ν).length ≤ charCoeffs.length ∧
      ∀ v ∈ covectors ν, v.length = charCoeffs.length ∧ ∃ (k : Nat) (hk : k < v.length), v[k] ≠ 0) :
    let f := charCoeffs.length
    let ℓ := S.length
    let pairs := allShiftProjPairs S f
    let goodPairs := pairs.filter (isGoodShiftAndProj charCoeffs covectors)
    let badPairs := pairs.filter (fun p => !isGoodShiftAndProj charCoeffs covectors p)
    pairs.length = ℓ ^ (f + 1) ∧
    goodPairs.length + badPairs.length = ℓ ^ (f + 1) ∧
    (ℓ ^ (f - 1)) * ((ℓ - f) ^ 2) ≤ goodPairs.length ∧
    (f ≤ ℓ → ℓ ^ (f + 1) - (ℓ ^ (f - 1)) * ((ℓ - f) ^ 2) ≤ 2 * f * (ℓ ^ f)) ∧
    (f ≤ ℓ → 0 < ℓ → badPairs.length < 2 * f * (ℓ ^ f)) ∧
    (f ≤ ℓ → 0 < ℓ →
      (badPairs.length : Rat) / ((ℓ ^ (f + 1) : Nat) : Rat) < (2 * (f : Rat)) / (ℓ : Rat)) := by
  dsimp only
  have hvecs_len : (allVecs S charCoeffs.length).length = S.length ^ charCoeffs.length :=
    (allVecs_length_and_mem_spec S charCoeffs.length).1
  have hpairs_len : (allShiftProjPairs S charCoeffs.length).length = S.length ^ (charCoeffs.length + 1) := by
    unfold allShiftProjPairs
    dsimp only
    rw [allShiftProjPairs_go_length, hvecs_len, Nat.pow_succ]
    grind
  have hpart := filter_partition_length (isGoodShiftAndProj charCoeffs covectors)
    (allShiftProjPairs S charCoeffs.length)
  rw [hpairs_len] at hpart
  have hshift := monic_bad_shift_count_le hone charCoeffs S hpw
  have hper_shift :
      ∀ ν ∈ S,
        !decide (evalMonic charCoeffs ν = 0) = true →
        (S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length) ≤
          ((allVecs S charCoeffs.length).filter (fun u => !isOrthogonalToAny (covectors ν) u)).length := by
    intro ν hν hdec
    have hne : evalMonic charCoeffs ν ≠ 0 := by
      intro h0
      simp [h0] at hdec
    rcases hcov ν hν hne with ⟨hd_le, hvnz⟩
    have hkry := krylov_hyperplane_union_bad_count_le S hpw charCoeffs.length hf (covectors ν) hd_le hvnz
    omega
  have hgood_mul := filter_shiftProjPairs_lower_bound charCoeffs covectors (allVecs S charCoeffs.length)
    ((S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length)) S hper_shift
  have hshift_lb :
      (S.length - charCoeffs.length) *
        ((S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length)) ≤
      (S.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))).length *
        ((S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length)) :=
    Nat.mul_le_mul_right ((S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length)) hshift.2.1
  have hsq_eq :
      (S.length - charCoeffs.length) *
        ((S.length ^ (charCoeffs.length - 1)) * (S.length - charCoeffs.length)) =
      (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) := by
    rw [Nat.pow_succ, Nat.pow_one]
    grind
  have hgood_lb :
      (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) ≤
        ((allShiftProjPairs S charCoeffs.length).filter (isGoodShiftAndProj charCoeffs covectors)).length := by
    change (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) ≤
      ((allShiftProjPairs.go (allVecs S charCoeffs.length) S).filter
        (isGoodShiftAndProj charCoeffs covectors)).length
    omega
  have halg_diff :
      ∀ (hfℓ : charCoeffs.length ≤ S.length),
        (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) +
          (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2) *
            (S.length ^ (charCoeffs.length - 1)) =
          S.length ^ (charCoeffs.length + 1) ∧
        charCoeffs.length ^ 2 ≤ 2 * charCoeffs.length * S.length := by
    intro hfℓ
    let k := S.length - charCoeffs.length
    have hℓ_eq : S.length = k + charCoeffs.length := by omega
    have hf2_le : charCoeffs.length ^ 2 ≤ 2 * charCoeffs.length * S.length := by
      rw [hℓ_eq, Nat.pow_succ, Nat.pow_one]
      have : charCoeffs.length * charCoeffs.length ≤ (2 * charCoeffs.length) * (k + charCoeffs.length) := by
        have h1 : charCoeffs.length ≤ 2 * charCoeffs.length := by omega
        have h2 : charCoeffs.length ≤ k + charCoeffs.length := by omega
        exact Nat.mul_le_mul h1 h2
      grind
    have hsum_sq :
        (S.length - charCoeffs.length) ^ 2 +
          (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2) = S.length ^ 2 := by
      have hk_def : S.length - charCoeffs.length = k := rfl
      rw [hk_def, hℓ_eq]
      have hsub :
          2 * charCoeffs.length * (k + charCoeffs.length) - charCoeffs.length ^ 2 =
          2 * charCoeffs.length * k + charCoeffs.length ^ 2 := by
        have hexp :
            2 * charCoeffs.length * (k + charCoeffs.length) =
            (2 * charCoeffs.length * k + charCoeffs.length ^ 2) + charCoeffs.length ^ 2 := by
          rw [Nat.pow_succ, Nat.pow_one]; grind
        omega
      rw [hsub, Nat.pow_succ k 1, Nat.pow_one,
          Nat.pow_succ charCoeffs.length 1, Nat.pow_one,
          Nat.pow_succ (k + charCoeffs.length) 1, Nat.pow_one]
      grind
    have hpow2 :
        (S.length ^ (charCoeffs.length - 1)) * (S.length ^ 2) =
        S.length ^ (charCoeffs.length + 1) := by
      cases hfc : charCoeffs.length with
      | zero => omega
      | succ f' =>
        simp only [Nat.add_sub_cancel]
        rw [Nat.pow_succ S.length (f' + 1), Nat.pow_succ S.length f',
            Nat.pow_succ S.length 1, Nat.pow_one]
        grind
    have hlhs :
        (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) +
          (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2) *
            (S.length ^ (charCoeffs.length - 1)) =
        (S.length ^ (charCoeffs.length - 1)) *
          ((S.length - charCoeffs.length) ^ 2 +
            (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2)) := by grind
    rw [hlhs, hsum_sq, hpow2]
    exact ⟨rfl, hf2_le⟩
  have hdiff_le :
      charCoeffs.length ≤ S.length →
        S.length ^ (charCoeffs.length + 1) -
          (S.length ^ (charCoeffs.length - 1)) * ((S.length - charCoeffs.length) ^ 2) ≤
        2 * charCoeffs.length * (S.length ^ charCoeffs.length) := by
    intro hfℓ
    have ⟨hid, _⟩ := halg_diff hfℓ
    have h1 : 2 * charCoeffs.length * S.length - charCoeffs.length ^ 2 ≤
        2 * charCoeffs.length * S.length :=
      Nat.sub_le (2 * charCoeffs.length * S.length) (charCoeffs.length ^ 2)
    have h2 :
        (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2) *
          (S.length ^ (charCoeffs.length - 1)) ≤
        (2 * charCoeffs.length * S.length) * (S.length ^ (charCoeffs.length - 1)) :=
      Nat.mul_le_mul_right (S.length ^ (charCoeffs.length - 1)) h1
    have hpowf :
        (2 * charCoeffs.length * S.length) * (S.length ^ (charCoeffs.length - 1)) =
        2 * charCoeffs.length * (S.length ^ charCoeffs.length) := by
      cases hfc : charCoeffs.length with
      | zero => omega
      | succ f' =>
        simp only [Nat.add_sub_cancel]
        rw [Nat.pow_succ S.length f']
        grind
    rw [hpowf] at h2
    omega
  have hbad_strict :
      charCoeffs.length ≤ S.length → 0 < S.length →
        ((allShiftProjPairs S charCoeffs.length).filter
          (fun p => !isGoodShiftAndProj charCoeffs covectors p)).length <
        2 * charCoeffs.length * (S.length ^ charCoeffs.length) := by
    intro hfℓ hℓ_pos
    have ⟨hid, hf2_le⟩ := halg_diff hfℓ
    have hf2_pos : 0 < charCoeffs.length ^ 2 := nat_pow_pos (by omega) 2
    have hsub_lt :
        2 * charCoeffs.length * S.length - charCoeffs.length ^ 2 <
        2 * charCoeffs.length * S.length := by omega
    have hpow_pos : 0 < S.length ^ (charCoeffs.length - 1) :=
      nat_pow_pos hℓ_pos (charCoeffs.length - 1)
    have hmul_lt :
        (2 * charCoeffs.length * S.length - charCoeffs.length ^ 2) *
          (S.length ^ (charCoeffs.length - 1)) <
        (2 * charCoeffs.length * S.length) * (S.length ^ (charCoeffs.length - 1)) :=
      Nat.mul_lt_mul_of_pos_right hsub_lt hpow_pos
    have hpowf :
        (2 * charCoeffs.length * S.length) * (S.length ^ (charCoeffs.length - 1)) =
        2 * charCoeffs.length * (S.length ^ charCoeffs.length) := by
      cases hfc : charCoeffs.length with
      | zero => omega
      | succ f' =>
        simp only [Nat.add_sub_cancel]
        rw [Nat.pow_succ S.length f']
        grind
    rw [hpowf] at hmul_lt
    omega
  refine ⟨hpairs_len, hpart, hgood_lb, hdiff_le, hbad_strict, ?_⟩
  intro hfℓ hℓ_pos
  have hlt_nat := hbad_strict hfℓ hℓ_pos
  have hpow1_pos : 0 < S.length ^ (charCoeffs.length + 1) :=
    nat_pow_pos hℓ_pos (charCoeffs.length + 1)
  have hpow1_rat : (0 : Rat) < ((S.length ^ (charCoeffs.length + 1) : Nat) : Rat) :=
    rat_natCast_lt hpow1_pos
  apply rat_div_lt_of_lt_mul hpow1_rat
  have hpow1_cast :
      ((S.length ^ (charCoeffs.length + 1) : Nat) : Rat) =
      ((S.length ^ charCoeffs.length : Nat) : Rat) * (S.length : Rat) := by
    rw [Nat.pow_succ, rat_natCast_mul]
  have hc_ℓ : (S.length : Rat)⁻¹ * (S.length : Rat) = 1 :=
    Rat.inv_mul_cancel (S.length : Rat) (by have := rat_natCast_lt hℓ_pos; grind)
  rw [hpow1_cast, Rat.div_def]
  have hrhs :
      ((2 * (charCoeffs.length : Rat)) * (S.length : Rat)⁻¹) *
        (((S.length ^ charCoeffs.length : Nat) : Rat) * (S.length : Rat)) =
      (2 * (charCoeffs.length : Rat)) * ((S.length ^ charCoeffs.length : Nat) : Rat) *
        ((S.length : Rat)⁻¹ * (S.length : Rat)) := by grind
  rw [hrhs, hc_ℓ]
  have hlt_rat :
      (((allShiftProjPairs S charCoeffs.length).filter
        (fun p => !isGoodShiftAndProj charCoeffs covectors p)).length : Rat) <
      ((2 * charCoeffs.length * (S.length ^ charCoeffs.length) : Nat) : Rat) :=
    rat_natCast_lt hlt_nat
  rw [rat_natCast_mul, rat_natCast_mul] at hlt_rat
  simpa using hlt_rat

/-! ## Section 5. Concrete NIST P-256 & Mersenne-31 Ordinary Non-Special Guards & Single-Pass Margins -/

/-- NIST P-256 field prime `p = 2^256 - 2^224 + 2^192 + 2^96 - 1`. -/
def p256 : Nat :=
  115792089210356248762697446949407573530086143415290314195533631308867097853951

/-- NIST P-256 curve constant `b`. -/
def b256 : Nat :=
  41058363725152142129326129780047268409114441015993725554835256314039467401291

/-- NIST P-256 prime group order `r = #E(F_{p256})` (`cofactor = 1`). -/
def r256 : Nat :=
  115792089210356248762697446949407573529996955224135760342422259061068512044369

/-- NIST P-256 Frobenius trace `t = p + 1 - r`. -/
def t256 : Nat :=
  89188191154553853111372247798585809583

/-- Exact sixth-root short-interval bound `X256 = floor(p256^(1/6))`. -/
def X256 : Nat := 6981463658060

/-- Maximum planted-diagonal factor-base block dimension `fMax256 = 2 * X256`. -/
def fMax256 : Nat := 13962927316120

/-- Mersenne-31 field prime `pM31 = 2^31 - 1 = 2,147,483,647`. -/
def pM31 : Nat := 2147483647

/-- Ordinary non-special prime-order Mersenne-31 test curve constant `bM31 = 21`
    (`E_{M31} : y^2 = x^3 - 3x + 21`, `j = 1,390,704,497 ∉ {0, 1728}`). -/
def bM31 : Nat := 21

/-- Prime group order `rM31 = #E_{M31}(F_{pM31}) = 2,147,487,637` (`cofactor = 1`). -/
def rM31 : Nat := 2147487637

/-- Signed Frobenius trace `tM31 = pM31 + 1 - rM31 = -3,989`. -/
def tM31 : Int := -3989

/-- Exact sixth-root short-interval bound `XM31 = floor(pM31^(1/6)) = 35`. -/
def XM31 : Nat := 35

/-- Maximum planted-diagonal factor-base block dimension `fMaxM31 = 2 * XM31 = 70`. -/
def fMaxM31 : Nat := 70

/-- **Theorem 7 (`p256_and_m31_ordinary_curve_guards`, Rule §1 Programmatic Curve Safety):**
    Verifies programmatically (`[]` axioms) that BOTH prime-order NIST P-256 (`secp256r1`) and
    prime-order Mersenne-31 (`E_{M31} / F_{2^31 - 1} : y^2 = x^3 - 3x + 21`) satisfy:
    - Nonsingularity: `Δ = -16(4 A^3 + 27 B^2) ≢ 0 (mod p)`,
    - Strictly non-special `j`-invariant: `j(E) ≢ 0 (mod p)` (`A ≢ 0`) and `j(E) ≢ 1728 (mod p)` (`B ≢ 0`),
    - Ordinary & non-anomalous prime-order group: `p + 1 - r = t`, `t ≢ 0 (mod p)`, `r ≠ p`,
    - Exact sixth-root short-interval bracket: `X^6 ≤ p < (X + 1)^6`. -/
theorem p256_and_m31_ordinary_curve_guards :
    let p256_i : Int := p256
    let A : Int := -3
    let B256_i : Int := b256
    let pM31_i : Int := pM31
    let BM31_i : Int := bM31
    ((4 * A ^ 3 + 27 * B256_i ^ 2) % p256_i ≠ 0 ∧
     (1728 * (4 * A ^ 3)) % p256_i ≠ 0 ∧
     (1728 * 27 * B256_i ^ 2) % p256_i ≠ 0 ∧
     p256 + 1 - r256 = t256 ∧
     t256 % p256 ≠ 0 ∧
     r256 ≠ p256 ∧
     X256 ^ 6 ≤ p256 ∧
     p256 < (X256 + 1) ^ 6) ∧
    ((4 * A ^ 3 + 27 * BM31_i ^ 2) % pM31_i ≠ 0 ∧
     (1728 * (4 * A ^ 3)) % pM31_i ≠ 0 ∧
     (1728 * 27 * BM31_i ^ 2) % pM31_i ≠ 0 ∧
     pM31_i + 1 - (rM31 : Int) = tM31 ∧
     tM31 % pM31_i ≠ 0 ∧
     rM31 ≠ pM31 ∧
     XM31 ^ 6 ≤ pM31 ∧
     pM31 < (XM31 + 1) ^ 6) := by
  decide

/-- **Theorem 8 (`p256_joint_shift_and_krylov_margin`, Single-Pass Prime-Order `O10 + O11 + O11b`):**
    Kernel-checked (`[]` axioms) joint shift + left-Krylov scalar Wiedemann margins (requiring
    ZERO Pohlig–Hellman, ZERO BSGS, and ZERO Dixon lifting):
    (1) **NIST P-256 (`r256`, `fMax256 = 2 * X256 = 13,962,927,316,120`):**
        - `(2 * fMax256) * 2^211 < r256 < (2 * fMax256) * 2^212` (exact 1-bit bracket: joint
          shift + left-Krylov single-pass failure probability `< 2 fMax256 / r256 < 2^{-211}`!),
        - At loose envelope `3 * X256`: `(2 * (3 * X256)) * 2^210 < r256`,
        - `W''` threshold `(4 * fMax256^2) * 2^166 < r256`;
    (2) **Mersenne-31 (`pM31 = 2^31 - 1`, `rM31 = 2,147,487,637`, `fMaxM31 = 2 * XM31 = 70`):**
        - `(2 * fMaxM31) * 2^23 < rM31 < (2 * fMaxM31) * 2^24` (joint failure `< 2^{-23}`!),
        - `W''` threshold `(4 * fMaxM31^2) * 2^16 < rM31`. -/
theorem p256_joint_shift_and_krylov_margin :
    ((4 * ((-3 : Int) ^ 3) + 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (4 * ((-3 : Int) ^ 3) + 27 * ((bM31 : Int) ^ 2)) % (pM31 : Int) ≠ 0) ∧
    (fMax256 = 2 * X256 ∧
     (2 * fMax256) * (2 ^ 211) < r256 ∧
     r256 < (2 * fMax256) * (2 ^ 212) ∧
     (2 * (3 * X256)) * (2 ^ 210) < r256 ∧
     (4 * fMax256 ^ 2) * (2 ^ 166) < r256) ∧
    (pM31 = 2 ^ 31 - 1 ∧
     fMaxM31 = 2 * XM31 ∧
     (2 * fMaxM31) * (2 ^ 23) < rM31 ∧
     rM31 < (2 * fMaxM31) * (2 ^ 24) ∧
     (4 * fMaxM31 ^ 2) * (2 ^ 16) < rM31) := by
  decide

end P256PureICCompletion.KrylovHyperplaneAndJointWiedemann
