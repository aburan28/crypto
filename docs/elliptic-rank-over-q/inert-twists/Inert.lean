import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace EllipticRank.Inert

abbrev Bit := ZMod 2

section Signs
variable {A I : Type} [Fintype I] [DecidableEq I]

def Fits (t z : A → I → Bit) (d : I → Bit) (x : A) : Prop :=
  ∀ j, z x j = d j * t x j

def SymmRel (t z : A → I → Bit) : Prop :=
  ∀ x y, ∑ j, t x j * z y j = ∑ j, z x j * t y j

def flipAt (d : I → Bit) (i j : I) : Bit := d j + if j = i then 1 else 0

variable {t z : A → I → Bit} {d : I → Bit} {i : I} {x y : A}

theorem crossBit (h : SymmRel t z) (hx : Fits t z d x)
    (hy : Fits t z (flipAt d i) y) : t x i * t y i = 0 := by
  have e := h x y
  have step (j : I) : t x j * z y j =
      z x j * t y j + if j = i then t x i * t y i else 0 := by
    rw [hx j, hy j, flipAt]
    split
    · subst j
      ring
    · ring
  simp_rw [step] at e
  rw [Finset.sum_add_distrib] at e
  simpa using e

theorem smaller (h : SymmRel t z) (hx : Fits t z d x) (hi : t x i ≠ 0)
    (hy : Fits t z (flipAt d i) y) : Fits t z d y ∧ y ≠ x := by
  have zero := (mul_eq_zero.mp (crossBit h hx hy)).resolve_left hi
  refine ⟨fun j => ?_, fun he => hi (he ▸ zero)⟩
  rw [hy j, flipAt]
  by_cases hj : j = i
  · simp [hj, zero]
  · simp [hj]

variable [Fintype A]

noncomputable def survivors (t z : A → I → Bit) (d : I → Bit) : Finset A :=
  open Classical in Finset.univ.filter (Fits t z d)

omit [Fintype I] [DecidableEq I] in
theorem memSurvivors : x ∈ survivors t z d ↔ Fits t z d x := by
  classical
  simp [survivors]

theorem drop (h : SymmRel t z) (hx : Fits t z d x) (hi : t x i ≠ 0) :
    (survivors t z (flipAt d i)).card < (survivors t z d).card := by
  apply Finset.card_lt_card
  refine ⟨fun y hy => memSurvivors.mpr (smaller h hx hi (memSurvivors.mp hy)).1, ?_⟩
  intro sub
  exact (smaller h hx hi (memSurvivors.mp (sub (memSurvivors.mpr hx)))).2 rfl

theorem minimum (h : SymmRel t z) :
    ∃ d, ∀ x, Fits t z d x ↔ t x = 0 ∧ z x = 0 := by
  classical
  obtain ⟨d, _, best⟩ := Finset.exists_min_image Finset.univ
    (fun a => (survivors t z a).card) Finset.univ_nonempty
  refine ⟨d, fun x => ⟨fun hx => ?_, ?_⟩⟩
  · have ht (i : I) : t x i = 0 := by
      by_contra hi
      exact (not_lt_of_ge (best _ (Finset.mem_univ _))) (drop h hx hi)
    exact ⟨funext ht, funext (fun j => by simp [hx j, ht j])⟩
  · rintro ⟨ht, hz⟩ j
    simp [ht, hz]

theorem annihilate [Zero A] (h : SymmRel t z)
    (detect : ∀ x, t x = 0 → z x = 0 → x = 0) :
    ∃ d, ∀ x, Fits t z d x → x = 0 := by
  obtain ⟨d, hd⟩ := minimum h
  exact ⟨d, fun x hx => (hd x |>.mp hx).elim (detect x)⟩

end Signs

section Distance
variable {A I : Type} {t z : A → I → Bit} {d e : I → Bit}

def Corrects (t z : A → I → Bit) (d : I → Bit) : Prop :=
  ∀ x, Fits t z d x → t x = 0

theorem necessary (good : Corrects t z e) (x : A) (hx : Fits t z d x)
    (zero : ∀ i, d i ≠ e i → t x i = 0) : t x = 0 := by
  apply good
  intro i
  rw [hx i]
  by_cases h : d i = e i
  · rw [h]
  · simp [zero i h]

variable [Fintype I]

theorem sufficient (h : SymmRel t z)
    (span : ∀ i, d i ≠ e i → ∃ x, Fits t z d x ∧ t x i = 1 ∧
      ∀ j, d j ≠ e j → j ≠ i → t x j = 0)
    (inject : ∀ y, Fits t z d y → (∀ i, d i ≠ e i → t y i = 0) → t y = 0) :
    Corrects t z e := by
  classical
  intro y hy
  have zero (i : I) (hi : d i ≠ e i) : t y i = 0 := by
    obtain ⟨x, hx, one, rest⟩ := span i hi
    have eq : ∑ j, (t x j * z y j - z x j * t y j) = 0 := by
      rw [Finset.sum_sub_distrib, h x y, sub_self]
    rw [Finset.sum_eq_single i] at eq
    · rw [hy i, hx i, one, one_mul, mul_one, ← sub_mul] at eq
      exact (mul_eq_zero.mp eq).resolve_left (sub_ne_zero.mpr hi.symm)
    · intro j _ hj
      rw [hy j, hx j]
      by_cases same : d j = e j
      · rw [same]
        ring
      · simp [rest j same hj]
    · simp
  apply inject y _ zero
  intro i
  rw [hy i]
  by_cases same : d i = e i
  · rw [same]
  · simp [zero i same]

end Distance

section Local

def hilbertOdd (minus a u b v : Bit) := minus*a*b + a*v + b*u

theorem splitPair (m a b u v r s : Bit) :
    hilbertOdd m a u b r + hilbertOdd m a v b s =
      a*(r+s) + (u+v)*b := by
  have two : (2 : Bit) = 0 := by decide
  unfold hilbertOdd
  calc
    _ = 2*m*a*b + a*(r+s) + (u+v)*b := by ring
    _ = _ := by rw [two]; ring

theorem conjugatePair (a b u v : Bit) :
    hilbertOdd 0 a u b v = a*v + u*b := by
  unfold hilbertOdd
  ring

theorem reciprocity {A I : Type} [Fintype I] {t z : A → I → Bit}
    (sumZero : ∀ x y, ∑ i, (t x i * z y i + z x i * t y i) = 0) :
    SymmRel t z := by
  intro x y
  have e := sumZero x y
  rw [Finset.sum_add_distrib] at e
  have neg (b : Bit) : -b = b := by
    apply neg_eq_of_add_eq_zero_left
    rw [← two_mul, show (2 : Bit) = 0 by decide, zero_mul]
  exact (eq_neg_of_add_eq_zero_left e).trans (neg _)

/-- m is the smaller valuation of the two distances, n the separation.
The implication for m < n is the norm condition with equal leading units. -/
theorem localGraph (m n : ℕ) (z δ : Bit)
    (close : 0 < m → z = δ) (far : m < n → z = 0)
    (bound : m ≤ n) (hn : (n : Bit) = 1) : z = δ * (m : Bit) := by
  rcases eq_or_lt_of_le bound with rfl | h
  · have pos : 0 < m := Nat.pos_of_ne_zero (by intro e; simp [e] at hn)
    rw [hn, mul_one, close pos]
  · by_cases hm : m = 0
    · simp [hm, far h]
    · rw [← close (Nat.pos_of_ne_zero hm), far h, zero_mul]

theorem evenInert (m n : ℕ) (z : Bit)
    (close : 0 < m → z = 1) (far : m < n → z = 0)
    (bound : m ≤ n) (hn : (n : Bit) = 0) : (m : Bit) = 0 := by
  rcases eq_or_lt_of_le bound with rfl | h
  · exact hn
  · by_cases hm : m = 0
    · simp [hm]
    · exact absurd ((far h).symm.trans (close (Nat.pos_of_ne_zero hm))) zero_ne_one

end Local

section Pencil
variable {K : Type} [Field K]

def pencil (a b x : K) := a*x + b*x^2

theorem difference (a b x y : K) :
    pencil a b x - pencil a b y = (x-y)*(a+b*(x+y)) := by
  unfold pencil
  ring

theorem oneCollision {a b x y z : K} (ha : (a,b) ≠ (0,0))
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (hit : pencil a b x = pencil a b y) : pencil a b x ≠ pencil a b z := by
  intro other
  have h := sub_eq_zero.mpr hit
  have k := sub_eq_zero.mpr other
  rw [difference] at h k
  have u := (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hxy)
  have v := (mul_eq_zero.mp k).resolve_left (sub_ne_zero.mpr hxz)
  have w : b*(y-z) = 0 := by
    calc
      _ = (a+b*(x+y)) - (a+b*(x+z)) := by ring
      _ = 0 := by rw [u, v, sub_self]
  have hb := (mul_eq_zero.mp w).resolve_right (sub_ne_zero.mpr hyz)
  simp [hb] at u
  exact ha (by rw [hb, u])

theorem isolatedGap {a b x y z : K} (hit : a+b*(x+y) = 0) :
    pencil a b x - pencil a b z = b*(x-z)*(z-y) := by
  rw [difference, eq_neg_of_add_eq_zero_left hit]
  ring

theorem crtLift (p a b x y : K) :
    (a+p+b*(x+y)) - (a+b*(x+y)) = p := by ring

theorem examplePoly {r : K} (h : r^3-r+1 = 0) (s : K) :
    let w := pencil 1 s r
    w^3 - 2*s*w^2 + (s^2+3*s-1)*w + (1-s^2-s^3) = 0 := by
  dsimp [pencil]
  calc
    _ = (r^3-r+1)*(r^3*s^3+3*r^2*s^2-r*s^3+3*r*s-s^3-s^2+1) := by ring
    _ = 0 := by rw [h, zero_mul]

end Pencil

section Shear

theorem twice (x : Bit) : x+x = 0 := by
  rw [← two_mul, show (2 : Bit) = 0 by decide, zero_mul]

theorem symplectic (t z r s e : Bit) :
    (t+e*z)*s + z*(r+e*s) = t*s + z*r := by
  calc
    _ = t*s + z*r + (e*z*s+e*z*s) := by ring
    _ = _ := by rw [twice, add_zero]

theorem evenSquare (m n : ℕ) (z : Bit)
    (close : 0 < m → z = 0) (far : m < n → z = 0) (positive : 0 < n) :
    z = 0 := by
  rcases Nat.eq_zero_or_pos m with h | h
  · exact far (h.symm ▸ positive)
  · exact close h

theorem evenGraph (m n : ℕ) (z δ : Bit)
    (close : 0 < m → z = δ) (far : m < n → z = 0)
    (bound : m ≤ n) (positive : 0 < n) (hn : (n : Bit) = 0) :
    z = δ * ((m : Bit) + z) := by
  have bits : ∀ b : ZMod 2, b = 0 ∨ b = 1 := by decide
  rcases bits δ with rfl | rfl
  · rw [zero_mul]
    exact evenSquare m n z close far positive
  · rw [evenInert m n z close far bound hn, zero_add, one_mul]

theorem sameCore (t z e : Bit) :
    (t + e*z = 0 ∧ z = 0) ↔ (t = 0 ∧ z = 0) := by
  constructor
  · rintro ⟨h, rfl⟩
    exact ⟨by simpa using h, rfl⟩
  · rintro ⟨rfl, rfl⟩
    simp

theorem commonKernel (t z : Bit) :
    (∀ d : Bit, z = d*t) ↔ t = 0 ∧ z = 0 := by
  constructor
  · intro h
    have hz : z = 0 := by simpa using h 0
    exact ⟨by simpa [hz] using (h 1).symm, hz⟩
  · rintro ⟨rfl, rfl⟩ d
    simp

end Shear

section Detect

/-- For the augmentation plane of the permutation module, a three-cycle
has no fixed vector. -/
theorem fixedPlane (x y z : Bit) (sum : x+y+z = 0)
    (h : x = y) (k : y = z) : x = 0 ∧ y = 0 ∧ z = 0 := by
  subst x
  subst y
  rw [twice, zero_add] at sum
  exact ⟨sum, sum, sum⟩

/-- Killing a cocycle on a normal subgroup with zero invariants
kills it on the ambient group. -/
theorem normalDetection {G W : Type} [Group G] [AddCommGroup W] [DistribMulAction G W]
    (c : G → W) (coc : ∀ g h, c (g*h) = c g + g • c h)
    (N : Set G) (normal : ∀ n ∈ N, ∀ g, g⁻¹*n*g ∈ N)
    (fixed : ∀ w : W, (∀ n ∈ N, n • w = w) → w = 0)
    (vanish : ∀ n ∈ N, c n = 0) (g : G) : c g = 0 := by
  apply fixed
  intro n hn
  have h : c (n*g) = c (g*(g⁻¹*n*g)) := by rw [← mul_assoc g, ← mul_assoc, mul_inv_cancel, one_mul]
  rw [coc, coc g, vanish n hn, vanish _ (normal n hn g), smul_zero, add_zero, zero_add] at h
  exact h

end Detect

section Numerical

open Module
variable {A I : Type} [AddCommGroup A] [Module Bit A]
variable (t z : A →ₗ[Bit] (I → Bit))

def space (d : I → Bit) : Submodule Bit A where
  carrier := {x | Fits t z d x}
  zero_mem' := by intro j; simp
  add_mem' := by
    intro x y hx hy j
    simp [hx j, hy j, mul_add]
  smul_mem' := by
    intro a x hx j
    simp [hx j, mul_left_comm]

def core : Submodule Bit A := LinearMap.ker t ⊓ LinearMap.ker z

theorem coreLe (d : I → Bit) : core t z ≤ space t z d := by
  intro x hx i
  change t x = 0 ∧ z x = 0 at hx
  simp [hx.1, hx.2]

variable [Fintype I] [DecidableEq I]

def changes (d e : I → Bit) : Finset I :=
  Finset.univ.filter fun i => d i ≠ e i

omit [DecidableEq I] in
theorem changesSelf (d : I → Bit) : changes d d = ∅ := by simp [changes]

theorem oneStep (d e : I → Bit) (i : I) :
    (changes d e).card ≤ (changes (flipAt d i) e).card + 1 := by
  apply le_trans _ (Finset.card_insert_le i (changes (flipAt d i) e))
  apply Finset.card_le_card
  intro j hj
  by_cases h : j = i
  · simp [h]
  · apply Finset.mem_insert_of_mem
    apply Finset.mem_filter.mpr
    exact ⟨Finset.mem_univ j, by simpa [flipAt, h] using (Finset.mem_filter.mp hj).2⟩

variable [FiniteDimensional Bit A]

omit [DecidableEq I] in
theorem distanceLower (d e : I → Bit) :
    finrank Bit (space t z d) ≤ finrank Bit (space t z e) + (changes d e).card := by
  let f : space t z d →ₗ[Bit] (↥(changes d e) → Bit) :=
    { toFun := fun x i => t x.val i.val
      map_add' := by intro x y; ext i; simp
      map_smul' := by intro a x; ext i; simp }
  have sub : (LinearMap.ker f).map (space t z d).subtype ≤ space t z e := by
    rintro _ ⟨x, hx, rfl⟩ j
    change z x.val j = e j * t x.val j
    rw [x.property j]
    by_cases h : d j = e j
    · rw [h]
    · have hz : f x = 0 := hx
      have zero : t x.val j = 0 := congrFun hz ⟨j, by simp [changes, h]⟩
      simp [zero]
  have k := Submodule.finrank_mono sub
  rw [Submodule.finrank_map_subtype_eq] at k
  have r := (LinearMap.range f).finrank_le
  rw [Module.finrank_pi, Fintype.card_coe] at r
  rw [← f.finrank_range_add_finrank_ker, Nat.add_comm]
  exact Nat.add_le_add k r

theorem distanceUpper (h : SymmRel t z) (d : I → Bit) :
    ∃ e, space t z e = core t z ∧
      finrank Bit (core t z) + (changes d e).card ≤ finrank Bit (space t z d) := by
  classical
  by_cases done : space t z d = core t z
  · exact ⟨d, done, by rw [changesSelf, Finset.card_empty, Nat.add_zero, done]⟩
  have witness : ∃ x, Fits t z d x ∧ ∃ i, t x i ≠ 0 := by
    by_contra! no
    apply done
    refine le_antisymm ?_ (coreLe t z d)
    intro x hx
    have ht := no x hx
    exact ⟨funext ht, funext (fun i => by simp [hx i, ht i])⟩
  obtain ⟨x, hx, i, hi⟩ := witness
  have lt : space t z (flipAt d i) < space t z d := by
    refine ⟨fun y hy => (smaller h hx hi hy).1, fun sub => ?_⟩
    exact (smaller h hx hi (sub hx)).2 rfl
  have decrease := Submodule.finrank_lt_finrank_of_lt lt
  obtain ⟨e, he, bound⟩ := distanceUpper h (flipAt d i)
  exact ⟨e, he, by have := oneStep d e i; omega⟩
termination_by finrank Bit (space t z d)

theorem distanceFormula (h : SymmRel t z) (d : I → Bit) :
    ∃ e, space t z e = core t z ∧
      finrank Bit (space t z d) = finrank Bit (core t z) + (changes d e).card ∧
      ∀ a, space t z a = core t z → (changes d e).card ≤ (changes d a).card := by
  obtain ⟨e, he, bound⟩ := distanceUpper t z h d
  have eq := distanceLower t z d e
  rw [he] at eq
  refine ⟨e, he, le_antisymm eq bound, fun a ha => ?_⟩
  have lower := distanceLower t z d a
  rw [ha] at lower
  exact Nat.le_of_add_le_add_left (bound.trans lower)

end Numerical

end EllipticRank.Inert
