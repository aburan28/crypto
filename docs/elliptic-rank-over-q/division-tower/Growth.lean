import Mathlib.Tactic.Group
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.Abel
import Mathlib.SetTheory.Cardinal.Finite
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Module.NatInt
import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Tactic.Ring

namespace EllipticRank.Growth

variable {A : Type} [AddCommGroup A]

def Killed (D : AddSubgroup A) (n : ℕ) :=
  {x : A // x ∈ D ∧ (23^n : ℕ) • x = 0}

/-- The arithmetic inputs are bounds on the two local errors, not a
formula for the order of any of the finite layers. -/
structure Layers (A : Type) [AddCommGroup A] where
  D : AddSubgroup A
  C : ℕ → AddSubgroup A
  finite : ∀ n, Finite (C n)
  inc : Monotone C
  tors : ∀ n, ∀ x ∈ C n, (23^n : ℕ) • x = 0
  div : ∀ x ∈ D, ∃ y ∈ D, (23 : ℕ) • y = x
  contains : ∀ n, ∀ x ∈ D, (23^n : ℕ) • x = 0 → x ∈ C n
  cover : ∃ s : Finset A, (∀ x ∈ s, ∃ n, x ∈ C n) ∧
    ∀ n, ∀ x ∈ C n, ∃ y ∈ s, x-y ∈ D


/-- A local primitive whose p^n multiple is local torsion of exponent
dividing p^c is fixed over the shifted division field. -/
theorem localShift (b : A) (n c : ℕ) (σ : A → A)
    (tors : (23^c : ℕ) • ((23^n : ℕ) • b) = 0)
    (fixed : ∀ x, (23^(n+c) : ℕ) • x = 0 → σ x = x) :
    σ b - b = 0 := by
  apply sub_eq_zero.mpr
  exact fixed b (by rw [add_comm, pow_add, mul_smul, tors])

/-- Lowering the coefficient level need not kill the local boundary. -/
theorem unchangedBoundary (b : A) (n c : ℕ) :
    (23^n : ℕ) • ((23^c : ℕ) • b) = (23^(n+c) : ℕ) • b := by
  rw [pow_add, mul_smul]

namespace Layers
variable (T : Layers A)

theorem lift (x : A) (h : x ∈ T.D) (n : ℕ) :
    ∃ y ∈ T.D, (23^n : ℕ) • y = x := by
  induction n with
  | zero => exact ⟨x,h,by simp⟩
  | succ n ih =>
    obtain ⟨y,hy,e⟩ := ih
    obtain ⟨z,hz,g⟩ := T.div y hy
    exact ⟨z,hz,by rw [pow_succ, mul_smul, g, e]⟩

theorem representatives :
    ∃ N : ℕ, ∀ m, ∀ x ∈ T.C m, ∃ y ∈ T.C N, x-y ∈ T.D := by
  classical
  obtain ⟨s,hs,ht⟩ := T.cover
  choose f hf using (show ∀ x : s, ∃ n, (x : A) ∈ T.C n from
    fun x => hs x.val x.property)
  refine ⟨Finset.univ.sup f, ?_⟩
  intro m x hx
  obtain ⟨y,hy,hd⟩ := ht m x hx
  exact ⟨y,T.inc (Finset.le_sup (f := f) (Finset.mem_univ (⟨y,hy⟩ : s))) (hf ⟨y,hy⟩),hd⟩

def Stable (n : ℕ) : Prop :=
  ∀ m, ∀ x ∈ T.C m, ∃ y ∈ T.C n, x-y ∈ T.D

theorem eventual : ∃ N, ∀ n ≥ N, T.Stable n := by
  obtain ⟨N,h⟩ := T.representatives
  refine ⟨N, ?_⟩
  intro n hn m x hx
  obtain ⟨y,hy,hd⟩ := h m x hx
  exact ⟨y,T.inc hn hy,hd⟩

theorem saturated {n : ℕ} (h : T.Stable n) (x : A) :
    x ∈ T.C n ↔ (∃ m, x ∈ T.C m) ∧ (23^n : ℕ) • x = 0 := by
  refine ⟨fun hx => ⟨⟨n,hx⟩,T.tors n x hx⟩, ?_⟩
  rintro ⟨⟨m,hm⟩,hz⟩
  obtain ⟨y,hy,hd⟩ := h m x hm
  have hc := T.contains n _ hd (by rw [smul_sub, hz, T.tors _ _ hy, sub_zero])
  simpa using (T.C n).add_mem hc hy

theorem topImage {n : ℕ} (h : T.Stable n) {x : A} (hx : x ∈ T.C (n+1)) :
    (23^n : ℕ) • x ∈ T.D ∧ (23 : ℕ) • ((23^n : ℕ) • x) = 0 := by
  obtain ⟨y,hy,hd⟩ := h _ x hx
  have hm := T.D.nsmul_mem hd (23^n)
  rw [smul_sub, T.tors _ _ hy, sub_zero] at hm
  exact ⟨hm,by rw [← mul_smul, ← pow_succ', T.tors _ _ hx]⟩

theorem step {n : ℕ} (h : T.Stable n) :
    Nat.card (T.C (n+1)) = Nat.card (T.C n) * Nat.card (Killed T.D 1) := by
  classical
  have pick (x : Killed T.D 1) : ∃ y ∈ T.C (n+1), (23^n : ℕ) • y = x.val := by
    obtain ⟨y,hy,g⟩ := T.lift _ x.property.1 n
    exact ⟨y, T.contains _ y hy (by rw [pow_succ',mul_smul,g]; simpa using x.property.2),g⟩
  choose s hs ht using pick
  let f : T.C n × Killed T.D 1 → T.C (n+1) := fun z =>
    ⟨z.1.val + s z.2, (T.C _).add_mem (T.inc (Nat.le_succ n) z.1.property) (hs z.2)⟩
  have proj (z : T.C n × Killed T.D 1) : (23^n : ℕ) • (f z).val = z.2.val := by
    change (23^n : ℕ) • (z.1.val + s z.2) = _
    rw [smul_add,T.tors _ _ z.1.property,zero_add,ht]
  have bij : Function.Bijective f := by
    constructor
    · rintro ⟨x,y⟩ ⟨u,v⟩ he
      have hh := congrArg (fun z : T.C (n+1) => (23^n : ℕ) • z.val) he
      change (23^n : ℕ) • (f (x,y)).val = (23^n : ℕ) • (f (u,v)).val at hh
      rw [proj,proj] at hh
      have eq : y = v := Subtype.ext hh
      subst v
      have hxu : x.val + s y = u.val + s y := congrArg Subtype.val he
      rw [show x = u from Subtype.ext (add_right_cancel hxu)]
    · intro x
      let y : Killed T.D 1 := ⟨_,by simpa only [pow_one] using T.topImage h x.property⟩
      have e : (23^n : ℕ) • x.val = y.val := rfl
      have hm : x.val - s y ∈ T.C n := (T.saturated h _).mpr
        ⟨⟨_,(T.C _).sub_mem x.property (hs y)⟩,by rw [smul_sub,ht,e,sub_self]⟩
      exact ⟨(⟨_,hm⟩,y),Subtype.ext (sub_add_cancel x.val (s y))⟩
  rw [← Nat.card_congr (Equiv.ofBijective f bij), Nat.card_prod]


theorem growth (t : ℕ) (hd : Nat.card (Killed T.D 1) = 23^t) :
    ∃ N, ∀ n ≥ N, Nat.card (T.C (n+1)) = Nat.card (T.C n) * 23^t := by
  obtain ⟨N,h⟩ := T.eventual
  exact ⟨N, fun n hn => by rw [T.step (h n hn),hd]⟩

def Ratio (n t : ℕ) := Nat.card (T.C (n+1)) = Nat.card (T.C n) * 23^t

theorem unique (t : ℕ) (hd : Nat.card (Killed T.D 1) = 23^t)
    (j : ℕ) (often : ∀ N, ∃ n ≥ N, T.Ratio n j) : j = t := by
  obtain ⟨N,h⟩ := T.growth t hd
  obtain ⟨n,hn,hj⟩ := often N
  have := T.finite n
  have hp : 0 < Nat.card (T.C n) := Nat.card_pos
  have e := Nat.eq_of_mul_eq_mul_left hp (hj.symm.trans (h n hn))
  exact Nat.pow_right_injective (by decide : 1 < 23) e

/-- The exponent is the corank of the strict group. The sign recovers
the ordinary corank, leaving the divisible Sha contribution explicit. -/
theorem recover {rank sha t lost e j : ℕ}
    (hd : Nat.card (Killed T.D 1) = 23^t)
    (exactness : t + lost = rank + sha) (one : lost ≤ 1)
    (parity : (rank + sha) % 2 = e)
    (often : ∀ N, ∃ n ≥ N, T.Ratio n j) :
    rank + sha = j + (j+e)%2 ∧ rank ≤ j + (j+e)%2 ∧
      (rank = j + (j+e)%2 ↔ sha = 0) := by
  have := T.unique t hd j often
  omega

theorem slope {rank sha t lost : ℕ}
    (exactness : t + lost = rank + sha) (one : lost ≤ 1)
    (localRank : rank > 0 → lost = 1) :
    rank ≤ t+1 ∧ (rank > 0 → t = rank-1+sha) ∧
      (sha = 0 → t = rank-1) := by
  by_cases hr : rank > 0
  · specialize localRank hr
    omega
  · omega

theorem threshold (t b : ℕ) (hd : Nat.card (Killed T.D 1) = 23^t) :
    (∀ N, ∃ n ≥ N, Nat.card (T.C (n+1)) ≤ Nat.card (T.C n) * 23^b) ↔ t ≤ b := by
  obtain ⟨N,h⟩ := T.growth t hd
  constructor
  · intro hsmall
    obtain ⟨n,hn,hh⟩ := hsmall N
    have := T.finite n
    have hp : 0 < Nat.card (T.C n) := Nat.card_pos
    rwa [h n hn, Nat.mul_le_mul_left_iff hp,
      Nat.pow_le_pow_iff_right (by decide : 1 < 23)] at hh
  · intro hle N'
    refine ⟨max N N', le_max_right _ _, ?_⟩
    rw [h _ (le_max_left _ _)]
    exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) hle)


/-- The last nonzero place in a block of n+1 digits. -/
def Top (n : ℕ) : Set A :=
  {y | ∃ x ∈ T.C (n+1), (23^n : ℕ) • x = y}

theorem allLevels (n : ℕ) (x : Killed T.D 1) : x.val ∈ T.Top n := by
  obtain ⟨y,hy,g⟩ := T.lift _ x.property.1 n
  exact ⟨y, T.contains _ y hy (by rw [pow_succ',mul_smul,g]; simpa using x.property.2),g⟩

theorem topBound (n : ℕ) :
    Nat.card (Killed T.D 1) ≤ Nat.card (T.Top n) := by
  have := T.finite (n+1)
  let f : T.C (n+1) → T.Top n := fun x =>
    ⟨_, x.val, x.property, rfl⟩
  have hf : Function.Surjective f := by
    rintro ⟨y,x,hx,rfl⟩
    exact ⟨⟨x,hx⟩, rfl⟩
  have := Finite.of_surjective _ hf
  exact Nat.card_le_card_of_injective (fun x => ⟨x.val, T.allLevels n x⟩)
    (fun _ _ e => Subtype.ext (congrArg (fun z : T.Top n => z.val) e))

theorem topExact {n : ℕ} (h : T.Stable n) :
    Nat.card (T.Top n) = Nat.card (Killed T.D 1) := by
  let f : Killed T.D 1 → T.Top n := fun x => ⟨x.val, T.allLevels n x⟩
  have hf : Function.Bijective f := by
    refine ⟨fun _ _ e => Subtype.ext (congrArg (fun z : T.Top n => z.val) e), ?_⟩
    rintro ⟨y,x,hx,rfl⟩
    exact ⟨⟨_,by simpa only [pow_one] using T.topImage h hx⟩,rfl⟩
  exact (Nat.card_congr (Equiv.ofBijective f hf)).symm

theorem finiteCriterion {t b : ℕ} (hd : Nat.card (Killed T.D 1) = 23^t) :
    (∃ n, Nat.card (T.Top n) ≤ 23^b) ↔ t ≤ b := by
  constructor
  · rintro ⟨n,hn⟩
    have h := (T.topBound n).trans hn
    rwa [hd, Nat.pow_le_pow_iff_right (by decide : 1 < 23)] at h
  · intro h
    obtain ⟨N,hN⟩ := T.eventual
    exact ⟨N, by rw [T.topExact (hN N le_rfl),hd]; exact Nat.pow_le_pow_right (by decide) h⟩

theorem finiteUpper {t b rank sha lost e n : ℕ}
    (hd : Nat.card (Killed T.D 1) = 23^t)
    (exactness : t + lost = rank + sha) (one : lost ≤ 1)
    (parity : (rank + sha) % 2 = e) (test : Nat.card (T.Top n) ≤ 23^b) :
    rank + sha ≤ b + (b+e)%2 := by
  have := (T.finiteCriterion hd).mp (show ∃ n, Nat.card (T.Top n) ≤ 23^b from ⟨n,test⟩)
  omega

end Layers

/-- Restriction of a normalized cocycle to powers of a unipotent. -/
def Recursion (f : ℕ → A × A) (u : ℕ) (b : A) : Prop :=
  f 0 = 0 ∧ ∀ n, f (n+1) = ((f n).1 + (n*u) • b, (f n).2 + b)

theorem powerRule {f : ℕ → A × A} {u : ℕ} {b : A} (h : Recursion f u b) (n : ℕ) :
    (2 : ℕ) • (f n).1 + (n*u) • b = (n*n*u) • b ∧ (f n).2 = n • b := by
  induction n with
  | zero => simp [h.1]
  | succ n ih =>
    rw [h.2]
    simp only [smul_add, ih.2]
    constructor
    · have e : (n+1)*(n+1)*u = n*n*u + 2*(n*u) + u := by ring
      rw [e,add_smul,add_smul,ih.1.symm, mul_smul 2, Nat.succ_mul,add_smul]
      abel
    · rw [succ_nsmul]

theorem tateBounds {f : ℕ → A × A} {u : ℕ} {b : A}
    (h : Recursion f u b) (m : ℕ) (d : A)
    (horizontal : (f (m+1)).1 + ((m+1)*u) • d = 0)
    (vertical : (f (m+1)).2 + d = b + d) :
    m • b = 0 ∧ (2*((m+1)*u)) • d = 0 := by
  obtain ⟨h₁,h₂⟩ := powerRule h (m+1)
  have hb : m • b = 0 := by
    rw [h₂, succ_nsmul] at vertical
    exact add_right_cancel ((add_right_cancel vertical).trans (zero_add b).symm)
  have e : (m+1)*(m+1)*u = ((m+1)*u)*m + (m+1)*u := by ring
  rw [e, add_smul, mul_smul _ m, hb, smul_zero] at h₁
  have hd := congrArg (fun x : A => (2 : ℕ) • x) horizontal
  refine ⟨hb, ?_⟩
  rw [mul_smul]
  simpa only [smul_add, add_right_cancel h₁, zero_add, smul_zero] using hd

section Descent
variable {R : Type*} [CommRing R]
variable {G A : Type*} [Group G] [AddCommGroup A] [Module R A]
  (ρ : G →* (A ≃ₗ[R] A)) (z : G)

def delta (g : G) := g * z * g⁻¹ * z⁻¹

theorem delta_mul (g h : G) :
    delta z (g*h) = g * delta z h * g⁻¹ * delta z g := by
  unfold delta
  group

/-- A character on the normal subgroup is represented by any function
on G satisfying these equations on the subgroup. -/
structure Character (N : Subgroup G) (φ : G → A) : Prop where
  add : ∀ x ∈ N, ∀ y ∈ N, φ (x*y) = φ x + φ y
  inv : ∀ x ∈ N, φ x⁻¹ = -φ x
  equiv : ∀ g : G, ∀ x ∈ N, φ (g*x*g⁻¹) = ρ g (φ x)

def Cocycle (c : G → A) : Prop := ∀ g h, c (g*h) = c g + ρ g (c h)

theorem extend (N : Subgroup G) [N.Normal] (central : ∀ g, delta z g ∈ N)
    (a u : R) (unit : u * (1-a) = 1) (scalar : ∀ x, ρ z x = a • x) (φ : G → A) (h : Character ρ N φ) :
    ∃ c, Cocycle ρ c ∧ ∀ n ∈ N, c n = φ n := by
  refine ⟨fun g => u • φ (delta z g), ?_, ?_⟩
  · intro g t
    dsimp only
    rw [delta_mul, h.add _ (Subgroup.Normal.conj_mem (inferInstance : N.Normal)
      _ (central t) g) _ (central g), h.equiv _ _ (central t), smul_add,
      map_smul, add_comm]
  · intro n hn
    have he : delta z n = n * (z*n⁻¹*z⁻¹) := by unfold delta; group
    dsimp only
    rw [he, h.add _ hn _ (Subgroup.Normal.conj_mem (inferInstance : N.Normal)
      _ (N.inv_mem hn) z), h.equiv _ _ (N.inv_mem hn), h.inv n hn,
      scalar, smul_neg, ← sub_eq_add_neg]
    have heq : φ n - a • φ n = (1-a) • φ n := by rw [sub_smul, one_smul]
    rw [heq,smul_smul,unit,one_smul]

theorem centralKill (N : Subgroup G) (central : ∀ g, delta z g ∈ N)
    (triv : ∀ n ∈ N, ∀ x, ρ n x = x)
    (a u : R) (unit : u * (1-a) = 1) (scalar : ∀ x, ρ z x = a • x) (c : G → A) (hc : Cocycle ρ c)
    (zero : ∀ n ∈ N, c n = 0) :
    ∃ a : A, ∀ g, c g = ρ g a - a := by
  refine ⟨-(u • c z), fun g => ?_⟩
  have e : g*z = delta z g * (z*g) := by unfold delta; group
  have h := congrArg c e
  rw [hc, hc, zero _ (central g), triv _ (central g), zero_add, hc, scalar] at h
  have e' : (1-a) • c g = c z - ρ g (c z) := by
    rw [sub_smul, one_smul, sub_eq_sub_iff_add_eq_add]
    exact h
  calc
    c g = u • (1-a) • c g := by rw [smul_smul,unit,one_smul]
    _ = _ := by rw [e', smul_sub, map_neg, map_smul, sub_neg_eq_add, add_comm, sub_eq_add_neg]

end Descent

end EllipticRank.Growth
