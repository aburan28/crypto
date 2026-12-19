import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.Algebra.Module.NatInt
import Mathlib.Data.Finset.Max
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.SetTheory.Cardinal.Finite
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring

namespace EllipticRank.Components

section Congruence
variable {A : Type} [AddCommGroup A] (f : A →+ A)

theorem power (x d : A) (hx : f x = x+d) (hd : f d = d) (n : ℕ) :
    f^[n] x = x + n • d := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, map_add, hx, map_nsmul, hd, succ_nsmul]
    abel

theorem cocycleSum (x d : A) (hx : f x = x+d) (hd : f d = d)
    (s : ℕ → A) (zero : s 0 = 0) (step : ∀ i, s (i+1) = s i + f^[i] x)
    (n : ℕ) : s n = n • x + n.choose 2 • d := by
  induction n with
  | zero => simp [zero]
  | succ n ih =>
    rw [step, ih, power f x d hx hd, Nat.choose_succ_succ, Nat.choose_one_right, add_smul n (n.choose 2),
      succ_nsmul]
    abel

theorem adjacent (n : ℕ) (hn : 0 < n)
    (tors : ∀ x : A, (23^(n+1) : ℕ) • x = 0)
    (cong : ∀ x, ∃ y, f x = x + (23^n : ℕ) • y)
    (x : A) (s : ℕ → A) (zero : s 0 = 0)
    (step : ∀ i, s (i+1) = s i + f^[i] x) :
    f^[23] x = x ∧ s 23 = (23 : ℕ) • x := by
  obtain ⟨y,hy⟩ := cong x
  let d := (23^n : ℕ) • y
  have h0 : (23 : ℕ) • d = 0 := by
    unfold d
    rw [← mul_smul, ← pow_succ', tors]
  have hd : f d = d := by
    obtain ⟨z,hz⟩ := cong y
    unfold d
    rw [map_nsmul, hz, smul_add, ← mul_smul, ← pow_add, show n+n = (n+1)+(n-1) by omega,
        pow_add, mul_comm, mul_smul, tors, smul_zero, add_zero]
  constructor
  · rw [power f x d hy hd, h0, add_zero]
  · rw [cocycleSum f x d hy hd s zero step,
        show Nat.choose 23 2 = 11 * 23 by decide, mul_smul, h0, smul_zero, add_zero]

end Congruence

section Tower
variable {A : Type} [AddCommGroup A]

/-- Indexed by n=0,1,..., with B 0 trivial. Membership in B n
means that the cohomology class at level n is unramified upstairs. -/
structure Tower (A : Type) [AddCommGroup A] where
  B : ℕ → AddSubgroup A
  desc : ∀ n, ∀ x ∈ B (n+1), (23 : ℕ) • x ∈ B n
  inc : Monotone B

namespace Tower
variable (T : Tower A)

def Reach (n j : ℕ) (x : A) : Prop :=
  ∃ y ∈ T.B (n+j+1), (23^n : ℕ) • y = x ∧ (23 : ℕ) • x = 0

theorem next {n j : ℕ} {x : A} (h : T.Reach (n+1) j x) : T.Reach n j x := by
  obtain ⟨y,hy,e,hx⟩ := h
  rw [show n+1+j+1 = n+j+1+1 by omega] at hy
  exact ⟨_,T.desc _ y hy,by rw [← mul_smul, ← pow_succ,e],hx⟩

theorem down {n m j : ℕ} (h : n ≤ m) {x : A} (hx : T.Reach m j x) :
    T.Reach n j x := by
  induction h with
  | refl => exact hx
  | step _ ih => exact ih (T.next hx)

theorem horizontal {n j k : ℕ} (h : j ≤ k) {x : A} (hx : T.Reach n j x) :
    T.Reach n k x := by
  obtain ⟨y,hy,e,hx⟩ := hx
  exact ⟨y,T.inc (by omega : n+j+1 ≤ n+k+1) hy,e,hx⟩

theorem bottom {n j : ℕ} {x : A} (h : T.Reach n j x) : x ∈ T.B (j+1) := by
  obtain ⟨y,hy,he,_⟩ := T.down (Nat.zero_le _) h
  simp only [zero_add, pow_zero, one_smul] at hy he
  exact he ▸ hy

theorem cutoff (j : ℕ) (finite : Finite (T.B (j+1))) :
    ∃ N, ∀ n ≥ N, ∀ x, T.Reach n j x ↔ ∀ m, T.Reach m j x := by
  classical
  let _ := Fintype.ofFinite (T.B (j+1))
  have find (x : T.B (j+1)) : ∃ n, T.Reach n j x.val → ∀ m, T.Reach m j x.val := by
    by_cases h : ∀ m, T.Reach m j x.val
    · exact ⟨0, fun _ => h⟩
    push Not at h
    obtain ⟨m,hm⟩ := h
    exact ⟨m,fun h => (hm h).elim⟩
  choose f hf using find
  refine ⟨Finset.univ.sup f, ?_⟩
  intro n hn x
  refine ⟨fun hx => ?_,fun h => h n⟩
  let y : T.B (j+1) := ⟨x,T.bottom hx⟩
  exact hf y (T.down ((Finset.le_sup (f := f) (Finset.mem_univ y)).trans hn) hx)


variable {L F : Type} [AddCommGroup L] [AddCommGroup F]
  (a : ℕ → L →+ A) (compat : ∀ n x, (23 : ℕ) • a (n+1) x = a n x)
  (φ : L →+ F) (good : ∀ x, φ x = 0 → ∀ n, a n x ∈ T.B n)

theorem sameImage (safe : ∀ x, φ x = 0 → ∀ n, a n x ∈ T.B n)
    {x y : L} (h : φ x = φ y) (n : ℕ) :
    a n x ∈ T.B n ↔ a n y ∈ T.B n := by
  have he := safe (x-y) (by rw [map_sub,h,sub_self]) n
  rw [map_sub] at he
  constructor
  · intro hx
    simpa using (T.B n).sub_mem hx he
  · intro hy
    simpa using (T.B n).add_mem he hy

include compat in
theorem acceptsDown {n m : ℕ} (h : n ≤ m) {x : L} (hx : a m x ∈ T.B m) :
    a n x ∈ T.B n := by
  induction h with
  | refl => exact hx
  | step _ ih =>
    apply ih
    rw [← compat]
    exact T.desc _ _ hx

include compat good in
theorem fixedLattice [Finite F] :
    ∃ N, ∀ n ≥ N, ∀ x, a n x ∈ T.B n ↔ ∀ m, a m x ∈ T.B m := by
  classical
  let _ := Fintype.ofFinite F
  have fail (u : F) : ∃ n, ∀ x, φ x = u → a n x ∈ T.B n → ∀ m, a m x ∈ T.B m := by
    by_cases h : ∀ x, φ x = u → ∀ m, a m x ∈ T.B m
    · exact ⟨0,fun x hx _ => h x hx⟩
    push Not at h
    obtain ⟨y,hy,m,hm⟩ := h
    exact ⟨m, fun _ hx hs => (hm ((T.sameImage a φ good (hx.trans hy.symm) m).mp hs)).elim⟩
  choose f hf using fail
  refine ⟨Finset.univ.sup f, ?_⟩
  intro n hn x
  exact ⟨fun h => hf (φ x) x rfl (T.acceptsDown a compat
    ((Finset.le_sup (f := f) (Finset.mem_univ (φ x))).trans hn) h), fun h => h n⟩

include compat in
theorem lowerLevel (n j : ℕ) (x : L) :
    (23^j : ℕ) • a (n+j) x = a n x := by
  induction j with
  | zero => simp
  | succ j ih => rw [pow_succ,mul_smul,← Nat.add_assoc,compat,ih]

include compat good in
theorem finiteReach (n j : ℕ) (x : L) (h : (23^j : ℕ) • φ x = 0)
    (zero : a 0 x = 0) : T.Reach n j (a 1 x) := by
  have e := good ((23^j : ℕ) • x) (by rw [map_nsmul,h]) (n+j+1)
  rw [map_nsmul, show n+j+1 = n+1+j by omega,lowerLevel a compat, show n+1+j = n+j+1 by omega] at e
  refine ⟨_,e,?_,?_⟩
  · rw [Nat.add_comm n 1,lowerLevel a compat]
  · exact (compat 0 x).trans zero

end Tower
end Tower

section Numerical

/-- A bound on the size of the obstruction quotient, together with
the image in the last digit, gives a finite upper bound. -/
theorem lossBound {V Y Z : Type} [Finite V] [Finite Y] [Finite Z]
    (lab : V → Y) (readout : V → Z)
    (sep : ∀ x y, lab x = lab y → readout x = readout y → x = y)
    (t b d : ℕ) (h : Nat.card V = 23^t) (hy : Nat.card Y ≤ 23^b)
    (hz : Nat.card Z ≤ 23^d) : t ≤ b+d := by
  let e := fun x => (lab x, readout x)
  have he : Function.Injective e :=
    fun x y eq => sep x y (congrArg Prod.fst eq) (congrArg Prod.snd eq)
  have hle := Nat.card_le_card_of_injective e he
  rw [h,Nat.card_prod] at hle
  have hc := hle.trans (Nat.mul_le_mul hy hz)
  rw [← pow_add,Nat.pow_le_pow_iff_right (by decide : 1 < 23)] at hc
  exact hc

theorem rankBound {r s t lost e b d : ℕ} (h : t ≤ b+d)
    (exactness : r+s = t+lost) (hlo : lost ≤ 1) (hp : (r+s)%2 = e) :
    r ≤ b+d + (b+d+e)%2 := by omega

theorem tateValuation (n a k : ℕ) :
    23^n ∣ 23^(n-min n a)*k ↔ 23^(min n a) ∣ k := by
  have h : 23^n = (23 : ℕ)^(n-min n a) * 23^(min n a) := by
    rw [← pow_add, Nat.sub_add_cancel (min_le_left _ _)]
  conv_lhs => lhs; rw [h]
  exact Nat.mul_dvd_mul_iff_left (Nat.pow_pos (by decide))

theorem blockLength (n a j : ℕ) (ha : a ≤ n) (hj : j < n) :
    n-j ≤ n-a ↔ a ≤ j := by omega

theorem tailJump (n a : ℕ) (ha : a ≤ n) :
    n+1-a = (n-a)+1 := by omega

/-- The observed localization matrix is nonsingular modulo 23. -/
theorem exampleKernel (x y : ZMod 23) :
    x + 8*y = 0 ∧ 9*x+y = 0 ↔ x = 0 ∧ y = 0 := by
  constructor
  · rintro ⟨h,g⟩
    have hy : y = 0 := calc
      y = (12 : ZMod 23) * 71 * y := by rw [show (12 : ZMod 23)*71 = 1 by decide,one_mul]
      _ = 12*(9*(x+8*y)-(9*x+y)) := by ring
      _ = 0 := by rw [h,g]; simp
    exact ⟨by simpa [hy] using h,hy⟩
  · rintro ⟨rfl,rfl⟩
    simp

theorem missedDirection :
    ((-8 : ZMod 23) + 8*1 = 0) ∧ (9*(-8 : ZMod 23) + 1 ≠ 0) := by decide

end Numerical

section Joint
variable {A L F : Type} [AddCommGroup A] [AddCommGroup L] [AddCommGroup F]
    (T : Tower A) (a : ℕ → L →+ A)
    (compat : ∀ n x, (23 : ℕ) • a (n+1) x = a n x)
    (φ : L →+ F) (safe : ∀ x, φ x = 0 → ∀ n, a n x ∈ T.B n)
    (zero : ∀ x, a 0 x = 0)

include compat safe zero in
theorem jointDifference (n j : ℕ) (x y z : L)
    (same : (23^j : ℕ) • φ x - (23^j : ℕ) • φ y = (23^(j+1) : ℕ) • φ z) :
    T.Reach n j (a 1 x - a 1 y) := by
  have h0 : (23^j : ℕ) • φ (x-y-(23 : ℕ) • z) = 0 := by
    rw [map_sub,map_sub,map_nsmul,smul_sub,smul_sub,same,pow_succ,mul_smul,sub_self]
  have he := T.finiteReach a compat φ safe n j _ h0 (zero _)
  have hk : (23 : ℕ) • a 1 z = 0 := (compat 0 z).trans (zero z)
  rwa [map_sub,map_sub,map_nsmul,hk,sub_zero] at he

theorem countLabels {V Y : Type} [Finite V] [Finite Y] (n j b d t : ℕ)
    [Finite {x // T.Reach n j x}]
    (lab : V → Y) (v : V → A) (hv : Function.Injective v)
    (same : ∀ x y, lab x = lab y → T.Reach n j (v x - v y))
    (card : Nat.card V = 23^t) (labels : Nat.card Y ≤ 23^b)
    (images : Nat.card {x // T.Reach n j x} ≤ 23^d) : t ≤ b+d := by
  classical
  let rep (y : Set.range lab) := Classical.choose y.property
  have sectionEq (y : Set.range lab) : lab (rep y) = y.val := Classical.choose_spec y.property
  let pick (x : V) : Set.range lab := ⟨lab x,x,rfl⟩
  let out (x : V) : {x // T.Reach n j x} :=
    ⟨v x - v (rep (pick x)), same x _ (sectionEq (pick x)).symm⟩
  refine lossBound lab out ?_ t b d card labels images
  intro x y e h
  have he : pick x = pick y := Subtype.ext e
  have hh : v x - v (rep (pick x)) = v y - v (rep (pick y)) := congrArg Subtype.val h
  rw [he] at hh
  exact hv (sub_left_inj.mp hh)

end Joint

/-- Integer representatives for the two local rows at level n+1. -/
theorem exampleParam (n : ℕ) (u x y : ℤ) (hu : (u : ZMod 23) = 8) :
    ((23 : ℤ)^(n+1) ∣ x + u*y) ∧ (23 : ℤ) ∣ 9*x+y ↔
    ∃ k z : ℤ, y = 23*k ∧ x = -u*(23*k) + 23^(n+1)*z := by
  constructor
  · rintro ⟨⟨z,hz⟩,h⟩
    have hd : (23 : ℤ) ∣ x + u*y := ⟨23^n*z, by rw [hz,pow_succ']; ring⟩
    have cast (a : ℤ) (ha : (23 : ℤ) ∣ a) : (a : ZMod 23) = 0 :=
      (ZMod.intCast_zmod_eq_zero_iff_dvd a 23).mpr (by simpa using ha)
    have h1 := cast _ hd
    have h2 := cast _ h
    simp only [Int.cast_add, Int.cast_mul, Int.cast_ofNat, hu] at h1 h2
    have hy := ((exampleKernel _ _).mp ⟨h1,h2⟩).2
    have dy : (23 : ℤ) ∣ y := by
      simpa using (ZMod.intCast_zmod_eq_zero_iff_dvd y 23).mp hy
    obtain ⟨k,hk⟩ := dy
    refine ⟨k,z,hk,?_⟩
    rw [← hk, ← hz]
    ring
  · rintro ⟨k,z,rfl,rfl⟩
    exact ⟨⟨z, by ring⟩, ⟨9*(-u*k+23^n*z)+k, by rw [pow_succ]; ring⟩⟩

theorem examplePeriod (n : ℕ) (k l : ℤ) :
    (23 : ℤ)^(n+1) ∣ 23*k-23*l ↔ (23 : ℤ)^n ∣ k-l := by
  rw [pow_succ', ← mul_sub]
  constructor
  · rintro ⟨a,h⟩
    rw [mul_assoc] at h
    exact ⟨a,by omega⟩
  · rintro ⟨a,h⟩
    exact ⟨a,by rw [h, mul_assoc]⟩

end EllipticRank.Components
