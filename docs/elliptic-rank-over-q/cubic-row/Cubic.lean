import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.NumberTheory.PrimesCongruentOne
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Group
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace EllipticRank.Cubic

abbrev F := ZMod 3
abbrev Plane := F × F
def row (l x : Plane) := l.1*x.1 + l.2*x.2

/-- Two independent conjugates of a row detect any nonzero vector. -/
theorem separate (l m x : Plane) (h : l.1*m.2 - l.2*m.1 ≠ 0)
    (u : row l x = 0) (v : row m x = 0) : x = 0 := by
  have j : (l.1*m.2 - l.2*m.1)*x.1 = 0 := by
    calc
      _ = m.2*row l x-l.2*row m x := by unfold row; ring
      _ = 0 := by rw [u,v]; ring
  have k : (l.1*m.2 - l.2*m.1)*x.2 = 0 := by
    calc
      _ = l.1*row m x-m.1*row l x := by unfold row; ring
      _ = 0 := by rw [u,v]; ring
  exact Prod.ext ((mul_eq_zero.mp j).resolve_left h) ((mul_eq_zero.mp k).resolve_left h)

section Descent
variable {G : Type*} [Group G] (ρ : G → Plane →ₗ[F] Plane)
    (c : G → Plane) (cc : ∀ g h, c (g*h) = c g + ρ g (c h))

include cc in
theorem evalMul (l : Plane) (g h : G) (fix : ∀ x, row l (ρ g x) = row l x) :
    row l (c (g*h)) = row l (c g) + row l (c h) := by
  rw [cc, ← fix (c h)]
  simp only [row,Prod.fst_add,Prod.snd_add]
  ring

omit [Group G] in
theorem insensitive (l : Plane) (g : G) (x : Plane)
    (fix : ∀ y, row l (ρ g y) = row l y) :
    row l (c g + (ρ g x - x)) = row l (c g) := by
  calc
    _ = row l (c g) + (row l (ρ g x) - row l x) := by
      simp only [row,Prod.fst_add,Prod.snd_add,Prod.fst_sub,Prod.snd_sub]
      ring
    _ = _ := by rw [fix,sub_self,add_zero]

include cc in
theorem conjugate (g n : G) (triv : ∀ x, ρ (g*n*g⁻¹) x = x) :
    c (g*n*g⁻¹) = ρ g (c n) := by
  have p := cc (g*n*g⁻¹) g
  rw [inv_mul_cancel_right,cc,triv] at p
  exact add_right_cancel (p.symm.trans (add_comm _ _))

include cc in
theorem detect (N : Subgroup G) (normal : ∀ g n, n ∈ N → g*n*g⁻¹ ∈ N)
    (triv : ∀ n ∈ N, ∀ x, ρ n x = x) (l m : Plane) (g : G)
    (move : ∀ x, row l (ρ g x) = row m x)
    (indep : l.1*m.2 - l.2*m.1 ≠ 0)
    (zero : ∀ n ∈ N, row l (c n) = 0) :
    ∀ n ∈ N, c n = 0 := by
  intro n hn
  have h := normal g n hn
  have e := zero _ h
  rw [conjugate ρ c cc g n (triv _ h), move] at e
  exact separate l m _ indep (zero _ hn) e

include cc in
theorem cube (g : G) (u : Plane)
    (step : ρ g (c g) = c g + u) (fixed : ρ g u = u) :
    c (g^3) = 0 := by
  rw [show g^3 = g*(g*g) by simp [pow_succ,mul_assoc],cc,cc,map_add,step,map_add,step,fixed]
  have triple (x : Plane) : x + x + x = 0 := by
    have e : ((1+1+1 : F) • x) = 0 := by rw [show (1+1+1 : F) = 0 by decide,zero_smul]
    simpa only [add_smul,one_smul] using e
  calc
    _ = (c g + c g + c g) + (u+u+u) := by abel
    _ = 0 := by rw [triple,triple,add_zero]

end Descent

/-- A homomorphism killed on the kernel of a surjective cubic
character is a scalar multiple of that character in each coordinate. -/
theorem throughRadical {G : Type*} [Group G] (c : G → Plane) (χ : G → F)
    (hc : ∀ x y, c (x*y) = c x + c y) (hχ : ∀ x y, χ (x*y) = χ x + χ y)
    (kill : ∀ x, χ x = 0 → c x = 0) (z : G) (hz : χ z = 1) :
    ∀ x, c x = χ x • c z := by
  have e : ∀ x y, χ x = χ y → c x = c y := by
    intro x y h
    have k : χ (x*y⁻¹) = 0 := by
      have a := hχ (x*y⁻¹) y
      rw [inv_mul_cancel_right,h] at a
      exact add_right_cancel (a.symm.trans (zero_add _).symm)
    have a := hc (x*y⁻¹) y
    rwa [inv_mul_cancel_right,kill _ k,zero_add] at a
  intro x
  have cases : ∀ t : F, t = 0 ∨ t = 1 ∨ t = 1+1 := by decide
  rcases cases (χ x) with h | h | h
  · rw [h,zero_smul,kill _ h]
  · rw [h,one_smul]
    exact e x z (h.trans hz.symm)
  · rw [h,add_smul,one_smul,← hc]
    exact e x (z*z) (by rw [hχ,hz,h])

theorem noCyclo {G : Type*} (c : G → Plane) (χ : G → F) (z : G)
    (ρ : G → Plane →ₗ[F] Plane) (det : G → F) (conj : G → G → G)
    (mult : ∀ x, c x = χ x • c z)
    (act : ∀ g, c (conj g z) = ρ g (c z)) (cyclo : ∀ g, χ (conj g z) = det g)
    (absent : ∀ v, (∀ g, ρ g v = det g • v) → v = 0) : ∀ x, c x = 0 := by
  have hh : c z = 0 := absent _ (fun g => by rw [← act, mult (conj g z), cyclo])
  intro x
  rw [mult x,hh,smul_zero]

section Bounds
open Module
variable {U S C Y : Type*}
    [AddCommGroup U] [Module F U]
    [AddCommGroup S] [Module F S] [FiniteDimensional F S]
    [AddCommGroup C] [Module F C] [FiniteDimensional F C]
    [AddCommGroup Y] [Module F Y]

theorem filtered (r b : ℕ) (loc : S →ₗ[F] U) (res : loc.ker →ₗ[F] C)
    (test : C →ₗ[F] Y) (valid : ∀ x, test (res x) = 0)
    (loss : finrank F res.ker ≤ b) (mw : r+b ≤ finrank F S) :
    r + finrank F test.range ≤ finrank F C + finrank F loc.range := by
  have h : res.range ≤ test.ker := by
    rintro _ ⟨x,rfl⟩
    exact valid x
  have e := Submodule.finrank_mono h
  have a := loc.finrank_range_add_finrank_ker
  have b' := res.finrank_range_add_finrank_ker
  have d := test.finrank_range_add_finrank_ker
  omega

theorem rankUpper (r c f d : ℕ) (h : r+f ≤ c+d) (hd : d ≤ 2) :
    r ≤ c-f+2 := by omega

theorem fieldDegree (l k : ℕ) (hl : l ≤ 8) (hk : k ≤ 3) : l*k ≤ 24 :=
  Nat.mul_le_mul hl hk

omit [FiniteDimensional F C] in
theorem inertiaLower (k : ℕ) (inertia : S →ₗ[F] U) (eqs : S →ₗ[F] C)
    (ray : 4*k ≤ finrank F inertia.range + finrank F inertia.ker + 2)
    (eqRank : finrank F eqs.range ≤ 3*k) :
    k ≤ finrank F eqs.ker + 2 := by
  have a := inertia.finrank_range_add_finrank_ker
  have d := eqs.finrank_range_add_finrank_ker
  omega

end Bounds

/-- Local tame inertia on the four representatives of the pairs ±row.
In coordinates with first basis vector on the Tate line, use rows
(1,0), (0,1), (1,1), (1,-1). -/
theorem localLine (a b c d : F) :
    (b = 0 ∧ c - a = 0 ∧ d - a = 0) ↔
      ∃ u : F, (a,b,c,d) = (u,0,u,u) := by
  simp only [sub_eq_zero, Prod.mk.injEq]
  constructor
  · rintro ⟨h,i,j⟩
    exact ⟨a,rfl,h,i,j⟩
  · rintro ⟨u,h,i,j,k⟩
    exact ⟨i,j.trans h.symm,k.trans h.symm⟩

theorem missingRow :
    ∃ a b c d : F, b = 0 ∧ c - a = 0 ∧ d - a ≠ 0 :=
  ⟨0,0,0,1,by decide⟩

theorem selectedPrimes (k : ℕ) :
    ∃ s : List ℕ, s.length = k ∧ s.Nodup ∧
      ∀ q ∈ s, q.Prime ∧ 11 < q ∧ q % 12 = 1 := by
  induction k with
  | zero => exact ⟨[],by simp⟩
  | succ k ih =>
    obtain ⟨s,hs,hn,hp⟩ := ih
    obtain ⟨q,hq,gt,eq⟩ :=
      Nat.exists_prime_gt_modEq_one (s.sum+12) (k := 12) (by decide)
    have out : q ∉ s := by
      intro h
      have := List.le_sum_of_mem h
      omega
    refine ⟨q::s,by simp [hs],List.nodup_cons.mpr ⟨out,hn⟩,?_⟩
    intro p h
    rcases List.mem_cons.mp h with rfl | h
    · exact ⟨hq,by omega,eq⟩
    · exact hp p h

theorem model (q u : ℤ) :
    -16*(4*(-3)^3 + 27*(2+q^3*u)^2) = -432*q^3*u*(4+q^3*u) := by ring

theorem leading : (-432 : ℚ)*4/144^3 = (-1/12 : ℚ)^3 := by norm_num

theorem gap (k r s f B : ℕ) (large : k ≤ s+2) (bound : r+f ≤ s+2)
    (small : s-f ≤ B) : r ≤ B+2 ∧ k ≤ f+B+2 := by omega

theorem antiLift {V W : Type*} [AddCommGroup V] [Module F V] [AddCommGroup W] [Module F W]
    (i : V →ₗ[F] V) (j : W →ₗ[F] W) (f : V →ₗ[F] W)
    (comm : ∀ v, f (i v) = j (f v)) (invol : ∀ v, i (i v) = v)
    (x : V) (odd : j (f x) = -f x) :
    ∃ y, i y = -y ∧ f y = f x := by
  refine ⟨i x - x, by rw [map_sub,invol,neg_sub],?_⟩
  rw [map_sub,comm,odd]
  have h : ((-1-1 : F) • f x) = f x := by
    rw [show (-1-1 : F) = 1 by decide,one_smul]
  simpa only [sub_smul,neg_smul,one_smul] using h

theorem rayLower (k u a b c : ℕ) (units : u ≤ 2) (image : 4*k ≤ a+u)
    (embeds : a ≤ b+c) (three : b ≤ 3*k) : k ≤ c+2 := by omega

theorem unboundedInertia
    {E : Type*} (rank tests size : E → ℕ)
    (family : ∀ k, ∃ e, rank e = 0 ∧ k ≤ tests e)
    (lower : ∀ e, tests e ≤ size e + 2) :
    ∀ bound, ∃ e, rank e = 0 ∧ bound < size e := by
  intro bound
  obtain ⟨e,h,i⟩ := family (bound+3)
  have := lower e
  exact ⟨e,h,by omega⟩

end EllipticRank.Cubic
