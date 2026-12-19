import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

namespace EllipticRank.Paired

section Pencil
variable {R : Type*} [CommRing R]

def D (s : R) := s^3+s-2
def N (s : R) := 1-3*s^2+18*s
def L (s : R) := -3*s^4-6*s^2+24*s+1
def H (s : R) := -3*s^4+36*s^3+6*s^2-12*s+37
def A (s : R) := 54*s^6+36*s^5-270*s^4+1080*s^3+90*s^2+228*s-450
def cub (s x w : R) :=
  N s*(x^3+x*w^2-2*w^3)+D s*(3*x^2*w-18*x*w^2-w^3)

theorem root (s : R) : cub s s 1 = 0 := by unfold cub N D; ring

theorem denominator (s z : R) :
    N s*(1+3*D s*z)-3*D s*(s+N s*z) = L s := by unfold L N D; ring

theorem inverse (s z : R) :
    (s+N s*z)-s*(1+3*D s*z) = z*L s := by unfold L N D; ring

set_option maxHeartbeats 800000 in
theorem pencil (s z : R) :
    cub s (s+N s*z) (1+3*D s*z) = L s*z*(H s+A s*z+H s^2*z^2) := by
  unfold cub N D L H A
  ring

theorem weierstrass (s z y : R) (e : y^2 = z*(H s+A s*z+H s^2*z^2)) :
    (H s^2*y)^2 = (H s^2*z)^3 + A s*(H s^2*z)^2 + H s^3*(H s^2*z) := by
  rw [mul_pow, e]
  ring

theorem otherFactor (s : R) : A s^2 - 4*H s^3 = -112*L s^3 := by
  unfold A H L
  ring

theorem bezout (s : R) :
    (9*s^3-109*s^2-9*s+65)*L s + (-9*s^3+s^2-15*s+83)*H s = 3136 := by
  unfold L H
  ring

theorem simpleL (s : R) :
    (12*s^2+16)*L s + (-3*s^3-7*s+18)*(-12*s^3-12*s+24) = 448 := by
  unfold L
  ring

theorem simpleH (s : R) :
    (-12*s^2+72*s+340)*H s + (3*s^3-27*s^2-115*s+3)*(-12*s^3+108*s^2+12*s-12)
      = 12544 := by
  unfold H
  ring

theorem discriminant (s : R) :
    16*(H s^3)^2*(A s^2-4*H s^3) = -1792*H s^6*L s^3 := by
  rw [otherFactor]
  ring

theorem dualFactor (a b : R) : (-2*a)^2-4*(a^2-4*b) = 16*b := by ring

end Pencil

section Residues
variable {K : Type*} [Field K]

/-- On a split nodal cubic with the two nonzero roots coincident,
every nonzero abscissa has square residue, including at the node. -/
theorem squareAtNode (x y u : K) (split : IsSquare u)
    (eq : y^2 = x*(x-u)^2) : IsSquare x := by
  by_cases h : x = u
  · exact h.symm ▸ split
  have nz : x-u ≠ 0 := sub_ne_zero.mpr h
  refine ⟨y/(x-u),?_⟩
  rw [← sq,div_pow,eq,mul_div_cancel_right₀ _ (pow_ne_zero _ nz)]

theorem nodeForm (a b x u : K) (ha : a = -2*u) (hb : b = u^2) :
    x^3+a*x^2+b*x = x*(x-u)^2 := by rw [ha,hb]; ring

end Residues

abbrev F := ZMod 3
abbrev Plane := F × F

/-- In symplectic coordinates, the two terms of the self cup agree. -/
theorem selfCup (u v : Plane) :
    (u.1*v.2-u.2*v.1) - (v.1*u.2-v.2*u.1) = 2*(u.1*v.2-u.2*v.1) := by ring

theorem forcedLine (u v : Plane) (nonzero : u ≠ 0)
    (cup : (u.1*v.2-u.2*v.1) - (v.1*u.2-v.2*u.1) = 0) :
    ∃ c : F, v = c • u := by
  rw [selfCup] at cup
  have h := sub_eq_zero.mp ((mul_eq_zero.mp cup).resolve_left (by decide))
  by_cases a : u.1 = 0
  · have b : u.2 ≠ 0 := fun e => nonzero (Prod.ext a e)
    rw [a,zero_mul] at h
    have t := (mul_eq_zero.mp h.symm).resolve_left b
    refine ⟨v.2/u.2,Prod.ext ?_ ?_⟩
    · change v.1 = _ * u.1
      rw [t,a,mul_zero]
    · exact (div_mul_cancel₀ _ b).symm
  · refine ⟨v.1/u.1,Prod.ext (div_mul_cancel₀ _ a).symm ?_⟩
    change v.2 = v.1 / u.1 * u.2
    field_simp
    exact (mul_comm _ _).trans (h.trans (mul_comm _ _))

/-- Exact annihilator form of the Poitou–Tate input, specialized
to a prime where all dual localizations vanish. -/
theorem prescribed {X Y : Type*} [Zero Y] (loc : X → Plane) (dual : Set Y)
    (pair : Plane → Y → F)
    (pt : ∀ u, u ∈ Set.range loc ↔ ∀ y ∈ dual, pair u y = 0)
    (split : ∀ y ∈ dual, y = 0) (zero : ∀ u, pair u 0 = 0) :
    Function.Surjective loc := by
  intro u
  exact (pt u).mpr fun y hy => by rw [split y hy,zero]

theorem zeroInertiaCounterexample : ∃ u v : Plane,
    u = 0 ∧ 2*(u.1*v.2-u.2*v.1) = 0 ∧ ¬ ∃ c : F, v = c • u := by
  exact ⟨0,(1,0),rfl,by simp, by simp⟩

section PairedBound
open Module
abbrev B := ZMod 2

/-- At opposite primes the binary cross matrix is the identity. -/
theorem solveCross {k : ℕ} (x : Fin k → B) (m : Fin k → Fin k → B)
    (identity : ∀ i j, m i j = if j = i then 1 else 0)
    (sq : ∀ i, ∑ j, m i j * x j = 0) : x = 0 := by
  ext i
  simpa [identity] using sq i

theorem reverseCross {k : ℕ} (m n : Fin k → Fin k → B)
    (identity : ∀ i j, m i j = if j = i then 1 else 0)
    (reciprocity : ∀ i j, n i j = m j i) :
    ∀ i j, n i j = if j = i then 1 else 0 := by
  intro i j
  rw [reciprocity,identity]
  by_cases h : i = j
  · subst j; simp
  · simp [h,Ne.symm h]

theorem binaryBound {X : Type*} [AddCommGroup X] [Module B X]
    [FiniteDimensional B X] {k b : ℕ}
    (outside : X →ₗ[B] (Fin b → B)) (selected : X →ₗ[B] (Fin k → B))
    (support : ∀ x, outside x = 0 → selected x = 0 → x = 0)
    (m : Fin k → Fin k → B) (identity : ∀ i j, m i j = if j = i then 1 else 0)
    (sq : ∀ x, outside x = 0 → ∀ i, ∑ j, m i j * selected x j = 0) :
    finrank B X ≤ b := by
  have inj : Function.Injective outside := by
    intro x y e
    have z : outside (x-y) = 0 := by rw [map_sub,e,sub_self]
    exact sub_eq_zero.mp (support _ z (solveCross _ m identity (sq _ z)))
  simpa using outside.finrank_le_finrank_of_injective inj

theorem cap (r a c b : ℕ) (sizes : r+2 = a+c) (ha : a ≤ b+1) (hc : c ≤ b+1) :
    r ≤ 2*b := by omega

end PairedBound

section Gluing
open Module
variable {X : Type*} [AddCommGroup X] [Module F X] {k : ℕ}

/-- Local inertia functionals normalized to send their chosen direction to one. -/
theorem readSum (cls : Fin k → X) (read : Fin k → X →ₗ[F] F)
    (atPrime : ∀ i j, read i (cls j) = if j = i then 1 else 0)
    (w : Fin k → F) (i : Fin k) :
    read i (∑ j, w j • cls j) = w i := by
  simp [map_sum,map_smul,atPrime]

theorem survive (cls : Fin k → X) (read : Fin k → X →ₗ[F] F)
    (atPrime : ∀ i j, read i (cls j) = if j = i then 1 else 0)
    {b : ℕ} (extra : (Fin k → F) →ₗ[F] (Fin b → F))
    (strict : Submodule F X) [FiniteDimensional F strict]
    (accepted : ∀ w, extra w = 0 → (∑ j, w j • cls j) ∈ strict) :
    k ≤ finrank F strict + b := by
  let f : extra.ker →ₗ[F] strict :=
    { toFun := fun w => ⟨∑ j, w.val j • cls j, accepted w.val w.property⟩
      map_add' := by
        intro x y
        apply Subtype.ext
        simp [add_smul,Finset.sum_add_distrib]
      map_smul' := by
        intro a x
        apply Subtype.ext
        simp [Finset.smul_sum,mul_smul] }
  have inj : Function.Injective f := by
    intro x y h
    have eq : (∑ j, x.val j • cls j) = (∑ j, y.val j • cls j) := congrArg Subtype.val h
    apply Subtype.ext
    funext i
    rw [← readSum cls read atPrime x.val i,eq,readSum cls read atPrime]
  have h := f.finrank_le_finrank_of_injective inj
  have e := extra.finrank_range_add_finrank_ker
  have le := Submodule.finrank_le extra.range
  simp only [Module.finrank_pi,Fintype.card_fin] at e le
  omega

end Gluing

theorem estimates (r b k s c h : ℕ)
    (rank : r ≤ 2*b) (survives : 2*k ≤ s + 2*b)
    (row : s ≤ c) (kummer : s ≤ r + h) :
    2*k ≤ c + 2*b ∧ 2*k ≤ h + 4*b := by omega

theorem fixedBound {E : Type*} (rank row sha : E → ℕ) (b : ℕ)
    (family : ∀ k : ℕ, ∃ e, rank e ≤ 2*b ∧ 2*k ≤ row e + 2*b ∧ 2*k ≤ sha e + 4*b) :
    ∀ n, ∃ e, rank e ≤ 2*b ∧ n < row e ∧ n < sha e := by
  intro n
  obtain ⟨e,hr,hc,hs⟩ := family (n+2*b+1)
  exact ⟨e,hr,by omega,by omega⟩

/-- In the first order test after a simple residue root, precisely
one lift is forbidden. -/
theorem badLift {K : Type*} [Field K] (a d : K) (hd : d ≠ 0) :
    ∃! t : K, a+t*d = 0 := by
  refine ⟨-a/d,by change a+(-a/d)*d=0; rw [div_mul_cancel₀ _ hd,add_neg_cancel],?_⟩
  intro y hy
  apply (eq_div_iff hd).mpr
  exact eq_neg_of_add_eq_zero_left (by rw [add_comm,hy])

theorem roughCount (x z m t : ℕ) (hx : 1 < x)
    (rough : x ≤ z^m) (small : z^t ≤ x^9) : t ≤ 9*m := by
  have le : x^t ≤ x^(9*m) := calc
    x^t ≤ (z^m)^t := Nat.pow_le_pow_left rough _
    _ = (z^t)^m := by rw [← pow_mul, Nat.mul_comm m t, pow_mul]
    _ ≤ (x^9)^m := Nat.pow_le_pow_left small _
    _ = x^(9*m) := (pow_mul x 9 m).symm
  exact (Nat.pow_le_pow_iff_right hx).mp le

/-- Given the prime-by-prime lifting and the local cup equation,
every chosen line at every selected prime has a matching class.
The off-diagonal zeros are essential. -/
theorem chooseLines {k : ℕ} {X : Type*}
    (inertia frob : X → Fin k → Plane)
    (lift : ∀ i u, ∃ x, inertia x i = u ∧
      ∀ j, j ≠ i → inertia x j = 0 ∧ frob x j = 0)
    (global : ∀ x i, (∀ j, j ≠ i → inertia x j = 0 ∧ frob x j = 0) →
      let u := inertia x i
      let v := frob x i
      (u.1*v.2-u.2*v.1) - (v.1*u.2-v.2*u.1) = 0)
    (line : Fin k → Plane) (nz : ∀ i, line i ≠ 0) :
    ∃ cls : Fin k → X, ∀ i,
      (∀ j, inertia (cls i) j = if j = i then line i else 0) ∧
      ∀ j, ∃ c : F, frob (cls i) j = c • line j := by
  choose f hf using fun i => lift i (line i)
  refine ⟨f,fun i => ⟨?_,?_⟩⟩
  · intro j
    split
    · next h => subst j; exact (hf i).1
    · next h => exact ((hf i).2 j h).1
  · intro j
    by_cases h : j = i
    · subst j
      have cup := global _ i (hf i).2
      dsimp only at cup
      rw [(hf i).1] at cup
      exact forcedLine _ _ (nz i) cup
    · exact ⟨0,by rw [((hf i).2 j h).2,zero_smul]⟩

theorem boundedRankUnboundedSha {E : Type*} (rank strict row sha : E → ℕ)
    (b : ℕ)
    (input : ∀ k, ∃ e a c, rank e+2 = a+c ∧ a ≤ b+1 ∧ c ≤ b+1 ∧
      2*k ≤ strict e + 2*b ∧ strict e ≤ row e ∧ strict e ≤ rank e + sha e) :
    ∀ n, ∃ e, rank e ≤ 2*b ∧ n < row e ∧ n < sha e := by
  apply fixedBound rank row sha b
  intro k
  obtain ⟨e,a,c,sizes,ha,hc,lo,re,ku⟩ := input k
  have h := cap _ _ _ _ sizes ha hc
  exact ⟨e,h,estimates _ _ _ _ _ _ h lo re ku⟩

section Transfer
variable {G I : Type*} [Fintype I]

theorem rayCharacter {W : Type*} [AddCommGroup W] [Module F W] (t : W) (nz : t ≠ 0) :
    ∃ ψ : Module.Dual F W, ψ t = 1 :=
  Module.Projective.exists_dual_eq_one F nz

/-- The action permutes the summands. There is no division by the index. -/
theorem transfer [Group G] (p : G → Equiv.Perm I) (ρ : G → Plane →ₗ[F] Plane)
    (w : I → Plane) (a : G → I → F)
    (perm : ∀ g h i, p (g*h) i = p g (p h i))
    (act : ∀ g i, w (p g i) = ρ g (w i))
    (rule : ∀ g h i, a (g*h) i = a g (p h i)+a h i) (g h : G) :
    (∑ i, a (g*h) i • w (p (g*h) i)) =
    (∑ i, a g i • w (p g i)) + ρ g (∑ i, a h i • w (p h i)) := by
  simp only [rule,perm,add_smul,Finset.sum_add_distrib,map_sum,map_smul]
  congr 1
  · exact Equiv.sum_comp (p h) (fun i => a g i • w (p g i))
  · simp only [act g]

theorem onePlace (w : I → Plane) (a : I → F) (i : I)
    (atI : a i = 1) (off : ∀ j, j ≠ i → a j = 0) :
    (∑ j, a j • w j) = w i := by
  rw [Finset.sum_eq_single i,atI,one_smul]
  · exact fun j _ h => by rw [off j h,zero_smul]
  · simp

theorem sectionChange (p : Equiv.Perm I) (r : Plane →ₗ[F] Plane)
    (w : I → Plane) (act : ∀ i, w (p i) = r (w i))
    (a b : I → F) :
    (∑ i, (a i + b i - b (p i)) • w (p i)) =
      (∑ i, a i • w (p i)) + r (∑ i, b i • w i) - ∑ i, b i • w i := by
  have e := Equiv.sum_comp p (fun i => b i • w i)
  simp only [sub_smul,add_smul,Finset.sum_sub_distrib,Finset.sum_add_distrib,e]
  simp only [act,map_sum,map_smul]

end Transfer

end EllipticRank.Paired
