import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.Group.TypeTags.Basic
import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

namespace EllipticRank.Audit

section Sieve

def H (s : ℤ) := -3*s^4 + 36*s^3 + 6*s^2 - 12*s + 37
def L (s : ℤ) := -3*s^4 - 6*s^2 + 24*s + 1
def halfA (s : ℤ) := 27*s^6 + 18*s^5 - 135*s^4 + 540*s^3 + 45*s^2 + 114*s - 225

theorem scaledDual (s : ℤ) :
    halfA s ^ 2 - 4*(-7*L s^3) = H s^3 := by
  unfold H L halfA
  ring

theorem noSmallRoots (s : ℤ) (p : ℕ) (hp : p ∈ [2,3,5,7,11])
    (h : (p : ℤ) ∣ s) : ¬ (p : ℤ) ∣ H s * L s := by
  obtain ⟨u,rfl⟩ := h
  have e : ((H (p*u) * L (p*u) : ℤ) : ZMod p) = 37 := by
    unfold H L
    simp
  intro he
  have x := (ZMod.intCast_zmod_eq_zero_iff_dvd _ p).mpr he
  rw [e] at x
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hp
  rcases hp with rfl|rfl|rfl|rfl|rfl <;> revert x <;> decide

theorem Hmod5 (x : ZMod 5) :
    3*(-3*x^4 + 36*x^3 + 6*x^2 - 12*x + 37) =
      x^4 + 3*x^3 + 3*x^2 + 4*x + 1 := by
  revert x
  decide

theorem Lmod5 (x : ZMod 5) :
    3*(-3*x^4 - 6*x^2 + 24*x + 1) = x^4 + 2*x^2 + 2*x + 3 := by
  revert x
  decide

theorem noLinear : ∀ x : ZMod 5,
    x^4 + 3*x^3 + 3*x^2 + 4*x + 1 ≠ 0 ∧ x^4 + 2*x^2 + 2*x + 3 ≠ 0 := by decide

/-- If (X²+aX+b)(X²+cX+d) has the prescribed top coefficients,
then c and d are forced. Neither quartic admits the two bottom ones. -/
theorem noQuadratics : ∀ a b : ZMod 5,
    (let c := 3-a
     let d := 3-b-a*c
     ¬ (a*d+b*c = 4 ∧ b*d = 1)) ∧
    (let c := -a
     let d := 2-b-a*c
     ¬ (a*d+b*c = 2 ∧ b*d = 3)) := by decide

theorem avoidRoot {p : ℕ} [Fact p.Prime] (m n t : ZMod p) (hm : m ≠ 0) :
    ∃ x, n + m*x = t := by
  exact ⟨(t-n)/m, by rw [mul_div_cancel₀ _ hm]; ring⟩

theorem dividedValue (p a v y : ℤ) (h : p*a = v) (one : ¬ p^2 ∣ v)
    (coprime : IsCoprime p y) : ¬ p ∣ a*y := by
  intro bad
  have e := coprime.dvd_of_dvd_mul_right bad
  apply one
  rw [← h,pow_two]
  exact mul_dvd_mul_left _ e

end Sieve

section Lifting

abbrev Bit := ZMod 2

/-- The sign of each earlier prime is independent. A cube kills
the elementary 3-extension and preserves every quadratic sign. -/
theorem cubeSigns {G U : Type*} [Group G] [Group U] {k : ℕ}
    (π : G →* U) (sign : G →* Multiplicative (Fin k → Bit))
    (lift : ∀ i : Fin k, ∃ g, π g ^ 3 = 1 ∧
      ∀ j, (sign g).toAdd j = if j = i then 1 else 0)
    (wanted : Fin k → Bit) : ∃ g, π g = 1 ∧ (sign g).toAdd = wanted := by
  classical
  have aux (s : Finset (Fin k)) :
      ∃ g, π g = 1 ∧ ∀ j, (sign g).toAdd j = if j ∈ s then wanted j else 0 := by
    induction s using Finset.induction_on with
    | empty => exact ⟨1,by simp,by simp⟩
    | @insert i s hi ih =>
      obtain ⟨g,hg,sg⟩ := ih
      obtain ⟨u,hu,su⟩ := lift i
      have bits : ∀ x : Bit, x = 0 ∨ x = 1 := by decide
      rcases bits (wanted i) with h|h
      · refine ⟨g,hg,fun j => ?_⟩
        by_cases eq : j = i
        · subst j; simp [sg,h,hi]
        · simp [sg,eq]
      · refine ⟨u^3*g,by rw [map_mul,map_pow,hu,hg,mul_one],fun j => ?_⟩
        rw [map_mul,map_pow,show (sign u)^3 = (sign u)*(sign u)*(sign u) by simp [pow_succ]]
        simp only [toAdd_mul,Pi.add_apply,su,sg]
        by_cases eq : j = i
        · subst j; simp [hi,h]; decide
        · simp [eq]
  obtain ⟨g,hg,sg⟩ := aux Finset.univ
  exact ⟨g,hg,funext fun j => by simpa using sg j⟩

end Lifting

section Local

theorem minusOneAtSeven (u v w : ZMod 7) (prim : u ≠ 0 ∨ v ≠ 0) :
    w^2 ≠ -u^4 + 5*u^2*v^2 - v^4 := by
  revert u v w
  decide

theorem sevenAtTwo (u v w : ZMod 4) (prim : u.val%2 ≠ 0 ∨ v.val%2 ≠ 0) :
    w^2 ≠ 7*u^4 + u^2*v^2 - v^4 := by
  revert u v w
  decide

theorem positiveDual {x y a c : ℚ} (ha : 0 < a) (hc : 0 < c) (hx : x ≠ 0)
    (e : y^2 = x*(x^2-a*x+c)) : 0 < x := by
  by_contra! n
  have h := lt_of_le_of_ne n hx
  have p := mul_neg_of_pos_of_neg ha h
  have q : 0 < x^2-a*x+c := add_pos (sub_pos.mpr (p.trans_le (sq_nonneg x))) hc
  exact (not_lt.mpr (sq_nonneg y)) (e.trans_lt (mul_neg_of_neg_of_pos h q))

end Local

section Ranks
open Module
variable {X : Type*} [AddCommGroup X] [Module Bit X]

/-- The only possible residual class after eliminating the paired primes
would be minus one on the source or seven on the scaled dual. -/
theorem supportBound {k h : ℕ}
    (extra : X →ₗ[Bit] (Fin h → Bit)) (paired : X →ₗ[Bit] (Fin k → Bit))
    (symbols : ∀ x, extra x = 0 → ∀ i, paired x i = 0)
    (eliminate : ∀ x, extra x = 0 → paired x = 0 → x = 0) :
    finrank Bit X ≤ h := by
  have inj : Function.Injective extra := by
    intro x y he
    have h0 : extra (x-y) = 0 := by rw [map_sub,he,sub_self]
    exact sub_eq_zero.mp (eliminate _ h0 (funext (symbols _ h0)))
  simpa using extra.finrank_le_finrank_of_injective inj

theorem twoDirections (a c h l r : ℕ)
    (first : a ≤ h) (second : c ≤ l) (exactSizes : r+2 = a+c) :
    r+2 ≤ h+l := by omega

theorem explicitCap (a c h l r : ℕ)
    (first : a ≤ h) (second : c ≤ l) (exactSizes : r+2 = a+c)
    (sieve : h+l ≤ 11) : r ≤ 9 := by omega

theorem twoExtra (a c r : ℕ) (ha : a ≤ 1) (hc : c ≤ 1)
    (e : r+2 = a+c) : r = 0 := by omega

theorem singleTest {Y : Type*} [AddCommGroup Y] [Module (ZMod 3) Y]
    [FiniteDimensional (ZMod 3) Y] (f : Y →ₗ[ZMod 3] ZMod 3) :
    finrank (ZMod 3) Y ≤ finrank (ZMod 3) f.ker + 1 := by
  have h := f.finrank_range_add_finrank_ker
  have e := Submodule.finrank_le f.range
  rw [Module.finrank_self] at e
  omega

theorem shaEstimate (k r h l d t : ℕ) (cap : r+2 ≤ h+l) (sieve : h+l ≤ 11)
    (survival : 2*k ≤ d+(h+l)) (kummer : d ≤ r+t) :
    r ≤ 9 ∧ 2*k ≤ d+11 ∧ 2*k ≤ t+20 := by omega

theorem unboundedAtNine {E : Type*} (rank sha : E → ℕ)
    (hyp : ∀ k : ℕ, ∃ e h l d, rank e+2 ≤ h+l ∧ h+l ≤ 11 ∧
      2*k ≤ d+(h+l) ∧ d ≤ rank e + sha e) :
    ∀ n, ∃ e, rank e ≤ 9 ∧ n < sha e := by
  intro n
  obtain ⟨e,h,l,d,a,b,c,f⟩ := hyp (n+11)
  have z := shaEstimate _ _ _ _ _ _ a b c f
  exact ⟨e,z.1,by omega⟩

end Ranks

theorem largeSigns (t : ℤ) (ht : 16 ≤ t) :
    H t < 0 ∧ L t < 0 ∧ 0 < halfA t := by
  obtain ⟨n,hn,eq⟩ : ∃ n : ℤ, 0 ≤ n ∧ t = n+16 := ⟨t-16,by omega,by omega⟩
  subst t
  unfold H L halfA
  constructor
  · rw [← neg_pos]
    ring_nf
    positivity
  constructor
  · rw [← neg_pos]
    ring_nf
    positivity
  · ring_nf
    positivity

theorem dualUnitTest : ∀ d u v w : ZMod 4, d.val % 2 = 1 →
    (u.val % 2 ≠ 0 ∨ v.val % 2 ≠ 0) →
    w^2 = d*u^4 + u^2*v^2 + d*v^4 → d = 1 := by decide

theorem sourceAtSeven {K : Type*} [Field K] : ∀ d u v w : K, (u ≠ 0 ∨ v ≠ 0) →
    d*w^2 = (d*u^2-v^2)^2 → ∃ r, r^2 = d := by
  intro d u v w prim eq
  by_cases h : w = 0
  · have e : d*u^2 = v^2 := by
      rw [h,zero_pow (by decide : 2 ≠ 0),mul_zero] at eq
      exact sub_eq_zero.mp (sq_eq_zero_iff.mp eq.symm)
    have hu : u ≠ 0 := by
      intro t
      rw [t,zero_pow (by decide : 2 ≠ 0),mul_zero] at e
      exact prim.elim (fun f => f t) (fun f => f (sq_eq_zero_iff.mp e.symm))
    exact ⟨v/u, by rw [div_pow,← e,mul_div_cancel_right₀ _ (pow_ne_zero _ hu)]⟩
  · exact ⟨(d*u^2-v^2)/w,by rw [div_pow,← eq,mul_div_cancel_right₀ _ (pow_ne_zero _ h)]⟩

section Independent
open Module

/-- A scalar obstruction per extra prime costs at most one dimension
each, even when some local maps are dependent. -/
theorem combinedTests {Y : Type*} [AddCommGroup Y] [Module (ZMod 3) Y]
    [FiniteDimensional (ZMod 3) Y] {j : ℕ} (φ : Y →ₗ[ZMod 3] (Fin j → ZMod 3))
    (sel : Submodule (ZMod 3) Y) (ok : ∀ y, φ y = 0 → y ∈ sel) :
    finrank (ZMod 3) Y ≤ finrank (ZMod 3) sel + j := by
  have h : φ.ker ≤ sel := fun y hy => ok y hy
  have d := Submodule.finrank_mono h
  have c := Submodule.finrank_le φ.range
  simp only [Module.finrank_pi,Fintype.card_fin] at c
  have e := φ.finrank_range_add_finrank_ker
  omega

end Independent


section General
open Module

/-- Write [a/p] for the additive Legendre symbol. Removing the sign
at seven and the factor seven at two restores transposition. -/
theorem correctedTranspose (qp pq qSeven sevenQ ep eq : Bit)
    (cross : pq = qp + ep*eq) (atSeven : sevenQ = qSeven + eq) :
    pq + sevenQ*ep = qp + ep*qSeven := by
  rw [cross,atSeven]
  have h : (2 : Bit) = 0 := by decide
  calc
    _ = qp + ep*qSeven + 2*ep*eq := by ring
    _ = _ := by rw [h,zero_mul,zero_mul,add_zero]

theorem rawFails : (1 : Bit) + 1*1 ≠ 1 := by decide

/-- If removing e extra coordinates puts the selected vector in
the kernel of the corrected matrix M, bound the original space. -/
theorem rectangular {X : Type*} [AddCommGroup X] [Module Bit X] [FiniteDimensional Bit X]
    {h e l : ℕ} (extra : X →ₗ[Bit] (Fin e → Bit)) (coords : X →ₗ[Bit] (Fin h → Bit))
    (M : (Fin h → Bit) →ₗ[Bit] (Fin l → Bit))
    (residues : ∀ x, extra x = 0 → M (coords x) = 0)
    (exclude : ∀ x, extra x = 0 → coords x = 0 → x = 0) :
    finrank Bit X + finrank Bit M.range ≤ h + e := by
  let f := (coords.comp extra.ker.subtype).codRestrict M.ker
    (fun x => residues _ x.property)
  have inj : Function.Injective f := by
    intro x y h
    have eq : coords x.val = coords y.val := congrArg Subtype.val h
    apply Subtype.ext
    apply sub_eq_zero.mp
    exact exclude _ (by rw [map_sub,x.property,y.property,sub_self]) (by rw [map_sub,eq,sub_self])
  have a := f.finrank_le_finrank_of_injective inj
  have b := extra.finrank_range_add_finrank_ker
  have c := Submodule.finrank_le extra.range
  have d := M.finrank_range_add_finrank_ker
  simp only [Module.finrank_pi,Fintype.card_fin] at c d
  omega

theorem matrixBound (r a c h l e f m : ℕ)
    (first : a+m ≤ h+e) (second : c+m ≤ l+f) (exactSizes : r+2 = a+c) :
    r+2*m+2 ≤ h+l+e+f := by omega

/-- A term of odd valuation cannot be cancelled
by a square of even valuation. -/
theorem oddNodeOrders (r d : ℤ) (odd : Odd d) (even : Even (min (2*r) d)) :
    2*r < d := by
  obtain ⟨a,ha⟩ := odd
  obtain ⟨b,hb⟩ := even
  omega

end General

end EllipticRank.Audit
