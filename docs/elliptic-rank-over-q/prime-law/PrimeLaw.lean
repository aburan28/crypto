import Twist
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Fintype.BigOperators

namespace EllipticRank.PrimeLaw
open Twist

def shift (r s p : F) : Mat := ((r*s,r*p),(p*s,p*p))

theorem generate (m : Mat) :
    shift m.1.2 m.2.1 1 + shift 0 0 (m.2.2+1) +
      shift (m.1.1+m.1.2*m.2.1) 1 0 = m := by
  revert m
  decide

def pf (t : F) (m : Mat) : F :=
  t*t + (m.1.1+t)*(m.2.2+t) + m.1.2*(m.2.1+t)

theorem expand (t : F) (m : Mat) :
    pf t m = m.1.1*m.2.2 + m.1.2*m.2.1 + t*(m.1.1+m.2.2+m.1.2) := by
  revert t m
  decide

-- If b=0 and both repeated-character signs are A, the comparison
-- on the reversed pair loses all dependence on its unknown seed bit.
theorem reverse (A t u c e : F)
    (same : pf t ((1+A,0),(c,A)) = pf u ((A,0),(e,A))) : t = A := by
  revert A t u c e
  decide

def kills (t : F) (m x : Mat) : Prop :=
  t*x.1.2 + (m.1.1+t)*x.2.1 + m.1.2*x.2.2 = 0 ∧
  t*x.1.1 + (m.2.1+t)*x.2.1 + (m.2.2+t)*x.2.2 = 0 ∧
  (m.1.1+t)*x.1.1 + (m.2.1+t)*x.1.2 + t*x.2.2 = 0 ∧
  m.1.2*x.1.1 + (m.2.2+t)*x.1.2 + t*x.2.1 = 0

instance decKills (t : F) (m x : Mat) : Decidable (kills t m x) := by
  unfold kills
  infer_instance

def test (t : F) (m : Mat) := if pf t m = 1 then (1:ℕ) else 0

set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem criterion (t : F) (m : Mat) :
    pf t m = 1 ↔ ∀ x, kills t m x → x = 0 := by
  revert t m
  decide

theorem sixteen (t : F) : ∑ m, test t m = if t = 1 then 10 else 6 := by
  have pair (f : V → ℕ) : ∑ x, f x = f (0,0) + f (0,1) + (f (1,0) + f (1,1)) := by
    have e : (Finset.univ : Finset F) = {0,1} := by decide
    rw [Fintype.sum_prod_type]
    simp [e,show (0:F) ≠ 1 by decide]
  rw [Fintype.sum_prod_type]
  simp only [pair]
  revert t
  decide

variable {G : Type} [Group G]

structure Signs (H : Subgroup G) (r s p : G → F) (m : G → Mat) : Prop where
  add : ∀ x y, r (x*y) = r x+r y ∧ s (x*y) = s x+s y ∧ p (x*y) = p x+p y
  ker : ∀ x, x ∈ H ↔ r x = 0 ∧ s x = 0 ∧ p x = 0
  onto : ∀ a b c, ∃ x, r x = a ∧ s x = b ∧ p x = c
  cup : ∀ x y, m (x*y) = m x + m y +
    ((r x*s y,r x*p y),(p x*s y,p x*p y))

variable {H : Subgroup G} {r s p : G → F} {m : G → Mat}

theorem plus (h : Signs H r s p m) (x y : H) :
    m (x*y).val = m x.val + m y.val := by
  obtain ⟨a,_,c⟩ := (h.ker _).mp x.property
  rw [Subgroup.coe_mul,h.cup,a,c]
  simp

theorem realize (h : Signs H r s p m) (v : Mat) : ∃ x : H, m x.val = v := by
  have one (a b c : F) : ∃ x : H, m x.val = shift a b c := by
    obtain ⟨g,ha,hb,hc⟩ := h.onto a b c
    obtain ⟨u,w,z⟩ := h.add g g
    have dbl : ∀ a : F, a+a=0 := by decide
    have hg : g*g ∈ H := (h.ker _).mpr ⟨u.trans (dbl _),w.trans (dbl _),z.trans (dbl _)⟩
    refine ⟨⟨g*g,hg⟩,?_⟩
    change m (g*g) = _
    rw [h.cup,ha,hb,hc,(show ∀ x : Mat, x+x=0 by decide),zero_add]
    rfl
  obtain ⟨x,hx⟩ := one v.1.2 v.2.1 1
  obtain ⟨y,hy⟩ := one 0 0 (v.2.2+1)
  obtain ⟨z,hz⟩ := one (v.1.1+v.1.2*v.2.1) 1 0
  exact ⟨x*y*z,by rw [plus h,plus h,hx,hy,hz,generate]⟩

theorem frequency [Fintype H] (h : Signs H r s p m) (f : Mat → ℕ) :
    16 * (∑ x : H, f (m x.val)) = Fintype.card H * ∑ v, f v := by
  have row (v : Mat) : ∑ x : H, f (m x.val + v) = ∑ x : H, f (m x.val) := by
    obtain ⟨y,hy⟩ := realize h v
    have a := Equiv.sum_comp (Equiv.mulRight y) (fun x : H => f (m x.val))
    change ∑ x : H, f (m (x*y).val) = _ at a
    simpa only [plus h,hy] using a
  have col (x : H) : ∑ v, f (m x.val + v) = ∑ v, f v :=
    Equiv.sum_comp (Equiv.addLeft (m x.val)) f
  have e := Finset.sum_comm (s:=Finset.univ) (t:=Finset.univ)
    (f:=fun v (x : H) => f (m x.val + v))
  simpa only [row,col,Finset.sum_const,Finset.card_univ,nsmul_eq_mul,Nat.cast_id,
    show Fintype.card Mat = 16 by decide] using e

theorem counts [Fintype H] (h : Signs H r s p m) (t : F) :
    16 * (∑ x : H, test t (m x.val)) = Fintype.card H * (if t = 1 then 10 else 6) := by
  rw [frequency h,sixteen]

-- Upper triangle in order 01,02,03,12,13,23. Test both old torsion vectors.
theorem torsion (a b c d t f : F)
    (first : a+b+c=0 ∧ d+t=0 ∧ d+f=0 ∧ t+f=0)
    (second : a+b=0 ∧ a+d=0 ∧ b+d=0 ∧ c+t+f=0) :
    a=t ∧ b=t ∧ c=0 ∧ d=t ∧ f=t := by
  have e : ∀ x y : F, x+y=0 → x=y := by decide
  obtain ⟨h,i,_,k⟩ := first
  have at' := (e _ _ second.2.1).trans (e _ _ i)
  have bt := (e _ _ second.1).symm.trans at'
  have zero : a+b=0 := second.1
  rw [zero,zero_add] at h
  exact ⟨at',bt,h,e _ _ i,(e _ _ k).symm⟩

-- A fourth-root exponent is the low character bit plus twice the high bit.
def encoded (a b : F) : ZMod 4 := (a.val : ZMod 4) + 2*b.val

theorem carry (r a b c d e f : F)
    (rule : encoded e f = encoded a b + (if r = 1 then -encoded c d else encoded c d)) :
    f = b+d+(a+r)*c := by
  revert r a b c d e f
  decide

theorem mixed (h : Signs H r s p m) (z : G → F)
    (root : ∀ x y, encoded (p (x*y)) (z (x*y)) = encoded (p x) (z x) +
      (if r x = 1 then -encoded (p y) (z y) else encoded (p y) (z y)))
    (split : ∀ χ : G → F, (∀ x y, χ (x*y) = χ x + χ y) → ∀ x : H, χ x.val = 0)
    (x : H) : z x.val = (m x.val).1.2 + (m x.val).2.2 := by
  let χ := fun g => z g + (m g).1.2 + (m g).2.2
  have hom (a b : G) : χ (a*b) = χ a + χ b := by
    unfold χ
    rw [carry _ _ _ _ _ _ _ (root a b),h.cup]
    simp only [Prod.fst_add,Prod.snd_add,add_mul]
    have dbl : ∀ a : F, a+a=0 := by decide
    linear_combination dbl (p a * p b) + dbl (r a * p b)
  have a := split χ hom x
  unfold χ at a
  exact (show ∀ a b c : F, a+b+c=0 → a=b+c by decide) _ _ _ a

-- Swapping the prime roles may change both the old bit and the norm sign.
def Compatible (H : Subgroup G) (m : G → Mat) (A t : F) :=
  ∀ h : H, ∃ u e : F, pf t (m h.val) =
    pf u ((A,(m h.val).1.2),(e,(m h.val).1.2 + (m h.val).2.2))

theorem recover (h : Signs H r s p m) {A t : F} (swap : Compatible H m A t) :
    t = A := by
  obtain ⟨x,hx⟩ := realize h ((1+A,0),(0,A))
  obtain ⟨u,e,eq⟩ := swap x
  rw [hx] at eq
  exact reverse A t u 0 e (by simpa using eq)

theorem exactCount [Fintype H] (h : Signs H r s p m) {A t : F}
    (swap : Compatible H m A t) :
    16 * (∑ x : H, test t (m x.val)) = Fintype.card H * (if A = 1 then 10 else 6) := by
  rw [counts h,recover h swap]

end EllipticRank.PrimeLaw
