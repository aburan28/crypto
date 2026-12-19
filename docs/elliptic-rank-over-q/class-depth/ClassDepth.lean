import Depth
import Mathlib.SetTheory.Cardinal.Finite
import Mathlib.Algebra.Module.NatInt
import Mathlib.Tactic.Choose

namespace EllipticRank.ClassDepth
open Depth

variable {A B : Type} [AddCommGroup A] [AddCommGroup B]

abbrev Layer (A : Type) [AddCommGroup A] (i : ℕ) :=
  {x : A // (2 : ℕ) • x = 0 ∧ ∃ a, (2^i : ℕ) • a = x}

theorem adjacent (i : ℕ) [Finite (Layer B i)] (f : A →+ B) (g : B →+ A)
    (comp : ∀ a, g (f a) = (2 : ℕ) • a) :
    Nat.card (Layer A (i+1)) ≤ Nat.card (Layer B i) := by
  classical
  let X := Layer A (i+1)
  let Y := Layer B i
  let K := {y : Y // g y.val = 0}
  let z : X := ⟨0,by simp,0,by simp⟩
  let k0 : K := ⟨⟨0,by simp,0,by simp⟩,map_zero g⟩
  have kp : 0 < Nat.card K := Nat.card_pos_iff.mpr ⟨⟨k0⟩,inferInstance⟩
  choose a ha using fun x : X => x.property.2
  let b (x : X) := (2^i : ℕ) • f (a x)
  have gb (x : X) : g (b x) = x.val := by
    unfold b
    rw [map_nsmul,comp,← mul_smul,← pow_succ,ha]
  have db (x : X) : (2 : ℕ) • b x = f x.val := by
    unfold b
    rw [← mul_smul,← pow_succ',← map_nsmul,ha]
  let d (x : X) : K := ⟨⟨f x.val,by rw [← map_nsmul,x.property.1,map_zero],
    (2 : ℕ) • f (a x),by rw [← mul_smul,← pow_succ,← map_nsmul,ha]⟩,
    by rw [comp,x.property.1]⟩
  have pick (k : K) : ∃ r : X, ∀ x : X, d x = k → d r = k := by
    by_cases h : ∃ x, d x = k
    · obtain ⟨x,hx⟩ := h
      exact ⟨x,fun _ _ => hx⟩
    exact ⟨z,fun x hx => (h ⟨x,hx⟩).elim⟩
  choose r hr using pick
  let t (x : X) (k : K) : Y := ⟨b x + k.val.val - b (r (d x)),by
    rw [smul_sub,smul_add,db,db,k.val.property.1,add_zero]
    exact sub_eq_zero.mpr (congrArg (fun q : K => q.val.val) (hr (d x) x rfl).symm),
    by
      obtain ⟨v,hv⟩ := k.val.property.2
      exact ⟨f (a x) + v - f (a (r (d x))),by rw [smul_sub,smul_add,hv]⟩⟩
  let encode : X × K → K × Y := fun p => (d p.1,t p.1 p.2)
  have inj : Function.Injective encode := by
    rintro ⟨x,k⟩ ⟨y,l⟩ he
    have hd : d x = d y := congrArg Prod.fst he
    have ht : b x + k.val.val - b (r (d x)) = b y + l.val.val - b (r (d y)) :=
      congrArg (fun p : K × Y => p.2.val) he
    rw [hd] at ht
    have h := sub_left_inj.mp ht
    have eq := congrArg g h
    rw [map_add,map_add,gb,gb,k.property,l.property,add_zero,add_zero] at eq
    have xy : x = y := Subtype.ext eq
    subst y
    exact Prod.ext rfl (Subtype.ext (Subtype.ext (add_left_cancel h)))
  have H := Nat.card_le_card_of_injective encode inj
  rw [Nat.card_prod,Nat.card_prod,mul_comm (Nat.card K)] at H
  exact Nat.le_of_mul_le_mul_right H kp

theorem interior (i m : ℕ) [Finite (Layer B (i+1))] [Finite (Layer A i)]
    (f : A →+ B) (g : B →+ A) (gf : ∀ a, g (f a) = (2 : ℕ) • a)
    (fg : ∀ b, f (g b) = (2 : ℕ) • b)
    (lo : Nat.card (Layer A (i+2)) = m) (hi : Nat.card (Layer A i) = m) :
    Nat.card (Layer B (i+1)) = m := by
  exact le_antisymm ((adjacent i g f fg).trans_eq hi)
    (lo.symm.trans_le (adjacent (i+1) f g gf))

theorem class_failure (R : ℤ → ℕ → ℕ) (rank : ℤ → ℕ)
    (S : ℤ → Type) [∀ d, AddCommGroup (S d)]
    (law : Distribution R)
    (kummer : ∀ d, d ≠ 0 → ∀ i, rank d ≤ R d i)
    (layers : ∀ d, d ≠ 0 → rank d = 0 → ∀ i,
      Nat.card (Layer (S d) i) = 2 ^ R d i)
    (bound depth : ℕ) :
    ∃ d, d ≠ 0 ∧ rank d = 0 ∧ R d (depth+2) = 0 ∧
      ∀ (T : Type) [AddCommGroup T] (f : S d →+ T) (g : T →+ S d),
        (∀ a, g (f a) = (2 : ℕ) • a) →
        ∀ i ≤ depth, Finite (Layer T i) → 2^bound < Nat.card (Layer T i) := by
  obtain ⟨d,hd,hr,h,hz⟩ := simultaneous_failure law kummer bound (depth+1)
  refine ⟨d,hd,hr,hz,?_⟩
  intro T inst f g gf i hi fin
  apply lt_of_lt_of_le _ (adjacent i f g gf)
  rw [layers d hd hr]
  exact Nat.pow_lt_pow_right (by decide) (h _ (Nat.succ_le_succ hi))

theorem window (m D : ℕ) [∀ i, Finite (Layer A i)] [∀ i, Finite (Layer B i)]
    (f : A →+ B) (g : B →+ A) (gf : ∀ a, g (f a) = (2 : ℕ) • a)
    (fg : ∀ b, f (g b) = (2 : ℕ) • b)
    (plateau : ∀ i, Nat.card (Layer A i) = 2 ^ profile m (D+1) i) :
    (∀ i < D, Nat.card (Layer B (i+1)) = 2 ^ (2*m)) ∧
    Nat.card (Layer B (D+3)) = 1 := by
  constructor
  · intro i hi
    apply interior i _ f g gf fg
    · rw [plateau,profile,ite_eq_left (by omega)]
    · rw [plateau,profile,ite_eq_left (by omega)]
  · have h := adjacent (D+2) g f fg
    rw [plateau,profile,ite_eq_right (by omega),pow_zero] at h
    have hz : Nonempty (Layer B (D+3)) := ⟨⟨0,by simp,0,by simp⟩⟩
    exact le_antisymm h (Nat.card_pos_iff.mpr ⟨hz,inferInstance⟩)

end EllipticRank.ClassDepth
