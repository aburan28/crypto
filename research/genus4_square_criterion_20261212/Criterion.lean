import Init
namespace Criterion

variable {V : Type}
def norm (p : V → V) (s : V → V → Bool) (x y : V) :=
  xor (s x y) (s (p x) (p y))

theorem twisted (p : V → V) (inv : ∀ x, p (p x) = x)
    (s : V → V → Bool) (sym : ∀ x y, s x y = s y x) (x : V) :
    norm p s x (p x) = false := by
  unfold norm
  rw [inv, sym (p x) x]
  cases s x (p x) <;> rfl

theorem fixedPair (p : V → V) (s : V → V → Bool) (x y : V)
    (hx : p x = x) (hy : p y = y) : norm p s x y = false := by
  unfold norm
  rw [hx,hy]
  cases s x y <;> rfl

-- Polarization of d(x,Px). Only the mixed terms remain.
theorem invariant (p : V → V) (inv : ∀ x, p (p x) = x)
    (add : V → V → V) (linear : ∀ x y, p (add x y) = add (p x) (p y))
    (d : V → V → Bool) (sym : ∀ x y, d x y = d y x)
    (left : ∀ x y z, d (add x y) z = xor (d x z) (d y z))
    (right : ∀ x y z, d x (add y z) = xor (d x y) (d x z))
    (zero : ∀ x, d x (p x) = false) (x y : V) :
    d (p x) (p y) = d x y := by
  have h := zero (add x (p y))
  rw [linear,left,right,right,zero,zero,inv,sym (p y) (p x)] at h
  cases ha : d (p x) (p y) <;> cases hb : d x y <;> rw [ha,hb] at h <;> first | rfl | contradiction

-- On the unordered entries of a permutation basis, choose the
-- lower index of each two-entry orbit. No search is involved.
def pick (p : V → V) (index : V → Nat) (d : V → Bool) (i : V) :=
  if index i < index (p i) then d i else false

theorem construct (p : V → V) (inv : ∀ i, p (p i) = i)
    (index : V → Nat) (inj : ∀ i j, index i = index j → i = j)
    (d : V → Bool) (same : ∀ i, d (p i) = d i)
    (zero : ∀ i, p i = i → d i = false) (i : V) :
    xor (pick p index d i) (pick p index d (p i)) = d i := by
  unfold pick
  rw [inv,same]
  by_cases h : index i < index (p i)
  · rw [ite_eq_left h, ite_eq_right (by omega)]
    cases d i <;> rfl
  · rw [ite_eq_right h]
    by_cases g : index (p i) < index i
    · rw [ite_eq_left g]
      cases d i <;> rfl
    · rw [ite_eq_right g,zero i (inj _ _ (by omega))]
      rfl

theorem pairedEntries (x y z : Bool) :
    xor x y = z ↔ y = xor x z := by
  cases x <;> cases y <;> cases z <;> decide

theorem countCells (r f : Nat) :
    (2*r+f)*(2*r+f+1) = 2*r + f*(f+1) + 4*r*(r+f) := by
  grind

theorem totals :
    1024+1536+128+128=2816 ∧
    1024+1536*4+128*8+128*16=10240 ∧
    1536*3 + 128*7 + 128*7=6400 ∧ 128*8=1024 ∧
    1024*64+1536*4*4+128*8*16+128*16*4=114688 ∧
    256*1024+2560*64=425984 := by decide +kernel
end Criterion
#print axioms Criterion.twisted
#print axioms Criterion.fixedPair
#print axioms Criterion.invariant
#print axioms Criterion.construct
#print axioms Criterion.pairedEntries
#print axioms Criterion.countCells
#print axioms Criterion.totals
