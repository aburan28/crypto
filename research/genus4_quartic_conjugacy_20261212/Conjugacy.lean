import Init
namespace Conjugacy
set_option maxHeartbeats 1000000

variable {V : Type}
-- A symmetric binary form s on the quotient, with involution p.
def norm (p : V → V) (s : V → V → Bool) (x y : V) :=
  xor (s x y) (s (p x) (p y))

theorem invariant (p : V → V) (inv : ∀ x, p (p x) = x)
    (s : V → V → Bool) (x y : V) :
    norm p s (p x) (p y) = norm p s x y := by
  unfold norm
  rw [inv, inv]
  cases s x y <;> cases s (p x) (p y) <;> rfl

theorem vanishes (p : V → V) (inv : ∀ x, p (p x) = x)
    (s : V → V → Bool) (sym : ∀ x y, s x y = s y x) (x : V) :
    norm p s x (p x) = false := by
  unfold norm
  rw [inv, sym (p x) x]
  cases s x (p x) <;> rfl

-- Binary rank one means that there is a nonzero row and all
-- nonzero rows coincide. No matrix representation is needed.
def oneRow (d : V → V → Bool) : Prop :=
  (∃ x y, d x y = true) ∧
    ∀ x y z w, d x y = true → d z w = true → d x = d z

theorem excludes (p : V → V) (inv : ∀ x, p (p x) = x)
    (s : V → V → Bool) (sym : ∀ x y, s x y = s y x) :
    ¬ oneRow (norm p s) := by
  rintro ⟨⟨x,y,h⟩,eq⟩
  have hy : norm p s y x = true := by
    unfold norm
    rw [sym y x, sym (p y) (p x)]
    exact h
  have hp : norm p s (p x) (p y) = true := by
    rw [invariant p inv, h]
  have e := eq y x (p x) (p y) hy hp
  have k : norm p s (p x) x = true := by rw [← e, hy]
  have z := vanishes p inv s sym (p x)
  rw [inv,k] at z
  contradiction

-- A conjugator acting on the point group transports displacement
-- values by the same bijection, preserving a two-element image.
theorem transport (d e g : V → V) (o v : V) (fix : g o = o)
    (onto : ∀ y, ∃ x, g x = y) (injective : ∀ x y, g x = g y → x = y)
    (conj : ∀ x, e (g x) = g (d x)) (distinct : v ≠ o)
    (range : ∀ x, d x = o ∨ d x = v) (hit : ∃ x, d x = v) :
    g v ≠ o ∧ (∀ y, e y = o ∨ e y = g v) ∧ ∃ y, e y = g v := by
  refine ⟨fun h => distinct (injective v o (h.trans fix.symm)), ?_, ?_⟩
  · intro y
    obtain ⟨x,rfl⟩ := onto y
    rw [conj]
    rcases range x with a|a
    · exact Or.inl (by rw [a,fix])
    · exact Or.inr (by rw [a])
  · obtain ⟨x,hx⟩ := hit
    exact ⟨g x,by rw [conj,hx]⟩

-- Congruences used by the reflection construction. A lift with
-- the same even norm and odd mutual product yields norm two.
theorem normTwo (x y b : Nat) (same : x%4 = y%4)
    (even : x%2=0) (odd : b%2=1) : (x+y+2*b)%4=2 := by omega
theorem reflection (b c : Nat) :
    (b + c + c + 2*c)%4 = b%4 := by omega
theorem halfParity (x y z : Nat) (short : (2*y)%4=0) (cross : (2*z)%4=0) :
    (x+y+2*z)%2=x%2 := by omega

theorem totals :
    256*15+2560*7=21760 ∧ 12288+6144+192+3136=21760 ∧
    256*3+2560=3328 ∧ 96+160*3+2560=3136 ∧
    2816+6400+1024=10240 ∧
    74240+36352+4096=114688 := by decide +kernel
end Conjugacy
#print axioms Conjugacy.invariant
#print axioms Conjugacy.vanishes
#print axioms Conjugacy.excludes
#print axioms Conjugacy.transport
#print axioms Conjugacy.normTwo
#print axioms Conjugacy.reflection
#print axioms Conjugacy.halfParity
#print axioms Conjugacy.totals
