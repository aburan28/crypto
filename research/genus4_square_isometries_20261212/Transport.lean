import Init
namespace Transport
variable {V : Type}

def pass (p : V → V) (d : V → V → Bool) : Prop :=
   (∀ x, d x (p x) = false) ∧
   (∀ x y, p x = x → p y = y → d x y = false)

def pull (g : V → V) (d : V → V → Bool) (x y : V) := d (g x) (g y)

-- With g P = P' g, testing the pullback against P is equivalent
-- to testing the original form against P'. No involution search here.
theorem transport (g p p' : V → V) (d : V → V → Bool)
    (inj : ∀ x y, g x = g y → x = y) (onto : ∀ y, ∃ x, g x = y)
    (intertwine : ∀ x, g (p x) = p' (g x)) :
    pass p (pull g d) ↔ pass p' d := by
  constructor
  · intro h
    constructor
    · intro a
      obtain ⟨x, rfl⟩ := onto a
      rw [← intertwine]
      exact h.1 x
    · intro a b ha hb
      obtain ⟨x, rfl⟩ := onto a
      obtain ⟨y, rfl⟩ := onto b
      exact h.2 x y (inj _ _ ((intertwine x).trans ha)) (inj _ _ ((intertwine y).trans hb))
  · intro h
    constructor
    · intro x
      unfold pull
      rw [intertwine]
      exact h.1 _
    · intro x y hx hy
      apply h.2
      · rw [← intertwine, hx]
      · rw [← intertwine, hy]

theorem centralizer (g p : V → V) (d : V → V → Bool)
    (inj : ∀ x y, g x = g y → x = y) (onto : ∀ y, ∃ x, g x = y)
    (commute : ∀ x, g (p x) = p (g x)) :
    pass p (pull g d) ↔ pass p d :=
  transport g p p d inj onto commute

-- Self-pairings use additive exponents modulo four.
theorem polarization (a b t u : Nat)
    (same : (a+b+2*t)%4 = (a+b+2*u)%4) :
    (2*t)%4 = (2*u)%4 := by omega

theorem longDiagonal (d : Nat) (small : d < 4) (even : d%2 = 0) :
    ((d / 2) + (d / 2)) % 4 = d := by omega

-- Compose the two intertwiners through their common representative.
theorem viaRepresentative (x y t gx gyInv : V → V)
    (hx : ∀ v, gx (x v) = t (gx v))
    (hy : ∀ v, gyInv (t v) = y (gyInv v)) (v : V) :
    gyInv (gx (x v)) = y (gyInv (gx v)) := by
  rw [hx, hy]

-- Arithmetic only. The finite counts are checked by the Rust replay.
theorem counts :
    5152 + 1280 + 736 + 512 + 384 + 109312 = 117376 ∧
    5152 + 2*1280 + 736 + 2*512 + 2*384 = 10240 ∧
    736*(3-1) + 512*(4-2) + 384*(12-2) = 6336 ∧
    3264 + 3072 = 6336 ∧ 10240 + 6336 + 409408 = 425984 := by
  decide

#print axioms transport
#print axioms centralizer
#print axioms polarization
#print axioms longDiagonal
#print axioms viaRepresentative
#print axioms counts
end Transport
