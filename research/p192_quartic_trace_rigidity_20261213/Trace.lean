import Std

namespace QuarticTrace

/-- One normalized component after collecting all its occurrences. -/
structure Term (α : Type) where
  weight : Int
  residual : α → Int
  fixed : Int

variable {α : Type}

def total (f : Term α → Int) : List (Term α) → Int
  | [] => 0
  | t :: ts => t.weight * f t + total f ts

/-- The current witness can be reused in rows already removed. -/
def Peels : List (Term α) → Prop
  | [] => True
  | t :: ts =>
    (∃ x, (t.residual x = 1 ∨ t.residual x = -1) ∧
      ∀ u ∈ ts, u.residual x = 0) ∧ Peels ts

theorem vanish (ts : List (Term α)) (f : Term α → Int)
    (h : ∀ t ∈ ts, f t = 0) : total f ts = 0 := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    have hf := h t (by simp)
    have ht := ih (fun u hu => h u (by simp [hu]))
    simp [total, hf, ht]

/-- A signed residual identity forces cancellation of *any* additive
    fixed observable of these components, independently of group order. -/
theorem private_trace (ts : List (Term α)) (hp : Peels ts)
    (hz : ∀ x, total (fun t => t.residual x) ts = 0)
    (f : Term α → Int) : total f ts = 0 := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    obtain ⟨⟨x, hsign, htail⟩, p⟩ := hp
    have h0 := vanish ts (fun u => u.residual x) htail
    have h := hz x
    have wt : t.weight = 0 := by
      rcases hsign with h1 | h1 <;> simp [total, h0, h1] at h <;> omega
    have rest := ih p (fun y => by simpa [total, wt] using hz y)
    simp [total, wt, rest]

theorem fixed_trace (ts : List (Term α)) (hp : Peels ts)
    (hz : ∀ x, total (fun t => t.residual x) ts = 0) :
    total Term.fixed ts = 0 :=
  private_trace ts hp hz Term.fixed

/-- The deck-character congruence is an input, established geometrically. -/
theorem branch_image (a b c d : Int)
    (hb : a % 3 = b % 3) (hc : a % 3 = c % 3) (hd : a % 3 = d % 3) :
    (a+b-c-d) % 3 = 0 ∧ (a+b-c-d = 0 ↔ a+b = c+d) := by
  omega

/-- The adjoint calculation, conditional on the two geometric identities.
    Six is grouped as three copies of the double. -/
theorem composite {E H C : Type} [Add E] [Add H]
    (pull : E → H) (push : H → E) (phi : H → C) (adj : C → H)
    (projection : ∀ x, push (pull x) = x + x)
    (polarization : ∀ z, adj (phi z) = z + z + z)
    (additive : ∀ u v, push (u+v) = push u + push v) (x : E) :
    (push ∘ adj) ((phi ∘ pull) x) = (x+x) + (x+x) + (x+x) := by
  simp only [Function.comp_apply, polarization, additive, projection]

#print axioms vanish
#print axioms private_trace
#print axioms fixed_trace
#print axioms branch_image
#print axioms composite

end QuarticTrace
