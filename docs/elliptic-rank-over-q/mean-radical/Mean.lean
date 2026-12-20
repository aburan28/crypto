import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace EllipticRank.Mean

abbrev F := ZMod 2

section Tests
variable {G V : Type} [Group G] [AddCommGroup V]

def Separated (a b : G → V) := ∃ h, a h ≠ 0 ∧ b h ≠ 0 ∧ a h ≠ b h

theorem oneZero {a b : G → V} (ha : ∀ g h, a (g*h) = a g + a h)
    (hb : ∀ g h, b (g*h) = b g + b h) (surj : Function.Surjective b)
    (room : ∀ x : V, ∃ v, v ≠ 0 ∧ v ≠ x)
    (two : ∀ x : V, x+x = 0) {g : G} (ag : a g ≠ 0) (bg : b g = 0) :
    Separated a b := by
  obtain ⟨v,hv,diff⟩ := room (a g)
  obtain ⟨h,bh⟩ := surj v
  by_cases h0 : a h = 0
  · exact ⟨g*h, by simpa [ha,h0] using ag, by simpa [hb,bg,bh] using hv, by simpa [ha,hb,bg,h0,bh] using diff.symm⟩
  by_cases eq : a h = v
  · refine ⟨g*h, ?_, by simpa [hb,bg,bh] using hv, ?_⟩
    · rw [ha,eq]
      intro k
      exact diff (add_right_cancel ((two v).trans k.symm))
    · rw [ha,hb,eq,bg,bh]
      exact fun k => ag (add_right_cancel k)
  exact ⟨h,h0,by rwa [bh],by rwa [bh]⟩

theorem separate {a b : G → V} (ha : ∀ g h, a (g*h) = a g + a h)
    (hb : ∀ g h, b (g*h) = b g + b h) (sa : Function.Surjective a)
    (sb : Function.Surjective b) (room : ∀ x : V, ∃ v, v ≠ 0 ∧ v ≠ x)
    (two : ∀ x : V, x+x = 0) (ne : a ≠ b) : Separated a b := by
  obtain ⟨g,hg⟩ := Function.ne_iff.mp ne
  by_cases a0 : a g = 0
  · obtain ⟨x,h,k,l⟩ := oneZero hb ha sa room two (by rw [a0] at hg; exact hg.symm) a0
    exact ⟨x,k,h,l.symm⟩
  by_cases b0 : b g = 0
  · exact oneZero ha hb sb room two a0 b0
  exact ⟨g,a0,b0,hg⟩

omit [AddCommGroup V] in
theorem squareChange (a b : G → V) (γ : G → F) (B : V → V → F)
    (cup : ∀ g h, γ (g*h) = γ g + γ h + B (a g) (b h))
    (h : G) : γ (h*h) = B (a h) (b h) := by
  rw [cup, ← two_mul, show (2:F) = 0 by decide, zero_mul, zero_add]

end Tests

section Moment
variable {X W : Type} [Fintype X] [Fintype W] [DecidableEq W] [AddCommGroup W]

def sign (b : F) : ℤ := if b = 0 then 1 else -1

theorem cancel {Y : Type} [Fintype Y] (c : Y → F) (e : Y ≃ Y)
    (flip : ∀ x, c (e x) = c x + 1) : ∑ x, sign (c x) = 0 := by
  have s : ∀ b : F, sign (b+1) = -sign b := by decide
  have h := e.sum_comp (fun x => sign (c x))
  simp only [flip, s, Finset.sum_neg_distrib] at h
  omega

variable (P : X → W → W → F)
def size (s : X) : ℤ := ∑ x, if ∀ y, P s x y = 0 then (1:ℤ) else 0

omit [DecidableEq W] [Fintype X] in
theorem rowSum (s : X) (x : W)
    (add : ∀ y z, P s x (y+z) = P s x y + P s x z) :
    ∑ y, sign (P s x y) = (if ∀ y, P s x y = 0 then (1:ℤ) else 0) * Fintype.card W := by
  split
  next h => simp [h, sign]
  next h =>
    push Not at h
    obtain ⟨z,hz⟩ := h
    have bits : ∀ b : F, b ≠ 0 → b = 1 := by decide
    rw [zero_mul]
    exact cancel (P s x) (Equiv.addRight z) (fun y => by
      change P s x (y+z) = _
      rw [add, bits _ hz])

omit [DecidableEq W] in
theorem moment
    (add : ∀ s x y z, P s x (y+z) = P s x y + P s x z)
    (dep : ∀ s x y, x = 0 ∨ y = 0 ∨ y = x → P s x y = 0)
    (flip : ∀ x y, x ≠ 0 → y ≠ 0 → y ≠ x →
      ∃ e : X ≃ X, ∀ s, P (e s) x y = P s x y + 1) :
    (∑ s, size P s) * Fintype.card W =
      (3 * (Fintype.card W : ℤ) - 2) * Fintype.card X := by
  classical
  have line (x : W) : ∑ y, ∑ s, sign (P s x y) =
      (2 + if x = 0 then (Fintype.card W : ℤ) - 2 else 0) * Fintype.card X := by
    by_cases hx : x = 0
    · have h (s : X) (y : W) := dep s x y (Or.inl hx)
      simp_rw [h]
      simp [hx, sign]
    have each (y : W) : ∑ s, sign (P s x y) =
        (if y = 0 then (Fintype.card X : ℤ) else 0) +
        (if y = x then (Fintype.card X : ℤ) else 0) := by
      by_cases hy : y = 0
      · have h (s : X) := dep s x y (Or.inr (Or.inl hy))
        simp_rw [h]
        simp [hy,sign,Ne.symm hx]
      by_cases he : y = x
      · have h (s : X) := dep s x y (Or.inr (Or.inr he))
        simp_rw [h]
        simp [he,sign,hx]
      obtain ⟨e,hh⟩ := flip x y hx hy he
      simpa [hy,he] using cancel (fun s => P s x y) e hh
    simp_rw [each]
    simp [Finset.sum_add_distrib,hx,two_mul]
  unfold size
  simp_rw [Finset.sum_mul, ← rowSum P _ _ (add _ _)]
  rw [Finset.sum_comm]
  simp_rw [show ∀ x, ∑ s, ∑ y, sign (P s x y) = _ from fun x => (Finset.sum_comm).trans (line x)]
  simp [← Finset.sum_mul, Finset.sum_add_distrib]
  left
  ring

end Moment

section Tail

/-- M is the total radical size over N eligible elements, with b exceptions. -/
theorem evenBound (q N M b : ℤ) (hq : 0 < q) (hN : 0 ≤ N)
    (avg : M*q = (3*q-2)*N) (cost : N + 3*b ≤ M) :
    3*(N-b) ≥ N := by
  have h : M ≤ 3*N := by
    apply le_of_mul_le_mul_right _ hq
    rw [avg]
    nlinarith
  omega

theorem oddBound (q N M b : ℤ) (hq : 0 < q) (hN : 0 ≤ N)
    (avg : M*q = (3*q-2)*N) (cost : 2*N + 6*b ≤ M) :
    6*(N-b) ≥ 5*N := by
  have h : M ≤ 3*N := by
    apply le_of_mul_le_mul_right _ hq
    rw [avg]
    nlinarith
  omega

theorem tailBound (q N M b k : ℤ) (hq : 0 < q) (hN : 0 ≤ N)
    (avg : M*q = (3*q-2)*N) (cost : N + (k-1)*b ≤ M) :
    (k-1)*b ≤ 2*N := by
  have h : M ≤ 3*N := by
    apply le_of_mul_le_mul_right _ hq
    rw [avg]
    nlinarith
  omega

end Tail

end EllipticRank.Mean
