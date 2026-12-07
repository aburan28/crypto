/-
Composition of kernel-torsion hypotheses along a chain of group homomorphisms,
extending the two-point reduction (TwoPointReduction.lean) to composites.
Floor: Mathlib only, plus the generic laws of TwoPointReduction. Group-level
abstraction: no statement about morphisms of curves or evaluation cost.
-/
import TwoPointReduction

namespace TwoPointReduction

variable {A B C : Type*} [AddCommGroup A] [AddCommGroup B] [AddCommGroup C]

/-- If `φ₁` has `m₁`-torsion kernel and `φ₂` has `m₂`-torsion kernel on the image of `φ₁`,
the composite has `m₂ * m₁`-torsion kernel. -/
theorem ker_torsion_comp (φ₁ : A →+ B) (φ₂ : B →+ C) (m₁ m₂ : ℕ)
    (h₁ : ∀ x, φ₁ x = 0 → m₁ • x = 0)
    (h₂ : ∀ y ∈ φ₁.range, φ₂ y = 0 → m₂ • y = 0) :
    ∀ x, (φ₂.comp φ₁) x = 0 → (m₂ * m₁) • x = 0 := by
  intro x hx
  have hy : φ₂ (φ₁ x) = 0 := hx
  have h0 : m₂ • φ₁ x = 0 := h₂ _ ⟨x, rfl⟩ hy
  have h1 : φ₁ (m₂ • x) = 0 := by rw [map_nsmul]; exact h0
  rw [mul_comm, ← smul_smul]
  exact h₁ _ h1

/-- Discrete-log transfer along a two-step chain: for `d₁ d₂ ∈ G` and `k : ℤ`,
`d₂ = k • d₁ ↔ φ₂ (φ₁ d₂) = k • φ₂ (φ₁ d₁)`, when every element of `G` is killed by a number
coprime to both kernel torsion exponents. -/
theorem dlog_transfer_iff_comp (φ₁ : A →+ B) (φ₂ : B →+ C) (m₁ m₂ : ℕ)
    (h₁ : ∀ x, φ₁ x = 0 → m₁ • x = 0)
    (h₂ : ∀ y ∈ φ₁.range, φ₂ y = 0 → m₂ • y = 0)
    (G : AddSubgroup A)
    (hG : ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime m₁ n ∧ Nat.Coprime m₂ n ∧ n • x = 0)
    {d₁ d₂ : A} (hd₁ : d₁ ∈ G) (hd₂ : d₂ ∈ G) (k : ℤ) :
    d₂ = k • d₁ ↔ φ₂ (φ₁ d₂) = k • φ₂ (φ₁ d₁) := by
  have hG' : ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime (m₂ * m₁) n ∧ n • x = 0 := by
    intro x hx
    obtain ⟨n, c1, c2, hn⟩ := hG x hx
    exact ⟨n, Nat.coprime_mul_iff_left.mpr ⟨c2, c1⟩, hn⟩
  exact dlog_transfer_iff (φ₂.comp φ₁) (m₂ * m₁) (ker_torsion_comp φ₁ φ₂ m₁ m₂ h₁ h₂) G hG' hd₁ hd₂ k

end TwoPointReduction
