import Wire
import TargetScale

noncomputable section
namespace IntervalTarget
open LiftMean SetupCost

variable {p : ℕ} [Fact p.Prime]

/-- The root query supplies the canonical representatives and no prefix. -/
def root (h : ℕ) (A B : ZMod p) (t : Target A B) : ClockLink.Query p h where
  frame := ⟨A.val, B.val, t.val.1.val, t.val.2.val, 0,
    ⟨A.val_lt, B.val_lt, t.val.1.val_lt, t.val.2.val_lt⟩, Nat.zero_le _⟩
  bits := []
  matchBits := rfl

private theorem cutoff (h : ℕ) (lo : h^7 ≤ p-1) (hi : p < (h+1)^7) :
    sInf {b : ℕ | p ≤ b^7} = h+1 := by
  refine IsLeast.csInf_eq ⟨hi.le, ?_⟩
  intro b hb
  change p ≤ b^7 at hb
  by_contra! small
  have pos := (Fact.out : p.Prime).pos
  have bad := hb.trans ((Nat.pow_le_pow_left (show b ≤ h by omega) 7).trans lo)
  omega

/-- A positive count at the empty prefix is equivalent to existence of
an ordered generic word. No injectivity of the string encoding is needed. -/
theorem rootIff (h : ℕ) (A B : ZMod p) [(primary A B).IsElliptic] (t : Target A B)
    (lo : h^7 ≤ p-1) (hi : p < (h+1)^7) :
    0 < ECDLP109.count 7 (root h A B t).input ↔
      ∃ P : Fin 7 → (primary A B).Point,
        (∀ i, P i ≠ 0 ∧ (xy (P i)).1.val < h+1) ∧
        (∀ k : Fin 7, 0 < k.val → let S := ((List.ofFn P).take k).sum
          S ≠ 0 ∧ (xy S).1 ≠ (xy (P k)).1) ∧
        (List.ofFn P).sum ≠ 0 ∧ xy (List.ofFn P).sum = t.val := by
  rw [Nat.pos_iff_ne_zero, Ne, ECDLP109.count_eq_zero_iff]
  change ECDLP109.strings 7 (p, A.val, B.val, t.val.1.val, t.val.2.val, []) ≠ ∅ ↔ _
  rw [← Set.nonempty_iff_ne_empty]
  rw [ECDLP109.strings, dite_eq_left (Fact.out : p.Prime), ZMod.natCast_zmod_val A,
    ZMod.natCast_zmod_val B, ZMod.natCast_zmod_val t.val.1, ZMod.natCast_zmod_val t.val.2,
    cutoff h lo hi]
  extract_lets W bound coords bits
  have same : coords = xy (A := A) (B := B) := by
    funext P
    cases P <;> rfl
  rw [same]
  constructor
  · rintro ⟨_, _, P, _, _, word⟩
    exact ⟨P, word⟩
  · rintro ⟨P, word⟩
    exact ⟨_, (primary A B).isUnit_Δ.ne_zero, P, rfl, List.nil_prefix, word⟩

end IntervalTarget
#print axioms IntervalTarget.rootIff
