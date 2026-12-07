import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring

/-!
# Character-sector generator obligations

These lemmas certify the modular fourth-exponent completion and the exact
finite sizes used by Protocol 009. They do not certify relation yield or an
ECDLP runtime bound.
-/

namespace CharacterSector

set_option maxRecDepth 100000

/-- The fourth exponent that puts a tuple in character coset `c`. -/
def completion {n : Nat} (c i j k : ZMod n) : ZMod n := c - i - j - k

/-- A computed fourth exponent makes the exponent sum equal the coset. -/
theorem completion_sound {n : Nat} (c i j k : ZMod n) :
    i + j + k + completion c i j k = c := by
  simp [completion]

/-- Every tuple in the coset has the unique fourth exponent computed above. -/
theorem completion_complete {n : Nat} (c i j k ell : ZMod n)
    (h : i + j + k + ell = c) : completion c i j k = ell := by
  rw [← h]
  simp [completion]
  ring

abbrev Quad (n : Nat) := Fin n × Fin n × Fin n × Fin n

def qi {n : Nat} (q : Quad n) : Fin n := q.1
def qj {n : Nat} (q : Quad n) : Fin n := q.2.1
def qk {n : Nat} (q : Quad n) : Fin n := q.2.2.1
def qell {n : Nat} (q : Quad n) : Fin n := q.2.2.2

def Increasing {n : Nat} (q : Quad n) : Prop :=
  qi q < qj q ∧ qj q < qk q ∧ qk q < qell q

def Valid {n : Nat} (c : Nat) (q : Quad n) : Prop :=
  Increasing q ∧
    ((qi q).val : ZMod n) + (qj q).val + (qk q).val + (qell q).val = c

def Emitted {n : Nat} (c : Nat) (q : Quad n) : Prop :=
  Increasing q ∧
    ((qell q).val : ZMod n) =
      completion c (qi q).val (qj q).val (qk q).val

instance {n c : Nat} (q : Quad n) : Decidable (Valid c q) := by
  unfold Valid Increasing qi qj qk qell
  infer_instance

/-- The increasing tuples emitted by triple completion are exactly the coset. -/
theorem valid_iff_emitted {n c : Nat} (q : Quad n) :
    Valid c q ↔ Emitted c q := by
  constructor
  · rintro ⟨hinc, hsum⟩
    exact ⟨hinc, (completion_complete c (qi q).val (qj q).val
      (qk q).val (qell q).val hsum).symm⟩
  · rintro ⟨hinc, hell⟩
    refine ⟨hinc, ?_⟩
    rw [hell]
    exact completion_sound c (qi q).val (qj q).val (qk q).val

def sector (n c : Nat) : Finset (Quad n) :=
  Finset.univ.filter (Valid c)

theorem sector_five_neutral_count : (sector 5 0).card = 1 := by decide

theorem sector_five_control_count : (sector 5 1).card = 1 := by decide

theorem sector_ten_neutral_count : (sector 10 0).card = 22 := by decide

theorem sector_ten_control_count : (sector 10 2).card = 22 := by decide

end CharacterSector

#print axioms CharacterSector.completion_sound
#print axioms CharacterSector.completion_complete
#print axioms CharacterSector.valid_iff_emitted
#print axioms CharacterSector.sector_five_neutral_count
#print axioms CharacterSector.sector_five_control_count
#print axioms CharacterSector.sector_ten_neutral_count
#print axioms CharacterSector.sector_ten_control_count
