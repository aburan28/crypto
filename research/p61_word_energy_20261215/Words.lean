import Mathlib.Data.Fintype.Perm
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators

noncomputable section
namespace WordEnergy

abbrev Word (α : Type*) (n : ℕ) := Fin n → α

variable {α β : Type*} {n : ℕ}

def collisions [DecidableEq β] (W : Finset (Word α n)) (out : Word α n → β) :
    Finset (Word α n × Word α n) :=
  (W ×ˢ W).filter fun z => out z.1 = out z.2

def clean (opp : α → α) (w : Word α n) : Prop := ∀ i j, w i ≠ opp (w j)

def signs (opp : α → α) (w v : Word α n) : Fin n ⊕ Fin n → α :=
  Sum.elim w (opp ∘ v)

def paired (opp : α → α) (w v : Word α n) : Prop :=
  ∃ τ : (Fin n ⊕ Fin n) → (Fin n ⊕ Fin n), Function.Involutive τ ∧
    (∀ i, τ i ≠ i) ∧ ∀ i, signs opp w v (τ i) = opp (signs opp w v i)

open Classical in
def residual [DecidableEq β] (opp : α → α) (W : Finset (Word α n)) (out : Word α n → β) :=
  (collisions W out).filter fun z => ¬paired opp z.1 z.2

end WordEnergy
