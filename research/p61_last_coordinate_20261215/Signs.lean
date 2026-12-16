import Mathlib.Algebra.Field.Defs
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.EquivFin

noncomputable section
namespace LastCoordinate

/-- Index the twelve signs relative to the first one. -/
def index : (Fin 12 → Bool) ≃ Fin 4096 :=
  Fintype.equivOfCardEq (by rw [Fintype.card_fun, Fintype.card_bool,
    Fintype.card_fin, Fintype.card_fin]; decide)

/-- Simultaneous reversal preserves the index and flips the orientation. -/
def code (b : Fin 13 → Bool) : Fin 4096 × Bool :=
  (index (fun i => Bool.xor (b i.succ) (b 0)), b 0)

theorem code_injective : Function.Injective code := by
  intro b c h
  have first : b 0 = c 0 := congrArg Prod.snd h
  have rel := index.injective (congrArg Prod.fst h)
  have cancel : ∀ x y z : Bool, Bool.xor x z = Bool.xor y z → x = y := by decide
  funext i
  cases i using Fin.cases with
  | zero => exact first
  | succ j =>
    have hj : Bool.xor (b j.succ) (b 0) = Bool.xor (c j.succ) (c 0) := congrFun rel j
    rw [first] at hj
    exact cancel _ _ _ hj

theorem code_neg (b : Fin 13 → Bool) :
    code (fun i => !(b i)) = ((code b).1, !((code b).2)) := by
  have flip : ∀ x y : Bool, Bool.xor (!x) (!y) = Bool.xor x y := by decide
  exact Prod.ext (congrArg index (funext fun i => flip (b i.succ) (b 0))) rfl

variable {E F : Type*} [Field F] [DecidableEq F]

def tag (a : E → Fin 13 → F) (r : Fin 13 → F) (e : E) : Fin 4096 × Bool :=
  code (fun i => decide (a e i = r i))

/-- Even when a reference value equals its negative, the comparison bit
determines the coordinate among the two allowed values. -/
theorem tag_injOn (S : Finset E) (a : E → Fin 13 → F) (r : Fin 13 → F)
    (choices : ∀ e ∈ S, ∀ i, a e i = r i ∨ a e i = -r i)
    (inj : Set.InjOn a (S : Set E)) : Set.InjOn (tag a r) (S : Set E) := by
  intro e he f hf h
  apply inj he hf
  funext i
  have eq : decide (a e i = r i) = decide (a f i = r i) :=
    congrFun (code_injective h) i
  by_cases hx : a e i = r i
  · rw [decide_eq_true hx] at eq
    exact hx.trans (of_decide_eq_true eq.symm).symm
  · rw [decide_eq_false hx] at eq
    have hy := of_decide_eq_false eq.symm
    exact ((choices e he i).resolve_left hx).trans ((choices f hf i).resolve_left hy).symm

end LastCoordinate
#print axioms LastCoordinate.code_injective
#print axioms LastCoordinate.code_neg
#print axioms LastCoordinate.tag_injOn
