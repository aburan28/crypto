import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.SDiff
import Mathlib.Tactic.Ring

namespace EllipticRank.Cube4
abbrev F := ZMod 2
abbrev V := F × F
def det (x y : V) := x.1*y.2 - x.2*y.1

theorem twice (x : F) : x+x = 0 := by revert x; decide

theorem shift {G : Type} [Group G] (a b : G → V) (c : G → F)
    (ha : ∀ g h, a (g*h) = a g + a h)
    (hc : ∀ g h, c (g*h) = c g + c h + det (a g) (b h)) (h : G) :
    a (h*h) = 0 ∧ c (h*h) = det (a h) (b h) := by
  rw [ha,hc,twice,zero_add]
  exact ⟨Prod.ext (twice _) (twice _),rfl⟩

variable {I L : Type} [DecidableEq I]
def tune (owner : L → I) (base goal : L → F)
    (delta slope : I → L → F) (i : I) (e : L) : F :=
  slope i e - delta i e + if owner e = i then goal e - base e else 0

theorem simultaneous (owner : L → I) (base goal : L → F)
    (delta slope : I → L → F) (T : Finset I) (e : L) (he : owner e ∈ T) :
    base e + (∑ i ∈ T, delta i e) + (∑ i ∈ T, tune owner base goal delta slope i e)
      = goal e + ∑ i ∈ T, slope i e := by
  simp only [tune,Finset.sum_add_distrib,Finset.sum_sub_distrib,Finset.sum_ite_eq,he,
    ↓reduceIte]
  ring

theorem constantTable (owner : L → I) (base goal : L → F)
    (delta : I → L → F) (T : Finset I) (e : L) (he : owner e ∈ T) :
    base e + (∑ i ∈ T, delta i e) + (∑ i ∈ T, tune owner base goal delta 0 i e)
      = goal e := by
  simpa using simultaneous owner base goal delta 0 T e he

def form (T : Finset I) (x y : I → V) : F := ∑ i ∈ T, det (x i) (y i)

theorem perfect (T : Finset I) (x : I → V)
    (h : ∀ y : I → V, form T x y = 0) (i : I) (hi : i ∈ T) : x i = 0 := by
  have test (v : V) : det (x i) v = 0 := by
    have a := h (fun j => if i=j then v else 0)
    rw [form,Finset.sum_eq_single_of_mem i hi] at a
    · simpa using a
    · intro j _ hj
      simp [Ne.symm hj,det]
  have a := test (1,0)
  have b := test (0,1)
  simp [det] at a b
  exact Prod.ext b a

end EllipticRank.Cube4
