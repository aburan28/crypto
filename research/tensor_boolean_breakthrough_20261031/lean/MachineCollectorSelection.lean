import MachineCollectorReplay
/-! Finite executable selected-position search agrees with posAlg on accepted transcripts. No search runtime bound is asserted. -/
namespace TensorBoundaryBounds.CollectorReplay
open ECDLP.L116

def selectedPosition? {O : Type*} {m f s Nd : Nat}
    (dec : O → Option (Fin m → Fin f)) (w : List O) (r : Fin f ⊕ Fin s) : Option (Fin Nd) :=
  (List.finRange Nd).find? (selectedPositionCheck dec w r)

theorem selectedPositionCheck_complete {O : Type*} {m f s Nd : Nat} [NeZero Nd]
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (hA : AccAlg (Nd := Nd) (s := s) dec w) (r : Fin f ⊕ Fin s) :
    selectedPositionCheck dec w r (posAlg dec w r : Fin Nd) = true := by
  apply decide_eq_true
  refine ⟨?_,posAlg_acc dec w hA r,nColl_pos dec w hA r⟩
  rw [hA.1]
  exact (posAlg (Nd := Nd) dec w r).isLt.le

theorem selectedPosition?_eq_posAlg {O : Type*} {m f s Nd : Nat} [NeZero Nd]
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (hA : AccAlg (Nd := Nd) (s := s) dec w) (r : Fin f ⊕ Fin s) :
    selectedPosition? (Nd := Nd) dec w r = some (posAlg dec w r) := by
  unfold selectedPosition?
  cases hs : (List.finRange Nd).find? (selectedPositionCheck dec w r) with
  | none =>
    have hnone := List.find?_eq_none.mp hs
    have hbad := hnone (posAlg (Nd := Nd) dec w r) (by simp)
    exact False.elim (hbad (selectedPositionCheck_complete dec w hA r))
  | some d =>
    have hcheck := List.find?_some hs
    have hv := selectedPositionCheck_sound dec w r d hcheck
    congr 1
    exact Fin.ext hv.symm
end TensorBoundaryBounds.CollectorReplay
