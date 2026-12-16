import Adaptive
import Moments
#check Flow.exactMean
#check Flow.priced
#check Flow.Price.cancel
#check Flow.Price.per
#check Cold.Match.cons
#check Cold.ValidModel
#check IntervalEnergy.hitsPositive
#check FirstMoment.assemble
#check IntervalLength.reduced_bound
#check Rat.inv_mul_cancel
#check Rat.mul_inv_cancel
#check Rat.inv_inv
#check Rat.div_def
#check Rat.mul_div_cancel

example (k c : Nat) :
    ∃ K : Nat, ∀ (b : Cold.Book) (a : Flow.Setup) (d : Flow.Price) (F R : Rat) (es),
      FirstMoment.Conditions b 420 2305843010027268529 c ((62:Rat)^k) 1 R es →
      Cold.work b = F + d.reserve a .setup →
      ∃ u : Nat, u^3 ≤ K*(2^61-1) ∧
        ∀ j v, Flow.Prefix a d j .setup v → F + v ≤ (u : Rat) := by
  obtain ⟨K,w⟩ := FirstMoment.p61 k c
  refine ⟨K,?_⟩
  intro b a d F R es h e
  obtain ⟨u,le,ub⟩ := w b R es h
  rw [e] at le
  exact ⟨u,ub,fun _ _ p =>
    Rat.le_trans (IntervalEnergy.addBounds Rat.le_refl (Flow.priced p trivial)) le⟩
