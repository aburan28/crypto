import ConcreteFloor
import LiteralRate
import ValidFrame

namespace CounterFloor
open ECDLP ECDLP.L77 SignedExtension.P61 IntervalTarget

/-- A single execution returns the right value and satisfies both estimates. -/
def CostAt (T : ℕ → ℕ) (i : Inst) : Prop :=
  ∃ u, Stops command i u (ECDLP109.encCount (ECDLP109.count 7 i)) ∧
    CostBridge.minimum + (5*(enc i).length - 5) ≤ u ∧ u ≤ T (enc i).length

theorem certified (T : ℕ → ℕ) (met : Timed command T) (i : Inst)
    (mod : i.1 = CostBridge.modulus) (g : Gx i) (len : (ECDLP.L61.pre i).length ≤ 70) :
    CostAt T i := by
  rcases i with ⟨q,a,b,x,y,π⟩
  change q = _ at mod
  subst q
  obtain ⟨u,hu,h⟩ := met (CostBridge.modulus,a,b,x,y,π)
  exact ⟨u,hu,lower a b x y π g len u _ hu,h⟩

theorem queryCost (T : ℕ → ℕ) (met : Timed command T) (u : ZMod p) (hu : u ≠ 0)
    (t : SetupCost.Target A B) : CostAt T (query 420 u hu t).input :=
  certified T met _ rfl (queryValid 420 u hu t) (Nat.zero_le _)

theorem joint : ∃ T, Subexp T ∧ Timed command T ∧
    ∀ (u : ZMod p) (hu : u ≠ 0) (t : SetupCost.Target A B), CostAt T (query 420 u hu t).input := by
  obtain ⟨T,h,met⟩ := publishedRate
  exact ⟨T,h,met,queryCost T met⟩

/-- The support bound and cost refer to identical interval queries. -/
theorem positives (T : ℕ → ℕ) (met : Timed command T) :
    115292150460684698 ≤ (IntervalDensity.many 420 A B 800000).card ∧
    ∀ u ∈ IntervalDensity.many 420 A B 800000, ∃ hu : u ≠ 0,
      2882303746333 ≤ (Finset.univ.filter fun t : SetupCost.Target A B =>
        0 < ECDLP109.count 7 (query 420 u hu t).input).card ∧
      ∀ t : SetupCost.Target A B, CostAt T (query 420 u hu t).input := by
  refine ⟨IntervalDensity.P61.distinct.1, ?_⟩
  intro u mem
  obtain ⟨hu,hits⟩ := IntervalDensity.P61.distinct.2 u mem
  exact ⟨hu,hits,queryCost T met u hu⟩

end CounterFloor
#print axioms CounterFloor.certified
#print axioms CounterFloor.joint
#print axioms CounterFloor.positives
