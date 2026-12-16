import TargetFamily
import Synthesis

noncomputable section
namespace IntervalTarget
open WordEnergy WordEnergy.Family LiftMean SetupCost LastCoordinate Turing IntervalLength ClockLink

abbrev Counter := TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7)

/-- Empty-prefix P-61 inputs need no more than 310 symbols. -/
theorem emptyCap (M : Counter) {C : ℕ} (rate : ∀ n, M.time n ≤ C * 2^(n/42))
    (q : Query (2^61-1) 420) (rootBits : q.bits = []) :
    (M.outputsFun q.input).steps ≤ C * 128 := by
  have zero : q.frame.bits = 0 := by rw [← q.matchBits,rootBits];rfl
  have small (x : ℕ) (hx : x < 2^61-1) : width x ≤ 61 :=
    (width_le_iff x 61).mpr (lt_trans hx (by decide))
  obtain ⟨a,b,x,y⟩ := q.frame.small
  have := small _ a
  have := small _ b
  have := small _ x
  have := small _ y
  have encoded : (ECDLP109.enc q.input).length ≤ 310 := by
    rw [wire, Population.length, IntervalLength.full, p61.2.2.1, zero]
    omega
  have exp : (ECDLP109.enc q.input).length / 42 ≤ 7 := by omega
  exact ((M.outputsFun q.input).steps_le_m.trans (rate _)).trans
    (Nat.mul_le_mul_left C (Nat.pow_le_pow_right (by decide) exp))

def Bound (M : Counter) (C k c K : ℕ) : Prop :=
  ∀ {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
      (d : Inputs h A B),
    (∀ u (hu : u ≠ 0), (d.family.model u).S =
      ((Finset.univ.filter fun t : Target A B =>
        0 < ECDLP109.count 7 (query h u hu t).input).card : ℚ)) ∧
    (∀ u (hu : u ≠ 0) (t : Target A B),
      (M.outputsFun (query h u hu t).input).steps ≤ C*2*(h+1)) ∧
    ∀ {G : Type} [AddCommGroup G]
      (r : Rates ((interval p h).card : ℚ))
      (f : Labels (interval p h) → LastCoordinate.Prefix (ZMod p))
      (g : ZMod p → (interval p h) × ZMod p → G),
    hasse (primary A B) → hasse (secondary A B) →
    (∀ i a, (sample d.family i a).Nonempty → Nonempty (Splitting d.family i a (f i) (g a))) →
    ∀ fees, Population.Costs fees M.time p h k c →
      Result d.family.es (groupSize A B) (zeroLabel B) r fees p K

/-- The same finite-alphabet machine answers the root queries and
supplies the clock appearing in the conditional family budget. -/
theorem joint :
    ∃ M : Counter, (∀ k, Finite (M.tm.Γ k)) ∧ ∃ C : ℕ,
      (∀ n, M.time n ≤ C * 2^(n/42)) ∧
      (∀ q : Query (2^61-1) 420, q.bits = [] → (M.outputsFun q.input).steps ≤ C*128) ∧
      ∀ k c : ℕ, ∃ K : ℕ, Bound M C k c K := by
  obtain ⟨M,finite,C,rate,_,all⟩ := SetupCost.joint
  refine ⟨M,finite,C,rate,emptyCap M rate,?_⟩
  intro k c
  obtain ⟨K,uniform⟩ := all k c
  refine ⟨K,?_⟩
  intro p h _ A B _ d
  refine ⟨fun u hu => d.targetCount hu,?_,?_⟩
  · intro u hu t
    have w := d.wide
    have cost := listBound M (by omega : 1 ≤ h) (d.lo.trans (Nat.sub_le ..)) d.hi rate
      [query h u hu t]
    simpa [runSteps] using cost
  · intro G _ r f g h₁ h₂ geo fees cost
    have lo : (interval p h).card^7 ≤ Fintype.card (ZMod p) - 1 := by
      rw [intervalCard d.lo,ZMod.card]; exact d.lo
    have hi : Fintype.card (ZMod p) < ((interval p h).card+1)^7 := by
      rw [intervalCard d.lo,ZMod.card]; exact d.hi
    have bill : Population.Costs fees M.time (Fintype.card (ZMod p)) (interval p h).card k c := by
      rw [intervalCard d.lo,ZMod.card]; exact cost
    have result := uniform d.family r f g (binary B) h₁ h₂ geo lo hi fees bill
    rw [ZMod.card] at result
    exact result

end IntervalTarget
#print axioms IntervalTarget.emptyCap
#print axioms IntervalTarget.joint
