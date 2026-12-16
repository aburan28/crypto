import Families
import FamilyRate

noncomputable section
namespace SetupCost
open WordEnergy WordEnergy.Family LiftMean LastCoordinate Turing
open Population (Fees weight)

/-- The fixed rates specify an exact rational mean. The prefix bound also
allows the adaptive success rates admitted by the earlier flow model. -/
def Result {h : ℚ} (es : List (IntervalEnergy.Model h)) (r z : ℚ)
    (p : Rates h) (u : Fees) (q K : ℕ) : Prop :=
  ∃ a : Flow.Setup, Prepared p r z es a ∧
    1 / a.accept.val ≤ 12 ∧
    coldSetup a u = rawSetup es z u ∧ online a u = rawOnline es r p u ∧
    Flow.Mean a u.event (u.event.reserve a .setup) ∧
    ∃ U : ℕ, U^3 ≤ K*q ∧ rawSetup es z u + rawOnline es r p u ≤ (U : ℚ) ∧
      ∀ j v, Flow.Prefix a u.event j .setup v → u.once + v ≤ (U : ℚ)

/-- The single K works for all tables and fields satisfying the listed
assumptions. The cost record refers to the very same machine as the clock. -/
def Uniform (time : ℕ → ℕ) (k c K : ℕ) : Prop :=
  ∀ {F G : Type} [Field F] [Fintype F] [DecidableEq F] [AddCommGroup G]
      {A B : F} [(primary A B).IsElliptic] {s : Finset F} {z : ℚ}
      (d : Family A B s z (Target A B))
      (p : Rates (s.card : ℚ)) (f : Labels s → LastCoordinate.Prefix F) (g : F → s × F → G),
    (z = 0 ∨ z = 1) → hasse (primary A B) → hasse (secondary A B) →
    (∀ i a, (sample d i a).Nonempty → Nonempty (Splitting d i a (f i) (g a))) →
    s.card^7 ≤ Fintype.card F - 1 → Fintype.card F < (s.card+1)^7 →
    ∀ u, Population.Costs u time (Fintype.card F) s.card k c →
      Result d.es (groupSize A B) z p u (Fintype.card F) K

theorem joint :
    ∃ M : TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7),
      (∀ k, Finite (M.tm.Γ k)) ∧ ∃ C : ℕ,
      (∀ n, M.time n ≤ C * 2^(n/42)) ∧
      (∀ q : ClockLink.Query (2^61-1) 420, (M.outputsFun q.input).steps ≤ C * 512) ∧
      ∀ k c : ℕ, ∃ K : ℕ, Uniform M.time k c K := by
  obtain ⟨M,finite,C,rate,_,fixture,prices⟩ := ClockLink.joint
  refine ⟨M,finite,C,rate,fixture,?_⟩
  intro k c
  obtain ⟨K,all,_⟩ := prices k c
  refine ⟨K,?_⟩
  intro F G _ _ _ _ A B _ s z d p f g hz h₁ h₂ geo gap top u cost
  obtain ⟨a,prep,pop⟩ := population d h₁ h₂ p hz f g geo gap top
  have large : 32 ≤ s.card := by exact_mod_cast d.wide
  have lo := gap.trans (Nat.sub_le _ _)
  obtain ⟨mean,U,ceiling,bound,paths⟩ :=
    all s.card (Fintype.card F) (by omega) lo top u a _ _ _ _ pop cost
  obtain ⟨wt,_,budget⟩ := Population.normalization pop
  obtain ⟨setup,onlineEq,both⟩ := phases prep wt u
  exact ⟨a,prep,budget,setup,onlineEq,mean,U,ceiling,both.symm.le.trans bound,paths⟩

end SetupCost

#print axioms SetupCost.joint
