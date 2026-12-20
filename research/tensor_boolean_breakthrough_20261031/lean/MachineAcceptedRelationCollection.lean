import MachineAcceptedPointRetry
import MachineMatrixCertificate

/-!
# Complete finite relation collection and certified recovery

This module executes every attempt in a finite list, retains only point records
whose explicit infinity bit is false, and carries the corresponding relation-row
metadata into the checked prime-order recovery theorem.

The collection theorem is deterministic and exact.  It does not assert that
enough relations exist, that collected rows have the required matrix layout, or
that the inverse/kernel/Howell certificates succeed.  Those facts remain named
premises of the recovery bridge.
-/

namespace TensorBoundaryBounds

open scoped BigOperators

/-- Execute every counted attempt, preserving input order and retaining exactly
the successful values selected by `keep`. -/
def collectAccepted {σ α ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option α))
    (keep : α → Bool) (emit : σ → α → ρ) :
    List σ → BooleanNetlist.Counted (List ρ)
  | [] => ⟨[], 1⟩
  | input :: inputs =>
      let attempt := run input
      let tail := collectAccepted run keep emit inputs
      let output := match attempt.value with
        | none => tail.value
        | some value =>
            if keep value = true then emit input value :: tail.value
            else tail.value
      ⟨output, attempt.steps + tail.steps + 1⟩

/-- Exact order-preserving semantics of complete collection. -/
theorem collectAccepted_value {σ α ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option α))
    (keep : α → Bool) (emit : σ → α → ρ) (inputs : List σ) :
    (collectAccepted run keep emit inputs).value =
      inputs.filterMap fun input =>
        match (run input).value with
        | none => none
        | some value =>
            if keep value = true then some (emit input value) else none := by
  induction inputs with
  | nil => rfl
  | cons input inputs ih =>
      simp only [collectAccepted, List.filterMap_cons]
      rw [ih]
      split
      · rfl
      · split <;> rfl

/-- Exact cost: all attempt costs, one dispatch per attempt, and one terminal
step. -/
theorem collectAccepted_steps {σ α ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option α))
    (keep : α → Bool) (emit : σ → α → ρ) (inputs : List σ) :
    (collectAccepted run keep emit inputs).steps =
      (inputs.map fun input => (run input).steps).sum + inputs.length + 1 := by
  induction inputs with
  | nil => rfl
  | cons input inputs ih =>
      simp only [collectAccepted, List.map_cons, List.sum_cons,
        List.length_cons]
      rw [ih]
      omega

theorem collectAccepted_steps_le {σ α ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option α))
    (keep : α → Bool) (emit : σ → α → ρ) (inputs : List σ) (work : ℕ)
    (hwork : ∀ input ∈ inputs, (run input).steps ≤ work) :
    (collectAccepted run keep emit inputs).steps ≤
      inputs.length * (work + 1) + 1 := by
  induction inputs with
  | nil => simp [collectAccepted]
  | cons input inputs ih =>
      have hhead := hwork input (by simp)
      have htail : ∀ source ∈ inputs, (run source).steps ≤ work := by
        intro source hsource
        exact hwork source (by simp [hsource])
      have hi := ih htail
      simp only [collectAccepted, List.length_cons]
      rw [Nat.succ_mul]
      omega

/-- Complete collection specialized to relation records.  A record is retained
only when a query succeeded and its explicit finite-point bit is false. -/
def collectInfinityRows {σ β ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → ρ) (inputs : List σ) :
    BooleanNetlist.Counted (List (ρ × (Bool × β))) :=
  collectAccepted run (fun point => !point.1) (fun input point => (row input, point)) inputs

/-- Every retained record is a checked infinity record and comes from an actual
input attempt. -/
theorem collectInfinityRows_member {σ β ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → ρ) (inputs : List σ) (entry : ρ × (Bool × β))
    (hentry : entry ∈ (collectInfinityRows run row inputs).value) :
    ∃ input ∈ inputs,
      (run input).value = some entry.2 ∧ row input = entry.1 ∧ entry.2.1 = false := by
  induction inputs with
  | nil => simp [collectInfinityRows, collectAccepted] at hentry
  | cons input inputs ih =>
      change entry ∈ (collectAccepted run (fun point => !point.1)
        (fun source point => (row source, point)) (input :: inputs)).value at hentry
      simp only [collectAccepted] at hentry
      split at hentry <;> rename_i hattempt
      · change entry ∈ (collectInfinityRows run row inputs).value at hentry
        obtain ⟨source, hsource, hrun, hrow, hfalse⟩ := ih hentry
        exact ⟨source, by simp [hsource], hrun, hrow, hfalse⟩
      · rename_i point
        split at hentry <;> rename_i hkeep
        · simp only [List.mem_cons] at hentry
          rcases hentry with hhead | htail
          · subst entry
            refine ⟨input, by simp, hattempt, rfl, ?_⟩
            cases hpoint : point.1 <;> simp [hpoint] at hkeep ⊢
          · change entry ∈ (collectInfinityRows run row inputs).value at htail
            obtain ⟨source, hsource, hrun, hrow, hfalse⟩ := ih htail
            exact ⟨source, by simp [hsource], hrun, hrow, hfalse⟩
        · change entry ∈ (collectInfinityRows run row inputs).value at hentry
          obtain ⟨source, hsource, hrun, hrow, hfalse⟩ := ih hentry
          exact ⟨source, by simp [hsource], hrun, hrow, hfalse⟩

/-- The false infinity bit converts the query's nonzero equivalence into the
zero relation equation for every collected row. -/
theorem collectInfinityRows_sound {σ β ρ G : Type} [Zero G]
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → ρ) (inputs : List σ) (semantic : ρ → Bool × β → G)
    (hquery : ∀ input ∈ inputs, ∀ point,
      (run input).value = some point →
        (point.1 = true ↔ semantic (row input) point ≠ 0)) :
    ∀ entry ∈ (collectInfinityRows run row inputs).value,
      semantic entry.1 entry.2 = 0 := by
  intro entry hentry
  obtain ⟨input, hinput, hrun, hrow, hfalse⟩ :=
    collectInfinityRows_member run row inputs entry hentry
  have hiff := hquery input hinput entry.2 hrun
  rw [hrow] at hiff
  by_contra hnonzero
  have htrue := hiff.mpr hnonzero
  simp [hfalse] at htrue

/-- Complete-collection cost over the canonical finite draw budget. -/
def PrefixLoadedRelationCollectionWork
    (s DT DP DA m L : ℕ) : ℕ :=
  CanonicalDrawBudgetEnvelope s m L *
    (PrefixLoadedAcceptedPointQueryWork s DT DP DA m L + 1) + 1

theorem prefixLoadedRelationCollectionWork_along_schedule
    (s DT DP DA : ℕ) :
    AlongScheduleSubexponential
      (PrefixLoadedRelationCollectionWork s DT DP DA) PrefixGrowingSchedule := by
  have hc (c : ℕ) := alongScheduleSubexponential_const c PrefixGrowingSchedule
  have hbudget := prefix_draw_budget_envelope_along_schedule s
  have hattempt : AlongScheduleSubexponential
      (fun m L => PrefixLoadedAcceptedPointQueryWork s DT DP DA m L + 1)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (prefixLoadedAcceptedPointQueryWork_along_schedule s DT DP DA) (hc 1)
  have hproduct := alongScheduleSubexponential_mul hbudget hattempt
  exact PrimeHowellBitCost.alongScheduleSubexponential_add hproduct (hc 1)

theorem collectInfinityRows_prefix_bound {σ β ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → ρ) (inputs : List σ) (s DT DP DA m L : ℕ)
    (hlen : inputs.length ≤ CanonicalDrawBudgetEnvelope s m L)
    (hwork : ∀ input ∈ inputs,
      (run input).steps ≤ PrefixLoadedAcceptedPointQueryWork s DT DP DA m L) :
    (collectInfinityRows run row inputs).steps ≤
      PrefixLoadedRelationCollectionWork s DT DP DA m L := by
  have h := collectAccepted_steps_le run (fun point => !point.1)
    (fun input point => (row input, point)) inputs
    (PrefixLoadedAcceptedPointQueryWork s DT DP DA m L) hwork
  unfold collectInfinityRows PrefixLoadedRelationCollectionWork
  exact h.trans (by nlinarith)

/-- Row data retained alongside a checked point query. -/
structure PrimeRelationRow (f N : ℕ) where
  factor : Fin f → ℤ
  tags : Fin 4 → ZMod N

/-- The group element whose checked vanishing is the relation-row equation. -/
def PrimeRelationRow.residual {G : Type} [AddCommGroup G]
    {N f : ℕ} [NeZero N]
    (V : Fin 4 → G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (row : PrimeRelationRow f N) : G :=
  (∑ F, row.factor F • FB F) - ECDLP.L114.evG V hN row.tags

/-- Read an entry at a certified list length. -/
def listAtLength {α : Type} {n : ℕ} (values : List α)
    (hlen : values.length = n) (i : Fin n) : α :=
  values.get ⟨i, by simp [hlen]⟩

theorem listAtLength_mem {α : Type} {n : ℕ} (values : List α)
    (hlen : values.length = n) (i : Fin n) :
    listAtLength values hlen i ∈ values := by
  exact List.get_mem values ⟨i, by simp [hlen]⟩

/-- End-to-end soundness from complete checked relation collection to the
existing certified prime-order recovery endpoint.  Collection sufficiency,
matrix layout, and every algebraic solver certificate are explicit premises. -/
theorem collectedCertifiedPrimeRecovery_sound
    {G σ β : Type} [AddCommGroup G]
    {N f rows : ℕ} [NeZero N] [Fact N.Prime]
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → PrimeRelationRow f N) (inputs : List σ)
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (hquery : ∀ input ∈ inputs, ∀ point,
      (run input).value = some point →
        (point.1 = true ↔
          (row input).residual ![H1, H2, P, Q] hN FB ≠ 0))
    (hlen : (collectInfinityRows run row inputs).value.length = f + rows)
    (T : Matrix (Fin f) (Fin f) Int)
    (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (hlayout : ∀ i F,
      (listAtLength (collectInfinityRows run row inputs).value hlen
        (finSumFinEquiv i)).1.factor F =
        ECDLP.L114.relMat T R nu i F)
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (hi : MatrixCertificate.inverseCheck
      ((T - Matrix.scalar (Fin f) nu).map (Int.castRingHom (ZMod N))) I = true)
    (hk : MatrixCertificate.kernelCheck
      (R.map (Int.castRingHom (ZMod N))) I kernel = true)
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N))
    (hp : projected = ECDLP.L114.combHom (AddMonoidHom.id _) kernel
      (fun i => (listAtLength
        (collectInfinityRows run row inputs).value hlen
          (finSumFinEquiv i)).1.tags))
    (z : ZMod N) (hz : PrimeHowell.fieldHowell projected = some z) :
    z.val • P = Q := by
  let collected := (collectInfinityRows run row inputs).value
  let indexedRow : Fin f ⊕ Fin rows → PrimeRelationRow f N := fun i =>
    (listAtLength collected hlen (finSumFinEquiv i)).1
  have hzero : ∀ i, (indexedRow i).residual ![H1, H2, P, Q] hN FB = 0 := by
    intro i
    exact collectInfinityRows_sound run row inputs
      (fun relation _point => relation.residual ![H1, H2, P, Q] hN FB)
      hquery (listAtLength collected hlen (finSumFinEquiv i))
      (listAtLength_mem collected hlen (finSumFinEquiv i))
  have hrow : ∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ECDLP.L114.evG ![H1, H2, P, Q] hN (indexedRow i).tags := by
    intro i
    have hzrow := hzero i
    rw [PrimeRelationRow.residual, sub_eq_zero] at hzrow
    simpa only [indexedRow, collected, hlayout] using hzrow
  exact MatrixCertificate.certifiedPrimeRecovery_sound H1 H2 P Q hN FB
    T R nu (fun i => (indexedRow i).tags) hrow I kernel hi hk projected
    (by simpa only [indexedRow, collected] using hp) z hz

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.collectAccepted_value
#print axioms TensorBoundaryBounds.collectAccepted_steps
#print axioms TensorBoundaryBounds.collectInfinityRows_sound
#print axioms TensorBoundaryBounds.prefixLoadedRelationCollectionWork_along_schedule
#print axioms TensorBoundaryBounds.collectInfinityRows_prefix_bound
#print axioms TensorBoundaryBounds.collectedCertifiedPrimeRecovery_sound
