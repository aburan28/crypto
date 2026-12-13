import MachineAcceptedRowLayout

/-!
# Canonical accepted-row collection and physical matrix layout

The accepted-history selector orders rows by `Fin f ⊕ Fin s`.  This module
uses that canonical finite order to execute one checked point query per row.
When the round relation is zero and every query returns a record whose bit is
equivalent to nonzeroness, complete collection keeps every row in that order.

Consequently the collection length and `relMat` factor layout required by
`collectedCertifiedPrimeRecovery_sound` are derived, not assumed.  Query
execution, the round relation, and the inverse/kernel/Howell certificates
remain explicit inputs.  The final theorem accepts the physical-to-`algSpec`
matrix equality proved by `historyPositions_matrices_eq_algSpec`; it does not
assert rank or certificate existence.
-/

namespace TensorBoundaryBounds

open scoped BigOperators
open ECDLP.L114 ECDLP.L116

/-- Canonical list order corresponding to the matrix row index equivalence. -/
def acceptedRowOrder (f rows : ℕ) : List (Fin f ⊕ Fin rows) :=
  List.ofFn finSumFinEquiv.symm

/-- Relation metadata whose factor coefficients are exactly one `relMat` row. -/
def roundPrimeRelationRow {N f rows : ℕ}
    (T : Matrix (Fin f) (Fin f) Int)
    (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (tags : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (i : Fin f ⊕ Fin rows) : PrimeRelationRow f N where
  factor := ECDLP.L114.relMat T R nu i
  tags := tags i

/-- If every finite attempt returns a false-bit record, complete collection is
exactly the input-order map. -/
theorem collectInfinityRows_all_false {σ β ρ : Type}
    (run : σ → BooleanNetlist.Counted (Option (Bool × β)))
    (row : σ → ρ) (inputs : List σ) (point : σ → Bool × β)
    (hrun : ∀ input ∈ inputs, (run input).value = some (point input))
    (hfalse : ∀ input ∈ inputs, (point input).1 = false) :
    (collectInfinityRows run row inputs).value =
      inputs.map fun input => (row input, point input) := by
  induction inputs with
  | nil => rfl
  | cons input inputs ih =>
      have hheadRun := hrun input (by simp)
      have hheadFalse := hfalse input (by simp)
      have htailRun : ∀ source ∈ inputs,
          (run source).value = some (point source) := by
        intro source hsource
        exact hrun source (by simp [hsource])
      have htailFalse : ∀ source ∈ inputs, (point source).1 = false := by
        intro source hsource
        exact hfalse source (by simp [hsource])
      simp only [collectInfinityRows, collectAccepted, List.map_cons,
        hheadRun, hheadFalse, Bool.not_false, ite_true]
      change (row input, point input) ::
          (collectInfinityRows run row inputs).value =
        (row input, point input) ::
          inputs.map fun source => (row source, point source)
      rw [ih htailRun htailFalse]

/-- `listAtLength` transports across an equality of the underlying lists;
proof irrelevance removes the dependent length-certificate difference. -/
theorem listAtLength_congr {α : Type} {n : ℕ}
    (left right : List α) (h : left = right)
    (hlenLeft : left.length = n) (hlenRight : right.length = n)
    (i : Fin n) :
    listAtLength left hlenLeft i = listAtLength right hlenRight i := by
  subst right
  rfl

/-- Canonically ordered checked queries derive the exact collection length and
row layout before entering certified prime-order recovery. -/
theorem orderedCollectedCertifiedPrimeRecovery_sound
    {G β : Type} [AddCommGroup G]
    {N f rows : ℕ} [NeZero N] [Fact N.Prime]
    (run : (Fin f ⊕ Fin rows) →
      BooleanNetlist.Counted (Option (Bool × β)))
    (point : (Fin f ⊕ Fin rows) → Bool × β)
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (T : Matrix (Fin f) (Fin f) Int)
    (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (tags : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (hrow : ∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ECDLP.L114.evG ![H1, H2, P, Q] hN (tags i))
    (hrun : ∀ i, (run i).value = some (point i))
    (hquery : ∀ i returned, (run i).value = some returned →
      (returned.1 = true ↔
        (roundPrimeRelationRow T R nu tags i).residual
          ![H1, H2, P, Q] hN FB ≠ 0))
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (hi : MatrixCertificate.inverseCheck
      ((T - Matrix.scalar (Fin f) nu).map
        (Int.castRingHom (ZMod N))) I = true)
    (hk : MatrixCertificate.kernelCheck
      (R.map (Int.castRingHom (ZMod N))) I kernel = true)
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N))
    (hp : projected = ECDLP.L114.combHom (AddMonoidHom.id _) kernel tags)
    (z : ZMod N) (hz : PrimeHowell.fieldHowell projected = some z) :
    z.val • P = Q := by
  let inputs := acceptedRowOrder f rows
  let row := roundPrimeRelationRow T R nu tags
  have hzero : ∀ i, (row i).residual ![H1, H2, P, Q] hN FB = 0 := by
    intro i
    rw [PrimeRelationRow.residual, sub_eq_zero]
    exact hrow i
  have hfalse : ∀ i, (point i).1 = false := by
    intro i
    apply Bool.eq_false_of_not_eq_true
    intro htrue
    have hnonzero := (hquery i (point i) (hrun i)).mp htrue
    exact hnonzero (hzero i)
  have hcollect :
      (collectInfinityRows run row inputs).value =
        inputs.map fun i => (row i, point i) := by
    apply collectInfinityRows_all_false run row inputs point
    · intro i hi
      exact hrun i
    · intro i hi
      exact hfalse i
  have hlen : (collectInfinityRows run row inputs).value.length = f + rows := by
    rw [hcollect]
    simp [inputs, acceptedRowOrder]
  have hmaplen :
      (inputs.map fun i => (row i, point i)).length = f + rows := by
    simp [inputs, acceptedRowOrder]
  have hlayout : ∀ i F,
      (listAtLength (collectInfinityRows run row inputs).value hlen
        (finSumFinEquiv i)).1.factor F = ECDLP.L114.relMat T R nu i F := by
    intro i F
    rw [listAtLength_congr _ _ hcollect hlen hmaplen (finSumFinEquiv i)]
    simp [listAtLength, inputs, acceptedRowOrder, row, roundPrimeRelationRow]
  have hp' : projected = ECDLP.L114.combHom (AddMonoidHom.id _) kernel
      (fun i => (listAtLength
        (collectInfinityRows run row inputs).value hlen
          (finSumFinEquiv i)).1.tags) := by
    rw [hp]
    congr 1
    funext i j
    rw [listAtLength_congr _ _ hcollect hlen hmaplen (finSumFinEquiv i)]
    simp [listAtLength, inputs, acceptedRowOrder, row, roundPrimeRelationRow]
  exact collectedCertifiedPrimeRecovery_sound run row inputs H1 H2 P Q hN FB
    (by
      intro i hi returned hreturned
      exact hquery i returned hreturned)
    hlen T R nu hlayout I kernel hi hk projected hp' z hz

/-- Physical accepted matrices equal to the concrete `algSpec` matrices remove
the collection length and row-layout premises from certified recovery.  The
history must be the actual `algSpec` transcript, and every row query must still
return its checked point record. -/
theorem physicalAcceptedCollectedPrimeRecovery_sound
    {G O β : Type} [AddCommGroup G]
    {N f rows Nd m : ℕ} [NeZero N] [NeZero Nd] [Fact N.Prime]
    (V : Fin 4 → G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (Orc : List O → G → O) (dec : O → Option (Fin m → Fin f))
    (t0 : Fin m → Fin f)
    (hOrc : ∀ (h : List O) (R : G) (t : Fin m → Fin f),
      dec (Orc h R) = some t → ∑ j, FB (t j) = R)
    (nu : Int) (a : Fin Nd → Fin 4 → ZMod N)
    (history : List O)
    (hhistory : history = ECDLP.L114.trans
      (ECDLP.L114.evG V hN) Orc
      ((algSpec (N := N) (s := rows) (Nd := Nd) V hN FB Orc dec t0 hOrc).shift nu)
      [] Nd a)
    (hA : (algSpec (N := N) (s := rows) (Nd := Nd)
      V hN FB Orc dec t0 hOrc).Acc history)
    (Tphysical : Matrix (Fin f) (Fin f) Int)
    (Rphysical : Matrix (Fin rows) (Fin f) Int)
    (hphysical : Tphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).Ttop history ∧
      Rphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).Rint history)
    (run : (Fin f ⊕ Fin rows) →
      BooleanNetlist.Counted (Option (Bool × β)))
    (point : (Fin f ⊕ Fin rows) → Bool × β)
    (hrun : ∀ i, (run i).value = some (point i))
    (hquery : ∀ i returned, (run i).value = some returned →
      (returned.1 = true ↔
        (roundPrimeRelationRow Tphysical Rphysical nu
          (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
            V hN FB Orc dec t0 hOrc).pos history r)) i).residual V hN FB ≠ 0))
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (hi : MatrixCertificate.inverseCheck
      ((Tphysical - Matrix.scalar (Fin f) nu).map
        (Int.castRingHom (ZMod N))) I = true)
    (hk : MatrixCertificate.kernelCheck
      (Rphysical.map (Int.castRingHom (ZMod N))) I kernel = true)
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N))
    (hp : projected = ECDLP.L114.combHom (AddMonoidHom.id _) kernel
      (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).pos history r)))
    (z : ZMod N) (hz : PrimeHowell.fieldHowell projected = some z) :
    z.val • V 2 = V 3 := by
  let tags : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N :=
    fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
      V hN FB Orc dec t0 hOrc).pos history r)
  have hAtrans := hA
  rw [hhistory] at hAtrans
  change (algSpec (N := N) (s := rows) (Nd := Nd)
    V hN FB Orc dec t0 hOrc).Acc
      (ECDLP.L114.trans (ECDLP.L114.evG V hN)
        (algSpec (N := N) (s := rows) (Nd := Nd)
          V hN FB Orc dec t0 hOrc).Orc
        ((algSpec (N := N) (s := rows) (Nd := Nd)
          V hN FB Orc dec t0 hOrc).shift nu) [] Nd a) at hAtrans
  have hrow : ∀ i, ∑ F, ECDLP.L114.relMat Tphysical Rphysical nu i F • FB F =
      ECDLP.L114.evG V hN (tags i) := by
    intro i
    rw [hphysical.1, hphysical.2, hhistory]
    simpa only [algSpec, mkSpec, tags, hhistory] using
      (algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).row_rel nu a hAtrans i
  have hV : ![V 0, V 1, V 2, V 3] = V := by
    funext i
    fin_cases i <;> rfl
  exact orderedCollectedCertifiedPrimeRecovery_sound run point
    (V 0) (V 1) (V 2) (V 3) hN FB Tphysical Rphysical nu tags hrow hrun
    (by simpa only [tags, hV] using hquery) I kernel hi hk projected
    (by simpa only [tags] using hp) z hz

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.collectInfinityRows_all_false
#print axioms TensorBoundaryBounds.orderedCollectedCertifiedPrimeRecovery_sound
#print axioms TensorBoundaryBounds.physicalAcceptedCollectedPrimeRecovery_sound
