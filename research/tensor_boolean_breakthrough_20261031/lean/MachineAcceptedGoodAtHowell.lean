import MachineAcceptedCertificateExistence

/-!
# Howell existence from a good accepted prime-order lattice

For a prime-order round, `GoodAt` identifies the additive closure of the
projected kernel rows with the local relation kernel.  The true ECDLP relation
therefore belongs to that closure.  The completeness half of the executable
field Howell specification rules out a `none` result.

This removes caller-supplied Howell output from the physical accepted-row
recovery wrapper.  The `GoodAt` premise itself, actual row-query returns, and
the determinant condition remain explicit.
-/

namespace TensorBoundaryBounds

open ECDLP.L114 ECDLP.L116

/-- If the projected rows generate the prime-order relation kernel, the
executable field Howell solver returns a scalar. -/
theorem fieldHowell_exists_of_good_span
    {G : Type} [AddCommGroup G]
    {N rows : ℕ} [NeZero N] [Fact N.Prime]
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0)
    (d : Int) (hQ : Q = d • P)
    (μ : Fin rows → Fin 4 → ZMod N)
    (hgood : AddSubgroup.closure (Set.range μ) =
      (ECDLP.L114.evL ![H1, H2, P, Q] hN (Nat.mul_one N)).ker) :
    ∃ z : ZMod N, PrimeHowell.fieldHowell μ = some z := by
  cases hfield : PrimeHowell.fieldHowell μ with
  | none =>
      have htrue := ECDLP.L114.true_relation_mem H1 H2 P Q hN
        (Nat.mul_one N) d hQ
      have hspan : PrimeHowell.target (d : ZMod N) ∈
          Submodule.span (ZMod N) (Set.range μ) := by
        change PrimeHowell.target (d : ZMod N) ∈
          (Submodule.span (ZMod N) (Set.range μ)).toAddSubgroup
        rw [← PrimeHowell.addClosure_eq_span]
        rw [hgood]
        simpa [PrimeHowell.target] using htrue
      exact False.elim ((PrimeHowell.fieldHowell_spec μ).2 hfield
        ⟨(d : ZMod N), hspan⟩)
  | some z =>
      exact ⟨z, rfl⟩

/-- Physical accepted-row recovery with projected Howell success constructed
from the singleton prime-order `GoodAt` premise and the true ECDLP relation. -/
theorem physicalAcceptedCollectedPrimeRecovery_of_good
    {G O β : Type} [AddCommGroup G]
    {N f rows Nd m : ℕ} [NeZero N] [NeZero Nd] [Fact N.Prime]
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (Orc : List O → G → O) (dec : O → Option (Fin m → Fin f))
    (t0 : Fin m → Fin f)
    (hOrc : ∀ (h : List O) (R : G) (t : Fin m → Fin f),
      dec (Orc h R) = some t → ∑ j, FB (t j) = R)
    (nu : Int) (a : Fin Nd → Fin 4 → ZMod N)
    (history : List O)
    (hhistory : history = ECDLP.L114.trans
      (ECDLP.L114.evG ![H1, H2, P, Q] hN) Orc
      ((algSpec (N := N) (s := rows) (Nd := Nd)
        ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).shift nu)
      [] Nd a)
    (hA : (algSpec (N := N) (s := rows) (Nd := Nd)
      ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).Acc history)
    (Tphysical : Matrix (Fin f) (Fin f) Int)
    (Rphysical : Matrix (Fin rows) (Fin f) Int)
    (hphysical : Tphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).Ttop history ∧
      Rphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).Rint history)
    (run : (Fin f ⊕ Fin rows) →
      BooleanNetlist.Counted (Option (Bool × β)))
    (point : (Fin f ⊕ Fin rows) → Bool × β)
    (hrun : ∀ i, (run i).value = some (point i))
    (hquery : ∀ i returned, (run i).value = some returned →
      (returned.1 = true ↔
        (roundPrimeRelationRow Tphysical Rphysical nu
          (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
            ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).pos history r)) i).residual
          ![H1, H2, P, Q] hN FB ≠ 0))
    (hdet : ¬ (N : Int) ∣
      (Tphysical - Matrix.scalar (Fin f) nu).det)
    (d : Int) (hQ : Q = d • P)
    (hGood :
      let q : Fin 1 → ℕ := fun _ => N
      let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
        intro i
        fin_cases i
        simp [q, ECDLP.L114.cofac]
      ECDLP.L114.GoodAt H1 H2 P Q hN
        (algSpec (N := N) (s := rows) (Nd := Nd)
          ![H1, H2, P, Q] hN FB Orc dec t0 hOrc)
        q 0 (hqM 0) nu a) :
    ∃ z : ZMod N,
      PrimeHowell.fieldHowell
        (ECDLP.L114.combHom (AddMonoidHom.id _)
          (ECDLP.L114.kerMat N Tphysical Rphysical nu)
          (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
            ![H1, H2, P, Q] hN FB Orc dec t0 hOrc).pos history r))) = some z ∧
      z.val • P = Q := by
  let R := algSpec (N := N) (s := rows) (Nd := Nd)
    ![H1, H2, P, Q] hN FB Orc dec t0 hOrc
  let q : Fin 1 → ℕ := fun _ => N
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let tags : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N :=
    fun r => a (R.pos history r)
  let projected : Matrix (Fin rows) (Fin 4) (ZMod N) :=
    ECDLP.L114.combHom (AddMonoidHom.id _)
      (ECDLP.L114.kerMat N Tphysical Rphysical nu) tags
  have hROrc : R.Orc = Orc := by rfl
  have hgoodSpan : AddSubgroup.closure (Set.range projected) =
      (ECDLP.L114.evL ![H1, H2, P, Q] hN (Nat.mul_one N)).ker := by
    dsimp only at hGood
    convert hGood using 1
    simp [ECDLP.L114.GoodAt, R, projected, tags, hhistory, hROrc,
      hphysical.1, hphysical.2, ECDLP.L114.combHom, ECDLP.L114.rho,
      ZMod.castHom_self, AddMonoidHom.compLeft]
    rfl
  obtain ⟨z, hz⟩ := fieldHowell_exists_of_good_span
    H1 H2 P Q hN d hQ projected hgoodSpan
  refine ⟨z, ?_, ?_⟩
  · simpa only [projected, tags, R] using hz
  exact physicalAcceptedCollectedPrimeRecovery_of_det_not_dvd
    ![H1, H2, P, Q] hN FB Orc dec t0 hOrc nu a history hhistory hA
    Tphysical Rphysical hphysical run point hrun hquery hdet z (by
      simpa only [projected, tags, R] using hz)

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.fieldHowell_exists_of_good_span
#print axioms TensorBoundaryBounds.physicalAcceptedCollectedPrimeRecovery_of_good
