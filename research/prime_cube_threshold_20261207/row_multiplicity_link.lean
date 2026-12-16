import ECDLPv2.L114_Rel

/-! Check the published multiplicity definition and an abstract sum obstruction. -/
open Finset

theorem published_multRow_sum {m f : ℕ} (t : Fin m → Fin f) :
    ∑ j, ECDLP.L114.multRow t j = (m : ℤ) := by
  simpa using (ECDLP.L114.row_of_decomp (fun _ : Fin f => (1 : ℤ)) t)

theorem published_rows_inconsistent {m f q : ℕ}
    (rows : Fin f → Fin m → Fin f) (ordinary : Fin m → Fin f)
    (hm : (m : ZMod q) ≠ 0) :
    ¬ ∃ x : Fin f → ZMod q, ∀ j,
      (∑ i, x i * (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
          if i = j then (m : ZMod q) else 0)) =
        -((ECDLP.L114.multRow ordinary j : ℤ) : ZMod q) := by
  intro ⟨x, hx⟩
  have hT : ∀ i, (∑ j, ((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q)) = m := by
    intro i
    have h := congrArg (fun n : ℤ => (n : ZMod q)) (published_multRow_sum (rows i))
    simpa using h
  have hr : (∑ j, ((ECDLP.L114.multRow ordinary j : ℤ) : ZMod q)) = m := by
    have h := congrArg (fun n : ℤ => (n : ZMod q)) (published_multRow_sum ordinary)
    simpa using h
  have hrows : ∀ i, (∑ j, (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
      if i = j then (m : ZMod q) else 0)) = 0 := by
    intro i
    simp [Finset.sum_sub_distrib, hT]
  have hz : (∑ j, ∑ i, x i * (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
      if i = j then (m : ZMod q) else 0)) = 0 := by
    calc
      (∑ j, ∑ i, x i * (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
          if i = j then (m : ZMod q) else 0)) =
        ∑ i, ∑ j, x i * (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
          if i = j then (m : ZMod q) else 0) := Finset.sum_comm
      _ = ∑ i, x i * (∑ j, (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
          if i = j then (m : ZMod q) else 0)) := by simp only [Finset.mul_sum]
      _ = 0 := by simp [hrows]
  have hn : (∑ j, ∑ i, x i * (((ECDLP.L114.multRow (rows i) j : ℤ) : ZMod q) -
      if i = j then (m : ZMod q) else 0)) = -m := by simp [hx, hr]
  exact hm (neg_eq_zero.mp (hn.symm.trans hz))

#print axioms published_multRow_sum
#print axioms published_rows_inconsistent
