import MachineRuntimeL76Check
import ECDLP.L92_Orc

namespace ECDLP.L76
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

def runtimeCheckAt (m : ℕ) : Cmd :=
  .seq (.setK 330 m) runtimeCheckC

theorem runtimeCheckAt_sizeOf (m : ℕ) :
    sizeOf (runtimeCheckAt m) = sizeOf runtimeCheckC +
      sizeOf (330 : ℕ) + sizeOf m + 2 := by
  simp only [runtimeCheckAt, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec]
  ring

theorem runtimeCheckAt_run_eq (m : ℕ) (s : St) :
    Cmd.run (runtimeCheckAt m) s =
      ((Cmd.run runtimeCheckC (s.setSc 330 m)).1,
       (Cmd.run runtimeCheckC (s.setSc 330 m)).2 + 2) := by
  simp only [runtimeCheckAt, Cmd.run_seq, Cmd.run_setK]
  apply Prod.ext
  · rfl
  · omega


end ECDLP.L76

namespace ECDLP.L80
open ECDLP.L76 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

theorem runtimePowStep_rng (C T1 T2 Pn tA tB : ℕ)
    (h1 : 20 ≤ T1 ∧ T1 ≤ 62) (h2 : 20 ≤ T2 ∧ T2 ≤ 62)
    (hA : 20 ≤ tA ∧ tA ≤ 62) (hB : 20 ≤ tB ∧ tB ≤ 62) :
    Rc (powStep C T1 T2 Pn tA tB) := by
  unfold powStep
  exact Rng.seq (mulMod_rng _ _ _ _ _ _ h2 hA hB) (copyA_rng _ _ h1)

theorem runtimePowSeq_rng (C T1 T2 Pn tA tB : ℕ)
    (h1 : 20 ≤ T1 ∧ T1 ≤ 62) (h2 : 20 ≤ T2 ∧ T2 ≤ 62)
    (hA : 20 ≤ tA ∧ tA ≤ 62) (hB : 20 ≤ tB ∧ tB ≤ 62) :
    Rc (runtimePowSeq C T1 T2 Pn tA tB) := by
  unfold runtimePowSeq
  exact Rng.seq (Rng.copy (by omega)) (Rng.seq (Rng.decr (by omega))
    (Rng.loop (by omega) (runtimePowStep_rng _ _ _ _ _ _ h1 h2 hA hB)))

theorem runtimeRootC_rng (C T1 T2 Pn p tA tB : ℕ)
    (hC : 20 ≤ C ∧ C ≤ 62) (h1 : 20 ≤ T1 ∧ T1 ≤ 62)
    (h2 : 20 ≤ T2 ∧ T2 ≤ 62) (hA : 20 ≤ tA ∧ tA ≤ 62)
    (hB : 20 ≤ tB ∧ tB ≤ 62) :
    Rc (runtimeRootC C T1 T2 Pn p tA tB) := by
  unfold runtimeRootC runtimeRootBody
  exact Rng.seq (zeroA_rng _ hC)
    (Rng.seq (Rng.setK (by omega))
      (Rng.seq (Rng.setK (by omega))
        (Rng.seq (Rng.copy (by omega))
          (Rng.loop (by omega)
            (Rng.seq (Rng.wr hC)
              (Rng.seq (copyA_rng _ _ h1)
                (Rng.seq (runtimePowSeq_rng _ _ _ _ _ _ h1 h2 hA hB)
                  (Rng.seq (geC_rng _ _ _ hA)
                    (Rng.seq (Rng.ifZero Rng.skip (Rng.wr hC))
                      (Rng.decr (by omega)))))))))))

theorem runtimeSetW_rng : Rc runtimeSetW := by
  unfold runtimeSetW setW
  exact Rng.seq (Rng.seq (Rng.setK (by omega)) (repN_rng 2))
    (Rng.loop (by omega) (by
      unfold addN
      exact Rng.loop (by omega) (Rng.incr (by omega))))

theorem runtimeNlenFlag_rng (l f : ℕ) (hf : 710 ≤ f ∧ f ≤ 799) :
    Rc (runtimeNlenFlag l f) := by
  unfold runtimeNlenFlag runtimeRepAdd addL
  exact Rng.seq (Rng.setK (by omega))
    (Rng.seq (Rng.loop (by omega)
      (Rng.seq (Rng.loop (by omega) (Rng.incr (by omega)))
        (Rng.incr (by omega))))
      (Rng.ifLt (Rng.setK hf) (Rng.setK hf)))

set_option maxHeartbeats 4000000 in
theorem runtimeComputeC_rng : Rc runtimeComputeC := by
  unfold runtimeComputeC
  refine Rng.seq (oneA_rng _ (by omega)) ?_
  refine Rng.seq (powA_rng _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (copyA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (dblMod_rng _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (Rng.copy (by omega)) ?_
  refine Rng.seq (runtimeRootC_rng _ _ _ _ _ _ _ (by omega) (by omega)
    (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (addC_rng _ _ _ (by omega)) ?_
  refine Rng.seq (copyA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (constA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (copyA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (constA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (addMod_rng _ _ _ _ (by omega) (by omega)) ?_
  refine Rng.seq (geC_rng _ _ _ (by omega)) ?_
  refine Rng.seq (Rng.copy (by omega)) ?_
  refine Rng.seq (copyA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (copyA_rng _ _ (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (mulMod_rng _ _ _ _ _ _ (by omega) (by omega) (by omega)) ?_
  refine Rng.seq (addMod_rng _ _ _ _ (by omega) (by omega)) ?_
  refine Rng.seq (addMod_rng _ _ _ _ (by omega) (by omega)) ?_
  refine Rng.seq (geC_rng _ _ _ (by omega)) ?_
  refine Rng.seq (Rng.copy (by omega)) ?_
  refine Rng.seq (geC_rng _ _ _ (by omega)) ?_
  exact Rng.copy (by omega)

set_option maxHeartbeats 4000000 in
theorem runtimeCheckC_rng : Rc runtimeCheckC := by
  unfold runtimeCheckC
  refine Rng.seq runtimeSetW_rng
    (Rng.seq parseAll_rng (Rng.seq runtimeComputeC_rng ?_))
  refine Rng.seq (sizeC_rng _ _ (by omega))
    (Rng.seq (runtimeNlenFlag_rng _ _ (by omega)) ?_)
  unfold oddC andFlags
  refine Rng.seq (Rng.seq (Rng.setK (by omega)) (Rng.rd (by omega))) ?_
  exact Rng.seq (Rng.setK (by omega))
    (Rng.ifZero Rng.skip
      (Rng.ifZero Rng.skip
        (Rng.ifZero Rng.skip
          (Rng.ifZero Rng.skip
            (Rng.ifZero Rng.skip (Rng.setK (by omega)))))))

theorem runtimeCheckAt_rng (m : ℕ) :
    Rng 10 799 20 62 (runtimeCheckAt m) := by
  have hc : Rng 10 799 20 62 runtimeCheckC := by
    refine ⟨?_, ?_⟩
    · intro y hy
      have := runtimeCheckC_rng.1 y hy
      omega
    · intro a ha
      exact runtimeCheckC_rng.2 a ha
  exact Rng.seq (Rng.setK (by omega)) hc


end ECDLP.L80
