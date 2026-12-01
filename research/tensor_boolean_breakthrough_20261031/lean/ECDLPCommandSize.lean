import ECDLP.L92_Orc
import ECDLP.L78_Len

/-! Syntax resources of existing ECDLP commands. SizeOf counts syntax fields;
these laws do not count construction or execution time. -/

open Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Copied.PLib.Cmd
/-! Register-shift resources, consumed below by the existing oracle. -/
theorem kmax_shift (S : Nat) (c : Cmd) : (c.shift S).kmax = c.kmax := by
  induction c <;> simp_all [Cmd.shift, Cmd.kmax]
theorem nvars_shift (S : Nat) (c : Cmd) : (c.shift S).nvars ≤ S + c.nvars := by
  induction c <;> simp_all [Cmd.shift, Cmd.nvars] <;> omega
theorem narrs_shift (S : Nat) (c : Cmd) : (c.shift S).narrs ≤ S + c.narrs := by
  induction c <;> simp_all [Cmd.shift, Cmd.narrs] <;> omega
theorem sizeOf_shift (S : Nat) (c : Cmd) :
    sizeOf (c.shift S) ≤ (3 * S + 1) * sizeOf c := by
  induction c <;> simp_all [Cmd.shift] <;> nlinarith
end Factoring.Aux.Copied.PLib.Cmd
-- First consumer: existing oracle wrapper, with no concrete engine unfolding.
theorem ECDLP.L92.oraC1_kmax (m S : Nat) (eng : Cmd) :
    (ECDLP.L92.oraC1 m S eng).kmax =
      max (ECDLP.L76.checkC m).kmax (max (ECDLP.L92.frameW' S).kmax eng.kmax) := by
  simp [ECDLP.L92.oraC1, Cmd.kmax, Cmd.kmax_shift]

theorem ECDLP.L92.oraC1_sizeOf_le (m S : Nat) (eng : Cmd) :
    sizeOf (ECDLP.L92.oraC1 m S eng) ≤
      sizeOf (ECDLP.L76.checkC m) + sizeOf (ECDLP.L92.frameW' S) +
        (3 * S + 1) * sizeOf eng + S + 10 := by
  have h := Cmd.sizeOf_shift S eng
  simp [ECDLP.L92.oraC1]
  omega

open Factoring.Aux.Copied.PLib
namespace ECDLP.L61
/-! Exact size of the existing driver and its arity recurrence. -/
theorem boundCmd_sizeOf (m : Nat) : sizeOf (boundCmd m) = 29 * m + 21 := by
  induction m with
  | zero => simp [boundCmd]
  | succ m ih => simp [boundCmd, addL, ih]; omega

theorem drvZ_sizeOf (m : Nat) (c : Cmd) :
    sizeOf (drvZ m c) + 3 =
      3 * sizeOf c + 29 * m + sizeOf (drvZ 0 .skip) := by
  simp [drvZ, roundBody, innerBody, boundCmd_sizeOf]
  omega
end ECDLP.L61

open Factoring.Aux.Copied.PLib
namespace ECDLP.L76
/-! Existing setup recurrences, followed by their actual root/check consumers. -/
theorem repN_sizeOf (k : Nat) : sizeOf (repN k) = 1500 * k + 1 := by
  induction k with
  | zero => simp [repN]
  | succ k ih => simp [repN, addN, ih]; omega

theorem repAdd_sizeOf (l k : Nat) :
    sizeOf (repAdd l k) = (l + 2361) * k + 1 := by
  induction k with
  | zero => simp [repAdd]
  | succ k ih => simp [repAdd, addL, ih]; ring

theorem powSeq_sizeOf (C T1 T2 Pn tA tB k : Nat) :
    sizeOf (powSeq C T1 T2 Pn tA tB k) =
      (sizeOf (powStep C T1 T2 Pn tA tB) + 1) * k + 1 := by
  induction k with
  | zero => simp [powSeq]
  | succ k ih => simp [powSeq, ih]; ring

theorem rootBody_sizeOf (m C T1 T2 Pn p tA tB : Nat) :
    sizeOf (rootBody m C T1 T2 Pn p tA tB) =
      sizeOf (rootBody 0 C T1 T2 Pn p tA tB) +
        (sizeOf (powStep C T1 T2 Pn tA tB) + 1) * (m - 1) := by
  simp only [rootBody, Cmd.seq.sizeOf_spec, powSeq_sizeOf,
    Nat.zero_sub, Nat.mul_zero]
  omega

theorem rootC_sizeOf (m C T1 T2 Pn p tA tB : Nat) :
    sizeOf (rootC m C T1 T2 Pn p tA tB) =
      sizeOf (rootC 0 C T1 T2 Pn p tA tB) +
        (sizeOf (powStep C T1 T2 Pn tA tB) + 1) * (m - 1) := by
  simp only [rootC, Cmd.seq.sizeOf_spec, Cmd.loop.sizeOf_spec]
  rw [rootBody_sizeOf m]
  omega

theorem computeC_sizeOf (m : Nat) :
    sizeOf (computeC m) = sizeOf (computeC 0) +
      (sizeOf (powStep 47 48 49 41 45 46) + 1) * (m - 1) := by
  simp only [computeC, Cmd.seq.sizeOf_spec]
  rw [rootC_sizeOf m]
  omega

theorem checkC_sizeOf (m : Nat) :
    sizeOf (checkC m) = sizeOf (checkC 0) + 4643 * m +
      (sizeOf (powStep 47 48 49 41 45 46) + 1) * (m - 1) := by
  simp [checkC, setW, nlenFlag, repN_sizeOf, repAdd_sizeOf]
  rw [computeC_sizeOf m]
  omega
end ECDLP.L76

namespace ECDLP.L78
open Factoring.Aux.Copied.PLib
/-! The length guard uses distinct setup commands from L76. -/
theorem addN_sizeOf (k : Nat) :
    sizeOf (addN k) = (sizeOf (addTo 710 0 950) + 1) * k + 1 := by
  induction k with
  | zero => simp [addN]
  | succ k ih => simp [addN, ih]; ring

theorem decrM_sizeOf (m : Nat) : sizeOf (decrM m) = 955 * m + 1 := by
  induction m with
  | zero => simp [decrM]
  | succ m ih => simp [decrM, ih]; omega

theorem lenCmd_sizeOf (m : Nat) :
    sizeOf (lenCmd m) = sizeOf (lenCmd 0) +
      (sizeOf (addTo 710 0 950) + 956) * m +
      (sizeOf (ECDLP.L76.powStep 47 48 49 41 45 46) + 1) * (m - 1) := by
  simp [lenCmd, setW, finC, addN_sizeOf, decrM_sizeOf]
  rw [ECDLP.L76.computeC_sizeOf m]
  ring
end ECDLP.L78

