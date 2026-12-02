import ECDLPNetworkRemainderResources
import ECDLPCommandSize
import PrefixCommandCost
/-! Syntax-size bounds for the original compiler and concrete engine.
These bounds count numeric syntax fields, not construction or execution time. -/

open Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Ex
/-- A common register envelope for every recursive compiler call. -/
theorem comp_sizeOf_budget (e : Ex) (d t B : Nat)
    (hd : d ≤ B) (ht : t + 9*sizeOf e ≤ B) :
    sizeOf (comp e d t) ≤ 1000 * sizeOf e * (B+1) := by
  induction e generalizing d t with
  | lit k =>
    simp only [Ex.lit.sizeOf_spec, sizeOf_nat] at ht ⊢
    simp only [comp, Cmd.setK.sizeOf_spec, sizeOf_nat]
    nlinarith
  | var x =>
    simp only [Ex.var.sizeOf_spec, sizeOf_nat] at ht ⊢
    simp only [comp, Cmd.copy.sizeOf_spec, sizeOf_nat]
    nlinarith
  | rd a i ih =>
    simp only [Ex.rd.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ih (t) (t+1) (by omega) (by omega)
    simp only [comp, Cmd.seq.sizeOf_spec, Cmd.rd.sizeOf_spec, sizeOf_nat]
    nlinarith
  | add e f ihe ihf =>
    simp only [Ex.add.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    simp only [comp, addTo, Cmd.seqs,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | sub e f ihe ihf =>
    simp only [Ex.sub.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    simp only [comp, subFrom, Cmd.seqs,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.decr.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | mul e f ihe ihf =>
    simp only [Ex.mul.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    simp only [comp, mulCmd, addTo, Cmd.seqs,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | div e f ihe ihf =>
    simp only [Ex.div.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    simp only [comp, dmCmd, Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.ifLt.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | mod e f ihe ihf =>
    simp only [Ex.mod.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    simp only [comp, dmCmd, Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.ifLt.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | ifLt e f u v ihe ihf ihu ihv =>
    simp only [Ex.ifLt.sizeOf_spec] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihf (t+1) (t+2) (by omega) (by omega)
    have h2 := ihu (d) (t+2) (by omega) (by omega)
    have h3 := ihv (d) (t+2) (by omega) (by omega)
    simp only [comp, Cmd.seq.sizeOf_spec, Cmd.ifLt.sizeOf_spec, sizeOf_nat]
    nlinarith
  | lett x e b ihe ihb =>
    simp only [Ex.lett.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ihe (t) (t+1) (by omega) (by omega)
    have h1 := ihb (t+2) (t+3) (by omega) (by omega)
    simp only [comp, Cmd.seq.sizeOf_spec, Cmd.copy.sizeOf_spec, sizeOf_nat]
    nlinarith
  | sum x n m b ihn ihm ihb =>
    simp only [Ex.sum.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ihn (t) (t+1) (by omega) (by omega)
    have h1 := ihm (t+1) (t+2) (by omega) (by omega)
    have h2 := ihb (t+5) (t+6) (by omega) (by omega)
    simp only [comp, dmCmd, modIn, addTo, Cmd.seqs,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.ifLt.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | prod x n m b ihn ihm ihb =>
    simp only [Ex.prod.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ihn (t) (t+1) (by omega) (by omega)
    have h1 := ihm (t+1) (t+2) (by omega) (by omega)
    have h2 := ihb (t+5) (t+6) (by omega) (by omega)
    simp only [comp, dmCmd, mulCmd, modIn, addTo, Cmd.seqs,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.ifLt.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
  | blk T e ihe =>
    simp only [Ex.blk.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ihe (d) (max t T) (by omega) (by omega)
    simp only [comp]
    nlinarith
  | iter x y n i b ihn ihi ihb =>
    simp only [Ex.iter.sizeOf_spec, sizeOf_nat] at ht ⊢
    have h0 := ihn (t) (t+1) (by omega) (by omega)
    have h1 := ihi (t+1) (t+2) (by omega) (by omega)
    have h2 := ihb (t+1) (t+5) (by omega) (by omega)
    simp only [comp, Cmd.seq.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.loop.sizeOf_spec, sizeOf_nat]
    nlinarith
theorem comp_sizeOf_le (e : Ex) (d t : Nat) :
    sizeOf (comp e d t) ≤ 1000 * sizeOf e * (max d t + 9*sizeOf e + 1) := by
  exact comp_sizeOf_budget e d t (max d t + 9*sizeOf e) (by omega) (by omega)
end Factoring.Aux.Ex
open Factoring.Aux
namespace ECDLP.L96
theorem Ereal2Code_sz_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp ((Ereal2Code r).sz) d t) ≤ 1000 * (sizeOf ((Ereal2Code 0).sz) + 3426*r) * (max d t + 9*(sizeOf ((Ereal2Code 0).sz) + 3426*r) + 1) := by
  simpa only [Ereal2Code_sz_sizeOf r] using Ex.comp_sizeOf_le ((Ereal2Code r).sz) d t
theorem Ereal2Code_c_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp ((Ereal2Code r).c) d t) ≤ 1000 * (sizeOf ((Ereal2Code 0).c) + 5020*r) * (max d t + 9*(sizeOf ((Ereal2Code 0).c) + 5020*r) + 1) := by
  simpa only [Ereal2Code_c_sizeOf r] using Ex.comp_sizeOf_le ((Ereal2Code r).c) d t
theorem Ereal2Code_W_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp ((Ereal2Code r).W) d t) ≤ 1000 * (sizeOf ((Ereal2Code 0).W) + 9857*r) * (max d t + 9*(sizeOf ((Ereal2Code 0).W) + 9857*r) + 1) := by
  simpa only [Ereal2Code_W_sizeOf r] using Ex.comp_sizeOf_le ((Ereal2Code r).W) d t
theorem Ereal2Code_l_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp ((Ereal2Code r).l) d t) ≤ 1000 * (sizeOf ((Ereal2Code 0).l) + 48646*r) * (max d t + 9*(sizeOf ((Ereal2Code 0).l) + 48646*r) + 1) := by
  simpa only [Ereal2Code_l_sizeOf r] using Ex.comp_sizeOf_le ((Ereal2Code r).l) d t
theorem Ereal2Code_r_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp ((Ereal2Code r).r) d t) ≤ 1000 * (sizeOf ((Ereal2Code 0).r) + 48646*r) * (max d t + 9*(sizeOf ((Ereal2Code 0).r) + 48646*r) + 1) := by
  simpa only [Ereal2Code_r_sizeOf r] using Ex.comp_sizeOf_le ((Ereal2Code r).r) d t
theorem gEreal2Code_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp (gEreal2Code r) d t) ≤ 1000 * (sizeOf (gEreal2Code 0) + 226*r) * (max d t + 9*(sizeOf (gEreal2Code 0) + 226*r) + 1) := by
  simpa only [gEreal2Code_sizeOf r] using Ex.comp_sizeOf_le (gEreal2Code r) d t
theorem btReal2Code_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp (btReal2Code r) d t) ≤ 1000 * (sizeOf (btReal2Code 0) + 2046*r) * (max d t + 9*(sizeOf (btReal2Code 0) + 2046*r) + 1) := by
  simpa only [btReal2Code_sizeOf r] using Ex.comp_sizeOf_le (btReal2Code r) d t
end ECDLP.L96
namespace ECDLP.L72
theorem edgeL0v_comp_sizeOf (r d t : Nat) :
    sizeOf (Ex.comp (edgeL0v r) d t) ≤
      1000 * (sizeOf (edgeL0v 0) + 3110196*r) *
        (max d t + 9*(sizeOf (edgeL0v 0) + 3110196*r) + 1) := by
  simpa only [edgeL0v_sizeOf r] using Ex.comp_sizeOf_le (edgeL0v r) d t
end ECDLP.L72

namespace Factoring.Aux
open Ex Copied.PLib
theorem fillE_sizeOf (f : Ex) (vi vK vγ vΘ : Nat) :
    sizeOf (fillE f vi vK vγ vΘ) = sizeOf f + 2*vi + 2*vK + vγ + vΘ + 8 := by
  simp only [fillE, Ex.lett.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.div.sizeOf_spec,
    Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem fillC_sizeOf (f : Ex) (vn vi vK vγ vΘ vpar : Nat) :
    sizeOf (fillC f vn vi vK vγ vΘ vpar) =
      sizeOf (cset (fillE f vi vK vγ vΘ) 990) +
      sizeOf (cset (cellE vi vpar) 991) + vn + vi + 1988 := by
  simp only [fillC, Cmd.loop.sizeOf_spec, Cmd.seq.sizeOf_spec,
    Cmd.wr.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux
namespace ECDLP.L85A
open Factoring.Aux Factoring.Aux.Copied.PLib
theorem uniC_UP'_sizeOf_balance (L S T : Ex) :
    sizeOf (uniC (UP' L S T)) + sizeOf (cset (.lit 0) 12) +
      sizeOf (cset (.lit 0) 15) + sizeOf (fillC (.lit 0) 321 311 316 82 83 320) =
    sizeOf (uniC (UP' (.lit 0) (.lit 0) (.lit 0))) +
      sizeOf (cset L 12) + sizeOf (cset S 15) + sizeOf (fillC T 321 311 316 82 83 320) := by
  simp only [uniC, Uni.setup, Uni.modBody, Uni.countM,
    UP'_pathBody, UP'_dmLoop, UP'_sweepBody, UP'_tset]
  simp only [UP', Cmd.seq.sizeOf_spec, Cmd.loop.sizeOf_spec, Cmd.ifLt.sizeOf_spec,
    Cmd.skip.sizeOf_spec, Cmd.copy.sizeOf_spec, Cmd.setK.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L85A
namespace ECDLP.L84
open Factoring.Aux Factoring.Aux.Copied.PLib
theorem engCmd_compiled_parts_sizeOf_le (r : Nat) (E : NEx) (gE btE : Ex) :
    sizeOf (engCmd r E gE btE) ≤
      sizeOf (uniC (ECDLP.L85A.UP' (.lit 0) (.lit 0) (.lit 0))) +
      sizeOf (cset (ECDLP.L72.edgeL0v r) 12) +
      sizeOf (cset (ECDLP.L72.searchMv E gE btE) 15) +
      sizeOf (fillC (ECDLP.L72.tabMv E gE btE) 321 311 316 82 83 320) := by
  have h := ECDLP.L85A.uniC_UP'_sizeOf_balance
    (ECDLP.L72.edgeL0v r) (ECDLP.L72.searchMv E gE btE) (ECDLP.L72.tabMv E gE btE)
  unfold engCmd
  omega

theorem engCmd_sizeOf_le (r : Nat) (E : NEx) (gE btE : Ex) :
    let L := sizeOf (ECDLP.L72.edgeL0v r)
    let S := sizeOf (ECDLP.L72.searchMv E gE btE)
    let T := sizeOf (ECDLP.L72.tabMv E gE btE) + 1427
    sizeOf (engCmd r E gE btE) ≤
      sizeOf (uniC (ECDLP.L85A.UP' (.lit 0) (.lit 0) (.lit 0))) +
      1000*L*(1001+9*L) + 1000*S*(1001+9*S) + 1000*T*(1001+9*T) +
      sizeOf (cset (cellE 311 320) 991) + 2620 := by
  dsimp only
  have h := engCmd_compiled_parts_sizeOf_le r E gE btE
  have hL := Ex.comp_sizeOf_le (ECDLP.L72.edgeL0v r) 12 1000
  have hS := Ex.comp_sizeOf_le (ECDLP.L72.searchMv E gE btE) 15 1000
  have hT := Ex.comp_sizeOf_le (fillE (ECDLP.L72.tabMv E gE btE) 311 316 82 83) 990 1000
  simp only [fillC_sizeOf, cset] at h ⊢
  simp only [fillE_sizeOf] at hT
  norm_num only [Nat.max_def, ite_true] at hL hS hT
  nlinarith
end ECDLP.L84

open Factoring.Aux
namespace Factoring.Aux.CoarsenEx
theorem sgE_sizeOf (P : CP) (grp : Nat) :
    sizeOf (sgE P grp) = 2 * sizeOf P.χE + sizeOf P.E.sz + 2 * grp + 8 := by
  simp only [sgE, Ex.ifEq, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.ifLt.sizeOf_spec, sizeOf_nat]
  omega
theorem ppE_sizeOf (P : CP) (grp : Nat) :
    sizeOf (ppE P grp) = 2 * P.u + 2 * sizeOf P.χE + sizeOf P.E.sz + 2 * grp + 11 := by
  simp only [ppE, sgE_sizeOf, Ex.nprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem digE_sizeOf (P : CP) (grp : Nat) :
    sizeOf (digE P grp) = 2 * P.u + P.w + 4 * sizeOf P.χE + 2 * sizeOf P.E.sz + 4 * grp + 24 := by
  simp only [digE, sgE_sizeOf, ppE_sizeOf, Ex.var.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, sizeOf_nat]
  omega
theorem digB_sizeOf (P : CP) (grp : Nat) :
    sizeOf (digB P grp) = 4 * P.u + P.w + 4 * sizeOf P.χE + 2 * sizeOf P.E.sz + 4 * grp + 27 := by
  simp only [digB, digE_sizeOf, Ex.var.sizeOf_spec, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
theorem chiB_sizeOf (P : CP)  :
    sizeOf (chiB P) = 2 * P.u + sizeOf P.χE + 3 := by
  simp only [chiB, Ex.var.sizeOf_spec, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
theorem crossE_sizeOf (P : CP) (g1 g2 : Nat) :
    sizeOf (crossE P g1 g2) = 20 * P.u + 20 * sizeOf P.χE + 10 * g1 + 10 * g2 + 96 := by
  simp only [crossE, chiB_sizeOf, Ex.ifEq, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.ifLt.sizeOf_spec, sizeOf_nat]
  omega
theorem usedE_sizeOf (P : CP)  :
    sizeOf (usedE P) = 22 * P.u + 20 * P.w + 20 * sizeOf P.χE + 111 := by
  simp only [usedE, crossE_sizeOf, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.ifLt.sizeOf_spec, sizeOf_nat]
  omega
theorem atPair_sizeOf (P : CP) (kv : Nat) (body : Ex) :
    sizeOf (atPair P kv body) = 2 * P.u + 3 * sizeOf P.gE + 2 * kv + sizeOf body + 8 := by
  simp only [atPair, Ex.var.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
theorem offE_sizeOf (P : CP)  :
    sizeOf (offE P) = 46 * P.u + 44 * P.w + 3 * sizeOf P.gE + 40 * sizeOf P.χE + sizeOf P.E.c + 260 := by
  simp only [offE, usedE_sizeOf, atPair_sizeOf, Ex.ifEq, Ex.nsum, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.sum.sizeOf_spec, sizeOf_nat]
  omega
theorem sz_sizeOf (P : CP)  :
    sizeOf (sz P) = P.u + 2 * P.w + sizeOf P.gE + 2 * sizeOf P.χE + sizeOf P.E.sz + 10 := by
  simp only [sz, sgE_sizeOf, Ex.nprod, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem W_sizeOf (P : CP)  :
    sizeOf (W P) = 21 * P.u + 22 * P.w + 6 * P.vm + 3 * sizeOf P.gE + 18 * sizeOf P.χE + 6 * sizeOf P.E.sz + sizeOf P.E.W + sizeOf P.E.c + sizeOf P.E.l + sizeOf P.E.r + 149 := by
  simp only [W, digE_sizeOf, digB_sizeOf, chiB_sizeOf, Ex.ifEq, Ex.pow2, Ex.zmul, Ex.zsum, Ex.zprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem c_sizeOf (P : CP)  :
    sizeOf (c P) = 46 * P.u + 43 * P.w + 5 * sizeOf P.gE + 40 * sizeOf P.χE + sizeOf P.E.c + 253 := by
  simp only [c, usedE_sizeOf, atPair_sizeOf, Ex.ifEq, Ex.nsum, Ex.lit.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.sum.sizeOf_spec, sizeOf_nat]
  omega
theorem l_sizeOf (P : CP)  :
    sizeOf (l P) = 114 * P.u + 110 * P.w + P.vm + 8 * sizeOf P.gE + 98 * sizeOf P.χE + 6 * sizeOf P.E.sz + sizeOf P.E.c + sizeOf P.E.l + 2 * sizeOf P.E.r + 650 := by
  simp only [l, digE_sizeOf, digB_sizeOf, chiB_sizeOf, usedE_sizeOf, atPair_sizeOf, offE_sizeOf, Ex.ifEq, Ex.pow2, Ex.zprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem r_sizeOf (P : CP)  :
    sizeOf (r P) = 108 * P.u + 110 * P.w + P.vm + 8 * sizeOf P.gE + 98 * sizeOf P.χE + 6 * sizeOf P.E.sz + sizeOf P.E.c + 2 * sizeOf P.E.l + sizeOf P.E.r + 659 := by
  simp only [r, digE_sizeOf, digB_sizeOf, chiB_sizeOf, usedE_sizeOf, atPair_sizeOf, offE_sizeOf, Ex.ifEq, Ex.pow2, Ex.zprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux.CoarsenEx
namespace Factoring.Aux.CliqueEx
theorem blkQ_sizeOf (P : KP) (j : Nat) :
    sizeOf (blkQ P j) = 2 * P.w + sizeOf P.LE + j + 12 := by
  simp only [blkQ, Ex.pow2, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem unitE_sizeOf (P : KP) :
    sizeOf (unitE P) = 2 * P.u + 4 * P.w + 2 * sizeOf P.LE + 4 * sizeOf P.E.c + 50 := by
  simp only [unitE, Ex.ifEq, Ex.pow2, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem padL_sizeOf (P : KP) :
    sizeOf (padL P) = 4 * P.u + 6 * P.w + P.vm + 4 * sizeOf P.LE + 5 * sizeOf P.E.c + sizeOf P.E.l + 75 := by
  simp only [padL, blkQ_sizeOf, unitE_sizeOf, Ex.zmul, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
theorem padR_sizeOf (P : KP) :
    sizeOf (padR P) = 4 * P.u + 6 * P.w + P.vm + 4 * sizeOf P.LE + 5 * sizeOf P.E.c + sizeOf P.E.r + 74 := by
  simp only [padR, blkQ_sizeOf, unitE_sizeOf, Ex.zmul, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
theorem tab_sizeOf (P : KP) :
    sizeOf (tab P) = 17 * P.u + 16 * P.w + 7 * P.vm + 2 * sizeOf P.kE + 8 * sizeOf P.LE + sizeOf P.E.sz + sizeOf P.E.W + 10 * sizeOf P.E.c + sizeOf P.E.l + sizeOf P.E.r + 182 := by
  simp only [tab, padL_sizeOf, padR_sizeOf, Ex.zmul, Ex.zsum, Ex.zprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux.CliqueEx
namespace Factoring.Aux.GroupV
theorem chiE_sizeOf (S : GSv) :
    sizeOf (chiE S) = 2 * S.u + S.vχ + 2 * S.vK + 53 := by
  simp only [chiE, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem okE_sizeOf (S : GSv) :
    sizeOf (okE S) = 181 * S.u + 42 * S.vχ + S.vL + 88 * S.vK + 6 * S.vg + S.v2g + sizeOf S.E.c + 4851 := by
  simp only [okE, CoarsenEx.c_sizeOf, Pc, chiE_sizeOf, Ex.ifEq, Ex.nsum, Ex.nprod, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem searchE_sizeOf (S : GSv) (vx vs : Nat) :
    sizeOf (searchE S vx vs) = 362 * S.u + 85 * S.vχ + 2 * S.vL + 176 * S.vK + 12 * S.vg + 2 * S.v2g + 4 * S.vKg + 2 * sizeOf S.E.c + 3 * vx + 7 * vs + 9724 := by
  simp only [searchE, okE_sizeOf, Ex.ifEq, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.iter.sizeOf_spec, sizeOf_nat]
  omega
theorem tab_sizeOf (S : GSv) :
    sizeOf (tab S) = 2643 * S.u + 15 * S.vm + 616 * S.vχ + 8 * S.vL + 1234 * S.vK + 70 * S.vg + 19 * sizeOf S.E.sz + sizeOf S.E.W + 13 * sizeOf S.E.c + 4 * sizeOf S.E.l + 4 * sizeOf S.E.r + 69590 := by
  simp only [tab, CliqueEx.tab_sizeOf, Pk, CoarsenEx.nex, CoarsenEx.sz_sizeOf, CoarsenEx.W_sizeOf, CoarsenEx.c_sizeOf, CoarsenEx.l_sizeOf, CoarsenEx.r_sizeOf, Pc, chiE_sizeOf, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux.GroupV
namespace ECDLP.L72
theorem clusM_sizeOf (gx gE btE : Ex) :
    sizeOf (clusM gx gE btE) = 4 * sizeOf gx + 2 * sizeOf gE + 4 * sizeOf btE + 333 := by
  simp only [clusM, accM, totM, Ex.nsum, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, sizeOf_nat]
  omega
theorem searchMv_sizeOf (E : NEx) (gE btE : Ex) :
    sizeOf (searchMv E gE btE) = 2 * sizeOf E.c + 170 * sizeOf gE + 320 * sizeOf btE + 54670 := by
  simp only [searchMv, GroupV.searchE_sizeOf, gsMv, CoarsenEx.nex, CoarsenEx.c_sizeOf, cpMv, clusM_sizeOf, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem tabMv_sizeOf (E : NEx) (gE btE : Ex) :
    sizeOf (tabMv E gE btE) = 73 * sizeOf E.sz + sizeOf E.W + 22 * sizeOf E.c + 13 * sizeOf E.l + 13 * sizeOf E.r + 2871 * sizeOf gE + 5440 * sizeOf btE + 717738 := by
  simp only [tabMv, GroupV.tab_sizeOf, gsMv, CoarsenEx.nex, CoarsenEx.sz_sizeOf, CoarsenEx.W_sizeOf, CoarsenEx.c_sizeOf, CoarsenEx.l_sizeOf, CoarsenEx.r_sizeOf, cpMv, clusM_sizeOf, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L72
namespace ECDLP.L96
theorem searchMv_real2Code_sizeOf (r : Nat) :
    sizeOf (ECDLP.L72.searchMv (Ereal2Code r) (gEreal2Code r) (btReal2Code r)) =
      sizeOf (ECDLP.L72.searchMv (Ereal2Code 0) (gEreal2Code 0) (btReal2Code 0)) + 703180*r := by
  simp only [ECDLP.L72.searchMv_sizeOf, Ereal2Code_c_sizeOf r, gEreal2Code_sizeOf r, btReal2Code_sizeOf r]
  omega
theorem tabMv_real2Code_sizeOf (r : Nat) :
    sizeOf (ECDLP.L72.tabMv (Ereal2Code r) (gEreal2Code r) (btReal2Code r)) =
      sizeOf (ECDLP.L72.tabMv (Ereal2Code 0) (gEreal2Code 0) (btReal2Code 0)) + 13414277*r := by
  simp only [ECDLP.L72.tabMv_sizeOf, Ereal2Code_sz_sizeOf r, Ereal2Code_W_sizeOf r,
    Ereal2Code_c_sizeOf r, Ereal2Code_l_sizeOf r, Ereal2Code_r_sizeOf r,
    gEreal2Code_sizeOf r, btReal2Code_sizeOf r]
  omega
end ECDLP.L96

namespace ECDLP.L96
open Factoring.Aux.Copied.PLib
/-- The original compiled engine has a uniform quadratic syntax envelope in arity. -/
theorem engCmd_real2Code_sizeOf_quadratic :
    ∃ C : Nat, ∀ r : Nat,
      sizeOf (ECDLP.L84.engCmd r (Ereal2Code r) (gEreal2Code r) (btReal2Code r)) ≤
        C * (r+1)^2 := by
  let F := fun a b : Nat => 1000*(a+b)*(1001+9*(a+b))
  have quadratic (a b r : Nat) :
      1000*(a+b*r)*(1001+9*(a+b*r)) ≤ F a b*(r+1)^2 := by
    have h1 : a+b*r ≤ (a+b)*(r+1) := by nlinarith
    have h2 : 1001+9*(a+b*r) ≤ (1001+9*(a+b))*(r+1) := by nlinarith
    calc
      _ ≤ (1000*((a+b)*(r+1)))*((1001+9*(a+b))*(r+1)) :=
        Nat.mul_le_mul (Nat.mul_le_mul_left 1000 h1) h2
      _ = _ := by dsimp [F]; ring
  let L := sizeOf (ECDLP.L72.edgeL0v 0)
  let S := sizeOf (ECDLP.L72.searchMv (Ereal2Code 0) (gEreal2Code 0) (btReal2Code 0))
  let T := sizeOf (ECDLP.L72.tabMv (Ereal2Code 0) (gEreal2Code 0) (btReal2Code 0)) + 1427
  let K := sizeOf (uniC (ECDLP.L85A.UP' (.lit 0) (.lit 0) (.lit 0))) +
    sizeOf (cset (cellE 311 320) 991) + 2620
  refine ⟨K + F L 3110196 + F S 703180 + F T 13414277, ?_⟩
  intro r
  have h := ECDLP.L84.engCmd_sizeOf_le r (Ereal2Code r) (gEreal2Code r) (btReal2Code r)
  dsimp only at h
  rw [ECDLP.L72.edgeL0v_sizeOf r, searchMv_real2Code_sizeOf r, tabMv_real2Code_sizeOf r] at h
  have hL := quadratic L 3110196 r
  have hS := quadratic S 703180 r
  have hT := quadratic T 13414277 r
  have hK : K ≤ K*(r+1)^2 := Nat.le_mul_of_pos_right K (by positivity)
  dsimp only [L, S, T, K] at hL hS hT hK ⊢
  nlinarith
end ECDLP.L96

namespace ECDLP.L70
open Factoring.Aux.Copied.PLib
theorem wrapCmd_sizeOf (g c : Cmd) :
    sizeOf (wrapCmd g c) = sizeOf g + sizeOf c + sizeOf flipCmd + 7 := by
  simp only [wrapCmd, Cmd.seq.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.skip.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L70

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L76 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied.PLib
/-- Syntax only: all original guard, wrapper and driver commands are retained. -/
theorem decompositionDriverCode_sizeOf_quadratic :
    ∃ C : Nat, ∀ r : Nat, sizeOf (decompositionDriverCode r) ≤ C*(r+1)^2 := by
  obtain ⟨C, hC⟩ := engCmd_real2Code_sizeOf_quadratic
  let P := sizeOf (powStep 47 48 49 41 45 46) + 1
  let A := 3*(sizeOf (lenCmd 0) + sizeOf (checkC 0) + sizeOf (frameW' 1400) + sizeOf flipCmd + 1417) + sizeOf (drvZ 0 .skip)
  let B := 3*(sizeOf (addTo 710 0 950) + 956 + 4643 + 2*P) + 29
  refine ⟨A+B+12603*C, ?_⟩
  intro r
  have hd := drvZ_sizeOf (r+1) (wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
    (ECDLP.L84.engCmd r (Ereal2Code r) (gEreal2Code r) (btReal2Code r))))
  have ho := oraC1_sizeOf_le (r+1) 1400
    (ECDLP.L84.engCmd r (Ereal2Code r) (gEreal2Code r) (btReal2Code r))
  rw [wrapCmd_sizeOf, lenCmd_sizeOf] at hd
  rw [checkC_sizeOf] at ho
  have he := hC r
  have hm : r+1 ≤ (r+1)^2 := by nlinarith
  have hA : A ≤ A*(r+1)^2 := Nat.le_mul_of_pos_right A (by positivity)
  have hB := Nat.mul_le_mul_left B hm
  have hP := Nat.mul_le_mul_left P (Nat.le_succ r)
  simp only [Nat.add_sub_cancel] at hd ho
  change sizeOf (drvZ (r+1) (wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
    (ECDLP.L84.engCmd r (Ereal2Code r) (gEreal2Code r) (btReal2Code r))))) ≤ _
  dsimp only [A, B, P] at hA hB hP ⊢
  nlinarith
end TensorBoundaryBounds
