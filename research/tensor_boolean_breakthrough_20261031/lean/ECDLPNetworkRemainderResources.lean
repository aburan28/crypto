import ECDLPNetworkResources

/-! Syntax resources for the existing network weight and message fields.
These exact sizes include numeric syntax fields; they do not bound execution time. -/
open Factoring.Aux
namespace ECDLP.L76
theorem xcDefE_sizeOf (Y : Lay) (i jj : Ex) :
    sizeOf (xcDefE Y i jj) = sizeOf i + 3*sizeOf Y.ellE + 2*sizeOf jj + sizeOf Y.piE + 15 := by
  simp only [xcDefE, pfDef, pidx, qOf, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem xcBitE_sizeOf (Y : Lay) (i jj : Ex) :
    sizeOf (xcBitE Y i jj) = sizeOf i + 2*sizeOf Y.ellE + sizeOf jj + Y.aPre + 18 := by
  simp only [xcBitE, pfBit, pidx, qOf, Ex.bitRd, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.rd.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L76
namespace ECDLP.L81
theorem eqE_sizeOf (a b : Ex) : sizeOf (eqE a b) = 2*sizeOf a + 2*sizeOf b + 6 := by
  simp only [eqE, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem xIn_sizeOf (i jj nb : Ex) :
    sizeOf (xIn i jj nb) = 4*sizeOf i + 10*sizeOf ECDLP.L76.lay72.ellE +
      6*sizeOf jj + 2*sizeOf ECDLP.L76.lay72.piE + 2*ECDLP.L76.lay72.aPre + 2*sizeOf nb + 83 := by
  simp only [xIn, eqE_sizeOf, ECDLP.L76.xcDefE_sizeOf, ECDLP.L76.xcBitE_sizeOf, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem badE_sizeOf (u n : Nat) : sizeOf (badE u n) = sizeOf (badE u 0) + 7*n := by
  simp only [badE, xIn_sizeOf, Ex.ifLt.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem srcE_badE_sizeOf (u n : Nat) :
    sizeOf (srcE u (badE u n)) = sizeOf (srcE u (badE u 0)) + 7*n := by
  simp only [srcE, srcCell, pw2, badE_sizeOf u n, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.iter.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L81
namespace ECDLP.L68
open ECDLP.L56
variable {m B g u : Nat} {Ctx : (Nat → Nat) → Prop} {A : Nat → Nat → Nat}
  {ι : Type} [Fintype ι] [DecidableEq ι] {P : PForced (ZMod m) ι}
  {e : ι ≃ Fin g} (X : PEx0 (B := B) (Ctx := Ctx) (A := A) P e u)
omit [Fintype ι] in
theorem digE_sizeOf (fr tt : Nat) :
    sizeOf (digE X fr tt) = sizeOf X.nfE + sizeOf X.parE + 2*sizeOf X.nmE + 9*u + 2*fr + 2*tt + 70 := by
  simp only [digE, un1, ppE, nAE, par2, Ex.nprod, Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L68
namespace ECDLP.L73
open Finset Ex ECDLP.L34 ECDLP.L35 ECDLP.L38 ECDLP.L54 ECDLP.L56 ECDLP.L58 ECDLP.L64 ECDLP.L68
variable {ι : Type} {K : ℕ} {ιc : Fin K → Type} {N0 : NPar} {w : Fin K → ℕ} {B : ℕ} {Ctx : (ℕ → ℕ) → Prop}
  {A : ℕ → ℕ → ℕ} [∀ c, Fintype (ιc c)] [∀ c, DecidableEq (ιc c)] [Fintype ι] [DecidableEq ι]
  {L : Lay ι ιc} {u : ℕ} (I : InstEx L N0 w B Ctx A u)
  {φ : ∀ c, ιc c → ι} {F : ∀ c, Form (ιc c)} {ok : ι → Fin N0.A → Dg N0 → Prop} {m : ℕ}
  (X : PEx0 (B := B) (Ctx := Ctx) (A := A) (edgeNetM (w := w) φ F ok m) (L.enum N0.A) u)
theorem carWX_sizeOf : sizeOf (carWX I X) =
    2*sizeOf (ECDLP.L68.digE X u (u+1)) + sizeOf (carJ I) + sizeOf (carPC (u := u)) +
    sizeOf (carPIB I) + sizeOf (carWE (u+10) (u+11) (u+92) (u+28) (u+93) (u+94)) + 12*u + 411 := by
  simp only [carWX, carWL', carIn', Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem wtChain_sizeOf (Sw : SrcWt (w := w) X) :
    sizeOf (wtChain I X Sw) = sizeOf Sw.srcE + sizeOf (carWX I X) + 5*u + 111 := by
  simp only [wtChain, Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem wtEx_sizeOf (Sw : SrcWt (w := w) X) :
    sizeOf (wtEx I X Sw) =
      5*sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE +
      sizeOf I.pbE + sizeOf I.bE + 3*sizeOf I.ncE + sizeOf I.MeE +
      sizeOf (wtChain I X Sw) + 96*u + 2198 := by
  simp only [wtEx, decodeE_sizeOf]
  omega
end ECDLP.L73
namespace ECDLP.L96
theorem Ereal2Code_W_sizeOf (r : Nat) :
    sizeOf (Ereal2Code r).W = sizeOf (Ereal2Code 0).W + 9857*r := by
  rw [Ereal2Code_eq r, Ereal2Code_eq 0]
  simp only [Ereal2, Efields, ECDLP.L64.WEx, Ex.lett.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx, ECDLP.L73.pexEdge]
  simp only [ECDLP.L73.wtEx_sizeOf, ECDLP.L73.wtChain_sizeOf, ECDLP.L73.carWX_sizeOf,
    ECDLP.L68.digE_sizeOf, ECDLP.L73.carJ, ECDLP.L73.carPIB, ECDLP.L73.decodeE_sizeOf]
  dsimp only [ECDLP.L73.pex0, rSrc2, ECDLP.L81.srcWtSlot, ECDLP.L81.srcWt]
  simp only [ECDLP.L73.nfEx_sizeOf, ECDLP.L73.nmEx_sizeOf, ECDLP.L73.parEx_sizeOf,
    ECDLP.L81.srcE_badE_sizeOf 16 r]
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst]
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L96

namespace ECDLP.L83
theorem nEx_sizeOf (n cv : Nat) :
    sizeOf (nEx n cv) = sizeOf (nEx 0 cv) + 184*n := by
  simp only [nEx, famChain_sizeOf, sgcEx_sizeOf, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem lEx_sizeOf (n cv tv : Nat) :
    sizeOf (lEx n cv tv) = sizeOf (lEx 0 cv tv) + 150*n := by
  simp only [lEx, famChain_sizeOf]
  omega
theorem rEx_sizeOf (n cv tv : Nat) :
    sizeOf (rEx n cv tv) = sizeOf (rEx 0 cv tv) + 150*n := by
  simp only [rEx, famChain_sizeOf]
  omega
theorem negEx_sizeOf (n cv tv : Nat) :
    sizeOf (negEx n cv tv) = sizeOf (negEx 0 cv tv) + 184*n := by
  simp only [negEx, famChain_sizeOf, sgcEx_sizeOf, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L83
namespace ECDLP.L95
theorem epsEx2_sizeOf (u n cv tv : Nat) :
    sizeOf (epsEx2 u n cv tv) = sizeOf (epsEx2 u 0 cv tv) + 184*n := by
  simp only [epsEx2, ECDLP.L83.negEx_sizeOf n cv tv, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L95
namespace ECDLP.L79
open Ex ECDLP.L68 ECDLP.L74
theorem faKindEC_sizeOf (u : Nat) (e : Ex) :
    sizeOf (faKindEC (u := u) e) + 1 = sizeOf (faKindEC (u := u) (.lit 0)) + sizeOf e := by
  simp only [faKindEC, kParams, faOutLD, faInD, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem midKindEC_sizeOf (u : Nat) (nE epsE lE rE : Ex) :
    sizeOf (midKindEC (u := u) nE epsE lE rE) + 4 =
      sizeOf (midKindEC (u := u) (.lit 0) (.lit 0) (.lit 0) (.lit 0)) +
        sizeOf nE + sizeOf epsE + sizeOf lE + sizeOf rE := by
  simp only [midKindEC, kParams2, kParams, midOutLD, midIn, midE,
    faE, sumE, mulE, hatYE, hatE, pwE, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.sum.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L79
namespace ECDLP.L64
open Ex ECDLP.L56
variable {m B g u : Nat} {Ctx : (Nat → Nat) → Prop} {A : Nat → Nat → Nat}
  {ι : Type} [Fintype ι] [DecidableEq ι] {P : PForced (ZMod m) ι}
  {E : ∀ i, P.Msg i ≃ Fin (Fintype.card (P.Msg i))}
  {EF : ∀ i, P.Free i ≃ Fin (Fintype.card (P.Free i))}
  {e : ι ≃ Fin g} [∀ i, Nonempty (P.Free i)]
  (X : PEx (B := B) (Ctx := Ctx) (A := A) P E EF e u)
theorem digE_sizeOf (fr tt : Nat) :
    sizeOf (digE X fr tt) = sizeOf X.nfE + sizeOf X.parE + 2*sizeOf X.nmE + 9*u + 2*fr + 2*tt + 70 := by
  simp only [digE, un1, ppE, nAE, par2, Ex.nprod, Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem mMsg_sizeOf (fr tt : Nat) :
    sizeOf (mMsg X fr tt) = sizeOf X.outE + sizeOf X.nfE + 3*sizeOf X.parE +
      2*sizeOf X.nmE + 17*u + 5*fr + 5*tt + 137 := by
  simp only [mMsg, digE_sizeOf, par2_sizeOf, Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem msgTest_sizeOf (mE cE : Ex) (vq x : Nat) :
    sizeOf (msgTest mE cE vq x) = 2*sizeOf mE + 2*sizeOf cE + 2*vq + 2*x + 20 := by
  simp only [msgTest, Ex.ifEq, Ex.pow2, Ex.ifLt.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L64
namespace ECDLP.L73
open Finset Ex ECDLP.L34 ECDLP.L35 ECDLP.L38 ECDLP.L54 ECDLP.L56 ECDLP.L58 ECDLP.L64 ECDLP.L68
variable {ι : Type} {K : ℕ} {ιc : Fin K → Type} {N0 : NPar} {w : Fin K → ℕ} {B : ℕ} {Ctx : (ℕ → ℕ) → Prop}
  {A : ℕ → ℕ → ℕ} [∀ c, Fintype (ιc c)] [∀ c, DecidableEq (ιc c)] [Fintype ι] [DecidableEq ι]
  {L : Lay ι ιc} {u : ℕ} (I : InstEx L N0 w B Ctx A u)
  {φ : ∀ c, ιc c → ι} {F : ∀ c, Form (ιc c)} {ok : ι → Fin N0.A → Dg N0 → Prop} {m : ℕ}
  (X : PEx0 (B := B) (Ctx := Ctx) (A := A) (edgeNetM (w := w) φ F ok m) (L.enum N0.A) u)
theorem carOutX_sizeOf : sizeOf (carOutX I X) =
    2*sizeOf (ECDLP.L68.digE X u (u+1)) + sizeOf (carJ I) + sizeOf (carPC (u := u)) +
    sizeOf (carPIB I) + sizeOf (carOutE (u+10) (u+11) (u+92) (u+93) (u+94)) + 10*u + 400 := by
  simp only [carOutX, carOutL', carIn', Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem outChain_sizeOf (Kd : Kinds (w := w) (m := m) X) :
    sizeOf (outChain I X Kd) = sizeOf Kd.fa.outE + sizeOf Kd.mid.outE + sizeOf Kd.ib.outE +
      sizeOf (carOutX I X) + 5*u + 114 := by
  simp only [outChain, Ex.ifLt.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem outEx_sizeOf (Kd : Kinds (w := w) (m := m) X) :
    sizeOf (outEx I X Kd) =
      5*sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE +
      sizeOf I.pbE + sizeOf I.bE + 3*sizeOf I.ncE + sizeOf I.MeE +
      sizeOf (dqE (u := u)) + sizeOf (outChain I X Kd) + 97*u + 2226 := by
  simp only [outEx, outBody, decodeE_sizeOf, Ex.lett.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L73
namespace ECDLP.L96
theorem dummyPEx2_outE_sizeOf (r : Nat) :
    sizeOf (@ECDLP.L64.PEx.outE _ _ _ _ _ _ _ _ _ _ _ _ (ECDLP.L64.edge_free_nonempty _ _ _ _) _ (dummyPEx2 r)) = sizeOf (@ECDLP.L64.PEx.outE _ _ _ _ _ _ _ _ _ _ _ _ (ECDLP.L64.edge_free_nonempty _ _ _ _) _ (dummyPEx2 0)) + 11773*r := by
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx, ECDLP.L89.clampE]
  simp only [Ex.mod.sizeOf_spec, ECDLP.L64.un1_sizeOf]
  dsimp only [ECDLP.L73.pexEdge, rInst2, rPhi2, rKinds2]
  simp only [ECDLP.L73.outEx_sizeOf, ECDLP.L73.outChain_sizeOf, ECDLP.L73.carOutX_sizeOf,
    ECDLP.L68.digE_sizeOf, ECDLP.L73.carJ, ECDLP.L73.carPIB, ECDLP.L73.decodeE_sizeOf]
  dsimp only [ECDLP.L73.pex0, rKinds2, ECDLP.L95.kindsReal2', ECDLP.L90.kindsC',
    ECDLP.L79.guardKind, ECDLP.L79.faKindC, ECDLP.L90.midKindC', ECDLP.L79.ibKindC]
  simp only [ECDLP.L79.guardE, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  have hf := ECDLP.L79.faKindEC_sizeOf 16 (ECDLP.L79.phiWrap 16 (rPhi2 (Ctx := fun _ => False) (A := fun _ _ => 0) r 3 0 0 0 0 [] (fun _ h => h.elim)).phiE)
  have hf0 := ECDLP.L79.faKindEC_sizeOf 16 (ECDLP.L79.phiWrap 16 (rPhi2 (Ctx := fun _ => False) (A := fun _ _ => 0) 0 3 0 0 0 0 [] (fun _ h => h.elim)).phiE)
  have hm := ECDLP.L79.midKindEC_sizeOf 16 (ECDLP.L83.nEx r 31) (ECDLP.L95.epsEx2 16 r 31 59) (ECDLP.L83.lEx r 31 59) (ECDLP.L83.rEx r 31 59)
  have hm0 := ECDLP.L79.midKindEC_sizeOf 16 (ECDLP.L83.nEx 0 31) (ECDLP.L95.epsEx2 16 0 31 59) (ECDLP.L83.lEx 0 31 59) (ECDLP.L83.rEx 0 31 59)
  simp only [ECDLP.L73.nfEx_sizeOf, ECDLP.L73.nmEx_sizeOf, ECDLP.L73.parEx_sizeOf] at *
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst] at *
  simp only [ECDLP.L79.phiWrap, ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r,
    ECDLP.L83.nEx_sizeOf r, ECDLP.L83.lEx_sizeOf r, ECDLP.L83.rEx_sizeOf r,
    ECDLP.L95.epsEx2_sizeOf 16 r, Ex.lett.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat] at *
  norm_num only at *
  omega
theorem Ereal2Code_l_sizeOf (r : Nat) :
    sizeOf (Ereal2Code r).l = sizeOf (Ereal2Code 0).l + 48646*r := by
  have hout := dummyPEx2_outE_sizeOf r
  rw [Ereal2Code_eq r, Ereal2Code_eq 0]
  simp only [Ereal2, Efields, ECDLP.L64.msgTest_sizeOf, ECDLP.L64.mMsg_sizeOf,
    ECDLP.L64.cEx_sizeOf]
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx, ECDLP.L73.pexEdge] at hout ⊢
  simp only [ECDLP.L73.nfEx_sizeOf, ECDLP.L73.nmEx_sizeOf, ECDLP.L73.parEx_sizeOf, ECDLP.L73.wEx_sizeOf] at hout ⊢
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst] at hout ⊢
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r, Ex.lit.sizeOf_spec, sizeOf_nat] at hout ⊢
  omega
theorem Ereal2Code_r_sizeOf (r : Nat) :
    sizeOf (Ereal2Code r).r = sizeOf (Ereal2Code 0).r + 48646*r := by
  have hout := dummyPEx2_outE_sizeOf r
  rw [Ereal2Code_eq r, Ereal2Code_eq 0]
  simp only [Ereal2, Efields, ECDLP.L64.msgTest_sizeOf, ECDLP.L64.mMsg_sizeOf,
    ECDLP.L64.cEx_sizeOf]
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx, ECDLP.L73.pexEdge] at hout ⊢
  simp only [ECDLP.L73.nfEx_sizeOf, ECDLP.L73.nmEx_sizeOf, ECDLP.L73.parEx_sizeOf, ECDLP.L73.wEx_sizeOf] at hout ⊢
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst] at hout ⊢
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r, Ex.lit.sizeOf_spec, sizeOf_nat] at hout ⊢
  omega
end ECDLP.L96

namespace ECDLP.L96
theorem Ereal2Code_W_comp_resources (r d t : Nat) :
    (Ex.comp (Ereal2Code r).W d t).kmax ≤ sizeOf (Ereal2Code 0).W + 9857*r ∧
    (Ex.comp (Ereal2Code r).W d t).narrs ≤ sizeOf (Ereal2Code 0).W + 9857*r ∧
    (Ex.comp (Ereal2Code r).W d t).nvars ≤
      max d t + 9 * (sizeOf (Ereal2Code 0).W + 9857*r) := by
  simpa only [Ereal2Code_W_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (Ereal2Code r).W d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (Ereal2Code r).W d t)
        (Ex.comp_nvars_le_sizeOf (Ereal2Code r).W d t))
theorem Ereal2Code_l_comp_resources (r d t : Nat) :
    (Ex.comp (Ereal2Code r).l d t).kmax ≤ sizeOf (Ereal2Code 0).l + 48646*r ∧
    (Ex.comp (Ereal2Code r).l d t).narrs ≤ sizeOf (Ereal2Code 0).l + 48646*r ∧
    (Ex.comp (Ereal2Code r).l d t).nvars ≤
      max d t + 9 * (sizeOf (Ereal2Code 0).l + 48646*r) := by
  simpa only [Ereal2Code_l_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (Ereal2Code r).l d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (Ereal2Code r).l d t)
        (Ex.comp_nvars_le_sizeOf (Ereal2Code r).l d t))
theorem Ereal2Code_r_comp_resources (r d t : Nat) :
    (Ex.comp (Ereal2Code r).r d t).kmax ≤ sizeOf (Ereal2Code 0).r + 48646*r ∧
    (Ex.comp (Ereal2Code r).r d t).narrs ≤ sizeOf (Ereal2Code 0).r + 48646*r ∧
    (Ex.comp (Ereal2Code r).r d t).nvars ≤
      max d t + 9 * (sizeOf (Ereal2Code 0).r + 48646*r) := by
  simpa only [Ereal2Code_r_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (Ereal2Code r).r d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (Ereal2Code r).r d t)
        (Ex.comp_nvars_le_sizeOf (Ereal2Code r).r d t))
end ECDLP.L96
