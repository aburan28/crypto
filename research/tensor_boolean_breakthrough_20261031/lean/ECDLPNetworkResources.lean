import ECDLPExpressionResources

/-! Syntax resources of the existing decoder, actual network size/width fields,
and engine top width. SizeOf counts numeric syntax fields, not runtime.
All compiled-resource endpoints use the unchanged expression compiler. -/
namespace ECDLP.L73
open Factoring.Aux Ex ECDLP.L34 ECDLP.L35 ECDLP.L38 ECDLP.L54 ECDLP.L56 ECDLP.L58 ECDLP.L64 ECDLP.L68
variable {ι : Type} {K : Nat} {ιc : Fin K → Type} {N0 : NPar}
  {w : Fin K → Nat} {B : Nat} {Ctx : (Nat → Nat) → Prop}
  {A : Nat → Nat → Nat} {L : Lay ι ιc} {u : Nat}
  (I : InstEx L N0 w B Ctx A u)

/-! Decoder owner laws, consumed by the network projections below. -/
theorem blkLoop_sizeOf :
    sizeOf (blkLoop I) = sizeOf I.ncE + 7*u + 185 := by
  simp only [blkLoop, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec,
    Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem offE_sizeOf (e : Ex) :
    sizeOf (offE I e) = sizeOf e + sizeOf I.ncE + 8*u + 278 := by
  simp only [offE, Ex.nsum, blkLoop_sizeOf, Ex.lit.sizeOf_spec,
    Ex.sum.sizeOf_spec, sizeOf_nat]
  omega
theorem kcodeE_sizeOf (xs : Nat) :
    sizeOf (kcodeE I xs) = sizeOf I.nIE + 13*u + xs + 256 := by
  simp only [kcodeE, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem djE_sizeOf (xs : Nat) :
    sizeOf (djE I xs) = sizeOf I.nIE + 28*u + 2*xs + 521 := by
  simp only [djE, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec,
    Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem dsE_sizeOf (xs : Nat) :
    sizeOf (dsE I xs) = sizeOf I.nIE + 7*u + 2*xs + 133 := by
  simp only [dsE, Ex.ifLt.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem decodeE_sizeOf (xs : Nat) (body : Ex) :
    sizeOf (decodeE I xs body) =
      5 * sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE +
      sizeOf I.pbE + sizeOf I.bE + 3 * sizeOf I.ncE + sizeOf I.MeE +
      sizeOf body + 89*u + 7*xs + 2170 := by
  simp only [decodeE, Ex.nsum, Ex.nprod, offE_sizeOf,
    kcodeE_sizeOf, djE_sizeOf, dsE_sizeOf, Ex.lett.sizeOf_spec,
    Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec,
    sizeOf_nat]
  omega

end ECDLP.L73

namespace ECDLP.L72
open Factoring.Aux
theorem edgeL0v_sizeOf (r : Nat) :
    sizeOf (edgeL0v r) = sizeOf (edgeL0v 0) + 3110196 * r := by
  simp only [edgeL0v, edgeU, edgeW, ECDLP.L65.Uc,
    ECDLP.L65.Wcn, Ex.div.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem edgeL0v_comp_resources (r d t : Nat) :
    (Ex.comp (edgeL0v r) d t).kmax ≤ sizeOf (edgeL0v 0) + 3110196*r ∧
    (Ex.comp (edgeL0v r) d t).narrs ≤ sizeOf (edgeL0v 0) + 3110196*r ∧
    (Ex.comp (edgeL0v r) d t).nvars ≤
      max d t + 9 * (sizeOf (edgeL0v 0) + 3110196*r) := by
  simpa only [edgeL0v_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (edgeL0v r) d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (edgeL0v r) d t)
        (Ex.comp_nvars_le_sizeOf (edgeL0v r) d t))
end ECDLP.L72

namespace ECDLP.L73
open Factoring.Aux Ex ECDLP.L34 ECDLP.L35 ECDLP.L38 ECDLP.L54 ECDLP.L56 ECDLP.L58 ECDLP.L64 ECDLP.L68
variable {ι : Type} {K : Nat} {ιc : Fin K → Type} {N0 : NPar}
  {w : Fin K → Nat} {B : Nat} {Ctx : (Nat → Nat) → Prop}
  {A : Nat → Nat → Nat} {L : Lay ι ιc} {u : Nat}
  (I : InstEx L N0 w B Ctx A u)
theorem gEx_sizeOf : sizeOf (gEx I) =
    sizeOf I.AE + sizeOf I.nIE + sizeOf I.KE + sizeOf I.ncE + 10*u + 306 := by
  simp only [gEx, offE_sizeOf, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.mul.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem nfEx_sizeOf : sizeOf (nfEx I) =
    5 * sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE + sizeOf I.pbE + sizeOf I.bE + 3 * sizeOf I.ncE + sizeOf I.MeE + 100*u + 2343 := by
  simp only [nfEx, decodeE_sizeOf, Ex.nprod, Ex.ifLt.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem nmEx_sizeOf : sizeOf (nmEx I) =
    5 * sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE + sizeOf I.pbE + sizeOf I.bE + 3 * sizeOf I.ncE + sizeOf I.MeE + 103*u + 2406 := by
  simp only [nmEx, decodeE_sizeOf, Ex.nprod, Ex.ifLt.sizeOf_spec,
    Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec,
    Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem wEx_sizeOf : sizeOf (wEx I) =
    5 * sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE + sizeOf I.pbE + sizeOf I.bE + 3 * sizeOf I.ncE + sizeOf I.MeE + 102*u + 2345 := by
  simp only [wEx, decodeE_sizeOf, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.mul.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem eqE_sizeOf (a b : Ex) :
    sizeOf (eqE a b) = 2 * sizeOf a + 2 * sizeOf b + 6 := by
  simp only [eqE, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem parEx_sizeOf (φ : ∀ c, ιc c → ι)
    (Ph : PhiEx L φ B Ctx A u) :
    sizeOf (parEx I φ Ph) = 5 * sizeOf I.nIE + sizeOf I.KE + sizeOf I.AE + sizeOf I.hE + sizeOf I.pbE + sizeOf I.bE + 3 * sizeOf I.ncE + sizeOf I.MeE + 2 * sizeOf Ph.phiE + 154*u + 3180 := by
  simp only [parEx, decodeE_sizeOf, eqE_sizeOf, Ex.lett.sizeOf_spec,
    Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.mod.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L73

namespace ECDLP.L64
open Factoring.Aux Ex ECDLP.L56
variable {m B g u : Nat} {Ctx : (Nat → Nat) → Prop} {A : Nat → Nat → Nat}
  {ι : Type} [Fintype ι] [DecidableEq ι] {P : PForced (ZMod m) ι}
  {E : ∀ i, P.Msg i ≃ Fin (Fintype.card (P.Msg i))}
  {EF : ∀ i, P.Free i ≃ Fin (Fintype.card (P.Free i))}
  {e : ι ≃ Fin g} [∀ i, Nonempty (P.Free i)]
  (X : PEx (B := B) (Ctx := Ctx) (A := A) P E EF e u)
theorem par2_sizeOf (p c : Nat) :
    sizeOf (par2 X p c) = sizeOf X.parE + 2*u + p + c + 15 := by
  simp only [par2, Ex.lett.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem un1_sizeOf (t : Nat) (body : Ex) :
    sizeOf (un1 X t body) = sizeOf body + u + t + 6 := by
  simp only [un1, Ex.lett.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem nAE_sizeOf (fr : Nat) :
    sizeOf (nAE X fr) = sizeOf X.parE + sizeOf X.nmE + 5*u + fr + 41 := by
  simp only [nAE, par2_sizeOf, un1_sizeOf, Ex.ifLt.sizeOf_spec,
    Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem szEx_sizeOf :
    sizeOf (szEx X) = sizeOf X.gE + sizeOf X.parE + sizeOf X.nmE + sizeOf X.nfE + 9*u + 58 := by
  simp only [szEx, Ex.nprod, nAE_sizeOf, un1_sizeOf,
    Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  omega
theorem cEx_sizeOf :
    sizeOf (cEx X) = 2 * sizeOf X.parE + 2 * sizeOf X.wE + 12*u + 56 := by
  simp only [cEx, par2_sizeOf, un1_sizeOf, Ex.ifLt.sizeOf_spec,
    Ex.add.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega

end ECDLP.L64

namespace ECDLP.L96
open Factoring.Aux
theorem Ereal2Code_sz_sizeOf (r : Nat) :
    sizeOf (Ereal2Code r).sz = sizeOf (Ereal2Code 0).sz + 3426*r := by
  rw [Ereal2Code_eq r, Ereal2Code_eq 0]
  simp only [Ereal2, Efields]
  simp only [ECDLP.L64.szEx_sizeOf]
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx,
    ECDLP.L73.pexEdge]
  simp only [ECDLP.L73.gEx_sizeOf, ECDLP.L73.nfEx_sizeOf, ECDLP.L73.nmEx_sizeOf, ECDLP.L73.parEx_sizeOf]
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst]
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem Ereal2Code_sz_comp_resources (r d t : Nat) :
    (Ex.comp (Ereal2Code r).sz d t).kmax ≤ sizeOf (Ereal2Code 0).sz + 3426*r ∧
    (Ex.comp (Ereal2Code r).sz d t).narrs ≤ sizeOf (Ereal2Code 0).sz + 3426*r ∧
    (Ex.comp (Ereal2Code r).sz d t).nvars ≤
      max d t + 9 * (sizeOf (Ereal2Code 0).sz + 3426*r) := by
  simpa only [Ereal2Code_sz_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (Ereal2Code r).sz d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (Ereal2Code r).sz d t)
        (Ex.comp_nvars_le_sizeOf (Ereal2Code r).sz d t))
theorem Ereal2Code_c_sizeOf (r : Nat) :
    sizeOf (Ereal2Code r).c = sizeOf (Ereal2Code 0).c + 5020*r := by
  rw [Ereal2Code_eq r, Ereal2Code_eq 0]
  simp only [Ereal2, Efields]
  simp only [ECDLP.L64.cEx_sizeOf]
  dsimp only [dummyPEx2, realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx,
    ECDLP.L73.pexEdge]
  simp only [ECDLP.L73.wEx_sizeOf, ECDLP.L73.parEx_sizeOf]
  dsimp only [rInst2, rPhi2, ECDLP.L95.instEx2, ECDLP.L83.phiExInst]
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
theorem Ereal2Code_c_comp_resources (r d t : Nat) :
    (Ex.comp (Ereal2Code r).c d t).kmax ≤ sizeOf (Ereal2Code 0).c + 5020*r ∧
    (Ex.comp (Ereal2Code r).c d t).narrs ≤ sizeOf (Ereal2Code 0).c + 5020*r ∧
    (Ex.comp (Ereal2Code r).c d t).nvars ≤
      max d t + 9 * (sizeOf (Ereal2Code 0).c + 5020*r) := by
  simpa only [Ereal2Code_c_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (Ereal2Code r).c d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (Ereal2Code r).c d t)
        (Ex.comp_nvars_le_sizeOf (Ereal2Code r).c d t))

end ECDLP.L96
