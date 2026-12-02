import ECDLPExponentSyntaxResources
namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L65 ECDLP.L60
theorem edgeEFamFromWidth_size_linear (r : Nat) :
    sizeOf (edgeEFamFromWidth r) ≤ 100000000*(r+1)+10*sizeOf log2E+10000 := by
  simp only [edgeEFamFromWidth, eFamFromWidthE, edgeU, edgeW, Uc, Wcn, Scn, XpE, pow2, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem edgeEPolyFromSetupE_size_linear (r : Nat) :
    sizeOf (edgeEPolyFromSetupE r) ≤ 100000000*(r+1)+10*sizeOf log2E+10000 := by
  simp only [edgeEPolyFromSetupE, edgeNodesFromSetupE, NetFamily.ePolyE, XpE, pow2, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
theorem edgeZPFromSetupE_size_linear (r : Nat) :
    sizeOf (edgeZPFromSetupE r) ≤ 100000000*(r+1)+10*sizeOf log2E+10000 := by
  simp only [edgeZPFromSetupE, zPFromComponentsE, edgeWnFromSetupE, fourthPowerE, cE, XpE, pow2, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L72
namespace Factoring.Aux.Ex
theorem mbnE_size_le (K0 d vN vL b : Nat) :
    sizeOf (mbnE K0 d vN vL b) ≤ sizeOf (mlE K0 d vL b)+vN+100 := by
  simp only [mbnE, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec,
    Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux.Ex

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L72
theorem edgeExponentSharedE_size_components (r d n : Nat) :
    sizeOf (edgeExponentSharedE r d n) ≤
      sizeOf (mlE K0u d 12 13)+sizeOf (edgeEFamFromWidth r)+
      sizeOf (edgeEPolyFromSetupE r)+
      sizeOf (chainMaxE K0u d 12 13 14 (log2BudgetE (380+66*(n+1))))+
      sizeOf (edgeZPFromSetupE r)+400 := by
  have hm := mbnE_size_le K0u d 0 12 13
  simp only [edgeExponentSharedE, edgeExponentBodyE, Ex.lett.sizeOf_spec,
    Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega

theorem edgeExponentSharedE_size_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    let R := J+30*n+2*(380+66*(n+1))+50014
    sizeOf (edgeExponentSharedE r (ellOf L) n) ≤
      (10*n+1)*7000*(R+1)^4+300000000*(n+1)+30*sizeOf log2E+30400 := by
  let J := 3*(48+10*n)^8
  let R := J+30*n+2*(380+66*(n+1))+50014
  have hc := edge_chainMaxE_size_uniform n L hL
  have hm := edge_mlE_size_uniform n L hL
  have hf := edgeEFamFromWidth_size_linear r
  have hp := edgeEPolyFromSetupE_size_linear r
  have hz := edgeZPFromSetupE_size_linear r
  have hb := edgeExponentSharedE_size_components r (ellOf L) n
  change sizeOf (chainMaxE K0u (ellOf L) 12 13 14 (log2BudgetE (380+66*(n+1)))) ≤
    (10*n+1)*5000*(R+1)^4 at hc
  change sizeOf (mlE K0u (ellOf L) 12 13) ≤ (10*n+1)*2000*(R+1)^4 at hm
  change sizeOf (edgeExponentSharedE r (ellOf L) n) ≤
    (10*n+1)*7000*(R+1)^4+300000000*(n+1)+30*sizeOf log2E+30400
  nlinarith only [hc, hm, hf, hp, hz, hb, hr]
end TensorBoundaryBounds
