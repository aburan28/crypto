import ECDLPCompleteExponentSyntax
namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L65
theorem edgeL0v_size_linear (r : Nat) :
    sizeOf (edgeL0v r) ≤ 10000000*(r+1)+10000 := by
  simp only [edgeL0v, edgeU, edgeW, Uc, Wcn, XpE, pow2,
    Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec, Ex.prod.sizeOf_spec,
    Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L72
namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni UCost ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib
theorem setupWidthPrefix_size_le (r : Nat) :
    let C := sizeOf (cset sE 11)+sizeOf (cset ellE 307)+sizeOf (cset (kbE 307) 43)+
      sizeOf (Cmd.copy 316 43)+sizeOf (topSet 43)+5
    let W := 10000000*(r+1)+10000
    sizeOf (setupWidthPrefix r) ≤ C+1000*W*(1001+9*W) := by
  have hw := edgeL0v_size_linear r
  have hc := comp_sizeOf_le (edgeL0v r) 12 1000
  have hd : max 12 1000 = 1000 := by decide
  rw [hd] at hc
  have hb : sizeOf (cset (edgeL0v r) 12) ≤
      1000*(10000000*(r+1)+10000)*(1001+9*(10000000*(r+1)+10000)) := by
    apply hc.trans
    exact Nat.mul_le_mul (Nat.mul_le_mul_left 1000 hw) (by omega)
  simp only [setupWidthPrefix, Cmd.seq.sizeOf_spec]
  omega
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni UCost ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib
theorem setupExponentCaller_size_uniform (n r : Nat) (hr : r ≤ n) :
    let C := sizeOf (cset sE 11)+sizeOf (cset ellE 307)+sizeOf (cset (kbE 307) 43)+
      sizeOf (Cmd.copy 316 43)+sizeOf (topSet 43)+5
    let W := 10000000*(n+1)+10000
    let J := 3*(48+10*n)^8
    let R := J+30*n+2*(380+66*(n+1))+50014
    let E := (10*n+1)*7000*(R+1)^4+300000000*(n+1)+30*sizeOf log2E+30400
    sizeOf (setupExponentCaller r n) ≤
      C+1000*W*(1001+9*W)+1000*E*(914+3*n+9*E)+1 := by
  let C := sizeOf (cset sE 11)+sizeOf (cset ellE 307)+sizeOf (cset (kbE 307) 43)+
      sizeOf (Cmd.copy 316 43)+sizeOf (topSet 43)+5
  let W := 10000000*(n+1)+10000
  let J := 3*(48+10*n)^8
  let R := J+30*n+2*(380+66*(n+1))+50014
  let E := (10*n+1)*7000*(R+1)^4+300000000*(n+1)+30*sizeOf log2E+30400
  have hw : 10000000*(r+1)+10000 ≤ W := by dsimp only [W]; omega
  have hp : sizeOf (setupWidthPrefix r) ≤ C+1000*W*(1001+9*W) := by
    have hpre := setupWidthPrefix_size_le r
    change sizeOf (setupWidthPrefix r) ≤
      C+1000*(10000000*(r+1)+10000)*(1001+9*(10000000*(r+1)+10000)) at hpre
    have hmult : 1000*(10000000*(r+1)+10000)*(1001+9*(10000000*(r+1)+10000)) ≤
        1000*W*(1001+9*W) :=
      Nat.mul_le_mul (Nat.mul_le_mul_left 1000 hw)
        (Nat.add_le_add_left (Nat.mul_le_mul_left 9 hw) 1001)
    exact hpre.trans (Nat.add_le_add_left hmult C)
  have he : sizeOf (edgeExponentSharedE r (ellOf n) n) ≤ E :=
    edgeExponentSharedE_size_uniform n r n hr (by omega)
  have ht : max 913 (14+3*ellOf n) ≤ 913+3*n := by
    apply max_le
    · exact Nat.le_add_right _ _
    · exact Nat.add_le_add (by decide) (Nat.mul_le_mul_left 3 (ellOf_le n))
  have hs : 1000*sizeOf (edgeExponentSharedE r (ellOf n) n)*
      (max 913 (14+3*ellOf n)+9*sizeOf (edgeExponentSharedE r (ellOf n) n)+1) ≤
      1000*E*(914+3*n+9*E) :=
    Nat.mul_le_mul (Nat.mul_le_mul_left 1000 he) (by
      calc
        _ ≤ (913+3*n)+9*E+1 :=
          Nat.add_le_add_right (Nat.add_le_add ht (Nat.mul_le_mul_left 9 he)) 1
        _ = _ := by ring)
  have hc := setupExponentCaller_size_le r n
  change sizeOf (setupExponentCaller r n) ≤
    C+1000*W*(1001+9*W)+1000*E*(914+3*n+9*E)+1
  exact hc.trans (Nat.add_le_add_right (Nat.add_le_add hp hs) 1)
end TensorBoundaryBounds
