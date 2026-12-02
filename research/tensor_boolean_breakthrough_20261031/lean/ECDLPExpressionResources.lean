import ECDLPCommandResources

/-! Exact syntax sizes and compiled resources of existing ECDLP expressions.
SizeOf includes natural-number syntax fields. These laws do not count
construction or execution time and do not change the source expressions. -/
open Factoring.Aux
namespace ECDLP.L76
/-! Size laws for the existing sign and identity-table expressions. -/
theorem sgE_sizeOf (Y : Lay) (i : Ex) :
    sizeOf (sgE Y i) = 2 * sizeOf i + 4 * sizeOf Y.ellE +
      sizeOf Y.piE + Y.aPre + 23 := by
  simp only [sgE, pidx, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.mul.sizeOf_spec, Ex.rd.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L76
namespace ECDLP.L83
theorem famChain_sizeOf (n cv : Nat) (rg ue cu s0x s0y srx sry e0 e1 e2 e3 sn : Ex) :
    sizeOf (famChain n cv rg ue cu s0x s0y srx sry e0 e1 e2 e3 sn) =
      sizeOf rg + sizeOf ue + sizeOf cu + sizeOf s0x + sizeOf s0y +
      sizeOf srx + sizeOf sry + sizeOf e0 + sizeOf e1 + sizeOf e2 +
      sizeOf e3 + sizeOf sn + 150 * n + 11 * cv + 133 := by
  simp only [famChain, Ex.ifLt.sizeOf_spec, Ex.var.sizeOf_spec,
    Ex.lit.sizeOf_spec, sizeOf_nat]
  omega

theorem sgcEx_sizeOf (n cv : Nat) :
    sizeOf (sgcEx n cv) = 34 * n + 2 * cv +
      4 * sizeOf ECDLP.L76.lay72.ellE + sizeOf ECDLP.L76.lay72.piE +
      ECDLP.L76.lay72.aPre + 51 := by
  simp only [sgcEx, ECDLP.L76.sgE_sizeOf, Ex.sub.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega

theorem ncEx_sizeOf (n u : Nat) :
    sizeOf (ncEx n u) = sizeOf (ncEx 0 u) + 184 * n := by
  simp only [ncEx, famChain_sizeOf, sgcEx_sizeOf,
    Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L83
namespace ECDLP.L96
theorem gEreal2Code_sizeOf (r : Nat) :
    sizeOf (gEreal2Code r) = sizeOf (gEreal2Code 0) + 226 * r := by
  simp only [gEreal2Code, Ex.nsum, Ex.lett.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.mul.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec,
    Ex.sum.sizeOf_spec, sizeOf_nat]
  rw [ECDLP.L83.ncEx_sizeOf r 16]
  omega
end ECDLP.L96

namespace ECDLP.L83
-- Existing table constructors, consumed by phiEx and the weight expression.
theorem tabX_sizeOf_nil (e : Ex) (k : Nat) :
    sizeOf (tabX e k []) = 1 := by simp [tabX]
theorem tabX_sizeOf_cons (e y : Ex) (k : Nat) (vs : List Ex) :
    sizeOf (tabX e k (y :: vs)) =
      sizeOf e + k + 3 + sizeOf y + sizeOf (tabX e (k + 1) vs) := by
  simp only [tabX, Ex.ifLt.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega

theorem phiEx_sizeOf (n cv ev : Nat) :
    sizeOf (phiEx n cv ev) = sizeOf (phiEx 0 cv ev) + 565 * n := by
  simp only [phiEx, famChain_sizeOf, tabX_sizeOf_nil,
    tabX_sizeOf_cons, aff, bndE, sgcEx_sizeOf,
    Ex.ifLt.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, sizeOf_nat]
  omega
end ECDLP.L83

namespace ECDLP.L96
theorem btReal2Code_sizeOf (r : Nat) :
    sizeOf (btReal2Code r) = sizeOf (btReal2Code 0) + 2046 * r := by
  simp only [btReal2Code, Ex.nsum, Ex.nprod, ECDLP.L73.eqE,
    Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.add.sizeOf_spec,
    Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec,
    Ex.mod.sizeOf_spec, Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec,
    Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec, sizeOf_nat]
  simp only [ECDLP.L83.ncEx_sizeOf r, ECDLP.L83.phiEx_sizeOf r]
  omega
end ECDLP.L96

open Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Ex
/-! Resource laws over the existing expression compiler. -/
theorem comp_kmax_le_sizeOf (e : Ex) (d t : Nat) :
    (comp e d t).kmax ≤ sizeOf e := by
  induction e generalizing d t <;>
    simp only [comp, dmCmd, mulCmd, modIn, addTo, subFrom, Cmd.seqs, Cmd.kmax,
      Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.rd.sizeOf_spec,
      Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec,
      Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec,
      Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec,
      Ex.blk.sizeOf_spec, Ex.iter.sizeOf_spec, sizeOf_nat, max_le_iff] <;> (repeat' apply And.intro) <;> grind
theorem sizeOf_pos (e : Ex) : 0 < sizeOf e := by
  cases e <;> simp

-- Index resources use the same existing compiler, including block scratch resets.
theorem comp_narrs_le_sizeOf (e : Ex) (d t : Nat) :
    (comp e d t).narrs ≤ sizeOf e := by
  induction e generalizing d t <;>
    simp only [comp, dmCmd, mulCmd, modIn, addTo, subFrom, Cmd.seqs, Cmd.narrs,
      Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.rd.sizeOf_spec,
      Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec,
      Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec,
      Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec,
      Ex.blk.sizeOf_spec, Ex.iter.sizeOf_spec, sizeOf_nat, max_le_iff] <;> (repeat' apply And.intro) <;> grind

theorem comp_nvars_le_sizeOf (e : Ex) (d t : Nat) :
    (comp e d t).nvars ≤ max d t + 9 * sizeOf e := by
  have hpos : ∀ f : Ex, 0 < sizeOf f := sizeOf_pos
  induction e generalizing d t <;>
    simp only [comp, dmCmd, mulCmd, modIn, addTo, subFrom, Cmd.seqs, Cmd.nvars,
      Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, Ex.rd.sizeOf_spec,
      Ex.add.sizeOf_spec, Ex.sub.sizeOf_spec, Ex.mul.sizeOf_spec,
      Ex.div.sizeOf_spec, Ex.mod.sizeOf_spec, Ex.ifLt.sizeOf_spec,
      Ex.lett.sizeOf_spec, Ex.sum.sizeOf_spec, Ex.prod.sizeOf_spec,
      Ex.blk.sizeOf_spec, Ex.iter.sizeOf_spec, sizeOf_nat, max_le_iff] <;> (repeat' apply And.intro) <;> grind

end Factoring.Aux.Ex


namespace ECDLP.L96
open Factoring.Aux

-- Actual compiled-expression consumer of the preceding owner laws.
theorem gEreal2Code_comp_resources (r d t : Nat) :
    (Ex.comp (gEreal2Code r) d t).kmax ≤ sizeOf (gEreal2Code 0) + 226 * r ∧
    (Ex.comp (gEreal2Code r) d t).narrs ≤ sizeOf (gEreal2Code 0) + 226 * r ∧
    (Ex.comp (gEreal2Code r) d t).nvars ≤
      max d t + 9 * (sizeOf (gEreal2Code 0) + 226 * r) := by
  simpa only [gEreal2Code_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (gEreal2Code r) d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (gEreal2Code r) d t)
        (Ex.comp_nvars_le_sizeOf (gEreal2Code r) d t))

-- Actual compiled-expression consumer of the preceding owner laws.
theorem btReal2Code_comp_resources (r d t : Nat) :
    (Ex.comp (btReal2Code r) d t).kmax ≤ sizeOf (btReal2Code 0) + 2046 * r ∧
    (Ex.comp (btReal2Code r) d t).narrs ≤ sizeOf (btReal2Code 0) + 2046 * r ∧
    (Ex.comp (btReal2Code r) d t).nvars ≤
      max d t + 9 * (sizeOf (btReal2Code 0) + 2046 * r) := by
  simpa only [btReal2Code_sizeOf r] using
    And.intro (Ex.comp_kmax_le_sizeOf (btReal2Code r) d t)
      (And.intro (Ex.comp_narrs_le_sizeOf (btReal2Code r) d t)
        (Ex.comp_nvars_le_sizeOf (btReal2Code r) d t))

end ECDLP.L96
