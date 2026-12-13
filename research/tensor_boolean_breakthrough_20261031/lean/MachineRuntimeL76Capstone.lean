import MachineRuntimeL76Merge
import ECDLP.L92_Hr3
import ECDLP.L96_Final

namespace ECDLP.L92
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib Ex
  ECDLP.L65 ECDLP.L60 ECDLP.L72 ECDLP.L80 ECDLP.L84 ECDLP.L85A
  ECDLP.L85B ECDLP.L70 ECDLP.L61 ECDLP ECDLP.L51 ECDLP.L88 Computability

theorem runtime_subexponentialRate_L92 (r : ℕ) (hr : r + 1 ≤ 2 ^ 19000)
    {E : NEx} {gE btE : Ex} (C : EdgeCore 200 r E gE btE)
    (hnet : EdgeNetValue r C) : ECDLP.SubexponentialRateStmt (r + 1) :=
  runtime_subexponentialRate_eng_L35 r (engFull r E gE btE) 1400 1 10
    le_rfl le_rfl (by norm_num) le_rfl
    (engFull_val r hr C hnet) (engFull_cost r hr C)

theorem runtime_subexponentialRate_L92H (r : ℕ) {E : NEx} {gE btE : Ex}
    (C : EdgeCore 200 r E gE btE) (hnet : EdgeNetValue r C) :
    ECDLP.SubexponentialRateStmt (r + 1) :=
  runtime_subexponentialRate_eng_L35 r (engFullH r E gE btE) 1400 1 10
    le_rfl le_rfl (by norm_num) le_rfl
    (engFullH_val r C hnet) (engFullH_cost r C)


end ECDLP.L92

namespace ECDLP.L96
open Finset Factoring.Aux Ex ECDLP.L84 ECDLP.L64 ECDLP.L56 ECDLP.L73
  ECDLP.L83 ECDLP.L81 ECDLP.L89 ECDLP.L80 ECDLP.L65 ECDLP.L70 ECDLP.L59
  ECDLP.L54 ECDLP.L44 ECDLP.L58 ECDLP.L34 ECDLP.L35 ECDLP.L51 ECDLP.L85B

theorem runtime_subexp_real2 (r : ℕ) (hr1 : 1 ≤ r)
    (hb : FrameBnd r (Ereal2 r) (gEreal2 r) (btReal2 r))
    (Hj : OffFrame r (Ereal2 r) (gEreal2 r) (btReal2 r)) :
    ECDLP.SubexponentialRateStmt (r + 1) :=
  ECDLP.L92.runtime_subexponentialRate_L92H r (edgeCore200_real2 r hb Hj)
    (ECDLP.L93.edgeNetValue_of_core r hr1 (edgeCore200_real2 r hb Hj)
      (realRep_real2 r))


end ECDLP.L96
