import ECDLPAdapterCost
import ECDLP.L104_Final

/-!
# Concrete prime-field ECDLP network adapter

This file records exactly what the pinned ECDLP development proves uniformly
over the relation arity `r`.

* `concrete_network_semantics_all_arities` supplies the missing semantic
  field for the actual clamped prime-field edge network.
* `concrete_network_size_bounds` exposes the network's node and total-weight
  bounds with their numerical constants.
* `concrete_node_expression_costs` derives one arity-uniform evaluator-cost
  envelope for all five node expressions.
* `concrete_long_engine_uniform_coefficient` exposes one explicit leading
  coefficient and degree `4808` for the long engine at every arity.
* `concrete_threshold_uniform_bound` bounds the lookup threshold uniformly
  by a fourth-degree polynomial when `r ≤ inputLength ≤ V`.

None of these statements turns the fixed-arity theorem into the conditional
growing-arity Proposition 7.2.  The complete `engFullH` wrapper theorem still
needs a kernel-manageable composition proof, and the scheduled `UniReq` value
bound plus relation/linear-algebra phases remain to be connected to
`ECDLPAdapterCostCertificate`.
-/

namespace TensorBoundaryBounds

open Finset
open Factoring.Aux
open Factoring.Aux.Copied
open Factoring.Aux.Copied.PLib
open Factoring.Aux.UCost85
open ECDLP
open ECDLP.L60 ECDLP.L61 ECDLP.L65 ECDLP.L70 ECDLP.L80
open ECDLP.L96 ECDLP.L104 ECDLP.L104R

/-- The actual clamped prime-field relation network computes the checked
ECDLP edge count, uniformly as a theorem over every positive arity. -/
theorem concrete_network_semantics_all_arities :
    ∀ r, 1 ≤ r →
      EdgeNetValueF r (edgeCoreFL_real2 r) := by
  intro r hr
  exact edgeNetValueF_of_core r hr (edgeCoreFL_real2 r)
    (ECDLP.L96.realRep_real2 r)
    (fun x τ hG hT s hF ↦ pl_of_frame r x τ hG hT s hF)

/-- The concrete frame network has explicit arity-uniform formulas for its
number of nodes and total cluster weight.  The numerical coefficients do not
depend on `r`, `m`, the frame, or the machine state. -/
theorem concrete_network_size_bounds
    (r m n k : ℕ) (A : ℕ → ℕ → ℕ) (hP : PL r n A) :
    ((edgeCoreFL_real2 r).D m n k A).gI ≤
        828 * (r + 1) * Xs n ^ 2 ∧
      ∑ a, ((edgeCoreFL_real2 r).D m n k A).wt a ≤
        1544832 * (r + 1) * Xs n ^ 4 := by
  have fields := (edgeCoreFL_real2 r).fields m n k A hP
  constructor
  · simpa only [nodesE] using fields.hnodes
  · simpa only [Ub, Uc] using fields.htot

/-- All five expressions defining one concrete network node have evaluator
cost at most `PB 200 V`.  This bound is uniform in the arity `r`; all runtime
preconditions are kept explicit. -/
theorem concrete_node_expression_costs
    (r V m n k ℓ : ℕ) (A : ℕ → ℕ → ℕ)
    (σ₀ σ : ℕ → ℕ) (hP : PL r n A)
    (hReq : EdgeReq r V m Factoring.Aux.K0u ℓ n) (hk : k ≤ n)
    (hA : ∀ a j, A a j ≤ 1) (hCtx : ECDLP.L85B.CtxM m n k σ₀)
    (hAg : Ag 13 σ₀ σ)
    (ha : σ (NVars.std 16).a < ((edgeCoreFL_real2 r).D m n k A).gI)
    (hz : σ (NVars.std 16).z ≤ Wv V)
    (hab : σ (NVars.std 16).a < σ (NVars.std 16).b)
    (hb : σ (NVars.std 16).b < ((edgeCoreFL_real2 r).D m n k A).gI)
    (hq : σ (NVars.std 16).q ≤ Wv V) :
    Ex.cost σ A (Ereal2 r).sz ≤ UCost85.PB 200 V ∧
      Ex.cost σ A (Ereal2 r).W ≤ UCost85.PB 200 V ∧
      Ex.cost σ A (Ereal2 r).c ≤ UCost85.PB 200 V ∧
      Ex.cost σ A (Ereal2 r).l ≤ UCost85.PB 200 V ∧
      Ex.cost σ A (Ereal2 r).r ≤ UCost85.PB 200 V := by
  letI : Fact (100 ≤ 200) := ECDLP.L85.fact200
  let C := edgeCoreFL_real2 r
  have hReq' : EdgeReq r (Wv V) m Factoring.Aux.K0u ℓ n :=
    hReq.mono le_Wv
  have hNB := ((C.fields m n k A hP).bnd
    (Wv V) ℓ hReq' hk hA σ₀ hCtx).1
  have dsz40 : Ex.dp (Ereal2 r).sz + 40 ≤ 200 := by
    simpa only [C] using C.syn.dsz
  have dW40 : Ex.dp (Ereal2 r).W + 40 ≤ 200 := by
    simpa only [C] using C.syn.dW
  have dc40 : Ex.dp (Ereal2 r).c + 40 ≤ 200 := by
    simpa only [C] using C.syn.dc
  have dl40 : Ex.dp (Ereal2 r).l + 40 ≤ 200 := by
    simpa only [C] using C.syn.dl
  have dr40 : Ex.dp (Ereal2 r).r + 40 ≤ 200 := by
    simpa only [C] using C.syn.dr
  have dsz : Ex.dp (Ereal2 r).sz ≤ 200 := by omega
  have dW : Ex.dp (Ereal2 r).W ≤ 200 := by omega
  have dc : Ex.dp (Ereal2 r).c ≤ 200 := by omega
  have dl : Ex.dp (Ereal2 r).l ≤ 200 := by omega
  have dr : Ex.dp (Ereal2 r).r ≤ 200 := by omega
  exact ⟨cost_le_PBD (hNB.sz σ hAg ha) dsz,
    cost_le_PBD (hNB.W σ hAg ha hz) dW,
    cost_le_PBD (hNB.c σ hAg hab hb) dc,
    cost_le_PBD (hNB.l σ hAg hab hb hz hq) dl,
    cost_le_PBD (hNB.r σ hAg hab hb hz hq) dr⟩

/-- The coefficient constructed inside `uniCF_cost'`, specialized to the
depth budget `200`.  Crucially, it contains no arity parameter. -/
def ConcreteLongEngineCoefficient : ℕ :=
  200 * (4 * 4096 ^ 200) ^ 4

private theorem yb200_four_le_uniform (V : ℕ) :
    200 * UCost85.YB 200 V ^ 4 ≤
      ConcreteLongEngineCoefficient * (V + 1) ^ 4808 := by
  letI : Fact (100 ≤ 200) := ECDLP.L85.fact200
  have h := Nat.mul_le_mul_left 200
    (Nat.pow_le_pow_left (UCost85.YB_le (D := 200) V) 4)
  unfold ConcreteLongEngineCoefficient
  generalize V + 1 = X at h ⊢
  generalize (4096 : ℕ) ^ 200 = c at h ⊢
  refine le_trans h (le_of_eq ?_)
  rw [mul_pow, ← pow_mul, mul_assoc]

/-- The long concrete engine has one coefficient and one degree for every
arity.  This strengthens the existential presentation in `engCost_longHF` by
exposing the explicit witness already constructed by `uniCF_cost'`. -/
theorem concrete_long_engine_uniform_coefficient
    (r V : ℕ) (x : Inst) (τ : List Bool)
    (hG : Good (r + 1) x τ)
    (hU : (edgeFamily r).UniReq V (redInp x τ).len)
    (hT : ECDLP.L92.T1 r ≤ (redInp x τ).len)
    (s : St) (hF : ECDLP.L92.FrameIn' r (redInp x τ) s) :
    (Cmd.run (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)) s).2 ≤
      ConcreteLongEngineCoefficient * (V + 1) ^ 4808 := by
  letI : Fact (100 ≤ 200) := ECDLP.L85.fact200
  have h0 : s.sc 0 = (redInp x τ).len := hF.1.1
  have h2 : s.sc 2 = 0 := hF.1.2.1
  have hlen : 1 ≤ (redInp x τ).len := by
    unfold EdgeInp.len
    omega
  have hkn : s.sc 2 < s.sc 0 := by omega
  have hn : 4 * Uc r ^ 4 ≤ (redInp x τ).len :=
    le_trans (le_max_right _ _) hT
  have hP : PL r (s.sc 0) s.ar := by
    rw [h0]
    exact pl_of_frame r x τ hG hT s hF.1
  have hR : (ECDLP.L85B.famH r).UniReq V (s.sc 0) := by
    rw [h0]
    exact ECDLP.L85B.uniReq_famH hU (ECDLP.L85B.V_ge_Ub hn hU)
  have raw := ECDLP.L104A.uniCF_cost_le'
    (ECDLP.L104A.topIfaceF_edgeH r (PL_cong r) (PL_norm r)
      (edgeCoreFL_real2 r))
    (ECDLP.L85B.famH_spec r) V s hP hkn hR
  exact le_trans raw (yb200_four_le_uniform V)

/-- A numerical coefficient bounding the arity-dependent lookup threshold by
the fourth power of the value bound when `r ≤ n ≤ V`. -/
def ConcreteThresholdCoefficient : ℕ :=
  4 * 1544832 ^ 4 + 22

theorem concrete_threshold_uniform_bound
    {r V n : ℕ} (hrn : r ≤ n) (hnV : n ≤ V) :
    ECDLP.L92.T1 r ≤ ConcreteThresholdCoefficient * (V + 1) ^ 4 := by
  have hru : r + 1 ≤ V + 1 := by omega
  have hp2 : (r + 1) ^ 2 ≤ (V + 1) ^ 2 :=
    Nat.pow_le_pow_left hru 2
  have hp4 : (r + 1) ^ 4 ≤ (V + 1) ^ 4 :=
    Nat.pow_le_pow_left hru 4
  have hp24 : (V + 1) ^ 2 ≤ (V + 1) ^ 4 :=
    Nat.pow_le_pow_right (by omega) (by norm_num)
  have hc22 : 22 ≤ ConcreteThresholdCoefficient := by
    unfold ConcreteThresholdCoefficient
    exact Nat.le_add_left 22 _
  have hc4 : 4 * 1544832 ^ 4 ≤ ConcreteThresholdCoefficient := by
    unfold ConcreteThresholdCoefficient
    exact Nat.le_add_right _ 22
  unfold ECDLP.L92.T1
  apply max_le
  · calc
      ECDLP.L92.T0of r =
          18 * (r + 1) ^ 2 + 3 * (r + 1) + 1 := rfl
      _ ≤
          22 * (r + 1) ^ 2 := by
            have ht : r + 1 ≤ (r + 1) ^ 2 :=
              Nat.le_self_pow (by norm_num) (r + 1)
            omega
      _ ≤ 22 * (V + 1) ^ 2 := Nat.mul_le_mul_left 22 hp2
      _ ≤ ConcreteThresholdCoefficient * (V + 1) ^ 4 :=
        Nat.mul_le_mul hc22 hp24
  · calc
      4 * Uc r ^ 4 = 4 * (1544832 * (r + 1)) ^ 4 := rfl
      _ =
          (4 * 1544832 ^ 4) * (r + 1) ^ 4 := by ring
      _ ≤ (4 * 1544832 ^ 4) * (V + 1) ^ 4 :=
        Nat.mul_le_mul_left _ hp4
      _ ≤ ConcreteThresholdCoefficient * (V + 1) ^ 4 :=
        Nat.mul_le_mul_right _ hc4

/-- One explicit arity-independent polynomial envelope for the complete
lookup-or-count engine. -/
def ConcreteFullEngineEnvelope (V : ℕ) : ℕ :=
  (38 * ConcreteThresholdCoefficient + 4) * (V + 1) ^ 4 +
    (ConcreteLongEngineCoefficient + 3) * (V + 1) ^ 4808

private theorem short_term_le_full_envelope (V : ℕ) :
    (38 * ConcreteThresholdCoefficient + 4) * (V + 1) ^ 4 ≤
      ConcreteFullEngineEnvelope V := by
  unfold ConcreteFullEngineEnvelope
  exact Nat.le_add_right _ _

private theorem long_term_le_full_envelope (V : ℕ) :
    (ConcreteLongEngineCoefficient + 3) * (V + 1) ^ 4808 ≤
      ConcreteFullEngineEnvelope V := by
  unfold ConcreteFullEngineEnvelope
  exact Nat.le_add_left _ _

end TensorBoundaryBounds
