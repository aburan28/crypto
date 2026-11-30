import ECDLPConcreteNetworkAdapter

/-!
# Uniform envelope for the complete concrete ECDLP engine

The direct monolithic proof of the complete `engFullH` cost expanded too much
of `Cmd.run` during kernel checking.  This file factors the two branches into
small generic theorems, then composes those opaque results with the concrete
uniform long-engine and lookup-threshold bounds.
-/

namespace TensorBoundaryBounds

open Factoring.Aux
open Factoring.Aux.Copied
open Factoring.Aux.Copied.PLib
open ECDLP
open ECDLP.L60 ECDLP.L61 ECDLP.L65 ECDLP.L70 ECDLP.L80
open ECDLP.L92 ECDLP.L96 ECDLP.L104R

/-- Exact lookup-branch cost of `engBr`, including all sequencing nodes. -/
theorem engBr_short_cost
    (r T : ℕ) (eng : Cmd) (s : St) (hlt : s.sc 0 < T) :
    (Cmd.run (engBr r T eng) s).2 ≤ 38 * T + 4 := by
  have e0 : (s.setSc 22 T).sc 0 = s.sc 0 := by
    simp [St.setSc, Function.update_of_ne]
  have e22 : (s.setSc 22 T).sc 22 = T := by simp [St.setSc]
  simp only [engBr, Cmd.run_seq, Cmd.run_setK, Cmd.run_ifLt, e0, e22,
    hlt, if_true]
  have hlook := look_cost (r + 1) T (s.setSc 22 T) hlt
  omega

/-- Exact counting-branch overhead of `engBr`: three sequencing cost units
are added to the supplied cost of the long command. -/
theorem engBr_long_cost
    (r T C : ℕ) (eng : Cmd) (s : St) (hge : T ≤ s.sc 0)
    (hcost : (Cmd.run eng (s.setSc 22 T)).2 ≤ C) :
    (Cmd.run (engBr r T eng) s).2 ≤ C + 3 := by
  have e0 : (s.setSc 22 T).sc 0 = s.sc 0 := by
    simp [St.setSc, Function.update_of_ne]
  have e22 : (s.setSc 22 T).sc 22 = T := by simp [St.setSc]
  have hlt : ¬ s.sc 0 < T := Nat.not_lt_of_ge hge
  simp only [engBr, Cmd.run_seq, Cmd.run_setK, Cmd.run_ifLt, e0, e22,
    hlt, if_false]
  omega

theorem short_branch_uniform_envelope
    {T V : ℕ}
    (hT : T ≤ ConcreteThresholdCoefficient * (V + 1) ^ 4) :
    38 * T + 4 ≤ ConcreteFullEngineEnvelope V := by
  have hone : 1 ≤ (V + 1) ^ 4 :=
    Nat.one_le_pow _ _ (Nat.succ_le_succ (Nat.zero_le V))
  have hmul := Nat.mul_le_mul_left 38 hT
  calc
    38 * T + 4 ≤
        38 * (ConcreteThresholdCoefficient * (V + 1) ^ 4) + 4 :=
      Nat.add_le_add_right hmul 4
    _ ≤ 38 * (ConcreteThresholdCoefficient * (V + 1) ^ 4) +
        4 * (V + 1) ^ 4 :=
      Nat.add_le_add_left (Nat.mul_le_mul_left 4 hone) _
    _ = (38 * ConcreteThresholdCoefficient + 4) * (V + 1) ^ 4 := by
      rw [Nat.add_mul, Nat.mul_assoc]
    _ ≤ ConcreteFullEngineEnvelope V := by
      unfold ConcreteFullEngineEnvelope
      exact Nat.le_add_right _ _

theorem long_branch_uniform_envelope
    {cost V : ℕ}
    (hcost : cost ≤ ConcreteLongEngineCoefficient * (V + 1) ^ 4808) :
    cost + 3 ≤ ConcreteFullEngineEnvelope V := by
  have hone : 1 ≤ (V + 1) ^ 4808 :=
    Nat.one_le_pow _ _ (Nat.succ_le_succ (Nat.zero_le V))
  calc
    cost + 3 ≤ ConcreteLongEngineCoefficient * (V + 1) ^ 4808 + 3 :=
      Nat.add_le_add_right hcost 3
    _ ≤ ConcreteLongEngineCoefficient * (V + 1) ^ 4808 +
        3 * (V + 1) ^ 4808 :=
      Nat.add_le_add_left (Nat.mul_le_mul_left 3 hone) _
    _ = (ConcreteLongEngineCoefficient + 3) * (V + 1) ^ 4808 := by
      rw [Nat.add_mul]
    _ ≤ ConcreteFullEngineEnvelope V := by
      unfold ConcreteFullEngineEnvelope
      exact Nat.le_add_left _ _

/-- One polynomial envelope, with no arity-dependent coefficient, for the
complete concrete lookup-or-count engine whenever `r ≤ inputLength`. -/
theorem concrete_full_engine_uniform_envelope
    (r V : ℕ) (x : Inst) (τ : List Bool)
    (hG : Good (r + 1) x τ)
    (hU : (edgeFamily r).UniReq V (redInp x τ).len)
    (hrL : r ≤ (redInp x τ).len)
    (s : St) (hF : FrameIn' r (redInp x τ) s) :
    (Cmd.run
      (engFullH r (Ereal2 r) (gEreal2 r) (btReal2 r)) s).2 ≤
      ConcreteFullEngineEnvelope V := by
  let T := T1 r
  let eng := ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)
  have h0 : s.sc 0 = (redInp x τ).len := hF.1.1
  have hnV : (redInp x τ).len ≤ V :=
    le_trans (by omega) hU.small
  have hTb : T ≤ ConcreteThresholdCoefficient * (V + 1) ^ 4 :=
    concrete_threshold_uniform_bound hrL hnV
  change (Cmd.run (engBr r T eng) s).2 ≤ ConcreteFullEngineEnvelope V
  by_cases hlt : s.sc 0 < T
  · exact (engBr_short_cost r T eng s hlt).trans
      (short_branch_uniform_envelope hTb)
  · have hge : T ≤ s.sc 0 := Nat.le_of_not_gt hlt
    have e0 : (s.setSc 22 T).sc 0 = s.sc 0 := by
      simp [St.setSc, Function.update_of_ne]
    have hF2 : FrameIn' r (redInp x τ) (s.setSc 22 T) :=
      ⟨⟨by rw [e0]; exact hF.1.1,
        by simpa [St.setSc, Function.update_of_ne] using hF.1.2.1,
        reads72n_sc0 e0 hF.1.2.2⟩, hF.2⟩
    have hTle : T ≤ (redInp x τ).len := by rwa [← h0]
    have hlong := concrete_long_engine_uniform_coefficient
      r V x τ hG hU hTle (s.setSc 22 T) hF2
    exact (engBr_long_cost r T
      (ConcreteLongEngineCoefficient * (V + 1) ^ 4808) eng s hge hlong).trans
      (long_branch_uniform_envelope le_rfl)

/-- A single coefficient absorbs both branches of the concrete wrapper.  It
is independent of the arity; all input dependence is through `V`. -/
def ConcreteFullEngineCoefficient : ℕ :=
  (38 * ConcreteThresholdCoefficient + 4) +
    (ConcreteLongEngineCoefficient + 3)

theorem concrete_full_engine_envelope_polynomial (V : ℕ) :
    ConcreteFullEngineEnvelope V ≤
      ConcreteFullEngineCoefficient * (V + 1) ^ 4808 := by
  have hbase : 1 ≤ V + 1 := by omega
  have hpow : (V + 1) ^ 4 ≤ (V + 1) ^ 4808 :=
    Nat.pow_le_pow_right hbase (by norm_num)
  unfold ConcreteFullEngineEnvelope ConcreteFullEngineCoefficient
  calc
    (38 * ConcreteThresholdCoefficient + 4) * (V + 1) ^ 4 +
          (ConcreteLongEngineCoefficient + 3) * (V + 1) ^ 4808 ≤
        (38 * ConcreteThresholdCoefficient + 4) * (V + 1) ^ 4808 +
          (ConcreteLongEngineCoefficient + 3) * (V + 1) ^ 4808 :=
      Nat.add_le_add_right
        (Nat.mul_le_mul_left (38 * ConcreteThresholdCoefficient + 4) hpow) _
    _ = ((38 * ConcreteThresholdCoefficient + 4) +
          (ConcreteLongEngineCoefficient + 3)) * (V + 1) ^ 4808 := by
      exact (Nat.add_mul
        (38 * ConcreteThresholdCoefficient + 4)
        (ConcreteLongEngineCoefficient + 3) ((V + 1) ^ 4808)).symm

/-- For every fixed arity, the complete concrete engine has subexponential
binary work in the reduced input length.  The order of quantifiers is
intentional: the multiplicative constant may depend on `r` and `k`, because
`uniReq_expG` is a theorem for one fixed network family.  This theorem must
not be read as a growing-arity bound. -/
theorem concrete_full_engine_fixed_arity_subexponential (r : ℕ) :
    ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ,
      ∀ (x : Inst) (τ : List Bool), Good (r + 1) x τ →
        r ≤ (redInp x τ).len → ∀ s : St,
          FrameIn' r (redInp x τ) s →
          (Cmd.run
            (engFullH r (Ereal2 r) (gEreal2 r) (btReal2 r)) s).2 ≤
            C * 2 ^ ((redInp x τ).len / k) := by
  obtain ⟨Z, hReq, hZ⟩ :=
    NetFamily.uniReq_expG (edgeFamily_spec r)
  intro k hk
  obtain ⟨C, hC⟩ := hZ ((4808 + 1) * k) (by nlinarith)
  refine ⟨ConcreteFullEngineCoefficient * 2 ^ (4808 * (C + 1)),
    fun x τ hG hrL s hF => ?_⟩
  have hrun := concrete_full_engine_uniform_envelope
    r (2 ^ Z (redInp x τ).len) x τ hG
      (hReq (redInp x τ).len) hrL s hF
  calc
    (Cmd.run
        (engFullH r (Ereal2 r) (gEreal2 r) (btReal2 r)) s).2 ≤
        ConcreteFullEngineEnvelope (2 ^ Z (redInp x τ).len) := hrun
    _ ≤ ConcreteFullEngineCoefficient *
          (2 ^ Z (redInp x τ).len + 1) ^ 4808 :=
      concrete_full_engine_envelope_polynomial _
    _ ≤ ConcreteFullEngineCoefficient *
          (2 ^ (4808 * (C + 1)) *
            2 ^ ((redInp x τ).len / k)) :=
      Nat.mul_le_mul_left _
        (pow_absorb 4808 k C (redInp x τ).len
          (Z (redInp x τ).len) hk (hC _))
    _ = (ConcreteFullEngineCoefficient * 2 ^ (4808 * (C + 1))) *
          2 ^ ((redInp x τ).len / k) := by ring

/-! ## Necessary exponent growth of the production requirements -/

/-- The real `UniReq` interface already forces the value bound to cover the
per-cluster ECDLP width.  This lower bound is independent of the generic
fixed-family asymptotic proof. -/
theorem concrete_uniReq_forces_cluster_width
    {r V n : ℕ} (hU : (edgeFamily r).UniReq V n) :
    2 ^ Wm r n ≤ V := by
  have hM : 2 ≤ 2 * (edgeFamily r).Mof K0u (ellOf n) n + 1 := by
    unfold NetFamily.Mof
    omega
  have hEdge := hU.main.top 2 (by norm_num) hM
  change EdgeReq r V 2 K0u (ellOf n) n at hEdge
  exact (Nat.pow_le_pow_right (by norm_num)
    (show Wm r n ≤ Pb r (Gs K0u (ellOf n)) n by
      unfold Pb
      exact Nat.le_add_left _ _)).trans hEdge.hWc

/-- Consequently every binary exponent witnessing `UniReq` is at least the
explicit arity-times-`Xs^3` cluster width. -/
theorem concrete_uniReq_exponent_lower_bound
    {r Z n : ℕ} (hU : (edgeFamily r).UniReq (2 ^ Z) n) :
    20532 * (r + 1) * Xs n ^ 3 ≤ Z := by
  have hpow := concrete_uniReq_forces_cluster_width hU
  have hexp : Wm r n ≤ Z :=
    (Nat.pow_le_pow_iff_right (by norm_num : 1 < 2)).mp hpow
  simpa [Wm, Wcn] using hexp

/-- A proposed balanced engine exponent `Z ≤ c*n/(r+1)` can satisfy the
production requirements only if the squared-arity scale below fits in `c*n`.
This is the exact natural-number obstruction behind the `n^(1/8)` arity
balance (`Xs n` has fourth-power scale `n`). -/
theorem balanced_uniReq_exponent_forces_arity_scale
    {r Z n c : ℕ} (hU : (edgeFamily r).UniReq (2 ^ Z) n)
    (hZ : Z ≤ c * (n / (r + 1))) :
    20532 * (r + 1) ^ 2 * Xs n ^ 3 ≤ c * n := by
  have hlow := concrete_uniReq_exponent_lower_bound hU
  calc
    20532 * (r + 1) ^ 2 * Xs n ^ 3 =
        (r + 1) * (20532 * (r + 1) * Xs n ^ 3) := by ring
    _ ≤ (r + 1) * Z := Nat.mul_le_mul_left _ hlow
    _ ≤ (r + 1) * (c * (n / (r + 1))) :=
      Nat.mul_le_mul_left _ hZ
    _ = c * ((r + 1) * (n / (r + 1))) := by ring
    _ ≤ c * n := Nat.mul_le_mul_left _ (Nat.mul_div_le n (r + 1))

end TensorBoundaryBounds
