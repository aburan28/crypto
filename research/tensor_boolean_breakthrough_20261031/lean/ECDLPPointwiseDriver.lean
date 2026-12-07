import ECDLPPointwiseOracle
import ECDLP.L61_Main

/-! Pointwise owner laws for the existing decomposition driver. -/
namespace ECDLP.L61
open ECDLP Computability
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- The existing driver theorem with its input-specific Orc contract exposed. -/
theorem driver_out_pointwise (m : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc m x) (okInst m x) T) :
    outOf ((srcOut (drvZ m c) (encB x)).ar 2) = encOut (lexLeast m x) ∧
      srcCost (drvZ m c) (encB x) ≤ drvBound m (encB x).length T := by
  obtain ⟨p, a, b, xR, yR, π⟩ := x
  set x : Inst := (p, a, b, xR, yR, π) with hx
  have hxs : encB x = block (pre x) ++ [p, a, b, xR, yR].flatMap (fun n => block (encodeNat n)) := rfl
  set L := (encB x).length with hL
  have hπ : okInst m x (pre x) := ⟨List.prefix_refl _, le_max_right _ _⟩
  have hW : 0 < Zc m x (pre x) → ∀ i, i < m * (L + 1) + 1 → ((stepF (Zc m x))^[i] (pre x, false)).2 = false →
      okInst m x (((stepF (Zc m x))^[i] (pre x, false)).1 ++ [false]) ∧
      okInst m x (((stepF (Zc m x))^[i] (pre x, false)).1 ++ [true]) := by
    intro h0 i _ hd
    obtain ⟨hp, hz⟩ := walk_inv m x h0 i
    have hl := Zc_pos_len m x _ (hz hd)
    refine ⟨⟨hp.trans (List.prefix_append _ _), ?_⟩, ⟨hp.trans (List.prefix_append _ _), ?_⟩⟩ <;>
      simp only [List.length_append, List.length_singleton] <;> omega
  obtain ⟨h1, h2⟩ := drvZ_spec m c (encB x) (pre x) _ hxs (Zc m x) (okInst m x) T hkeep ho hπ hW
  refine ⟨?_, h2⟩
  rw [h1]
  congr 1
  rw [lexLeast_eq_iter m x (m * (L + 1) + 1)]
  intro hpos
  have := Zc_pos_len m x _ hpos
  have hn : nlen m x ≤ m * ((encodeNat p).length + 1) := nlen_le m p a b xR yR π
  have hp : (encodeNat p).length ≤ L := len_encB_ge p a b xR yR π
  have : m * ((encodeNat p).length + 1) ≤ m * (L + 1) := Nat.mul_le_mul_left _ (by omega)
  omega


/-- The concrete driver's bound is polynomial in field length times call cost,
under explicit arity and input-encoding bounds. -/
theorem driver_bound_polynomial (A m L n T : ℕ)
    (hm : m ≤ n + 1) (hL : L ≤ A * (n + 1)) :
    drvBound m L T ≤ 313 * (A + 1) * (n + 1) ^ 2 * (T + 1) := by
  have hcoef : 71 * (m + 2) + 100 ≤ 313 * (n + 1) := by omega
  have hlen : L + 1 ≤ (A + 1) * (n + 1) := by nlinarith
  calc
    _ ≤ (71 * (m + 2) + 100) * ((L + 1) * (T + 1)) := drvBound_le m L T
    _ ≤ (313 * (n + 1)) * (((A + 1) * (n + 1)) * (T + 1)) :=
      Nat.mul_le_mul hcoef (Nat.mul_le_mul_right _ hlen)
    _ = _ := by ring

/-- Transfer a call budget at denominator 2k through the actual driver bound. -/
theorem driver_bound_rate_transfer (A k : ℕ) (hk : 1 ≤ k) :
    ∃ D, ∀ m L n T C : ℕ, m ≤ n + 1 → L ≤ A * (n + 1) →
      T ≤ C * 2 ^ (n / (2 * k)) → drvBound m L T ≤ D * (C + 1) * 2 ^ (n / k) := by
  obtain ⟨Cp, hCp⟩ := ECDLP.L80.poly_subexp 2 (2 * k) (by omega)
  refine ⟨313 * (A + 1) * Cp, fun m L n T C hm hL hT => ?_⟩
  have hplus : T + 1 ≤ (C + 1) * 2 ^ (n / (2 * k)) := by
    have := Nat.one_le_two_pow (n := n / (2 * k))
    nlinarith
  have hpow : 2 ^ (n / (2 * k)) * 2 ^ (n / (2 * k)) ≤ 2 ^ (n / k) := by
    rw [← pow_add]
    apply Nat.pow_le_pow_right (by omega)
    have := Factoring.Aux.mul_div_mul_le 2 k n
    omega
  calc
    drvBound m L T ≤ 313 * (A + 1) * (n + 1) ^ 2 * (T + 1) :=
      driver_bound_polynomial A m L n T hm hL
    _ ≤ 313 * (A + 1) * (Cp * 2 ^ (n / (2 * k))) *
        ((C + 1) * 2 ^ (n / (2 * k))) :=
      Nat.mul_le_mul (Nat.mul_le_mul_left _ (hCp n)) hplus
    _ = (313 * (A + 1) * Cp) * (C + 1) *
        (2 ^ (n / (2 * k)) * 2 ^ (n / (2 * k))) := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ hpow

end ECDLP.L61

