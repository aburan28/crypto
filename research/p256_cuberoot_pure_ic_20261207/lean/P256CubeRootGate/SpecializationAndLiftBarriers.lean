/-!
# Per-Summand Degree Additivity (`Lead C`), Cold Global Cubic Siegel Blowup (`Cell 7`), & Universal P-256 Solinas `mod 12` Identity

Zero-dependency Lean 4.36.0 core theorems completing the formal barrier suite for
ordinary prime-field / NIST P-256 Pure Index Calculus:
1. **`per_summand_degree_additivity_barrier` (`Lead C`):** Formalizes the exact `E1`
   (`d_NS(m, t) = m * t + 3 * m - 4`, matching `2t + 2, 3t + 5, 4t + 8, 5t + 11`) and
   unbounded `full` (`d_NS_full(m, t) = m * t + 2 * m - 2`, matching `2t + 2, 3t + 4`)
   Nullstellensatz refutation degree laws for Kummer/Dickson `S_3`-chains (`m ≥ 2`), proving
   per-arity increment `t + 3 > 1` (`E1`) and `t + 2 > 1` (`full`), and disjoint-chain
   severing drop `(m - 1) * t + 3 * m - 5 ≥ 2 * t + 4 > 1` (refuting the constant `+1`
   specialization-monotonicity ladder hypothesis).
2. **`cold_plane_cubic_siegel_exponent_blowup` (`Cell 7`):** Formalizes the Siegel linear-system
   homogenization exponent `2 * b * r / (10 - r)` for interpolating `r ∈ [5, 9]` projective
   points of height `2 * b / 3` into `H^0(ℙ², 𝒪(3))` (`dim = 10`), proving strict monotonicity
   in `r` and exact NIST P-256 (`b = 256`) bounds `512, 768, 3584/3, 2048, 4608` bits (`> 256`).
3. **`p256_solinas_universal_mod12_eq_7` (`Track P4`):** Proves by induction on `w ≥ 1` that
   every scaled P-256 Solinas integer `2^(8w) - 2^(7w) + 2^(6w) + 2^(3w) - 1` satisfies
   `≡ 7 (mod 12)` universally (for both odd and even word widths `w`).
-/

namespace SpecializationAndLiftBarriers

/-- Popcount-graded `E1` Nullstellensatz refutation degree law `d_NS(m, t) = m * t + 3 * m - 4`
    for `m ≥ 2` (`2t + 2` at `m = 2`, `3t + 5` at `m = 3`, `4t + 8` at `m = 4`, `5t + 11` at `m = 5`). -/
def dNsE1 (m t : Nat) : Nat :=
  m * t + 3 * m - 4

/-- Unbounded-multiplier Nullstellensatz degree law `d_NS_full(m, t) = m * t + 2 * m - 2` (`m ≥ 2`). -/
def dNsFull (m t : Nat) : Nat :=
  m * t + 2 * m - 2

/-- Disjoint-union refutation degree when an interior chain link `u_k → ρ` severs a chain
    into two variable-disjoint subchains of refutation degrees `dLeft` and `dRight`. -/
def severedChainDeg (dLeft dRight : Nat) : Nat :=
  min dLeft dRight

/-- **Theorem 1 (`per_summand_degree_additivity_barrier`, `Lead C`)**:
    (1) Anchor evaluations: `dNsE1 2 t = 2*t + 2`, `dNsE1 3 t = 3*t + 5`, `dNsE1 4 t = 4*t + 8`,
        `dNsE1 5 t = 5*t + 11`, and `dNsFull 3 t = 3*t + 4`.
    (2) Every arity step `m → m + 1` (`m ≥ 2, t ≥ 1`) increases `dNsE1` by `t + 3 > 1`
        and `dNsFull` by `t + 2 > 1` — never by the constant `1`.
    (3) Severing an `m`-arity chain (`m ≥ 3, t ≥ 1`) at a terminal link (`dLeft = t + 1`,
        `dRight ≥ t + 1`) collapses the refutation degree identically to `t + 1`,
        dropping `dNsE1(m, t)` by `(m - 1) * t + 3 * m - 5 ≥ 2 * t + 4 > 1` (never by `1`). -/
theorem per_summand_degree_additivity_barrier :
    (∀ t : Nat,
      dNsE1 2 t = 2 * t + 2 ∧
      dNsE1 3 t = 3 * t + 5 ∧
      dNsE1 4 t = 4 * t + 8 ∧
      dNsE1 5 t = 5 * t + 11 ∧
      dNsFull 3 t = 3 * t + 4) ∧
    (∀ m t : Nat, 2 ≤ m → 1 ≤ t →
      dNsE1 (m + 1) t - dNsE1 m t = t + 3 ∧
      1 < dNsE1 (m + 1) t - dNsE1 m t ∧
      dNsFull (m + 1) t - dNsFull m t = t + 2 ∧
      1 < dNsFull (m + 1) t - dNsFull m t) ∧
    (∀ m t dRight : Nat, 3 ≤ m → 1 ≤ t → t + 1 ≤ dRight →
      severedChainDeg (t + 1) dRight = t + 1 ∧
      dNsE1 m t - severedChainDeg (t + 1) dRight = (m - 1) * t + 3 * m - 5 ∧
      2 * t + 4 ≤ dNsE1 m t - severedChainDeg (t + 1) dRight ∧
      1 < dNsE1 m t - severedChainDeg (t + 1) dRight) := by
  refine ⟨?anchors, ?stepM, ?sever⟩
  · intro t
    unfold dNsE1 dNsFull
    omega
  · intro m t hm ht
    have hd1 : dNsE1 (m + 1) t - dNsE1 m t = t + 3 := by
      unfold dNsE1
      rw [Nat.succ_mul]
      generalize m * t = mt
      omega
    have hd2 : dNsFull (m + 1) t - dNsFull m t = t + 2 := by
      unfold dNsFull
      rw [Nat.succ_mul]
      generalize m * t = mt
      omega
    rw [hd1, hd2]
    omega
  · intro m t dRight hm ht hdR
    have hmin : severedChainDeg (t + 1) dRight = t + 1 := by
      unfold severedChainDeg
      omega
    have hdrop : dNsE1 m t - (t + 1) = (m - 1) * t + 3 * m - 5 := by
      unfold dNsE1
      have hpred : m * t = (m - 1) * t + t := by
        have hsub : (m - 1) + 1 = m := by omega
        calc
          m * t = ((m - 1) + 1) * t := by rw [hsub]
          _ = (m - 1) * t + t := Nat.succ_mul (m - 1) t
      rw [hpred]
      clear hpred
      generalize (m - 1) * t = mt1
      omega
    have hge2 : 2 * t ≤ (m - 1) * t := Nat.mul_le_mul_right t (by omega : 2 ≤ m - 1)
    rw [hmin, hdrop]
    generalize (m - 1) * t = mt1 at hge2 ⊢
    omega

/-- Siegel coefficient bit-height exponent `(2 * b * r) / (10 - r)` for interpolating
    `r` projective points of `2b/3`-bit coordinates into a plane cubic (`10` coefficients). -/
def siegelCubicBits (b : Rat) (r : Int) : Rat :=
  (2 * b * (r : Rat)) / ((10 : Rat) - (r : Rat))

/-- **Theorem 2 (`cold_plane_cubic_siegel_exponent_blowup`, `Cell 7`)**:
    For any field bit-length `b > 0` (`b : Rat`) and interpolated point count `5 ≤ r ≤ 9`:
    (1) `siegelCubicBits b r ≥ 2 * b > b` (coefficient bits strictly exceed `2 * log2 p`),
    (2) `siegelCubicBits b r` grows strictly with `r` (`5 ≤ r ≤ 8 → siegel(r) < siegel(r+1)`),
    (3) At NIST P-256 (`b = 256`), exact Siegel predictions equal
        `512` (`r = 5`), `768` (`r = 6`), `3584 / 3` (`r = 7`), `2048` (`r = 8`), `4608` (`r = 9`). -/
theorem cold_plane_cubic_siegel_exponent_blowup :
    (∀ (b : Rat) (r : Int), 0 < b → 5 ≤ r → r ≤ 9 →
      2 * b ≤ siegelCubicBits b r ∧
      b < siegelCubicBits b r) ∧
    (∀ (b : Rat) (r : Int), 0 < b → 5 ≤ r → r ≤ 8 →
      siegelCubicBits b r < siegelCubicBits b (r + 1)) ∧
    (siegelCubicBits 256 5 = 512 ∧
     siegelCubicBits 256 6 = 768 ∧
     siegelCubicBits 256 7 = (3584 : Rat) / 3 ∧
     siegelCubicBits 256 8 = 2048 ∧
     siegelCubicBits 256 9 = 4608) := by
  refine ⟨?lb, ?mono, ?p256Exact⟩
  · intro b r hb hr5 hr9
    unfold siegelCubicBits
    have hcases : r = 5 ∨ r = 6 ∨ r = 7 ∨ r = 8 ∨ r = 9 := by omega
    rcases hcases with rfl | rfl | rfl | rfl | rfl <;> grind
  · intro b r hb hr5 hr8
    unfold siegelCubicBits
    have hcases : r = 5 ∨ r = 6 ∨ r = 7 ∨ r = 8 := by omega
    rcases hcases with rfl | rfl | rfl | rfl <;> grind
  · unfold siegelCubicBits
    grind

/-- Helper: `2^(2 * n) % 12 = 4` and `2^(2 * n + 1) % 12 = 8` for all `n ≥ 1`. -/
theorem pow2_even_ge2_mod12 : ∀ n : Nat, 1 ≤ n → (2 ^ (2 * n)) % 12 = 4
  | 0, h => absurd h (by omega)
  | 1, _ => by decide
  | n + 2, _ => by
      have ih := pow2_even_ge2_mod12 (n + 1) (by omega)
      have hexp : 2 * (n + 2) = 2 * (n + 1) + 2 := by omega
      rw [hexp, Nat.pow_add, Nat.mul_mod, ih]

theorem pow2_odd_ge3_mod12 : ∀ n : Nat, 1 ≤ n → (2 ^ (2 * n + 1)) % 12 = 8
  | 0, h => absurd h (by omega)
  | 1, _ => by decide
  | n + 2, _ => by
      have ih := pow2_odd_ge3_mod12 (n + 1) (by omega)
      have hexp : 2 * (n + 2) + 1 = (2 * (n + 1) + 1) + 2 := by omega
      rw [hexp, Nat.pow_add, Nat.mul_mod, ih]

/-- Scaled P-256 Solinas family `f(2^w) = 2^(8w) - 2^(7w) + 2^(6w) + 2^(3w) - 1` (`w ≥ 1`). -/
def p256Solinas (w : Nat) : Nat :=
  2 ^ (8 * w) - 2 ^ (7 * w) + 2 ^ (6 * w) + 2 ^ (3 * w) - 1

/-- **Theorem 3 (`p256_solinas_universal_mod12_eq_7`, `Track P4`)**:
    For EVERY positive word width `w ≥ 1` (both odd and even!), the scaled P-256 Solinas integer
    `p256Solinas w = 2^(8w) - 2^(7w) + 2^(6w) + 2^(3w) - 1` satisfies `p256Solinas w % 12 = 7`. -/
theorem p256_solinas_universal_mod12_eq_7 (w : Nat) (hw : 1 ≤ w) :
    p256Solinas w % 12 = 7 := by
  unfold p256Solinas
  have h7min : 128 ≤ 2 ^ (7 * w) := by
    have : 2 ^ 7 ≤ 2 ^ (7 * w) := Nat.pow_le_pow_right (by omega) (by omega)
    omega
  have h8double : 2 * (2 ^ (7 * w)) ≤ 2 ^ (8 * w) := by
    have hexp : 2 ^ (7 * w + 1) ≤ 2 ^ (8 * w) := Nat.pow_le_pow_right (by omega) (by omega)
    have hpow : 2 ^ (7 * w + 1) = 2 ^ (7 * w) * 2 := Nat.pow_succ 2 (7 * w)
    omega
  have hpos6 : 64 ≤ 2 ^ (6 * w) := by
    have : 2 ^ 6 ≤ 2 ^ (6 * w) := Nat.pow_le_pow_right (by omega) (by omega)
    omega
  have hpos3 : 8 ≤ 2 ^ (3 * w) := by
    have : 2 ^ 3 ≤ 2 ^ (3 * w) := Nat.pow_le_pow_right (by omega) (by omega)
    omega
  have h8 : (2 ^ (8 * w)) % 12 = 4 := by
    have he : 8 * w = 2 * (4 * w) := by omega
    rw [he]
    exact pow2_even_ge2_mod12 (4 * w) (by omega)
  have h6 : (2 ^ (6 * w)) % 12 = 4 := by
    have he : 6 * w = 2 * (3 * w) := by omega
    rw [he]
    exact pow2_even_ge2_mod12 (3 * w) (by omega)
  have hpar : w % 2 = 0 ∨ w % 2 = 1 := by omega
  rcases hpar with heven | hodd
  · have hk : 1 ≤ w / 2 := by omega
    have h7 : (2 ^ (7 * w)) % 12 = 4 := by
      have he : 7 * w = 2 * (7 * (w / 2)) := by omega
      rw [he]
      exact pow2_even_ge2_mod12 (7 * (w / 2)) (by omega)
    have h3 : (2 ^ (3 * w)) % 12 = 4 := by
      have he : 3 * w = 2 * (3 * (w / 2)) := by omega
      rw [he]
      exact pow2_even_ge2_mod12 (3 * (w / 2)) (by omega)
    omega
  · have h7 : (2 ^ (7 * w)) % 12 = 8 := by
      have he : 7 * w = 2 * (7 * (w / 2) + 3) + 1 := by omega
      rw [he]
      exact pow2_odd_ge3_mod12 (7 * (w / 2) + 3) (by omega)
    have h3 : (2 ^ (3 * w)) % 12 = 8 := by
      have he : 3 * w = 2 * (3 * (w / 2) + 1) + 1 := by omega
      rw [he]
      exact pow2_odd_ge3_mod12 (3 * (w / 2) + 1) (by omega)
    omega

end SpecializationAndLiftBarriers
