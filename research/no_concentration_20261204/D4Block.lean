/-
  D4Block.lean — the D4 low-bit concentration on a frozen low block.

  `D4Fibre.lean` counts the low-`l` fibre of `t² + t` on the *full* cube
  `t < 2^l`: exactly `2` on the even patterns and `0` on the odd ones — one
  bit of excess.  The D4 hazard is that this does not survive to arbitrary
  t-sets: a cube whose free values are a block of multiples of `2^l` keeps
  `t² + t ≡ 0 (mod 2^l)` on every point, so *all* of it lies in the class `0`.

  Proved here:

    * `block_val` — for `t = 2^l k`, `t² + t ≡ 0 (mod 2^l)`.
    * `block_fibre` — the fibre of the pattern `0` over the block
      `{2^l k : k < K}` is the whole block, `K`.
    * `block_excess` — `K / 2^l < K` (for `K > 0`, `l ≥ 1`): the fibre
      exceeds uniform by the full factor `2^l`, i.e. `l` bits, against the one
      bit of the full cube.

  The contrast with `D2General.lean` is the point: the D2 low-bit count is a
  sub-count of the full window for *every* free low-bit subset, while the D4
  low-bit count is not — its concentration on a frozen block is exactly the
  degeneracy the D4 dispatch has to remove.  So the model-link input fibre
  can be the whole cube for a D4 row (no wrap), and no subset-robust bound
  exists there.

  Toys: `l = 2`, `K = 4`: `t = 0, 4, 8, 12`, every one in the class `0`,
  fibre `4` against the uniform `1`.

  Audit: see d4_block_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace D4Block

/-- **The frozen block.**  For `t = 2^l k`, `t² + t ≡ 0 (mod 2^l)`. -/
theorem block_val (l k : ℕ) : ((2 ^ l * k) * (2 ^ l * k) + 2 ^ l * k) % 2 ^ l = 0 := by
  rw [show (2 ^ l * k) * (2 ^ l * k) + 2 ^ l * k = (2 ^ l * k * k + k) * 2 ^ l by ring]
  exact Nat.mul_mod_left _ _

/-- **The whole block is in the class `0`.**  The fibre of the pattern `0`
over `{2^l k : k < K}` is `K`. -/
theorem block_fibre (l K : ℕ) :
    ((Finset.range K).filter
        (fun k => ((2 ^ l * k) * (2 ^ l * k) + 2 ^ l * k) % 2 ^ l = 0)).card = K := by
  rw [Finset.filter_true_of_mem (fun k _ => block_val l k), Finset.card_range]

/-- **The excess is `l` bits.**  The block fibre `K` exceeds the uniform
`K / 2^l` whenever `K > 0` and `l ≥ 1`. -/
theorem block_excess (l K : ℕ) (hl : 1 ≤ l) (hK : 0 < K) : K / 2 ^ l < K := by
  have h2 : 1 < 2 ^ l := by
    have hp : (2 : ℕ) ^ 1 ≤ 2 ^ l := Nat.pow_le_pow_right (by norm_num) hl
    simp only [Nat.pow_one] at hp
    omega
  exact Nat.div_lt_self hK h2

/-! ## Toys -/

/-- `l = 2`, `K = 4`: `t = 0, 4, 8, 12`, all in the class `0`, fibre `4`. -/
theorem toy_fibre : ((Finset.range 4).filter
    (fun k => ((2 ^ 2 * k) * (2 ^ 2 * k) + 2 ^ 2 * k) % 2 ^ 2 = 0)).card = 4 := by
  decide

/-- The same against the uniform `4 / 4 = 1`. -/
theorem toy_excess : (4 : ℕ) / 2 ^ 2 < 4 := by norm_num

end D4Block
