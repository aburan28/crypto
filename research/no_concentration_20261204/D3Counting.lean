/-
  D3Counting.lean — the counting corollary of the D3 dispatch
  (HNC_ROADMAP §2, "D3 dispatch"): the item D3Dispatch.lean leaves to
  this file.

  Setting. `p = 2^b − 1` with `b ≥ 1`. The multiplier is `x₀ = 2^j` or
  its negative `−2^j mod p` (`mult b j s`, `s` the sign). The cube is the
  set of `b`-bit vectors whose bits on `F` are `c₀` (dimension
  `d = b − #F`). A pattern prescribes the bits of `x₀ • y mod p` on `Z`.

  Proved here:
    * `card_prescribed`, `card_cube_pattern`,
      `card_cube_pattern_of_not_consistent` — the number of vectors of a
      cube carrying a pattern that is read through a position bijection
      (abstract; `Consistent` means the pattern agrees with `c₀` on the
      frozen positions it touches).
    * `rot_testBit` — the k-th bit of the rotation of `y` is the bit of
      `y` at the rotated position `(k + (b − j)) % b`; `rotPerm` — those
      positions form a permutation of `Fin b`.
    * `pos_testBit`, `neg_testBit` — the bits of `x₀ • y mod p` are the
      bits of `y` at the rotated positions, complemented for the
      negative multiplier. This holds off the exceptional vectors
      `exc b s`: the all-ones vector (its product is `0`, not the
      all-ones rotation), and for the negative multiplier also the zero
      vector.
    * `d3_cube`, `d3_fibre`, `d3_fibre_empty`, `d3_fibre_of_degenerate` —
      the count on bit vectors (`Fin b → Bool`): `2 ^ (b − #F − m)`, or
      `0` when the pattern contradicts a frozen bit; the whole cube when
      `m = 0`.
    * `d3_count`, `d3_count_of_not_consistent` — **the exact count**
      `N b j s F Z c₀ c` of cube points whose product has the pattern
      `c` on `Z`. Let `m` be the number of pattern positions that fall
      on free bits. The exceptional vectors of the cube are counted on
      each side as they behave (their product is `0`):
      - If the pattern agrees with `c₀` wherever it touches `F`:
        `N + #{exceptional cube points with the rotated pattern}
           = 2^(d − m) + #{exceptional cube points with an all-false
           pattern on Z}`.
      - Otherwise `N` is the second exceptional count alone.
      Off the exceptional vectors the fibre is exactly `2^(d − m)`: the
      whole cube when `m = 0`, a `2^(−m)` fraction otherwise
      (`d3_count_of_forall_not_mem`, `d3_count_degenerate`).
    * `N_le` — `N ≤ 2^(d − m) + #(exc b s)` in every case.
    * `check_b3_*` — the b = 3 instance (p = 7, x = ±2, the whole cube,
      one pattern position), evaluated by the kernel.

  What is shown and what is not. The count is for one multiplier, one
  cube and one pattern; by commutativity of the product the same count
  holds for a cube with the other coordinate fixed. That the door-4
  chain's dispatch (`hdisp`) follows from these counts is not formalised
  here.

  Audit: see d3_counting_audit.log (standard axioms, no sorryAx).
-/

import D3Dispatch

open Classical

namespace D3Counting

/-! ## 1. Prescribing values -/

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- A function determined by its values on `K` is its values off `K`. -/
def restrictOff (K : Finset ι) (v : ι → Bool) :
    {y : ι → Bool // ∀ i ∈ K, y i = v i} ≃ ({i // i ∉ K} → Bool) where
  toFun y i := (y : ι → Bool) i
  invFun g :=
    ⟨fun i => if h : i ∈ K then v i else g ⟨i, h⟩, fun i hi => dif_pos hi⟩
  left_inv := by
    intro y
    apply Subtype.ext
    funext i
    show (if h : i ∈ K then v i else (y : ι → Bool) i) = (y : ι → Bool) i
    by_cases h : i ∈ K
    · rw [dif_pos h, y.2 i h]
    · rw [dif_neg h]
  right_inv := by
    intro g
    funext i
    show (if h : (i : ι) ∈ K then v i else g ⟨i, h⟩) = g i
    rw [dif_neg i.2]

lemma filter_not_eq_sdiff (K : Finset ι) :
    Finset.univ.filter (fun i => i ∉ K) = Finset.univ \ K := by
  ext i
  simp

/-- Prescribing the values of a Bool function on `K` leaves
`2 ^ (#ι − #K)` functions. -/
lemma card_prescribed (K : Finset ι) (v : ι → Bool) :
    Fintype.card {y : ι → Bool // ∀ i ∈ K, y i = v i} = 2 ^ ((Finset.univ \ K).card) := by
  rw [Fintype.card_congr (restrictOff K v), Fintype.card_fun, Fintype.card_bool,
    Fintype.card_subtype, filter_not_eq_sdiff]

/-! ## 2. A pattern read through a position bijection -/

/-- The pattern `c` on the positions `Z`, read through `π`, agrees with
the frozen bits `c₀` wherever it touches a frozen position. -/
def Consistent (π : ι ≃ ι) (F Z : Finset ι) (c₀ c : ι → Bool) : Prop :=
  ∀ k ∈ Z, π k ∈ F → c k = c₀ (π k)

/-- `y` lies in the cube (agrees with `c₀` on `F`) and has the pattern
`c` on `Z` (read through `π`). -/
def CubePattern (π : ι ≃ ι) (F Z : Finset ι) (c₀ c : ι → Bool) (y : ι → Bool) :
    Prop :=
  (∀ i ∈ F, y i = c₀ i) ∧ ∀ k ∈ Z, y (π k) = c k

/-- The prescribed values: the frozen bits, and the pattern off them. -/
def prescribed (π : ι ≃ ι) (F : Finset ι) (c₀ c : ι → Bool) (i : ι) : Bool :=
  if i ∈ F then c₀ i else c (π.symm i)

omit [Fintype ι] in
lemma prescribed_of_mem {i : ι} (hi : i ∈ F) : prescribed π F c₀ c i = c₀ i :=
  dif_pos hi

omit [Fintype ι] in
lemma prescribed_of_not_mem {i : ι} (hi : i ∉ F) : prescribed π F c₀ c i = c (π.symm i) :=
  dif_neg hi

omit [Fintype ι] in
lemma cubePattern_iff (h : Consistent π F Z c₀ c) (y : ι → Bool) :
    CubePattern π F Z c₀ c y ↔ ∀ i ∈ F ∪ Z.image π, y i = prescribed π F c₀ c i := by
  constructor
  · rintro ⟨hF, hZ⟩ i hi
    by_cases hf : i ∈ F
    · rw [prescribed_of_mem hf, hF i hf]
    · have hp : i ∈ Z.image π := by
        simpa [hf, or_false] using hi
      obtain ⟨k, hk, rfl⟩ := Finset.mem_image.mp hp
      rw [prescribed_of_not_mem hf, Equiv.symm_apply_apply]
      exact hZ k hk
  · intro hpres
    constructor
    · intro i hi
      exact (hpres i (by simp [hi])).trans (prescribed_of_mem hi)
    · intro k hk
      have hi : π k ∈ F ∪ Z.image π :=
        Finset.mem_union_right _ (Finset.mem_image.mpr ⟨k, hk, rfl⟩)
      rw [hpres (π k) hi]
      by_cases hf : π k ∈ F
      · rw [prescribed_of_mem hf]
        exact (h k hk hf).symm
      · rw [prescribed_of_not_mem hf, Equiv.symm_apply_apply]

/-- **The count.** When the pattern is consistent with the frozen bits it
touches, the fibre has `2 ^ (#ι − #(F ∪ π '' Z))` elements. -/
theorem card_cube_pattern (h : Consistent π F Z c₀ c) :
    Fintype.card {y : ι → Bool // CubePattern π F Z c₀ c y}
      = 2 ^ ((Finset.univ \ (F ∪ Z.image π)).card) := by
  rw [Fintype.card_congr (Equiv.subtypeEquivRight (cubePattern_iff h))]
  exact card_prescribed _ _

/-- When the pattern contradicts a frozen bit it touches, the fibre is
empty. -/
theorem card_cube_pattern_of_not_consistent (h : ¬ Consistent π F Z c₀ c) :
    Fintype.card {y : ι → Bool // CubePattern π F Z c₀ c y} = 0 := by
  unfold Consistent at h
  push_neg at h
  obtain ⟨k, hk, hkF, hkc⟩ := h
  rw [Fintype.card_eq_zero_iff]
  refine ⟨fun y => ?_⟩
  obtain ⟨yF, yZ⟩ := y.2
  exact hkc ((yZ k hk).symm.trans (yF _ hkF))

/-! ## 3. The bits of the rotation -/

open Nat D3

/-- **The bits of the rotation.** For a `b`-bit `y`, the `k`-th bit of
the `b`-bit rotation of `y` by `j` is the bit of `y` at the rotated
position `(k + (b - j)) % b`. -/
theorem rot_testBit (y j b k : ℕ) (hy : y < 2 ^ b) (hj : j ≤ b) (hk : k < b) :
    (rot y j b).testBit k = y.testBit ((k + (b - j)) % b) := by
  have hb : 0 < b := by omega
  have hpow : 0 < 2 ^ (b - j) := Nat.two_pow_pos _
  have hmlt : y % 2 ^ (b - j) < 2 ^ (b - j) := Nat.mod_lt _ hpow
  have htl : y / 2 ^ (b - j) < 2 ^ j := div_lt_pow b j y hj hy
  have hmod : (y % 2 ^ (b - j) * 2 ^ j + y / 2 ^ (b - j)) % 2 ^ j = y / 2 ^ (b - j) := by
    rw [Nat.mul_comm (y % 2 ^ (b - j)) (2 ^ j), Nat.add_comm,
      Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt htl]
  rw [Nat.testBit_eq_decide_div_mod_eq]
  show decide ((y % 2 ^ (b - j) * 2 ^ j + y / 2 ^ (b - j)) / 2 ^ k % 2 = 1) = _
  by_cases hkj : j ≤ k
  · -- the bit comes from the low `b - j` bits of `y`, shifted up by `j`
    have hmj : k - j < b - j := by omega
    have hchunk : y % 2 ^ (b - j) % 2 ^ (k - j) < 2 ^ (k - j) := Nat.mod_lt _ (Nat.two_pow_pos _)
    have hpowk : 2 ^ (k - j) * 2 ^ j = 2 ^ k := by
      rw [← Nat.pow_add]
      congr 1
      omega
    have hrest : y % 2 ^ (b - j) % 2 ^ (k - j) * 2 ^ j + y / 2 ^ (b - j) < 2 ^ k := by
      have h1 : (y % 2 ^ (b - j) % 2 ^ (k - j) + 1) * 2 ^ j ≤ 2 ^ (k - j) * 2 ^ j :=
        Nat.mul_le_mul_right _ (Nat.succ_le_of_lt hchunk)
      rw [hpowk, Nat.add_mul, Nat.one_mul] at h1
      linarith
    have hsplit :
        y % 2 ^ (b - j) * 2 ^ j + y / 2 ^ (b - j)
          = (y % 2 ^ (b - j) % 2 ^ (k - j) * 2 ^ j + y / 2 ^ (b - j))
              + 2 ^ k * (y % 2 ^ (b - j) / 2 ^ (k - j)) := by
      have hdm' : 2 ^ (k - j) * (y % 2 ^ (b - j) / 2 ^ (k - j)) * 2 ^ j
          + y % 2 ^ (b - j) % 2 ^ (k - j) * 2 ^ j = y % 2 ^ (b - j) * 2 ^ j := by
        conv_rhs => rw [← Nat.div_add_mod (y % 2 ^ (b - j)) (2 ^ (k - j)), Nat.add_mul]
      have hq : 2 ^ (k - j) * (y % 2 ^ (b - j) / 2 ^ (k - j)) * 2 ^ j
          = 2 ^ k * (y % 2 ^ (b - j) / 2 ^ (k - j)) := by
        rw [Nat.mul_right_comm, hpowk]
      rw [hq] at hdm'
      linarith
    have hdiv : (y % 2 ^ (b - j) * 2 ^ j + y / 2 ^ (b - j)) / 2 ^ k
        = y % 2 ^ (b - j) / 2 ^ (k - j) := by
      rw [hsplit, Nat.add_mul_div_left _ _ (Nat.two_pow_pos _), Nat.div_eq_of_lt hrest,
        Nat.zero_add]
    rw [hdiv, ← Nat.testBit_eq_decide_div_mod_eq, Nat.testBit_mod_two_pow, decide_eq_true hmj,
      Bool.true_and]
    have hpos : k + (b - j) = (k - j) + b := by omega
    rw [hpos, Nat.add_mod_right, Nat.mod_eq_of_lt (show k - j < b by omega)]
  · -- the bit is one of the high `j` bits of `y`
    have hkj' : k < j := by omega
    have h := Nat.testBit_mod_two_pow (y % 2 ^ (b - j) * 2 ^ j + y / 2 ^ (b - j)) j k
    rw [hmod, decide_eq_true hkj', Bool.true_and] at h
    rw [← Nat.testBit_eq_decide_div_mod_eq, ← h, Nat.testBit_div_two_pow]
    rw [Nat.mod_eq_of_lt (show k + (b - j) < b by omega)]

/-! ## 4. The rotated positions -/

/-- Adding `s`, reducing, then adding `t` and reducing again, returns `x`
when `s + t = b` and `x < b`. -/
lemma mod_add_add_mod (x s t b : ℕ) (hx : x < b) (hst : s + t = b) :
    ((x + s) % b + t) % b = x := by
  have hx' : x % b = x := Nat.mod_eq_of_lt hx
  have h : ((x + s) % b + t) ≡ x [MOD b] :=
    (Nat.ModEq.add_right t (Nat.mod_modEq (x + s) b)).trans
      (by
        show (x + s + t) % b = x % b
        rw [show x + s + t = x + b by omega, Nat.add_mod_right])
  exact Eq.trans h hx'

/-- **The rotated positions form a permutation** of `Fin b`. -/
def rotPerm (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) : Equiv.Perm (Fin b) where
  toFun k := ⟨((k : ℕ) + (b - j)) % b, Nat.mod_lt _ hb⟩
  invFun k := ⟨((k : ℕ) + j) % b, Nat.mod_lt _ hb⟩
  left_inv x := by
    apply Fin.ext
    show ((((x : ℕ) + (b - j)) % b + j) % b) = (x : ℕ)
    exact mod_add_add_mod (x : ℕ) (b - j) j b x.isLt (by omega)
  right_inv x := by
    apply Fin.ext
    show ((((x : ℕ) + j) % b + (b - j)) % b) = (x : ℕ)
    exact mod_add_add_mod (x : ℕ) j (b - j) b x.isLt (by omega)

@[simp] lemma rotPerm_apply (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (k : Fin b) :
    (rotPerm b j hb hj k : ℕ) = ((k : ℕ) + (b - j)) % b := rfl

/-- The bits of the rotation, indexed by `Fin b`. -/
theorem rot_testBit' (y j b : ℕ) (hb : 0 < b) (hj : j ≤ b) (hy : y < 2 ^ b) (k : Fin b) :
    (rot y j b).testBit (k : ℕ) = y.testBit (rotPerm b j hb hj k) := by
  rw [rotPerm_apply]
  exact rot_testBit y j b (k : ℕ) hy hj k.isLt

/-- The rotation is `0` only for `y = 0`. -/
lemma rot_ne_zero (b j y : ℕ) (hy : y ≠ 0) : rot y j b ≠ 0 := by
  intro h
  rw [rot] at h
  obtain ⟨h1, h2⟩ := Nat.add_eq_zero_iff.mp h
  rcases Nat.mul_eq_zero.mp h1 with h3 | h3
  · have hdm : 2 ^ (b - j) * (y / 2 ^ (b - j)) + y % 2 ^ (b - j) = y := Nat.div_add_mod y _
    rw [h2, h3, Nat.mul_zero, Nat.zero_add] at hdm
    exact hy hdm.symm
  · exact absurd h3 (Nat.two_pow_pos j).ne'

/-- Off the all-ones input the rotation misses the all-ones value. -/
lemma rot_lt_sub_one (b j y : ℕ) (hj : j ≤ b) (hy : y < 2 ^ b) (h1 : y ≠ 2 ^ b - 1) :
    rot y j b < 2 ^ b - 1 := by
  have hlt := rot_lt b j y hj hy
  have hmax := rot_max_imp_y_max b j y hj hy
  have hb : 0 < 2 ^ b := Nat.two_pow_pos b
  by_contra h
  omega

/-! ## 5. The bits of the product -/

/-- The D3 multipliers: `2 ^ j` (`s = false`), or its negative modulo
`2 ^ b − 1` (`s = true`). -/
def mult (b j : ℕ) (s : Bool) : ℕ :=
  if s then (2 ^ b - 1) - 2 ^ j % (2 ^ b - 1) else 2 ^ j

/-- **The positive multiplier.** For every `y < 2^b` other than the
all-ones value, the bits of `2^j • y mod (2^b − 1)` are the bits of `y`
at the rotated positions. -/
theorem pos_testBit (y j b k : ℕ) (hb : 0 < b) (hj : j ≤ b) (hy : y < 2 ^ b)
    (h1 : y ≠ 2 ^ b - 1) (hk : k < b) :
    (mult b j false * y % (2 ^ b - 1)).testBit k = y.testBit ((k + (b - j)) % b) := by
  show (2 ^ j * y % (2 ^ b - 1)).testBit k = _
  rw [mersenne_mod_eq_rot_of_ne b j y hb hj hy h1, rot_testBit y j b k hy hj hk]

/-- **The complement.** The bits of `2^b − 1 − u` are the complemented
bits of `u` (for `u < 2^b − 1`). -/
theorem sub_one_sub_testBit (b : ℕ) {u k : ℕ} (hu : u < 2 ^ b - 1) (hk : k < b) :
    ((2 ^ b - 1) - u).testBit k = !u.testBit k := by
  have hb : 0 < 2 ^ b := Nat.two_pow_pos b
  have heq : (2 ^ b - 1) - u = 2 ^ b - (u + 1) := by omega
  rw [heq, Nat.testBit_two_pow_sub_succ (by omega) k, decide_eq_true hk, Bool.true_and]

/-- **The negative multiplier's residue.** When `u = 2^j • y mod (2^b − 1)`
is nonzero, the product with `−2^j` is its complement `2^b − 1 − u`. -/
theorem mult_neg_mod (y j b : ℕ) (hb : 0 < b) (h0 : 2 ^ j * y % (2 ^ b - 1) ≠ 0) :
    ((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y % (2 ^ b - 1)
      = (2 ^ b - 1) - 2 ^ j * y % (2 ^ b - 1) := by
  have hb1 : 1 < 2 ^ b := Nat.one_lt_two_pow hb.ne'
  have hp : 0 < 2 ^ b - 1 := by omega
  have htp : 2 ^ j % (2 ^ b - 1) < 2 ^ b - 1 := Nat.mod_lt _ hp
  have hup : 2 ^ j * y % (2 ^ b - 1) < 2 ^ b - 1 := Nat.mod_lt _ hp
  have hpos : 0 < 2 ^ j * y % (2 ^ b - 1) := Nat.pos_of_ne_zero h0
  -- the two products sum to the multiple `(2^b − 1) * y`
  have hsum : ((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y + 2 ^ j % (2 ^ b - 1) * y
      = (2 ^ b - 1) * y := by
    rw [Nat.sub_mul, Nat.sub_add_cancel (Nat.mul_le_mul_right y htp.le)]
  have hmod : (((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y % (2 ^ b - 1)
      + 2 ^ j * y % (2 ^ b - 1)) % (2 ^ b - 1) = 0 := by
    rw [← Nat.mod_mul_mod (2 ^ j) y (2 ^ b - 1), ← Nat.add_mod, hsum, Nat.mul_mod_right]
  have hA : (((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y + 2 ^ j * y % (2 ^ b - 1))
      ≡ 0 [MOD 2 ^ b - 1] := by
    show (((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y + 2 ^ j * y % (2 ^ b - 1)) % (2 ^ b - 1)
      = 0 % (2 ^ b - 1)
    rw [Nat.add_mod, Nat.mod_eq_of_lt hup, hmod, Nat.zero_mod]
  have hB : ((2 ^ b - 1) - 2 ^ j * y % (2 ^ b - 1) + 2 ^ j * y % (2 ^ b - 1))
      ≡ 0 [MOD 2 ^ b - 1] := by
    show ((2 ^ b - 1) - 2 ^ j * y % (2 ^ b - 1) + 2 ^ j * y % (2 ^ b - 1)) % (2 ^ b - 1)
      = 0 % (2 ^ b - 1)
    rw [Nat.sub_add_cancel hup.le, Nat.mod_self, Nat.zero_mod]
  have hcong : ((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y
      ≡ (2 ^ b - 1) - 2 ^ j * y % (2 ^ b - 1) [MOD 2 ^ b - 1] :=
    (Nat.ModEq.add_right_cancel' (2 ^ j * y % (2 ^ b - 1)) (hB.trans hA.symm)).symm
  exact Eq.trans hcong (Nat.mod_eq_of_lt (Nat.sub_lt hp hpos))

/-- **The negative multiplier.** For every `y < 2^b` other than `0` and
the all-ones value, the bits of `−2^j • y mod (2^b − 1)` are the
complemented bits of `y` at the rotated positions. -/
theorem neg_testBit (y j b k : ℕ) (hb : 0 < b) (hj : j ≤ b) (hy : y < 2 ^ b)
    (h0 : y ≠ 0) (h1 : y ≠ 2 ^ b - 1) (hk : k < b) :
    (mult b j true * y % (2 ^ b - 1)).testBit k = !y.testBit ((k + (b - j)) % b) := by
  have hb1 : 1 < 2 ^ b := Nat.one_lt_two_pow hb.ne'
  have hp : 0 < 2 ^ b - 1 := by omega
  have hu0 : 2 ^ j * y % (2 ^ b - 1) ≠ 0 := by
    rw [mersenne_mod_eq_rot_of_ne b j y hb hj hy h1]
    exact rot_ne_zero b j y h0
  show ((((2 ^ b - 1) - 2 ^ j % (2 ^ b - 1)) * y % (2 ^ b - 1)).testBit k) = _
  rw [mult_neg_mod y j b hb hu0, sub_one_sub_testBit (b := b) (Nat.mod_lt _ hp) hk,
    mersenne_mod_eq_rot_of_ne b j y hb hj hy h1, rot_testBit y j b k hy hj hk]

/-! ## 6. The count on bit vectors -/

/-- The whole cube: the assignments agreeing with `c₀` on `F`. -/
theorem d3_cube (b : ℕ) (F : Finset (Fin b)) (c₀ : Fin b → Bool) :
    Fintype.card {y : Fin b → Bool // ∀ i ∈ F, y i = c₀ i} = 2 ^ (b - F.card) := by
  rw [Fintype.card_congr (restrictOff F c₀), Fintype.card_fun, Fintype.card_bool,
    Fintype.card_subtype, filter_not_eq_sdiff, Finset.card_sdiff, Finset.inter_univ,
    Finset.card_univ, Fintype.card_fin]

/-- **The fibre on bit vectors.** Over the cube that freezes `F` to the
bits of `c₀`, the vectors whose pattern at `Z`, read through the
rotation, is `c` number `2 ^ (b − #F − m)`, where `m` counts the
pattern positions that land on free bits — provided the pattern agrees
with the frozen bits it touches. -/
theorem d3_fibre (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) (h : Consistent (rotPerm b j hb hj) F Z c₀ c) :
    Fintype.card {y : Fin b → Bool // CubePattern (rotPerm b j hb hj) F Z c₀ c y}
      = 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card) := by
  rw [card_cube_pattern h]
  congr 1
  have hdis : Disjoint F (Z.image (rotPerm b j hb hj) \ F) := Finset.disjoint_sdiff
  have hu : F ∪ Z.image (rotPerm b j hb hj)
      = F ∪ (Z.image (rotPerm b j hb hj) \ F) := by
    ext k
    simp
  rw [Finset.card_sdiff, Finset.inter_univ, hu, Finset.card_union_of_disjoint hdis,
    Finset.card_univ, Fintype.card_fin]
  omega

/-- A pattern that contradicts a frozen bit it touches has an empty fibre. -/
theorem d3_fibre_empty (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) (h : ¬ Consistent (rotPerm b j hb hj) F Z c₀ c) :
    Fintype.card {y : Fin b → Bool // CubePattern (rotPerm b j hb hj) F Z c₀ c y} = 0 :=
  card_cube_pattern_of_not_consistent h

/-- **The degenerate sub-family.** If every pattern position hits a frozen
bit (and the pattern is consistent), the fibre is the whole cube. -/
theorem d3_fibre_of_degenerate (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) (h : Consistent (rotPerm b j hb hj) F Z c₀ c)
    (hall : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F) :
    Fintype.card {y : Fin b → Bool // CubePattern (rotPerm b j hb hj) F Z c₀ c y}
      = 2 ^ (b - F.card) := by
  rw [d3_fibre b j hb hj F Z c₀ c h]
  have himg : Z.image (rotPerm b j hb hj) \ F = ∅ :=
    Finset.sdiff_eq_empty_iff_subset.mpr (Finset.image_subset_iff.mpr hall)
  rw [himg]
  simp

/-! ## 7. From bit vectors to integers -/

/-- The `b`-bit vectors are the integers below `2 ^ b`. -/
def bitsEquiv (b : ℕ) : (Fin b → Bool) ≃ Fin (2 ^ b) where
  toFun v := ⟨Nat.ofBits v, Nat.ofBits_lt_two_pow v⟩
  invFun y i := (y : ℕ).testBit i
  left_inv v := by
    funext i
    exact Nat.testBit_ofBits_lt v (i : ℕ) i.isLt
  right_inv y := by
    apply Fin.ext
    show Nat.ofBits (fun i => (y : ℕ).testBit i) = (y : ℕ)
    rw [Nat.ofBits_testBit, Nat.mod_eq_of_lt y.isLt]

/-- The all-ones vector is the number `2 ^ b − 1`, and only it is. -/
theorem ones_ofBits (b : ℕ) : Nat.ofBits (fun _ : Fin b => true) = 2 ^ b - 1 := by
  apply Nat.eq_of_testBit_eq
  intro i
  rcases Nat.lt_or_ge i b with hi | hi
  · rw [Nat.testBit_ofBits_lt _ _ hi, Nat.testBit_two_pow_sub_one, decide_eq_true hi]
  · rw [Nat.testBit_ofBits_ge _ _ hi, Nat.testBit_two_pow_sub_one,
      decide_eq_false (Nat.not_lt.mpr hi)]

/-- The all-false vector is the number `0`, and only it is. -/
theorem zeros_ofBits (b : ℕ) : Nat.ofBits (fun _ : Fin b => false) = 0 := by
  apply Nat.eq_of_testBit_eq
  intro i
  rcases Nat.lt_or_ge i b with hi | hi
  · rw [Nat.testBit_ofBits_lt _ _ hi, Nat.zero_testBit]
  · rw [Nat.testBit_ofBits_ge _ _ hi, Nat.zero_testBit]

/-- Only the all-ones vector has the number `2 ^ b − 1`. -/
theorem eq_ones_of_ofBits {b : ℕ} {v : Fin b → Bool} (h : Nat.ofBits v = 2 ^ b - 1) :
    v = fun _ => true := by
  funext i
  have hb := Nat.testBit_ofBits_lt v (i : ℕ) i.isLt
  rw [h, Nat.testBit_two_pow_sub_one, decide_eq_true i.isLt] at hb
  exact hb.symm

/-- Only the all-false vector has the number `0`. -/
theorem eq_zeros_of_ofBits {b : ℕ} {v : Fin b → Bool} (h : Nat.ofBits v = 0) :
    v = fun _ => false := by
  funext i
  have hb := Nat.testBit_ofBits_lt v (i : ℕ) i.isLt
  rw [h, Nat.zero_testBit] at hb
  exact hb.symm

/-- **The exceptional vectors**: those whose product is `0` and not the
(complemented) rotation — the all-ones vector, and for the negative
multiplier also the zero vector. -/
def exc (b : ℕ) (s : Bool) : Finset (Fin b → Bool) :=
  if s then insert (fun _ => false) {fun _ => true} else {fun _ => true}

@[simp] lemma mem_exc_false (b : ℕ) (v : Fin b → Bool) :
    v ∈ exc b false ↔ v = fun _ => true := by
  simp [exc]

@[simp] lemma mem_exc_true (b : ℕ) (v : Fin b → Bool) :
    v ∈ exc b true ↔ (v = fun _ => false) ∨ (v = fun _ => true) := by
  simp [exc]

/-- There are at most two exceptional vectors. -/
lemma exc_card_le (b : ℕ) (s : Bool) : (exc b s).card ≤ 2 := by
  cases s
  · simp [exc]
  · rw [exc, if_pos rfl]
    have h : (insert (fun _ : Fin b => false)
        ({fun _ : Fin b => true} : Finset (Fin b → Bool))).card
        ≤ ({fun _ : Fin b => true} : Finset (Fin b → Bool)).card + 1 :=
      Finset.card_insert_le _ _
    simpa using h

/-- Membership in the cube: the bits on `F` are those of `c₀`. -/
def InCube (b : ℕ) (F : Finset (Fin b)) (c₀ : Fin b → Bool) (v : Fin b → Bool) : Prop :=
  ∀ i ∈ F, v i = c₀ i

/-- The product `x₀ • y mod (2 ^ b − 1)` has the pattern `c` on `Z`. -/
def HasPattern (b j : ℕ) (s : Bool) (Z : Finset (Fin b)) (c : Fin b → Bool) (y : ℕ) : Prop :=
  ∀ k ∈ Z, (mult b j s * y % (2 ^ b - 1)).testBit k = c k

/-- The rotated pattern: the bits of `v` at the rotated positions, with
the sign `s` — the pattern the product would have if its bits were the
(complemented) rotation. -/
def RotPattern (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (Z : Finset (Fin b))
    (c : Fin b → Bool) (v : Fin b → Bool) : Prop :=
  ∀ k ∈ Z, v (rotPerm b j hb hj k) = (s ^^ c k)

/-- **The D3 fibre count**: the integers `y < 2 ^ b` in the cube whose
product `x₀ • y mod (2 ^ b − 1)` has the pattern `c` on `Z`. -/
noncomputable def N (b j : ℕ) (s : Bool) (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool) : ℕ :=
  Fintype.card {y : Fin (2 ^ b) //
    InCube b F c₀ (fun i => (y : ℕ).testBit i) ∧ HasPattern b j s Z c (y : ℕ)}

lemma cube_iff (b : ℕ) (F : Finset (Fin b)) (c₀ : Fin b → Bool) (v : Fin b → Bool) :
    InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ↔ InCube b F c₀ v := by
  constructor
  · intro h i hi
    have h1 : (Nat.ofBits v).testBit (i : ℕ) = c₀ i := h i hi
    rw [Nat.testBit_ofBits_lt v _ i.isLt] at h1
    exact h1
  · intro h i hi
    exact (Nat.testBit_ofBits_lt v _ i.isLt).trans (h i hi)

/-- Off the exceptional vectors, the product's pattern is the rotated
pattern, and conversely. -/
lemma pattern_iff_of_not_mem (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (Z : Finset (Fin b))
    (c : Fin b → Bool) (v : Fin b → Bool) (hv : v ∉ exc b s) :
    HasPattern b j s Z c (Nat.ofBits v) ↔ RotPattern b j hb hj s Z c v := by
  have hy : Nat.ofBits v < 2 ^ b := Nat.ofBits_lt_two_pow v
  have hrw : ∀ k : Fin b, (Nat.ofBits v).testBit (((k : ℕ) + (b - j)) % b)
      = v (rotPerm b j hb hj k) :=
    fun k => Nat.testBit_ofBits_lt v _ (Nat.mod_lt _ hb)
  have hbit : ∀ k ∈ Z, (mult b j s * Nat.ofBits v % (2 ^ b - 1)).testBit (k : ℕ)
      = (s ^^ v (rotPerm b j hb hj k)) := by
    intro k hk
    cases s
    · have h1 : Nat.ofBits v ≠ 2 ^ b - 1 := fun h =>
        hv (mem_exc_false b v |>.mpr (eq_ones_of_ofBits h))
      rw [pos_testBit (Nat.ofBits v) j b (k : ℕ) hb hj hy h1 k.isLt, hrw k, Bool.false_xor]
    · have hnot : (v ≠ fun _ => false) ∧ (v ≠ fun _ => true) := by
        simpa only [mem_exc_true, not_or] using hv
      have h0 : Nat.ofBits v ≠ 0 := fun h => hnot.1 (eq_zeros_of_ofBits h)
      have h1 : Nat.ofBits v ≠ 2 ^ b - 1 := fun h => hnot.2 (eq_ones_of_ofBits h)
      rw [neg_testBit (Nat.ofBits v) j b (k : ℕ) hb hj hy h0 h1 k.isLt, hrw k, Bool.true_xor]
  constructor
  · intro h k hk
    have h1 := h k hk
    rw [hbit k hk] at h1
    cases s
    · simpa only [Bool.false_xor] using h1
    · cases hv : v (rotPerm b j hb hj k) <;> cases hc : c k <;> simp_all
  · intro h k hk
    rw [hbit k hk, h k hk]
    cases s <;> simp

/-- On the exceptional vectors the product is `0`, so the pattern is met
exactly when it is all `false` on `Z`. -/
lemma pattern_iff_of_mem (b j : ℕ) (s : Bool) (Z : Finset (Fin b)) (c : Fin b → Bool)
    (v : Fin b → Bool) (hv : v ∈ exc b s) :
    HasPattern b j s Z c (Nat.ofBits v) ↔ ∀ k ∈ Z, c k = false := by
  have hzero : mult b j s * Nat.ofBits v % (2 ^ b - 1) = 0 := by
    cases s
    · have hv' : v = fun _ => true := (mem_exc_false b v).mp hv
      subst hv'
      rw [ones_ofBits, Nat.mul_mod_left]
    · rcases (mem_exc_true b v).mp hv with rfl | rfl
      · rw [zeros_ofBits, Nat.mul_zero, Nat.zero_mod]
      · rw [ones_ofBits, Nat.mul_mod_left]
  constructor
  · intro h k hk
    have h1 : (mult b j s * Nat.ofBits v % (2 ^ b - 1)).testBit (k : ℕ) = c k := h k hk
    rw [hzero, Nat.zero_testBit] at h1
    exact h1.symm
  · intro h k hk
    show (mult b j s * Nat.ofBits v % (2 ^ b - 1)).testBit (k : ℕ) = c k
    rw [hzero, Nat.zero_testBit, h k hk]

/-- `InCube ∧ RotPattern` is `CubePattern` through the rotation. -/
def patternEquiv (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v}
      ≃ {y // CubePattern (rotPerm b j hb hj) F Z c₀ (fun k => s ^^ c k) y} :=
  Equiv.subtypeEquivRight fun _ => Iff.rfl

/-! ## 8. Splitting a count by a finite set of exceptions -/

section
variable {α : Type*} [Fintype α] [DecidableEq α]

/-- A conjunction of two predicates, flattened onto a subtype. -/
def flattenEquiv (p q : α → Prop) : {x // p x ∧ q x} ≃ {x : {x // p x} // q (x : α)} where
  toFun x := ⟨⟨x, x.2.1⟩, x.2.2⟩
  invFun x := ⟨((x : {x // p x}) : α), x.1.2, x.2⟩
  left_inv _ := rfl
  right_inv _ := rfl

/-- The points of `E` that satisfy `p`, as a subtype of `E`. -/
def subEquiv (E : Finset α) (p : α → Prop) :
    {x // p x ∧ x ∈ E} ≃ {x : {x // x ∈ E} // p (x : α)} where
  toFun x := ⟨⟨x, x.2.2⟩, x.2.1⟩
  invFun x := ⟨((x : {x // x ∈ E}) : α), x.2, x.1.2⟩
  left_inv _ := rfl
  right_inv _ := rfl

/-- **Splitting off a finite set of exceptions**: the points satisfying
`p` are the points off `E` plus the points of `E` that satisfy `p`. -/
def splitEquiv (E : Finset α) (p : α → Prop) :
    {x // p x} ≃ ({x // p x ∧ x ∉ E} ⊕ {x // p x ∧ x ∈ E}) := by
  have e1 : {x // p x}
      ≃ ({a : {x // p x} // (a : α) ∉ E} ⊕ {a : {x // p x} // ¬ ((a : α) ∉ E)}) :=
    (Equiv.sumCompl (fun x : {x // p x} => (x : α) ∉ E)).symm
  have e2 : {a : {x // p x} // (a : α) ∉ E} ≃ {x // p x ∧ x ∉ E} :=
    (flattenEquiv p (fun x => x ∉ E)).symm
  have e3 : {a : {x // p x} // ¬ ((a : α) ∉ E)} ≃ {x // p x ∧ x ∈ E} :=
    (Equiv.subtypeEquivRight fun _ => not_not).trans (flattenEquiv p (fun x => x ∈ E)).symm
  exact e1.trans (e2.sumCongr e3)

/-- **Splitting off a finite set of exceptions**, counted. -/
theorem card_split_finset (E : Finset α) (p : α → Prop) :
    Fintype.card {x // p x}
      = Fintype.card {x // p x ∧ x ∉ E} + Fintype.card {x // p x ∧ x ∈ E} := by
  rw [Fintype.card_congr (splitEquiv E p), Fintype.card_sum]

end

/-- **The split, for the product's fibre on bit vectors**: off the
exceptional set, plus the exceptional vectors. -/
lemma split_product (b j : ℕ) (s : Bool) (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool) :
    Fintype.card {v : Fin b → Bool //
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits v)}
      = Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∉ exc b s}
        + Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∈ exc b s} := by
  have e : {v : Fin b → Bool //
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits v)}
      ≃ ({x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∉ exc b s}
        ⊕ {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∈ exc b s}) :=
    splitEquiv (exc b s) (fun v : Fin b → Bool =>
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits v))
  rw [Fintype.card_congr e, Fintype.card_sum]

/-- **The split, for the rotated pattern's fibre**: off the exceptional
set, plus the exceptional vectors. -/
lemma split_pattern (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    Fintype.card {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v}
      = Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∉ exc b s}
        + Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∈ exc b s} := by
  have e : {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v}
      ≃ ({x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∉ exc b s}
        ⊕ {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∈ exc b s}) :=
    splitEquiv (exc b s)
      (fun v : Fin b → Bool => InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v)
  rw [Fintype.card_congr e, Fintype.card_sum]

/-- A conjunction with a side condition, rewritten under it. -/
lemma and_right_congr {a b c : Prop} (h : a → (b ↔ c)) : (b ∧ a) ↔ (c ∧ a) := by
  constructor
  · rintro ⟨hb, ha⟩
    exact ⟨(h ha).mp hb, ha⟩
  · rintro ⟨hc, ha⟩
    exact ⟨(h ha).mpr hc, ha⟩

/-- Off the exceptional vectors, the product's cube-and-pattern is the
rotated pattern's, and conversely. -/
lemma prod_iff_of_not_mem (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) (v : Fin b → Bool) (hv : v ∉ exc b s) :
    (InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits v))
      ↔ (InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v) := by
  rw [cube_iff, pattern_iff_of_not_mem b j hb hj s Z c v hv]

/-- Off the exceptional set, the product's fibre is the rotated pattern's
fibre. -/
def offEquiv (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∉ exc b s}
      ≃ {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∉ exc b s} :=
  Equiv.subtypeEquivRight fun v =>
    and_right_congr fun hv => prod_iff_of_not_mem b j hb hj s F Z c₀ c v hv

/-- The exceptional part of the product's fibre: the exceptional vectors
of the cube whose pattern is all `false` on `Z` (their product is `0`). -/
def excProductEquiv (b j : ℕ) (s : Bool) (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool) :
    {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∈ exc b s}
      ≃ {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} := by
  have e1 : {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∈ exc b s}
      ≃ {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ (fun i => (Nat.ofBits (e : Fin b → Bool)).testBit i)
        ∧ HasPattern b j s Z c (Nat.ofBits (e : Fin b → Bool))} :=
    subEquiv (exc b s) (fun v : Fin b → Bool =>
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits v))
  have e2 : {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ (fun i => (Nat.ofBits (e : Fin b → Bool)).testBit i)
        ∧ HasPattern b j s Z c (Nat.ofBits (e : Fin b → Bool))}
      ≃ {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} :=
    Equiv.subtypeEquivRight fun e : {e : Fin b → Bool // e ∈ exc b s} =>
      and_congr (cube_iff b F c₀ (e : Fin b → Bool))
        (pattern_iff_of_mem b j s Z c (e : Fin b → Bool) e.2)
  exact e1.trans e2

/-- The exceptional part of the rotated pattern's fibre. -/
def excPatternEquiv (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    {x : Fin b → Bool // (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∈ exc b s}
      ≃ {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e} :=
  subEquiv (exc b s) (fun v : Fin b → Bool => InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v)

/-! ## 9. The exact count -/

/-- **The fibre count, moved to bit vectors.** The product's fibre is the
rotated pattern's fibre off the exceptional vectors, plus the
exceptional vectors that lie in the cube and whose pattern is all `false`
on `Z` (their product is `0`). -/
theorem N_eq (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    N b j s F Z c₀ c
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e}
      = Fintype.card {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v}
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} := by
  have e1 : {v : Fin b → Bool //
      InCube b F c₀ (fun i => ((bitsEquiv b v : Fin (2 ^ b)) : ℕ).testBit i)
        ∧ HasPattern b j s Z c ((bitsEquiv b v : Fin (2 ^ b)) : ℕ)}
      ≃ {y : Fin (2 ^ b) //
      InCube b F c₀ (fun i => (y : ℕ).testBit i) ∧ HasPattern b j s Z c (y : ℕ)} :=
    Equiv.subtypeEquiv (bitsEquiv b) (fun _ => Iff.rfl)
  have e2 : {v : Fin b → Bool //
      InCube b F c₀ (fun i => ((bitsEquiv b v : Fin (2 ^ b)) : ℕ).testBit i)
        ∧ HasPattern b j s Z c ((bitsEquiv b v : Fin (2 ^ b)) : ℕ)}
      ≃ {v : Fin b → Bool //
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i)
        ∧ HasPattern b j s Z c (Nat.ofBits v)} :=
    Equiv.subtypeEquivRight fun _ => Iff.rfl
  have hN : N b j s F Z c₀ c = Fintype.card {v : Fin b → Bool //
      InCube b F c₀ (fun i => (Nat.ofBits v).testBit i)
        ∧ HasPattern b j s Z c (Nat.ofBits v)} :=
    Eq.trans (Fintype.card_congr e1.symm) (Fintype.card_congr e2)
  have hs := split_product b j s F Z c₀ c
  have hOff : Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∉ exc b s}
      = Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∉ exc b s} :=
    Fintype.card_congr (offEquiv b j hb hj s F Z c₀ c)
  have hB : Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ (fun i => (Nat.ofBits x).testBit i) ∧ HasPattern b j s Z c (Nat.ofBits x))
        ∧ x ∈ exc b s}
      = Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} :=
    Fintype.card_congr (excProductEquiv b j s F Z c₀ c)
  have hs2 := split_pattern b j hb hj s F Z c₀ c
  have hA : Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∈ exc b s}
      = Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e} :=
    Fintype.card_congr (excPatternEquiv b j hb hj s F Z c₀ c)
  rw [hN, hs, hOff, hB, hs2, hA]
  ring

/-- **The D3 counting corollary, exact form.** `N` counts the cube points
whose product has the pattern `c` on `Z`. If the pattern agrees with the
frozen bits wherever it touches them, then, up to the exceptional
vectors, the fibre is `2 ^ (b − #F − m)`, where `m` counts the pattern
positions that fall on free bits. The exceptional vectors are counted on
each side as they behave: their product is `0`. -/
theorem d3_count (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool)
    (h : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k)) :
    N b j s F Z c₀ c
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e}
      = 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card)
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} := by
  have h1 := N_eq b j hb hj s F Z c₀ c
  have h2 : Fintype.card {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v}
      = 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card) :=
    Eq.trans (Fintype.card_congr (patternEquiv b j hb hj s F Z c₀ c))
      (d3_fibre b j hb hj F Z c₀ (fun k => s ^^ c k) h)
  rw [h2] at h1
  exact h1

/-- If the pattern contradicts a frozen bit it touches, only exceptional
vectors can lie in the fibre. -/
theorem d3_count_of_not_consistent (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool)
    (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool)
    (h : ¬ ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k)) :
    N b j s F Z c₀ c
      = Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} := by
  have h1 := N_eq b j hb hj s F Z c₀ c
  have h2 : Fintype.card {v // InCube b F c₀ v ∧ RotPattern b j hb hj s Z c v} = 0 :=
    Eq.trans (Fintype.card_congr (patternEquiv b j hb hj s F Z c₀ c))
      (d3_fibre_empty b j hb hj F Z c₀ (fun k => s ^^ c k) h)
  have hs := split_pattern b j hb hj s F Z c₀ c
  have hA : Fintype.card {x : Fin b → Bool //
      (InCube b F c₀ x ∧ RotPattern b j hb hj s Z c x) ∧ x ∈ exc b s}
      = Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e} :=
    Fintype.card_congr (excPatternEquiv b j hb hj s F Z c₀ c)
  rw [h2, hA] at hs
  obtain ⟨_, hA0⟩ := Nat.add_eq_zero_iff.mp hs.symm
  rw [hA0, Nat.add_zero, h2, Nat.zero_add] at h1
  exact h1

/-! ## 10. Corollaries -/

/-- **The roadmap's statement.** For a cube that contains no exceptional
vector, the fibre is exactly `2 ^ (b − #F − m)` when the pattern agrees
with the frozen bits it touches. -/
theorem d3_count_of_forall_not_mem (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool)
    (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool)
    (hdis : ∀ e ∈ exc b s, ¬ InCube b F c₀ e)
    (h : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k)) :
    N b j s F Z c₀ c = 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card) := by
  have h1 := d3_count b j hb hj s F Z c₀ c h
  have hz1 : Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e} = 0 :=
    Fintype.card_eq_zero_iff.mpr ⟨fun x => absurd x.2.1 (hdis _ x.1.2)⟩
  have hz2 : Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} = 0 :=
    Fintype.card_eq_zero_iff.mpr ⟨fun x => absurd x.2.1 (hdis _ x.1.2)⟩
  rw [hz1, hz2, Nat.add_zero] at h1
  exact h1

/-- For a cube that contains no exceptional vector, a pattern that
contradicts a frozen bit it touches has an empty fibre. -/
theorem d3_count_empty_of_forall_not_mem (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool)
    (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool)
    (hdis : ∀ e ∈ exc b s, ¬ InCube b F c₀ e)
    (h : ¬ ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k)) :
    N b j s F Z c₀ c = 0 := by
  rw [d3_count_of_not_consistent b j hb hj s F Z c₀ c h]
  exact Fintype.card_eq_zero_iff.mpr ⟨fun x => absurd x.2.1 (hdis _ x.1.2)⟩

/-- **The degenerate sub-family.** When every pattern position hits a
frozen bit (`m = 0`) and the pattern agrees with the frozen bits, the
fibre is the whole cube, up to the exceptional vectors. -/
theorem d3_count_degenerate (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool)
    (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool)
    (h : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k))
    (hall : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F) :
    N b j s F Z c₀ c
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ RotPattern b j hb hj s Z c e}
      = 2 ^ (b - F.card)
        + Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} := by
  have h1 := d3_count b j hb hj s F Z c₀ c h
  have himg : Z.image (rotPerm b j hb hj) \ F = ∅ :=
    Finset.sdiff_eq_empty_iff_subset.mpr (Finset.image_subset_iff.mpr hall)
  rw [himg, Finset.card_empty, Nat.sub_zero] at h1
  exact h1

/-- **The bound.** The fibre never exceeds the uniform count by more than
the number of exceptional vectors. -/
theorem N_le (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (F Z : Finset (Fin b))
    (c₀ c : Fin b → Bool) :
    N b j s F Z c₀ c
      ≤ 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card) + (exc b s).card := by
  have hB : Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
      InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} ≤ (exc b s).card := by
    have h1 : Fintype.card {e : {e : Fin b → Bool // e ∈ exc b s} //
        InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false}
        ≤ Fintype.card {e : Fin b → Bool // e ∈ exc b s} :=
      Fintype.card_le_of_injective
        (fun x :
          {e : {e : Fin b → Bool // e ∈ exc b s} // InCube b F c₀ e ∧ ∀ k ∈ Z, c k = false} =>
          (x.1 : {e : Fin b → Bool // e ∈ exc b s}))
        (fun a b h => Subtype.ext h)
    rw [Fintype.card_coe] at h1
    exact h1
  obtain ⟨P, hP⟩ : ∃ P : ℕ, P = 2 ^ (b - F.card - (Z.image (rotPerm b j hb hj) \ F).card) :=
    ⟨_, rfl⟩
  rw [← hP]
  by_cases h : ∀ k ∈ Z, rotPerm b j hb hj k ∈ F → (s ^^ c k) = c₀ (rotPerm b j hb hj k)
  · have h1 := d3_count b j hb hj s F Z c₀ c h
    rw [← hP] at h1
    omega
  · have h1 := d3_count_of_not_consistent b j hb hj s F Z c₀ c h
    omega


/-! ## 11. A check at b = 3, by kernel reduction

The instances below are declared after the main development, so they play
no part in its elaboration; they make the fibre count computable at a
fixed size. -/

/-- The cube predicate is decidable (by enumeration of `F`). -/
instance decInCube (b : ℕ) (F : Finset (Fin b)) (c₀ v : Fin b → Bool) :
    Decidable (InCube b F c₀ v) := by
  unfold InCube
  infer_instance

/-- The product's pattern is decidable. -/
instance decHasPattern (b j : ℕ) (s : Bool) (Z : Finset (Fin b)) (c : Fin b → Bool) (y : ℕ) :
    Decidable (HasPattern b j s Z c y) := by
  unfold HasPattern
  infer_instance

/-- The rotated pattern is decidable. -/
instance decRotPattern (b j : ℕ) (hb : 0 < b) (hj : j ≤ b) (s : Bool) (Z : Finset (Fin b))
    (c v : Fin b → Bool) : Decidable (RotPattern b j hb hj s Z c v) := by
  unfold RotPattern
  infer_instance

/-- `Fintype.card` does not depend on the instance (the instance type is a
subsingleton). This swaps `N`'s classical instance for a computable one. -/
lemma card_inst {α : Type*} (I I' : Fintype α) : @Fintype.card α I = @Fintype.card α I' :=
  congrArg (fun J : Fintype α => @Fintype.card α J) (Subsingleton.elim I I')

/-- `N` as the size of a Finset of integers. -/
lemma N_eq_card (b j : ℕ) (s : Bool) (F Z : Finset (Fin b)) (c₀ c : Fin b → Bool) :
    N b j s F Z c₀ c
      = ((Finset.univ : Finset (Fin (2 ^ b))).filter (fun y : Fin (2 ^ b) =>
          InCube b F c₀ (fun i => (y : ℕ).testBit i)
            ∧ HasPattern b j s Z c (y : ℕ))).card := by
  unfold N
  rw [card_inst _ (inferInstance : Fintype {y : Fin (2 ^ b) //
    InCube b F c₀ (fun i => (y : ℕ).testBit i) ∧ HasPattern b j s Z c (y : ℕ)})]
  exact Fintype.card_subtype _

/-- **A check at `b = 3`.** `p = 7`, `x = 2`, the whole cube, one pattern
position: the fibre has 3 points for a `true` bit and 5 for a `false`
one, where the rotation alone would give 4 and 4 — the all-ones vector is
the difference, its product being `0`. -/
theorem check_b3_pos_true : N 3 1 false ∅ {0} (fun _ => true) (fun _ => true) = 3 := by
  rw [N_eq_card]
  decide

theorem check_b3_pos_false : N 3 1 false ∅ {0} (fun _ => true) (fun _ => false) = 5 := by
  rw [N_eq_card]
  decide

/-- The same for the negative multiplier `−2 ≡ 5 (mod 7)`: here the zero
vector is exceptional too, and for a `false` bit the two exceptions fall
on different sides (5 = 4 − 1 + 2). -/
theorem check_b3_neg_true : N 3 1 true ∅ {0} (fun _ => true) (fun _ => true) = 3 := by
  rw [N_eq_card]
  decide

theorem check_b3_neg_false : N 3 1 true ∅ {0} (fun _ => true) (fun _ => false) = 5 := by
  rw [N_eq_card]
  decide

/-- **`d3_count` at `b = 3`**, `x = 2`, whole cube, one pattern position:
the general theorem specializes to this identity. The one exceptional
vector of the cube (all ones) carries the rotated pattern, and the
uniform count is `2 ^ (3 − 0 − 1) = 4`. -/
theorem check_b3_count :
    N 3 1 false ∅ {0} (fun _ => true) (fun _ => true)
        + Fintype.card {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
          InCube 3 ∅ (fun _ => true) e
            ∧ RotPattern 3 1 (by decide) (by decide) false {0} (fun _ => true) e}
      = 2 ^ (3 - (∅ : Finset (Fin 3)).card
          - (({0} : Finset (Fin 3)).image (rotPerm 3 1 (by decide) (by decide)) \ ∅).card)
        + Fintype.card {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
          InCube 3 ∅ (fun _ => true) e
            ∧ ∀ k ∈ ({0} : Finset (Fin 3)), (fun _ => true) k = false}
      := by
  have h := d3_count 3 1 (by decide) (by decide) false ∅ {0} (fun _ => true) (fun _ => true)
    (by simp)
  rw [card_inst (α := {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
      InCube 3 ∅ (fun _ => true) e
        ∧ RotPattern 3 1 (by decide) (by decide) false {0} (fun _ => true) e}) _ inferInstance,
    card_inst (α := {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
      InCube 3 ∅ (fun _ => true) e
        ∧ ∀ k ∈ ({0} : Finset (Fin 3)), (fun _ => true) k = false}) _ inferInstance,
    N_eq_card, Fintype.card_subtype, Fintype.card_subtype] at h
  rw [N_eq_card, Fintype.card_subtype, Fintype.card_subtype]
  exact h

/-- The same identity, evaluated by the kernel: `3 + 1 = 4 + 0`. -/
theorem check_b3_count_decide :
    N 3 1 false ∅ {0} (fun _ => true) (fun _ => true)
        + Fintype.card {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
          InCube 3 ∅ (fun _ => true) e
            ∧ RotPattern 3 1 (by decide) (by decide) false {0} (fun _ => true) e}
      = 2 ^ (3 - (∅ : Finset (Fin 3)).card
          - (({0} : Finset (Fin 3)).image (rotPerm 3 1 (by decide) (by decide)) \ ∅).card)
        + Fintype.card {e : {e : Fin 3 → Bool // e ∈ exc 3 false} //
          InCube 3 ∅ (fun _ => true) e
            ∧ ∀ k ∈ ({0} : Finset (Fin 3)), (fun _ => true) k = false}
      := by
  rw [N_eq_card, Fintype.card_subtype, Fintype.card_subtype]
  decide

end D3Counting
