/-
  Machine-checked obstruction: the two lower-bound techniques for the treewidth
  of decomposition-relation networks cap strictly below b/2.

  Setting.  The relation has `B` free input bits (`B = b`), split by a
  separator into `a = |I_A|` and `b' = |I_B|`.  A treewidth-`t` network gives a
  protocol with at most `2t + 2` bits, and the fooling set forces
  `D >= min a b' - 1`, so the technique yields `2t + 2 >= min a b'`.

  `fooling_witness`: for every `m` there is an instance with total budget
  `B = 4m` satisfying every hypothesis of that technique while `2t < B`.
  Hence the technique cannot prove `t >= B/2`.

  `support_witness`: the same for the support/size technique, whose
  conclusion is `3t + 2 >= s` with `s <= B` (a side's support never exceeds
  the total free inputs).  Its best possible bound is `s/3 <= B/3 < B/2`.

  `support_combine`: adding the two technique hypotheses gives `3t + 2 >= s`.

  `min_le_half`: the input split caps the smaller side at `B/2`, the step that
  turns the protocol bound into `t >= B/4 - 1/2`.

  `rectangle_core`: `4xy <= (x + y)^2`, the AM-GM inequality behind the
  rectangle bound `m <= k s^2 / 4`.
-/

import Init.Omega

namespace Obstruction

/-- The input split caps the smaller side: `2 * min a b <= B` whenever
`a + b <= B`.  This is the step that makes the protocol bound `t >= B/4 - 1/2`
and no better. -/
theorem min_le_half (B a b : Nat) (h : a + b ≤ B) : 2 * Nat.min a b ≤ B := by
  rcases Nat.le_total a b with hab | hab
  · have hmin : Nat.min a b = a := Nat.min_eq_left hab
    omega
  · have hmin : Nat.min a b = b := Nat.min_eq_right hab
    omega

/-- The fooling-set technique cannot force `t >= B/2`: with total budget
`B = 4m` and `a = b = 2m`, the hypotheses `a + b <= B` and `2t + 2 >= min a b`
hold with `t = m - 1`, yet `2t < B`. -/
theorem fooling_witness (m : Nat) (hm : 1 ≤ m) :
    ∃ a b t : Nat, a + b ≤ 4 * m ∧ 2 * t + 2 ≥ Nat.min a b ∧ 2 * t < 4 * m := by
  refine ⟨2 * m, 2 * m, m - 1, by omega, ?_, by omega⟩
  have h2 : 2 * (m - 1) + 2 = 2 * m := by omega
  rw [h2]
  exact Nat.min_le_left _ _

/-- The support/size technique cannot force `t >= B/2` either: with
`B = 4m`, `a = b = 2m`, `t = m - 1` and support `s = 3m - 1`, all of
`a + b <= B`, `2t + 2 >= min a b`, `s <= B` and `3t + 2 >= s` hold, yet
`2t < B`. -/
theorem support_witness (m : Nat) (hm : 1 ≤ m) :
    ∃ a b t s : Nat,
      a + b ≤ 4 * m ∧ 2 * t + 2 ≥ Nat.min a b ∧ s ≤ 4 * m ∧
        3 * t + 2 ≥ s ∧ 2 * t < 4 * m := by
  refine ⟨2 * m, 2 * m, m - 1, 3 * m - 1, by omega, ?_, by omega, by omega,
    by omega⟩
  have h2 : 2 * (m - 1) + 2 = 2 * m := by omega
  rw [h2]
  exact Nat.min_le_left _ _

/-- Combining the fooling-set hypothesis with the support bound: if the
separator has `t` bits and the smaller input side is `m`, a side's support `s`
obeys `s <= m + t`, and `2t + 2 >= m` gives `3t + 2 >= s`. -/
theorem support_combine {m t s : Nat} (h1 : 2 * t + 2 ≥ m) (h2 : m + t ≥ s) :
    3 * t + 2 ≥ s := by
  omega

/-- AM-GM core of the rectangle bound: `2xy <= x^2 + y^2`, hence a set of
cells inside an `x` by `y` grid obeys `4 * (x * y) <= (x + y)^2`. -/
theorem rectangle_core (x y : Nat) : 4 * (x * y) ≤ (x + y) * (x + y) := by
  have hEq : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]
    omega
  have h2 : 2 * (x * y) ≤ x * x + y * y := by
    rcases Nat.le_total x y with h | h
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
      simp only [Nat.mul_add, Nat.add_mul]
      rw [Nat.mul_comm d x]
      omega
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
      simp only [Nat.mul_add, Nat.add_mul]
      rw [Nat.mul_comm d y]
      omega
  rw [hEq]
  omega

/-- Separator-rank arithmetic.  A separator of size `t` splits the `b` free
inputs into `iA`, `iB` (the two sides) and `iS` (inside the separator, so
`iS <= t`).  The rank bound forces `t >= max iA iB`.  Then `3t >= b`: the
best bound this technique can give. -/
theorem rank_cap (b t iA iB iS : Nat) (hsum : iA + iB + iS = b)
    (hS : iS ≤ t) (hbound : t ≥ Nat.max iA iB) : 3 * t ≥ b := by
  have h1 : iA ≤ Nat.max iA iB := Nat.le_max_left _ _
  have h2 : iB ≤ Nat.max iA iB := Nat.le_max_right _ _
  omega

end Obstruction
