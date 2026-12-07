/-
  The lopsided-separator arithmetic for the `tw >= b/2` question.

  Setting.  A relation network has `b` free input bits.  A separator `S` of
  size `t` splits the variables into `A`, `B`; the free input bits split as
  `iA` (feeding only A), `iB` (feeding only B), `iS` (inside S, hence visible
  to both sides), with `iA + iB + iS = b` and `iS <= t`.

  Rank bound (Appendix H): the projected solution matrix has rank
  `2^{max iA iB}` and rank `<= 2^t`, hence `t >= max iA iB`.  Therefore

      2t + iS >= b,        and with iS <= t,   3t >= b.

  The b/2 bound is exactly the case `iS = 0`:

      t >= max iA iB >= (iA + iB)/2 = b/2.

  The gap is `iS/2`: a separator carrying `iS` input bits weakens the rank
  bound from `b/2` to `(b - iS)/2`.  This is the lopsided escape.
-/

import Mathlib

namespace Lopsided

/-- Rank bound with the separator's input bits: `2t + iS >= b`. -/
theorem rank_lower (b t iA iB iS : Nat) (hsum : iA + iB + iS = b)
    (hbound : t ≥ Nat.max iA iB) : 2 * t + iS ≥ b := by
  have h1 : iA ≤ Nat.max iA iB := Nat.le_max_left _ _
  have h2 : iB ≤ Nat.max iA iB := Nat.le_max_right _ _
  omega

/-- If the separator carries no free input bits (`iS = 0`), the rank bound is
exactly `t >= b/2`. -/
theorem half_of_no_separator_inputs (b t iA iB : Nat) (hsum : iA + iB = b)
    (hbound : t ≥ Nat.max iA iB) : 2 * t ≥ b := by
  have h1 : iA ≤ Nat.max iA iB := Nat.le_max_left _ _
  have h2 : iB ≤ Nat.max iA iB := Nat.le_max_right _ _
  omega

/-- The general rank cap: `3t >= b` (the best the rank technique gives when
the separator may carry input bits). -/
theorem lopsided_rank_cap (b t iA iB iS : Nat) (hsum : iA + iB + iS = b)
    (hS : iS ≤ t) (hbound : t ≥ Nat.max iA iB) : 3 * t ≥ b := by
  have h1 : iA ≤ Nat.max iA iB := Nat.le_max_left _ _
  have h2 : iB ≤ Nat.max iA iB := Nat.le_max_right _ _
  omega

/-! ## The output-range bound (the new ingredient)

If the output gate lies on the B side, then B's computation depends only on its
`iB` free input bits and the `t` separator bits, so its output can take at most
`2^{iB+t}` values.  If the function's image has log-size `R`, then

    iB + t >= R.

Combined with the rank bound `t >= iB`, this gives `t >= R/2` for every
separator, regardless of `iA` or `iS`: the lopsided escape cannot weaken both
bounds at once. -/

/-- Range bound: B sees at most `iB + t` bits, so `iB + t >= R`. -/
theorem range_bound (iB t R : Nat) (himage : iB + t ≥ R) : t ≥ R - iB := by
  omega

/-- Two-bound core: rank gives `t >= iB`, range gives `iB + t >= R`; hence
`2t >= R`, i.e. `t >= R/2`.  No hypothesis on `iA` or `iS` is needed — this is
why the lopsided separator cannot escape. -/
theorem output_range_half (t iB R : Nat) (hrank : t ≥ iB) (hrange : iB + t ≥ R) :
    2 * t ≥ R := by
  omega

/-- With full coverage (`R = b`), the two bounds give exactly `2t >= b`. -/
theorem full_coverage_half (b t iB : Nat) (hrank : t ≥ iB)
    (hrange : iB + t ≥ b) : 2 * t ≥ b := by
  omega

/-- Slack version: the rank bound is `t + c >= iB` (the output determines the
B-inputs up to `2^c` preimages), and the range bound is `iB + t >= R`.  Then
`2t + c >= R`.  With `c = O(1)` and `R = b - O(1)` this is `t >= b/2 - O(1)`. -/
theorem output_range_half_slack (t iB R c : Nat) (hrank : t + c ≥ iB)
    (hrange : iB + t ≥ R) : 2 * t + c ≥ R := by
  omega

/-! ## The summary injection lemma -/

/-- If a `t`-bit summary is injective on the `2^{iA}` A-side input
projections, then `t >= iA`.  Semantically, a collision would make B output
the same value for two different P1's against every P2; the group law
(`P1 + P2` determines `P1`) forbids it. -/
theorem summary_injective (iA t : Nat) (h : 2 ^ iA ≤ 2 ^ t) : iA ≤ t :=
  (Nat.pow_le_pow_iff_right (by norm_num : 1 < 2)).mp h

/-! ## The fixed-bipartition rank step -/

/-- If a matrix of rank `R` factors through a bag of size `t` (`R <= 2^t`) and
has `2^k` independent rows (`2^k <= R`), then `k <= t`.  With `k = b/2` and
`R = |FB| = 2^{b/2}`, this is `tw >= b/2`. -/
theorem rank_bag_lower (t R k : Nat) (hR : R ≤ 2 ^ t) (hk : 2 ^ k ≤ R) : k ≤ t := by
  have h : 2 ^ k ≤ 2 ^ t := le_trans hk hR
  exact (Nat.pow_le_pow_iff_right (by norm_num : 1 < 2)).mp h

end Lopsided
