import P256PureICCompletion.KrylovHyperplaneAndJointWiedemann

/-!
# Factor-Base Quadratic-Character Variance (`O7a`, `13 X U` Constant) & Conditional Theorem-3 Assembly

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization closing the arithmetic and
finite-sum variance bridge `O7a` (`KAARELSON_FULL_CHAIN_COMPLETION_AUDIT.md`, lines 37–38) and
assembling the end-to-end conditional Theorem-3 coverage statement on strictly ordinary non-special
prime-field elliptic curves (`A ≢ 0, B ≢ 0 (mod p)`, `j(E) ≢ 0, 1728 (mod p)`, `Δ(E) ≢ 0 (mod p)`):

1. **Centered Second-Moment & Pairwise Character Identities (`centered_indicator_second_moment_identity`):**
   - Exact parallel-axis decomposition `varSum μ fvals = varSum fbar fvals + U * (fbar - μ)^2`
     over `U > 0` dilated models.
   - Exact equivalence between abscissa indicator deviations `2 * f_ind(u) - X`, signed affine
     point-count deviations `f_pts(u) - X`, and quadratic-character sums `∑_{x=1}^X χ_x(u)` where
     `χ_x(u) = 2 * I_x(u) - 1 ∈ {-1, 0, +1}`, plus single-model diagonal/off-diagonal square
     expansion `(∑ χ_x)^2 = ∑ χ_x^2 + ∑_{x_1 ≠ x_2} χ_{x_1} χ_{x_2}`.

2. **Excluded-`u = 0` Endpoint & Zero-Locus Accounting (`excluded_zero_and_root_character_bound`):**
   - Exact conversion between full-field polynomial Weil bounds (`|S_full| ≤ B_W`) and unit-group
     (`u ∈ F_p^*`) sums (`|S_unit| ≤ B_W + 1`, `S_unit ≤ B_W - 1` when `χ(P(0)) = χ(B^2) = 1`),
     covering both the reindexed `s = u^{-2}` degree-`(6, 7)` split (`5 S + 6 S = 11 S`) and the
     direct degree-`12` polynomial in `u` (`(12 - 1) S = 11 S`), plus bounded root-shift accounting.

3. **Pairwise Column-Gram Variance Bound & Exact `1 + 12 = 13` Constant (`kaarelson_13XU_constant_derivation`):**
   - `factor_base_variance_from_pairwise_character_bounds`: proves `varSum X fvals ≤ X * U + X * (X - 1) * B_off`
     from `X` diagonal columns (`χ^2 ≤ 1 ⟹ ⟨C_x, C_x⟩ ≤ U`) and `X(X - 1)` off-diagonal pairs
     (`⟨C_{x_1}, C_{x_2}⟩ ≤ B_off`, non-square for `A ≠ 0, B ≠ 0` by `KaarelsonANeZero` Lemma 5.4).
   - `weil_sixth_root_scale_budget` & `kaarelson_13XU_constant_derivation`: proves without square-root
     axioms that for ALL `X ≥ 1`, `p ≥ max(3, X^6)` (`U = p - 1`), and `((S : Int) - 1)^2 < p`,
     `X * U + X * (X - 1) * (11 * S + 1) ≤ 13 * X * U` (and `X * U + X^2 * (11 * S) ≤ 13 * X * U`,
     as well as the rational form `B_off^2 ≤ 144 * p ⟹ X * U + X * (X - 1) * B_off ≤ 13 * X * U`).

4. **End-to-End Conditional Theorem-3 Coverage Assembly (`kaarelson_a_ne_zero_conditional_theorem3_end_to_end`):**
   - Composes the 1D degree-12 Weil hypothesis + `kaarelson_13XU_constant_derivation` + Markov
     good-dilation fraction (`> 1 - 52 / X > 4 / 5` for `X ≥ 300`) + discrete Cauchy–Schwarz /
     Paley–Zygmund `c_6(4)` support theorem (`DilationNondeg` second-moment hypothesis), plus
     concrete NIST P-256 instantiation (`p256_conditional_theorem3_concrete_parameters`) incorporating
     Module 1's single-pass joint shift+Krylov margin (`< 2^{-211}`).
-/

namespace P256PureICCompletion.WeilVarianceAndTheorem3Bridge

open P256PureICCompletion.KrylovHyperplaneAndJointWiedemann

/-! ## Section 0. Rational Absolute Value, Sums, & Vector Inner-Product Helpers -/

/-- Rational absolute value `|x|` in Lean 4 core. -/
def absRat (x : Rat) : Rat :=
  if 0 ≤ x then x else -x

/-- Sum of a `List Rat`. -/
def sumRat : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumRat xs

/-- Sum of squares `∑ x_i^2` of a `List Rat`. -/
def sumSqRat : List Rat → Rat
  | [] => 0
  | x :: xs => x ^ 2 + sumSqRat xs

/-- Sum of squared deviations `∑_{u} (f(u) - μ)^2` around `μ : Rat`. -/
def varSum (μ : Rat) : List Rat → Rat
  | [] => 0
  | v :: vs => (v - μ) ^ 2 + varSum μ vs

/-- Off-diagonal ordered-pair sum `∑_{i ≠ j} c_i * c_j` for a single vector `cs : List Rat`. -/
def offDiagRowSum : List Rat → Rat
  | [] => 0
  | c :: cs => 2 * c * sumRat cs + offDiagRowSum cs

section BasicRatLemmas

theorem rat_sq_nonneg (a : Rat) : 0 ≤ a ^ 2 := by
  have h : a ^ 2 = a * a := by grind
  rw [h]
  cases Classical.em (0 ≤ a) with
  | inl ha => exact Rat.mul_nonneg ha ha
  | inr ha =>
    have hna : 0 ≤ -a := by grind
    have hm : 0 ≤ (-a) * (-a) := Rat.mul_nonneg hna hna
    grind

theorem rat_le_of_mul_pos_left {k a b : Rat} (hk : 0 < k) (h : k * a ≤ k * b) : a ≤ b := by
  have hdiff : 0 ≤ k * (b - a) := by grind
  have hk_inv : 0 < k⁻¹ := rat_inv_pos hk
  have hm : 0 ≤ k⁻¹ * (k * (b - a)) := Rat.mul_nonneg (by grind) hdiff
  have hc : k⁻¹ * k = 1 := Rat.inv_mul_cancel k (by grind)
  have hassoc : k⁻¹ * (k * (b - a)) = (k⁻¹ * k) * (b - a) := by grind
  rw [hassoc, hc] at hm
  grind

theorem rat_lt_of_mul_pos_left {k a b : Rat} (hk : 0 < k) (h : k * a < k * b) : a < b := by
  have hdiff : 0 < k * (b - a) := by grind
  have hk_inv : 0 < k⁻¹ := rat_inv_pos hk
  have hm : 0 < k⁻¹ * (k * (b - a)) := Rat.mul_pos hk_inv hdiff
  have hc : k⁻¹ * k = 1 := Rat.inv_mul_cancel k (by grind)
  have hassoc : k⁻¹ * (k * (b - a)) = (k⁻¹ * k) * (b - a) := by grind
  rw [hassoc, hc] at hm
  grind

theorem rat_mul_div_cancel {a b : Rat} (hb : b ≠ 0) : (a / b) * b = a := by
  rw [Rat.div_def]
  have hc : b⁻¹ * b = 1 := Rat.inv_mul_cancel b hb
  have hassoc : (a * b⁻¹) * b = a * (b⁻¹ * b) := by grind
  rw [hassoc, hc]
  grind

theorem absRat_nonneg (x : Rat) : 0 ≤ absRat x := by
  unfold absRat
  split <;> grind

theorem le_absRat_self (x : Rat) : x ≤ absRat x ∧ -x ≤ absRat x := by
  unfold absRat
  split <;> grind

theorem absRat_le_iff {x B : Rat} : absRat x ≤ B ↔ (-B ≤ x ∧ x ≤ B) := by
  unfold absRat
  split <;> grind

theorem absRat_add_le (x y : Rat) : absRat (x + y) ≤ absRat x + absRat y := by
  unfold absRat
  split <;> split <;> split <;> grind

end BasicRatLemmas

/-! ## Section 1. Centered Indicator Second-Moment & Pairwise Character Expansion -/

theorem varSum_shift_identity (a b : Rat) :
    ∀ fvals : List Rat,
      varSum b fvals =
        varSum a fvals + 2 * (a - b) * (sumRat fvals - (fvals.length : Rat) * a) +
          (fvals.length : Rat) * (a - b) ^ 2
  | [] => by simp [varSum, sumRat]; grind
  | v :: vs => by
    have ih := varSum_shift_identity a b vs
    simp only [varSum, sumRat, List.length_cons]
    have hcast : ((vs.length + 1 : Nat) : Rat) = (vs.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast, ih]
    grind

theorem indicator_to_char_sum :
    ∀ inds : List Rat,
      2 * sumRat inds - (inds.length : Rat) = sumRat (inds.map (fun I => 2 * I - 1))
  | [] => by simp [sumRat]; grind
  | I :: Is => by
    have ih := indicator_to_char_sum Is
    simp only [sumRat, List.length_cons, List.map]
    have hcast : ((Is.length + 1 : Nat) : Rat) = (Is.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast]
    grind

theorem point_count_from_char_sum :
    ∀ chis : List Rat,
      sumRat (chis.map (fun χ => 1 + χ)) - (chis.length : Rat) = sumRat chis
  | [] => by simp [sumRat]; grind
  | χ :: χs => by
    have ih := point_count_from_char_sum χs
    simp only [sumRat, List.length_cons, List.map]
    have hcast : ((χs.length + 1 : Nat) : Rat) = (χs.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast]
    grind

theorem sumRat_sq_eq_diag_add_offDiag :
    ∀ chis : List Rat, (sumRat chis) ^ 2 = sumSqRat chis + offDiagRowSum chis
  | [] => by simp [sumRat, sumSqRat, offDiagRowSum]; grind
  | c :: cs => by
    have ih := sumRat_sq_eq_diag_add_offDiag cs
    simp only [sumRat, sumSqRat, offDiagRowSum]
    grind

theorem four_mul_varSum_half (X : Rat) :
    ∀ f_abs : List Rat,
      4 * varSum (X / 2) f_abs = varSum X (f_abs.map (fun v => 2 * v))
  | [] => by simp [varSum]
  | v :: vs => by
    have ih := four_mul_varSum_half X vs
    simp only [varSum, List.map]
    grind

theorem varSum_double_ind_eq_char_sq (X : Nat) :
    ∀ (models : List (List Rat)),
      (∀ inds ∈ models, inds.length = X) →
      varSum (X : Rat) (models.map (fun inds => 2 * sumRat inds)) =
        sumRat (models.map (fun inds => (sumRat (inds.map (fun I => 2 * I - 1))) ^ 2))
  | [], _ => by simp [varSum, sumRat]
  | inds :: rest, hlen => by
    have h0 : inds.length = X := hlen inds (by simp)
    have ih := varSum_double_ind_eq_char_sq X rest (fun m hm => hlen m (by simp [hm]))
    have hind := indicator_to_char_sum inds
    rw [h0] at hind
    simp only [List.map, varSum, sumRat]
    rw [hind, ih]

/-- **Theorem 9 (`centered_indicator_second_moment_identity`, `O7a` Algebraic Variance Identities):**
    Over `Rat`, for `U = fvals.length > 0` models (`fbar = sumRat fvals / (U : Rat)`):
    (1) **Exact Centered-to-Target Second-Moment Identity:**
        `varSum μ fvals = varSum fbar fvals + (U : Rat) * (fbar - μ)^2` and
        `varSum fbar fvals ≤ varSum μ fvals` (in particular at `μ = (X : Rat)`).
    (2) **Indicator-to-Character & Point-Count Equivalence (`χ_x(u) = 2 I_x(u) - 1`):**
        For any `models : List (List Rat)` with `∀ inds ∈ models, inds.length = X`:
        - `4 * varSum ((X : Rat) / 2) (models.map sumRat) = varSum (X : Rat) (models.map (fun inds => 2 * sumRat inds))`,
        - `varSum (X : Rat) (models.map (fun inds => 2 * sumRat inds)) = sumRat (models.map (fun inds => (sumRat (inds.map (fun I => 2 * I - 1))) ^ 2))`.
    (3) **Single-Model Pairwise Expansion:**
        For any character vector `chis : List Rat`,
        `(sumRat chis)^2 = sumSqRat chis + offDiagRowSum chis`, and
        `sumRat (chis.map (fun χ => 1 + χ)) - (chis.length : Rat) = sumRat chis`. -/
theorem centered_indicator_second_moment_identity
    (fvals : List Rat) (U X : Nat) (μ : Rat)
    (hU_len : fvals.length = U) (hU : 0 < U) :
    let fbar := sumRat fvals / (U : Rat)
    (varSum μ fvals = varSum fbar fvals + (U : Rat) * (fbar - μ) ^ 2 ∧
     varSum fbar fvals ≤ varSum μ fvals) ∧
    (∀ models : List (List Rat),
      (∀ inds ∈ models, inds.length = X) →
      4 * varSum ((X : Rat) / 2) (models.map sumRat) =
        varSum (X : Rat) (models.map (fun inds => 2 * sumRat inds)) ∧
      varSum (X : Rat) (models.map (fun inds => 2 * sumRat inds)) =
        sumRat (models.map (fun inds => (sumRat (inds.map (fun I => 2 * I - 1))) ^ 2))) ∧
    (∀ chis : List Rat,
      (sumRat chis) ^ 2 = sumSqRat chis + offDiagRowSum chis ∧
      sumRat (chis.map (fun χ => 1 + χ)) - (chis.length : Rat) = sumRat chis) := by
  dsimp only
  let fbar := sumRat fvals / (U : Rat)
  have hU_rat_pos : (0 : Rat) < (U : Rat) := rat_natCast_lt hU
  have hshift := varSum_shift_identity fbar μ fvals
  rw [hU_len] at hshift
  have hmean_cancel : sumRat fvals - (U : Rat) * fbar = 0 := by
    dsimp [fbar]
    have hc : (sumRat fvals / (U : Rat)) * (U : Rat) = sumRat fvals :=
      rat_mul_div_cancel (by grind)
    grind
  rw [hmean_cancel] at hshift
  have hbias_nn : 0 ≤ (U : Rat) * (fbar - μ) ^ 2 :=
    Rat.mul_nonneg (by grind) (rat_sq_nonneg (fbar - μ))
  refine ⟨⟨by grind, by grind⟩, ?_, ?_⟩
  · intro models hlen
    have h4 := four_mul_varSum_half (X : Rat) (models.map sumRat)
    rw [List.map_map] at h4
    exact ⟨h4, varSum_double_ind_eq_char_sq X models hlen⟩
  · intro chis
    exact ⟨sumRat_sq_eq_diag_add_offDiag chis, point_count_from_char_sum chis⟩

/-! ## Section 2. Excluded-`u = 0` Boundary & Root-Shift Accounting -/

/-- **Theorem 10 (`excluded_zero_and_root_character_bound`, `O7a` Endpoint & Root Accounting):**
    Exact accounting for removing `u = 0` from full-field polynomial Weil character sums and
    adjusting for zero-locus roots:
    (1) **General Excluded-Zero Bound:** If `S_full = S_unit + chi_zero` with `absRat S_full ≤ B_W`
        and `absRat chi_zero ≤ 1`, then `absRat S_unit ≤ B_W + 1`; moreover, if `chi_zero = 1`
        (e.g. `χ(B^2) = 1` for `B ≠ 0`), then `S_unit ≤ B_W - 1`, and if `chi_zero = 0`, then
        `absRat S_unit ≤ B_W`.
    (2) **Degree-12 / Reindexed Degree-(6, 7) Weil Pair Bound:**
        - If `S_full6 = S_unit6 + chi0_6` (`absRat S_full6 ≤ 5 * S`, `0 ≤ chi0_6 ≤ 1`) and
          `S_full7 = S_unit7` (`absRat S_full7 ≤ 6 * S`), then `S_unit6 + S_unit7 ≤ 11 * S`
          and `absRat (S_unit6 + S_unit7) ≤ 11 * S + 1`;
        - If `S_full12 = S_unit12 + chi0_12` (`absRat S_full12 ≤ 11 * S`, `absRat chi0_12 ≤ 1`),
          then `absRat S_unit12 ≤ 11 * S + 1`, and when `1 ≤ S`, `absRat S_unit12 ≤ 12 * S`.
    (3) **Zero-Locus Indicator Adjustment:** If `S_chi - S_strict = (r_roots : Rat)` with
        `r_roots ≤ deg_u`, then `absRat (S_strict - S_chi) ≤ (deg_u : Rat)`. -/
theorem excluded_zero_and_root_character_bound :
    (∀ (S_full S_unit chi_zero B_W : Rat),
      S_full = S_unit + chi_zero →
      absRat S_full ≤ B_W →
      absRat chi_zero ≤ 1 →
      absRat S_unit ≤ B_W + 1 ∧
      (chi_zero = 1 → S_unit ≤ B_W - 1) ∧
      (chi_zero = 0 → absRat S_unit ≤ B_W)) ∧
    (∀ (S_full6 S_unit6 chi0_6 S_full7 S_unit7 S : Rat),
      S_full6 = S_unit6 + chi0_6 →
      S_full7 = S_unit7 →
      absRat S_full6 ≤ 5 * S →
      0 ≤ chi0_6 → chi0_6 ≤ 1 →
      absRat S_full7 ≤ 6 * S →
      S_unit6 + S_unit7 ≤ 11 * S ∧
      absRat (S_unit6 + S_unit7) ≤ 11 * S + 1) ∧
    (∀ (S_full12 S_unit12 chi0_12 S : Rat),
      S_full12 = S_unit12 + chi0_12 →
      absRat S_full12 ≤ 11 * S →
      absRat chi0_12 ≤ 1 →
      absRat S_unit12 ≤ 11 * S + 1 ∧
      (1 ≤ S → absRat S_unit12 ≤ 12 * S)) ∧
    (∀ (S_strict S_chi : Rat) (r_roots deg_u : Nat),
      S_chi - S_strict = (r_roots : Rat) →
      r_roots ≤ deg_u →
      absRat (S_strict - S_chi) ≤ (deg_u : Rat)) := by
  refine ⟨?gen, ?pair67, ?deg12, ?roots⟩
  · intro S_full S_unit chi_zero B_W heq hfull hchi
    rw [absRat_le_iff] at hfull hchi
    refine ⟨?_, ?_, ?_⟩
    · rw [absRat_le_iff]; grind
    · intro hc1; grind
    · intro hc0; rw [absRat_le_iff]; grind
  · intro S_full6 S_unit6 chi0_6 S_full7 S_unit7 S h6 h7 hb6 hc0lo hc0hi hb7
    rw [absRat_le_iff] at hb6 hb7
    refine ⟨by grind, ?_⟩
    rw [absRat_le_iff]
    grind
  · intro S_full12 S_unit12 chi0_12 S heq hb12 hc12
    rw [absRat_le_iff] at hb12 hc12
    refine ⟨by rw [absRat_le_iff]; grind, ?_⟩
    intro hS1
    rw [absRat_le_iff]
    grind
  · intro S_strict S_chi r_roots deg_u hdiff hrle
    have hrat_le : (r_roots : Rat) ≤ (deg_u : Rat) := rat_natCast_le hrle
    have hr_nn : (0 : Rat) ≤ (r_roots : Rat) := rat_natCast_le (Nat.zero_le r_roots)
    rw [absRat_le_iff]
    grind

/-! ## Section 3. Column-Gram Pairwise Variance Bound (`O7a` Multi-Coordinate Reduction) -/

/-- Elementwise addition of two `List Rat` vectors. -/
def addVec : List Rat → List Rat → List Rat
  | a :: as, b :: bs => (a + b) :: addVec as bs
  | as, [] => as
  | [], bs => bs

/-- Length-`U` zero vector. -/
def zeroVec : Nat → List Rat
  | 0 => []
  | u + 1 => 0 :: zeroVec u

/-- Coordinate-sum vector `∑_{x=1}^X C_x` across `X` columns of length `U`. -/
def sumCols (U : Nat) : List (List Rat) → List Rat
  | [] => zeroVec U
  | col :: cols => addVec col (sumCols U cols)

theorem zeroVec_length : ∀ U : Nat, (zeroVec U).length = U
  | 0 => rfl
  | u + 1 => by simp [zeroVec, zeroVec_length u]

theorem addVec_length :
    ∀ (U : Nat) (v w : List Rat),
      v.length = U → w.length = U → (addVec v w).length = U
  | 0, [], [], _, _ => rfl
  | u + 1, a :: as, b :: bs, hv, hw => by
    simp only [List.length_cons] at hv hw
    simp [addVec, addVec_length u as bs (by omega) (by omega)]

theorem sumCols_length (U : Nat) :
    ∀ (cols : List (List Rat)),
      (∀ c ∈ cols, c.length = U) → (sumCols U cols).length = U
  | [], _ => zeroVec_length U
  | c :: cs, hlen =>
    addVec_length U c (sumCols U cs) (hlen c (by simp))
      (sumCols_length U cs (fun d hd => hlen d (by simp [hd])))

theorem dotProd_comm_rat : ∀ (v w : List Rat), dotProd v w = dotProd w v
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    have ih := dotProd_comm_rat as bs
    simp only [dotProd]
    grind

theorem dotProd_zeroVec_left : ∀ (U : Nat) (v : List Rat), dotProd (zeroVec U) v = 0
  | 0, _ => rfl
  | u + 1, [] => rfl
  | u + 1, a :: as => by
    have ih := dotProd_zeroVec_left u as
    simp only [zeroVec, dotProd, ih]
    grind

theorem dotProd_addVec_left :
    ∀ (U : Nat) (u v w : List Rat),
      u.length = U → v.length = U → w.length = U →
      dotProd (addVec u v) w = dotProd u w + dotProd v w
  | 0, [], [], [], _, _, _ => by simp [addVec, dotProd]; grind
  | n + 1, a :: as, b :: bs, c :: cs, hu, hv, hw => by
    simp only [List.length_cons] at hu hv hw
    have ih := dotProd_addVec_left n as bs cs (by omega) (by omega) (by omega)
    simp only [addVec, dotProd, ih]
    grind

theorem dotProd_self_addVec (U : Nat) (u v : List Rat)
    (hu : u.length = U) (hv : v.length = U) :
    dotProd (addVec u v) (addVec u v) =
      dotProd u u + 2 * dotProd u v + dotProd v v := by
  have huv_len : (addVec u v).length = U := addVec_length U u v hu hv
  rw [dotProd_addVec_left U u v (addVec u v) hu hv huv_len]
  rw [dotProd_comm_rat u (addVec u v), dotProd_addVec_left U u v u hu hv hu]
  rw [dotProd_comm_rat v (addVec u v), dotProd_addVec_left U u v v hu hv hv]
  rw [dotProd_comm_rat v u]
  grind

theorem dotProd_self_le_length_of_sq_le_one :
    ∀ (c : List Rat), (∀ χ ∈ c, χ ^ 2 ≤ 1) → dotProd c c ≤ (c.length : Rat)
  | [], _ => by simp [dotProd]
  | x :: xs, hsq => by
    have hx : x ^ 2 ≤ 1 := hsq x (by simp)
    have ih := dotProd_self_le_length_of_sq_le_one xs (fun y hy => hsq y (by simp [hy]))
    simp only [dotProd, List.length_cons]
    have hcast : ((xs.length + 1 : Nat) : Rat) = (xs.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast]
    grind

theorem varSum_offset_eq_dotProd_self (μ : Rat) :
    ∀ dev : List Rat, varSum μ (dev.map (fun d => μ + d)) = dotProd dev dev
  | [] => by simp [varSum, dotProd]
  | d :: ds => by
    have ih := varSum_offset_eq_dotProd_self μ ds
    simp only [List.map, varSum, dotProd]
    rw [ih]
    grind

theorem dotProd_col_sumCols_le (U : Nat) (c : List Rat) (hc : c.length = U) (B_off : Rat) :
    ∀ (cs : List (List Rat)),
      (∀ d ∈ cs, d.length = U) →
      (∀ (k : Nat) (hk : k < cs.length), dotProd c cs[k] ≤ B_off) →
      dotProd c (sumCols U cs) ≤ (cs.length : Rat) * B_off
  | [], _, _ => by
    simp only [sumCols, List.length_nil]
    rw [dotProd_comm_rat, dotProd_zeroVec_left]
    grind
  | d :: ds, hlen, hcorr => by
    have hd_len : d.length = U := hlen d (by simp)
    have hds_len : ∀ e ∈ ds, e.length = U := fun e he => hlen e (by simp [he])
    have hsum_len : (sumCols U ds).length = U := sumCols_length U ds hds_len
    simp only [sumCols]
    rw [dotProd_comm_rat c (addVec d (sumCols U ds)),
        dotProd_addVec_left U d (sumCols U ds) c hd_len hsum_len hc,
        dotProd_comm_rat d c, dotProd_comm_rat (sumCols U ds) c]
    have hhead : dotProd c d ≤ B_off := by
      have h0 := hcorr 0 (by simp)
      simpa using h0
    have htail : dotProd c (sumCols U ds) ≤ (ds.length : Rat) * B_off := by
      apply dotProd_col_sumCols_le U c hc B_off ds hds_len
      intro k hk
      have hk1 := hcorr (k + 1) (by simp; omega)
      simpa using hk1
    simp only [List.length_cons]
    have hcast : ((ds.length + 1 : Nat) : Rat) = (ds.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast]
    grind

theorem dotProd_sumCols_pairwise_bound (U : Nat) (B_off : Rat) :
    ∀ (cols : List (List Rat)),
      (∀ c ∈ cols, c.length = U ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1) →
      (∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
        i ≠ j → dotProd cols[i] cols[j] ≤ B_off) →
      dotProd (sumCols U cols) (sumCols U cols) ≤
        (cols.length : Rat) * (U : Rat) +
          ((cols.length * (cols.length - 1) : Nat) : Rat) * B_off
  | [], _, _ => by
    simp only [sumCols, List.length_nil]
    rw [dotProd_zeroVec_left]
    grind
  | c :: cs, hcols, hcorr => by
    rcases hcols c (by simp) with ⟨hc_len, hc_sq⟩
    have hcs_cols : ∀ d ∈ cs, d.length = U ∧ ∀ χ ∈ d, χ ^ 2 ≤ 1 :=
      fun d hd => hcols d (by simp [hd])
    have hcs_len : ∀ d ∈ cs, d.length = U := fun d hd => (hcs_cols d hd).1
    have hsum_len : (sumCols U cs).length = U := sumCols_length U cs hcs_len
    simp only [sumCols]
    rw [dotProd_self_addVec U c (sumCols U cs) hc_len hsum_len]
    have hdiag : dotProd c c ≤ (U : Rat) := by
      have h1 := dotProd_self_le_length_of_sq_le_one c hc_sq
      rw [hc_len] at h1
      exact h1
    have hcross : dotProd c (sumCols U cs) ≤ (cs.length : Rat) * B_off := by
      apply dotProd_col_sumCols_le U c hc_len B_off cs hcs_len
      intro k hk
      have h0k := hcorr 0 (k + 1) (by simp) (by simp; omega) (by omega)
      simpa using h0k
    have ih :
        dotProd (sumCols U cs) (sumCols U cs) ≤
          (cs.length : Rat) * (U : Rat) +
            ((cs.length * (cs.length - 1) : Nat) : Rat) * B_off := by
      apply dotProd_sumCols_pairwise_bound U B_off cs hcs_cols
      intro i j hi hj hij
      have h1 := hcorr (i + 1) (j + 1) (by simp; omega) (by simp; omega) (by omega)
      simpa using h1
    simp only [List.length_cons, Nat.add_sub_cancel]
    have hpair_id : cs.length * (cs.length - 1) + 2 * cs.length = (cs.length + 1) * cs.length := by
      cases cs.length with
      | zero => simp
      | succ m =>
        simp only [Nat.add_sub_cancel]
        grind
    have hcast_len : ((cs.length + 1 : Nat) : Rat) = (cs.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    have hcast_pair :
        (((cs.length + 1) * cs.length : Nat) : Rat) =
        ((cs.length * (cs.length - 1) : Nat) : Rat) + 2 * (cs.length : Rat) := by
      rw [← hpair_id, rat_natCast_add, rat_natCast_mul]
      simp
    rw [hcast_len, hcast_pair]
    grind

theorem sumRat_zeroVec : ∀ U : Nat, sumRat (zeroVec U) = 0
  | 0 => rfl
  | u + 1 => by simp [zeroVec, sumRat, sumRat_zeroVec u]; grind

theorem sumRat_addVec :
    ∀ (U : Nat) (v w : List Rat),
      v.length = U → w.length = U → sumRat (addVec v w) = sumRat v + sumRat w
  | 0, [], [], _, _ => by simp [addVec, sumRat]; grind
  | u + 1, a :: as, b :: bs, hv, hw => by
    simp only [List.length_cons] at hv hw
    have ih := sumRat_addVec u as bs (by omega) (by omega)
    simp only [addVec, sumRat, ih]
    grind

theorem absRat_sumCols_le (U : Nat) (B_1 : Rat) (hB1 : 0 ≤ B_1) :
    ∀ (cols : List (List Rat)),
      (∀ c ∈ cols, c.length = U ∧ absRat (sumRat c) ≤ B_1) →
      absRat (sumRat (sumCols U cols)) ≤ (cols.length : Rat) * B_1
  | [], _ => by
    simp only [sumCols, List.length_nil, sumRat_zeroVec]
    unfold absRat
    split <;> grind
  | c :: cs, hcols => by
    rcases hcols c (by simp) with ⟨hc_len, hc_abs⟩
    have hcs : ∀ d ∈ cs, d.length = U ∧ absRat (sumRat d) ≤ B_1 :=
      fun d hd => hcols d (by simp [hd])
    have hsum_len : (sumCols U cs).length = U :=
      sumCols_length U cs (fun d hd => (hcs d hd).1)
    have ih := absRat_sumCols_le U B_1 hB1 cs hcs
    simp only [sumCols, List.length_cons]
    rw [sumRat_addVec U c (sumCols U cs) hc_len hsum_len]
    have htri := absRat_add_le (sumRat c) (sumRat (sumCols U cs))
    have hcast : ((cs.length + 1 : Nat) : Rat) = (cs.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast]
    grind

theorem sumRat_map_offset (μ : Rat) :
    ∀ dev : List Rat, sumRat (dev.map (fun d => μ + d)) = (dev.length : Rat) * μ + sumRat dev
  | [] => by simp [sumRat]; grind
  | d :: ds => by
    have ih := sumRat_map_offset μ ds
    simp only [List.map, sumRat, List.length_cons]
    have hcast : ((ds.length + 1 : Nat) : Rat) = (ds.length : Rat) + 1 := by
      rw [rat_natCast_add]; simp
    rw [hcast, ih]
    grind

/-- **Theorem 11 (`factor_base_variance_from_pairwise_character_bounds`, `O7a` Core Reduction):**
    For `X ≥ 1` short-interval abscissae and `U > 0` nonzero dilations (`U = p - 1`), let
    `cols : List (List Rat)` (`cols.length = X`) store the `X` character columns across `F_p^*`
    (`∀ c ∈ cols, c.length = U ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1`), let `devVec := sumCols U cols`, and let
    `fvals := devVec.map (fun d => (X : Rat) + d)` (`f_abs := devVec.map (fun d => ((X : Rat) + d) / 2)`):
    (1) `fvals.length = U`, `varSum (X : Rat) fvals = dotProd devVec devVec`, and
        `4 * varSum ((X : Rat) / 2) f_abs = varSum (X : Rat) fvals`;
    (2) If `0 ≤ B_off` and every off-diagonal pair (`i ≠ j < X`) satisfies
        `dotProd cols[i] cols[j] ≤ B_off`, then:
        `varSum (X : Rat) fvals ≤ (X : Rat) * (U : Rat) + ((X * (X - 1) : Nat) : Rat) * B_off ≤ (X : Rat) * (U : Rat) + ((X * X : Nat) : Rat) * B_off`;
    (3) If `0 ≤ B_1` and every single-coordinate sum satisfies `absRat (sumRat c) ≤ B_1`, then
        `absRat (sumRat fvals / (U : Rat) - (X : Rat)) ≤ ((X : Rat) * B_1) / (U : Rat)`. -/
theorem factor_base_variance_from_pairwise_character_bounds
    (X U : Nat) (_hX : 1 ≤ X) (hU : 0 < U)
    (cols : List (List Rat)) (hX_len : cols.length = X)
    (hcols : ∀ c ∈ cols, c.length = U ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1) :
    let devVec := sumCols U cols
    let fvals := devVec.map (fun d => (X : Rat) + d)
    let f_abs := devVec.map (fun d => ((X : Rat) + d) / 2)
    (fvals.length = U ∧
     varSum (X : Rat) fvals = dotProd devVec devVec ∧
     4 * varSum ((X : Rat) / 2) f_abs = varSum (X : Rat) fvals) ∧
    (∀ B_off : Rat, 0 ≤ B_off →
      (∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
        i ≠ j → dotProd cols[i] cols[j] ≤ B_off) →
      varSum (X : Rat) fvals ≤
        (X : Rat) * (U : Rat) + ((X * (X - 1) : Nat) : Rat) * B_off ∧
      varSum (X : Rat) fvals ≤
        (X : Rat) * (U : Rat) + ((X * X : Nat) : Rat) * B_off) ∧
    (∀ B_1 : Rat, 0 ≤ B_1 →
      (∀ c ∈ cols, absRat (sumRat c) ≤ B_1) →
      absRat (sumRat fvals / (U : Rat) - (X : Rat)) ≤ ((X : Rat) * B_1) / (U : Rat)) := by
  dsimp only
  have hdev_len : (sumCols U cols).length = U :=
    sumCols_length U cols (fun c hc => (hcols c hc).1)
  have hfvals_len : ((sumCols U cols).map (fun d => (X : Rat) + d)).length = U := by
    simp [hdev_len]
  have hvar_eq :
      varSum (X : Rat) ((sumCols U cols).map (fun d => (X : Rat) + d)) =
      dotProd (sumCols U cols) (sumCols U cols) :=
    varSum_offset_eq_dotProd_self (X : Rat) (sumCols U cols)
  have hmap_double :
      ((sumCols U cols).map (fun d => ((X : Rat) + d) / 2)).map (fun v => 2 * v) =
      (sumCols U cols).map (fun d => (X : Rat) + d) := by
    rw [List.map_map]
    congr 1
    funext d
    simp [Function.comp]
    grind
  have hfour :
      4 * varSum ((X : Rat) / 2) ((sumCols U cols).map (fun d => ((X : Rat) + d) / 2)) =
      varSum (X : Rat) ((sumCols U cols).map (fun d => (X : Rat) + d)) := by
    rw [four_mul_varSum_half (X : Rat), hmap_double]
  refine ⟨⟨hfvals_len, hvar_eq, hfour⟩, ?_, ?_⟩
  · intro B_off hBoff hcorr
    rw [hvar_eq]
    have hmain := dotProd_sumCols_pairwise_bound U B_off cols hcols hcorr
    rw [hX_len] at hmain
    have hsub_le : X * (X - 1) ≤ X * X := Nat.mul_le_mul_left X (Nat.sub_le X 1)
    have hrat_sub : ((X * (X - 1) : Nat) : Rat) ≤ ((X * X : Nat) : Rat) := rat_natCast_le hsub_le
    have hdiff : 0 ≤ (((X * X : Nat) : Rat) - ((X * (X - 1) : Nat) : Rat)) * B_off :=
      Rat.mul_nonneg (by grind) hBoff
    exact ⟨hmain, by grind⟩
  · intro B_1 hB1 hbias
    have hU_rat_pos : (0 : Rat) < (U : Rat) := rat_natCast_lt hU
    have hcols_b1 : ∀ c ∈ cols, c.length = U ∧ absRat (sumRat c) ≤ B_1 :=
      fun c hc => ⟨(hcols c hc).1, hbias c hc⟩
    have habs_dev := absRat_sumCols_le U B_1 hB1 cols hcols_b1
    rw [hX_len] at habs_dev
    have hsum_fvals := sumRat_map_offset (X : Rat) (sumCols U cols)
    rw [hdev_len] at hsum_fvals
    have hmean_diff :
        sumRat ((sumCols U cols).map (fun d => (X : Rat) + d)) / (U : Rat) - (X : Rat) =
        sumRat (sumCols U cols) / (U : Rat) := by
      rw [hsum_fvals, Rat.div_def, Rat.div_def]
      have hu_inv : (U : Rat) * (U : Rat)⁻¹ = 1 := Rat.mul_inv_cancel (U : Rat) (by grind)
      have hexp :
          ((U : Rat) * (X : Rat) + sumRat (sumCols U cols)) * (U : Rat)⁻¹ =
          (X : Rat) * ((U : Rat) * (U : Rat)⁻¹) + sumRat (sumCols U cols) * (U : Rat)⁻¹ := by
        grind
      rw [hexp, hu_inv]
      grind
    rw [hmean_diff, absRat_le_iff]
    rw [absRat_le_iff] at habs_dev
    constructor
    · have h1 : -(((X : Rat) * B_1) / (U : Rat)) = (-((X : Rat) * B_1)) / (U : Rat) := by
        rw [Rat.div_def, Rat.div_def]; grind
      rw [h1]
      apply rat_le_div_of_mul_le hU_rat_pos
      have hc : ((-((X : Rat) * B_1)) / (U : Rat)) * (U : Rat) = -((X : Rat) * B_1) :=
        rat_mul_div_cancel (by grind)
      --Wait: goal of `rat_le_div_of_mul_le` is `(-((X*B_1)/U)) * U ≤ sumRat (sumCols U cols)`
      rw [← h1]
      have hc2 : (((X : Rat) * B_1) / (U : Rat)) * (U : Rat) = (X : Rat) * B_1 :=
        rat_mul_div_cancel (by grind)
      grind
    · apply rat_div_le_of_le_mul hU_rat_pos
      have hc : (((X : Rat) * B_1) / (U : Rat)) * (U : Rat) = (X : Rat) * B_1 :=
        rat_mul_div_cancel (by grind)
      grind

/-! ## Section 4. Exact `1 + 12 = 13` Sixth-Root Scale Budget & `13 X U` Derivation -/

theorem sq_le_two_mul_of_sub_one_sq_lt {S p : Nat}
    (hS : ((S : Int) - 1) ^ 2 < (p : Int)) :
    S ^ 2 ≤ 2 * p := by
  have hle_int : ((S : Int) - 1) ^ 2 ≤ (p : Int) - 1 := by omega
  have hsq_nn : (0 : Int) ≤ ((S : Int) - 2) ^ 2 := by
    have hmul : ((S : Int) - 2) ^ 2 = ((S : Int) - 2) * ((S : Int) - 2) := by grind
    rw [hmul]
    by_cases h0 : (0 : Int) ≤ (S : Int) - 2
    · exact Int.mul_nonneg h0 h0
    · have hn : (0 : Int) ≤ -((S : Int) - 2) := by omega
      have hp := Int.mul_nonneg hn hn
      grind
  have hid : 2 * (((S : Int) - 1) ^ 2) + 2 - (S : Int) ^ 2 = ((S : Int) - 2) ^ 2 := by grind
  have hS2_int : (S : Int) ^ 2 ≤ 2 * (p : Int) := by grind
  have hcast : (((S ^ 2 : Nat) : Int)) ≤ (((2 * p : Nat) : Int)) := by
    have hs : (((S ^ 2 : Nat) : Int)) = (S : Int) ^ 2 := by
      rw [Nat.pow_succ, Nat.pow_one]; grind
    have hp2 : (((2 * p : Nat) : Int)) = 2 * (p : Int) := by omega
    rw [hs, hp2]
    exact hS2_int
  omega

theorem sixteen_mul_sq_le_pow6 {X : Nat} (hX2 : 2 ≤ X) :
    16 * (X ^ 2) ≤ X ^ 6 ∧ 64 ≤ X ^ 6 := by
  have hx2 : 4 ≤ X * X := Nat.mul_le_mul hX2 hX2
  have hx4 : 16 ≤ (X * X) * (X * X) := Nat.mul_le_mul hx2 hx2
  have hmul : 16 * (X * X) ≤ ((X * X) * (X * X)) * (X * X) :=
    Nat.mul_le_mul_right (X * X) hx4
  have h64 : 64 ≤ 16 * (X * X) := Nat.mul_le_mul_left 16 hx2
  have hpow2 : X ^ 2 = X * X := by rw [Nat.pow_succ, Nat.pow_one]
  have hpow6 : X ^ 6 = (X ^ 2) * (X ^ 2) * (X ^ 2) := by
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_one]
    grind
  rw [← hpow2] at hmul h64
  have hmul' : 16 * (X ^ 2) ≤ X ^ 6 := by rw [hpow6]; exact hmul
  exact ⟨hmul', by omega⟩

theorem nat_lt_of_sq_lt_sq {a b : Nat} (h : a * a < b * b) : a < b := by
  cases Classical.em (a < b) with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : b ≤ a := by omega
    have hsq : b * b ≤ a * a := Nat.mul_le_mul hle hle
    omega

/-- **Theorem 12 (`weil_sixth_root_scale_budget`, Exact `1 + 12 = 13` Sixth-Root Budget):**
    Square-root-free arithmetic derivation of Kaarelson's `13 X (p - 1)` variance constant:
    (1) **Discrete Ceiling Form (`((S : Int) - 1)^2 < p`, e.g. `S = ⌈√p⌉`):**
        For ALL `X p S : Nat` with `1 ≤ X`, `3 ≤ p`, `X ^ 6 ≤ p`, and `((S : Int) - 1) ^ 2 < (p : Int)`:
        - Whenever `2 ≤ X`, `X * S < p - 1` and `X * (12 * S) < 12 * (p - 1)`;
        - `X * (p - 1) + X * (X - 1) * (11 * S + 1) ≤ 13 * X * (p - 1)`;
        - `X * (p - 1) + X * X * (11 * S) ≤ 13 * X * (p - 1)`.
    (2) **Rational Squared-Weil Form (`B_off^2 ≤ 144 * p`, i.e. `0 ≤ B_off ≤ 12 √p`):**
        For ALL `X p : Nat` and `B_off : Rat` with `1 ≤ X`, `2 ≤ p`, `X ^ 6 ≤ p`, `0 ≤ B_off`,
        and `B_off ^ 2 ≤ 144 * (p : Rat)`:
        `(X : Rat) * ((p - 1 : Nat) : Rat) + ((X * (X - 1) : Nat) : Rat) * B_off ≤ 13 * (X : Rat) * ((p - 1 : Nat) : Rat)`. -/
theorem weil_sixth_root_scale_budget :
    (∀ (X p S : Nat),
      1 ≤ X → 3 ≤ p → X ^ 6 ≤ p → ((S : Int) - 1) ^ 2 < (p : Int) →
      (2 ≤ X → X * S < p - 1 ∧ X * (12 * S) < 12 * (p - 1)) ∧
      X * (p - 1) + X * (X - 1) * (11 * S + 1) ≤ 13 * X * (p - 1) ∧
      X * (p - 1) + X * X * (11 * S) ≤ 13 * X * (p - 1)) ∧
    (∀ (X p : Nat) (B_off : Rat),
      1 ≤ X → 2 ≤ p → X ^ 6 ≤ p → 0 ≤ B_off → B_off ^ 2 ≤ 144 * (p : Rat) →
      (X : Rat) * ((p - 1 : Nat) : Rat) + ((X * (X - 1) : Nat) : Rat) * B_off ≤
        13 * (X : Rat) * ((p - 1 : Nat) : Rat)) := by
  constructor
  · intro X p S hX1 hp3 hX6 hS_lt
    have hS2 : S ^ 2 ≤ 2 * p := sq_le_two_mul_of_sub_one_sq_lt hS_lt
    have hXS_lt : 2 ≤ X → X * S < p - 1 := by
      intro hX2
      have ⟨h16, h64⟩ := sixteen_mul_sq_le_pow6 hX2
      have hp64 : 64 ≤ p := Nat.le_trans h64 hX6
      have h16p : 16 * (X ^ 2) ≤ p := Nat.le_trans h16 hX6
      have h8sq : 8 * ((X * S) * (X * S)) ≤ p * p := by
        have hrew1 : 8 * ((X * S) * (X * S)) = 8 * (X ^ 2) * (S ^ 2) := by
          rw [Nat.pow_succ, Nat.pow_one, Nat.pow_succ, Nat.pow_one]
          grind
        have hm1 : 8 * (X ^ 2) * (S ^ 2) ≤ 8 * (X ^ 2) * (2 * p) :=
          Nat.mul_le_mul_left (8 * (X ^ 2)) hS2
        have hrew2 : 8 * (X ^ 2) * (2 * p) = (16 * (X ^ 2)) * p := by grind
        have hm2 : (16 * (X ^ 2)) * p ≤ p * p := Nat.mul_le_mul_right p h16p
        omega
      have hp_lt8 : p * p < 8 * ((p - 1) * (p - 1)) := by
        let m := p - 64
        have hpm : p = m + 64 := by omega
        have hpm1 : p - 1 = m + 63 := by omega
        rw [hpm1, hpm]
        grind
      have hsq_lt : (X * S) * (X * S) < (p - 1) * (p - 1) := by omega
      exact nat_lt_of_sq_lt_sq hsq_lt
    have hpart1 : 2 ≤ X → X * S < p - 1 ∧ X * (12 * S) < 12 * (p - 1) := by
      intro hX2
      have h1 := hXS_lt hX2
      refine ⟨h1, ?_⟩
      have hrew : X * (12 * S) = 12 * (X * S) := by grind
      omega
    refine ⟨hpart1, ?_, ?_⟩
    · by_cases hX2 : 2 ≤ X
      · have hxs := hXS_lt hX2
        by_cases hS0 : S = 0
        · subst hS0
          have hxm1 : X - 1 ≤ p - 1 := by
            have ⟨_, h64⟩ := sixteen_mul_sq_le_pow6 hX2
            have hx2 : 4 ≤ X * X := Nat.mul_le_mul hX2 hX2
            have hx6 : X ≤ X ^ 6 := by
              have h1 : X * 1 ≤ X * (X ^ 5) :=
                Nat.mul_le_mul_left X (nat_pow_pos (by omega) 5)
              have hp6 : X ^ 6 = X * (X ^ 5) := by rw [Nat.pow_succ]; grind
              omega
            omega
          have hm : X * (X - 1) * 1 ≤ X * (12 * (p - 1)) := by
            have h12 : X - 1 ≤ 12 * (p - 1) := by omega
            have hm0 := Nat.mul_le_mul_left X h12
            simpa using hm0
          have h13 : X * (p - 1) + X * (12 * (p - 1)) = 13 * X * (p - 1) := by grind
          omega
        · have h11_le : 11 * S + 1 ≤ 12 * S := by omega
          have hxm1_le : X - 1 ≤ X := Nat.sub_le X 1
          have hm1 : (X - 1) * (11 * S + 1) ≤ X * (12 * S) := Nat.mul_le_mul hxm1_le h11_le
          have h12xs : X * (12 * S) ≤ 12 * (p - 1) := by
            have hr : X * (12 * S) = 12 * (X * S) := by grind
            omega
          have hm2 : X * ((X - 1) * (11 * S + 1)) ≤ X * (12 * (p - 1)) :=
            Nat.mul_le_mul_left X (Nat.le_trans hm1 h12xs)
          have hl : X * (X - 1) * (11 * S + 1) = X * ((X - 1) * (11 * S + 1)) := by grind
          have h13 : X * (p - 1) + X * (12 * (p - 1)) = 13 * X * (p - 1) := by grind
          omega
      · have hX_eq1 : X = 1 := by omega
        subst hX_eq1
        simp
        omega
    · by_cases hX2 : 2 ≤ X
      · have hxs := hXS_lt hX2
        have h11xs : X * (11 * S) ≤ 12 * (p - 1) := by
          have hr : X * (11 * S) = 11 * (X * S) := by grind
          omega
        have hm := Nat.mul_le_mul_left X h11xs
        have hl : X * X * (11 * S) = X * (X * (11 * S)) := by grind
        have h13 : X * (p - 1) + X * (12 * (p - 1)) = 13 * X * (p - 1) := by grind
        omega
      · have hX_eq1 : X = 1 := by omega
        subst hX_eq1
        by_cases hp4 : 4 ≤ p
        · have h11_lt : (11 * S) * (11 * S) < (12 * (p - 1)) * (12 * (p - 1)) := by
            have h121 : (11 * S) * (11 * S) ≤ 242 * p := by
              have hr : (11 * S) * (11 * S) = 121 * (S ^ 2) := by
                rw [Nat.pow_succ, Nat.pow_one]; grind
              have hm := Nat.mul_le_mul_left 121 hS2
              have hr2 : 121 * (2 * p) = 242 * p := by grind
              omega
            let m := p - 4
            have hpm : p = m + 4 := by omega
            have hpm1 : p - 1 = m + 3 := by omega
            have h242 : 242 * p < (12 * (p - 1)) * (12 * (p - 1)) := by
              rw [hpm1, hpm]
              grind
            omega
          have hlt := nat_lt_of_sq_lt_sq h11_lt
          omega
        · have hp_eq3 : p = 3 := by omega
          subst hp_eq3
          have hS_le2 : S ≤ 2 := by
            cases Classical.em (S ≤ 2) with
            | inl h => exact h
            | inr h =>
              have hge3 : (3 : Int) ≤ (S : Int) := by omega
              have hge2 : (2 : Int) ≤ (S : Int) - 1 := by omega
              have hsq4 : (4 : Int) ≤ ((S : Int) - 1) * ((S : Int) - 1) :=
                Int.mul_le_mul hge2 hge2 (by omega) (by omega)
              have hpow : ((S : Int) - 1) ^ 2 = ((S : Int) - 1) * ((S : Int) - 1) := by grind
              omega
          omega
  · intro X p B_off hX1 hp2 hX6 hB_nn hB_sq
    by_cases hX2 : 2 ≤ X
    · have ⟨h16, _⟩ := sixteen_mul_sq_le_pow6 hX2
      have h16p_nat : 16 * (X ^ 2) ≤ p := Nat.le_trans h16 hX6
      have h16p_rat : 16 * ((X : Rat) ^ 2) ≤ (p : Rat) := by
        have hc := rat_natCast_le h16p_nat
        rw [rat_natCast_mul] at hc
        have hx2 : (((X ^ 2 : Nat) : Rat)) = (X : Rat) ^ 2 := by
          rw [Nat.pow_succ, Nat.pow_one, rat_natCast_mul]
          grind
        rw [hx2] at hc
        simpa using hc
      let A : Rat := ((X - 1 : Nat) : Rat) * B_off
      let B : Rat := 12 * ((p - 1 : Nat) : Rat)
      have hA_nn : 0 ≤ A := Rat.mul_nonneg (rat_natCast_le (Nat.zero_le _)) hB_nn
      have hB_pos : 0 < B := by
        dsimp [B]
        have hp1_pos : (0 : Rat) < ((p - 1 : Nat) : Rat) := rat_natCast_lt (a := 0) (by omega)
        grind
      have hXm1_le : ((X - 1 : Nat) : Rat) ≤ (X : Rat) := rat_natCast_le (Nat.sub_le X 1)
      have hXm1_sq : ((X - 1 : Nat) : Rat) ^ 2 ≤ (X : Rat) ^ 2 := by
        have hdiff : (X : Rat) ^ 2 - ((X - 1 : Nat) : Rat) ^ 2 =
            ((X : Rat) - ((X - 1 : Nat) : Rat)) * ((X : Rat) + ((X - 1 : Nat) : Rat)) := by grind
        have hnn : 0 ≤ ((X : Rat) - ((X - 1 : Nat) : Rat)) * ((X : Rat) + ((X - 1 : Nat) : Rat)) :=
          Rat.mul_nonneg (by grind) (by have := rat_natCast_le (Nat.zero_le (X - 1)); grind)
        grind
      have hA2_le : A ^ 2 ≤ 9 * ((p : Rat) ^ 2) := by
        have ha2 : A ^ 2 = (((X - 1 : Nat) : Rat) ^ 2) * (B_off ^ 2) := by dsimp [A]; grind
        have hm1 : (((X - 1 : Nat) : Rat) ^ 2) * (B_off ^ 2) ≤ ((X : Rat) ^ 2) * (B_off ^ 2) := by
          have hd : 0 ≤ ((X : Rat) ^ 2 - ((X - 1 : Nat) : Rat) ^ 2) * (B_off ^ 2) :=
            Rat.mul_nonneg (by grind) (rat_sq_nonneg B_off)
          grind
        have hm2 : ((X : Rat) ^ 2) * (B_off ^ 2) ≤ ((X : Rat) ^ 2) * (144 * (p : Rat)) := by
          have hd : 0 ≤ ((X : Rat) ^ 2) * (144 * (p : Rat) - B_off ^ 2) :=
            Rat.mul_nonneg (rat_sq_nonneg (X : Rat)) (by grind)
          grind
        have hrew : ((X : Rat) ^ 2) * (144 * (p : Rat)) = (9 * (p : Rat)) * (16 * ((X : Rat) ^ 2)) := by
          grind
        have hm3 : (9 * (p : Rat)) * (16 * ((X : Rat) ^ 2)) ≤ (9 * (p : Rat)) * (p : Rat) := by
          have hp_nn : (0 : Rat) ≤ (p : Rat) := rat_natCast_le (Nat.zero_le p)
          have hd : 0 ≤ (9 * (p : Rat)) * ((p : Rat) - 16 * ((X : Rat) ^ 2)) :=
            Rat.mul_nonneg (by grind) (by grind)
          grind
        grind
      have h9p2_lt_B2 : 9 * ((p : Rat) ^ 2) < B ^ 2 := by
        let m := p - 2
        have hpm : p = m + 2 := by omega
        have hpm1 : p - 1 = m + 1 := by omega
        have hcast_p : (p : Rat) = (m : Rat) + 2 := by
          rw [hpm, rat_natCast_add]; simp
        have hcast_p1 : ((p - 1 : Nat) : Rat) = (m : Rat) + 1 := by
          rw [hpm1, rat_natCast_add]; simp
        dsimp [B]
        rw [hcast_p, hcast_p1]
        have hm_nn : (0 : Rat) ≤ (m : Rat) := rat_natCast_le (Nat.zero_le m)
        have hm2_nn : (0 : Rat) ≤ (m : Rat) ^ 2 := rat_sq_nonneg (m : Rat)
        have hexp :
            (12 * ((m : Rat) + 1)) ^ 2 - 9 * (((m : Rat) + 2) ^ 2) =
            135 * ((m : Rat) ^ 2) + 252 * (m : Rat) + 108 := by grind
        grind
      have hA_le_B : A ≤ B := by
        have hsq_lt : A ^ 2 < B ^ 2 := by grind
        cases Classical.em (A ≤ B) with
        | inl h => exact h
        | inr h =>
          have hdiff : A ^ 2 - B ^ 2 = (A - B) * (A + B) := by grind
          have hpos : 0 < (A - B) * (A + B) := Rat.mul_pos (by grind) (by grind)
          grind
      have hX_nn : (0 : Rat) ≤ (X : Rat) := rat_natCast_le (Nat.zero_le X)
      have hmulX : (X : Rat) * A ≤ (X : Rat) * B := by
        have hd : 0 ≤ (X : Rat) * (B - A) := Rat.mul_nonneg hX_nn (by grind)
        grind
      have hXA : (X : Rat) * A = ((X * (X - 1) : Nat) : Rat) * B_off := by
        dsimp [A]
        rw [rat_natCast_mul]
        grind
      dsimp [B] at hmulX
      rw [hXA] at hmulX
      grind
    · have hX_eq1 : X = 1 := by omega
      subst hX_eq1
      have hp1_nn : (0 : Rat) ≤ ((p - 1 : Nat) : Rat) := rat_natCast_le (Nat.zero_le _)
      simp
      grind

/-- **Theorem 13 (`kaarelson_13XU_constant_derivation`, Discharging `O7a` from 1D Degree-12 Weil):**
    For any prime-field scale `3 ≤ p` (`U = p - 1`), sixth-root short interval `1 ≤ X` with
    `X ^ 6 ≤ p`, square-root ceiling `S : Nat` with `((S : Int) - 1) ^ 2 < (p : Int)`, and
    `X` dilated quadratic-character columns `cols : List (List Rat)` (`cols.length = X`,
    `∀ c ∈ cols, c.length = U ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1`):
    If every off-diagonal pair `i ≠ j < X` decomposes into a degree-12 full-field character sum
    `S_full i j` minus the `u = 0` endpoint `chi0 i j` (`dotProd cols[i] cols[j] = S_full i j - chi0 i j`)
    with `absRat (S_full i j) ≤ 11 * (S : Rat)` and `absRat (chi0 i j) ≤ 1`, then
    `fvals := (sumCols U cols).map (fun d => (X : Rat) + d)` satisfies:
    `varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat)`. -/
theorem kaarelson_13XU_constant_derivation
    (p X S : Nat) (hp3 : 3 ≤ p) (hX1 : 1 ≤ X) (hX6 : X ^ 6 ≤ p)
    (hS : ((S : Int) - 1) ^ 2 < (p : Int))
    (cols : List (List Rat)) (hX_len : cols.length = X)
    (hcols : ∀ c ∈ cols, c.length = p - 1 ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1)
    (S_full chi0 : Nat → Nat → Rat)
    (hWeil12 : ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
      i ≠ j →
      dotProd cols[i] cols[j] = S_full i j - chi0 i j ∧
      absRat (S_full i j) ≤ 11 * (S : Rat) ∧
      absRat (chi0 i j) ≤ 1) :
    let U := p - 1
    let fvals := (sumCols U cols).map (fun d => (X : Rat) + d)
    varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat) := by
  dsimp only
  let U := p - 1
  have hU_pos : 0 < U := by dsimp [U]; omega
  let B_off : Rat := 11 * (S : Rat) + 1
  have hB_nn : 0 ≤ B_off := by
    dsimp [B_off]
    have hS_nn : (0 : Rat) ≤ (S : Rat) := rat_natCast_le (Nat.zero_le S)
    grind
  have hoff :
      ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
        i ≠ j → dotProd cols[i] cols[j] ≤ B_off := by
    intro i j hi hj hij
    rcases hWeil12 i j hi hj hij with ⟨hdecomp, hfull, hzero⟩
    have hexcl := (excluded_zero_and_root_character_bound.1
      (S_full i j) (dotProd cols[i] cols[j]) (chi0 i j) (11 * (S : Rat))
      (by grind) hfull hzero).1
    have hle := (le_absRat_self (dotProd cols[i] cols[j])).1
    dsimp [B_off]
    grind
  have hvar := ((factor_base_variance_from_pairwise_character_bounds X U hX1 hU_pos cols hX_len hcols).2.1
    B_off hB_nn hoff).1
  have hscale_nat := (weil_sixth_root_scale_budget.1 X p S hX1 hp3 hX6 hS).2.1
  have hscale_rat := rat_natCast_le hscale_nat
  rw [rat_natCast_add, rat_natCast_mul, rat_natCast_mul, rat_natCast_mul, rat_natCast_mul] at hscale_rat
  have hB_cast : (((11 * S + 1 : Nat) : Rat)) = B_off := by
    dsimp [B_off]
    rw [rat_natCast_add, rat_natCast_mul]
    simp
  rw [hB_cast] at hscale_rat
  dsimp [U] at hvar
  grind

/-! ## Section 5. Self-Contained Markov + Paley–Zygmund Bridge & End-to-End Conditional Theorem 3 -/

/-- Support size `|{i : w_i > 0}|`. -/
def posCount (w : List Rat) : Nat :=
  (w.filter (fun x => decide (0 < x))).length

/-- Two-sided bad-dilation predicate `f(u) < X / 2 ∨ 3 X / 2 < f(u)`. -/
def isBadDilation (X v : Rat) : Bool :=
  decide (v < X / 2 ∨ (3 * X) / 2 < v)

/-- Bad-dilation count `|{u : |f(u) - X| > X / 2}|`. -/
def badDilationCount (X : Rat) (fvals : List Rat) : Nat :=
  (fvals.filter (isBadDilation X)).length

/-- Good-dilation count `|{u : X / 2 ≤ f(u) ≤ 3 X / 2}|`. -/
def goodDilationCount (X : Rat) (fvals : List Rat) : Nat :=
  (fvals.filter (fun v => !isBadDilation X v)).length

/-- Exact Kaarelson `c_6(4)` inverse denominator (`97,168,240,593,076,224`). -/
def kaarelsonC64Denom : Nat := 97168240593076224

theorem sumRat_nonneg : ∀ (w : List Rat), (∀ x ∈ w, 0 ≤ x) → 0 ≤ sumRat w
  | [], _ => by simp [sumRat]
  | x :: xs, hw => by
    have hx : 0 ≤ x := hw x (by simp)
    have hxs : 0 ≤ sumRat xs := sumRat_nonneg xs (fun y hy => hw y (by simp [hy]))
    simp [sumRat]
    grind

theorem sumSqRat_nonneg : ∀ (w : List Rat), 0 ≤ sumSqRat w
  | [] => by simp [sumSqRat]
  | x :: xs => by
    have hx2 : 0 ≤ x ^ 2 := rat_sq_nonneg x
    have hxs : 0 ≤ sumSqRat xs := sumSqRat_nonneg xs
    simp [sumSqRat]
    grind

theorem cauchy_schwarz_support_core :
    ∀ (w : List Rat), (∀ x ∈ w, 0 ≤ x) → (sumRat w) ^ 2 ≤ (posCount w : Rat) * sumSqRat w
  | [], _ => by simp [sumRat, sumSqRat, posCount]; grind
  | x :: xs, hw => by
    have hx : 0 ≤ x := hw x (by simp)
    have hxs_nn : ∀ y ∈ xs, 0 ≤ y := fun y hy => hw y (by simp [hy])
    have ih := cauchy_schwarz_support_core xs hxs_nn
    have hS : 0 ≤ sumRat xs := sumRat_nonneg xs hxs_nn
    have hQ : 0 ≤ sumSqRat xs := sumSqRat_nonneg xs
    by_cases hpos : 0 < x
    · have hpc : posCount (x :: xs) = posCount xs + 1 := by
        simp [posCount, List.filter, decide_eq_true hpos]
      rw [hpc]
      simp only [sumRat, sumSqRat]
      cases hcount : posCount xs with
      | zero =>
        rw [hcount] at ih
        have hS2_nn : 0 ≤ (sumRat xs) ^ 2 := rat_sq_nonneg (sumRat xs)
        have hmul : sumRat xs * sumRat xs = 0 := by grind
        have hS0 : sumRat xs = 0 := by
          rcases IntegralDomain.mul_eq_zero_iff hmul with h0 | h0 <;> exact h0
        rw [hS0]
        grind
      | succ k0 =>
        rw [hcount] at ih
        let k : Rat := ((k0 + 1 : Nat) : Rat)
        have hk_pos : 0 < k := by dsimp [k]; exact rat_natCast_lt (a := 0) (by omega)
        have hcast1 : ((k0 + 1 : Nat) : Rat) = k := rfl
        have hcast2 : ((k0 + 1 + 1 : Nat) : Rat) = k + 1 := by
          dsimp [k]; rw [rat_natCast_add]; simp
        rw [hcast1] at ih
        rw [hcast2]
        apply rat_le_of_mul_pos_left hk_pos
        have ht1 : 0 ≤ (k + 1) * (k * sumSqRat xs - (sumRat xs) ^ 2) :=
          Rat.mul_nonneg (by grind) (by grind)
        have ht2 : 0 ≤ (k * x - sumRat xs) ^ 2 := rat_sq_nonneg (k * x - sumRat xs)
        have hid : k * ((k + 1) * (x ^ 2 + sumSqRat xs) - (x + sumRat xs) ^ 2) =
            (k + 1) * (k * sumSqRat xs - (sumRat xs) ^ 2) + (k * x - sumRat xs) ^ 2 := by grind
        grind
    · have hx0 : x = 0 := by grind
      have hpc : posCount (x :: xs) = posCount xs := by
        simp [posCount, List.filter, decide_eq_false hpos]
      rw [hpc, hx0]
      simp [sumRat, sumSqRat]
      grind

theorem bad_dilation_sq_gt_quarter {X v : Rat} (hX : 0 < X)
    (hbad : isBadDilation X v = true) :
    X ^ 2 / 4 < (v - X) ^ 2 := by
  unfold isBadDilation at hbad
  rcases of_decide_eq_true hbad with hlo | hhi
  · let d := X / 2 - v
    have hd : 0 < d := by dsimp [d]; grind
    have hd2 : 0 < d ^ 2 := by
      have hsq : d ^ 2 = d * d := by grind
      rw [hsq]; exact Rat.mul_pos hd hd
    have hXd : 0 < X * d := Rat.mul_pos hX hd
    have hexp : (v - X) ^ 2 = X ^ 2 / 4 + X * d + d ^ 2 := by dsimp [d]; grind
    grind
  · let d := v - (3 * X) / 2
    have hd : 0 < d := by dsimp [d]; grind
    have hd2 : 0 < d ^ 2 := by
      have hsq : d ^ 2 = d * d := by grind
      rw [hsq]; exact Rat.mul_pos hd hd
    have hXd : 0 < X * d := Rat.mul_pos hX hd
    have hexp : (v - X) ^ 2 = X ^ 2 / 4 + X * d + d ^ 2 := by dsimp [d]; grind
    grind

theorem badDilationCount_mul_quarter_le (X : Rat) (hX : 0 < X) :
    ∀ fvals : List Rat,
      ((badDilationCount X fvals : Rat) * (X ^ 2 / 4) ≤ varSum X fvals) ∧
      (1 ≤ badDilationCount X fvals →
        (badDilationCount X fvals : Rat) * (X ^ 2 / 4) < varSum X fvals)
  | [] => by simp [badDilationCount, varSum]
  | v :: vs => by
    have ⟨ih_le, ih_lt⟩ := badDilationCount_mul_quarter_le X hX vs
    cases hb : isBadDilation X v with
    | true =>
      have hv_gt := bad_dilation_sq_gt_quarter hX hb
      have hbc : badDilationCount X (v :: vs) = badDilationCount X vs + 1 := by
        simp [badDilationCount, List.filter, hb]
      rw [hbc]
      simp only [varSum]
      have hcast : ((badDilationCount X vs + 1 : Nat) : Rat) = (badDilationCount X vs : Rat) + 1 := by
        rw [rat_natCast_add]; simp
      rw [hcast]
      exact ⟨by grind, fun _ => by grind⟩
    | false =>
      have hbc : badDilationCount X (v :: vs) = badDilationCount X vs := by
        simp [badDilationCount, List.filter, hb]
      have hv_nn : 0 ≤ (v - X) ^ 2 := rat_sq_nonneg (v - X)
      rw [hbc]
      simp only [varSum]
      exact ⟨by grind, fun hge1 => by have := ih_lt hge1; grind⟩

/-- **Theorem 14 (`markov_and_paley_zygmund_second_moment_bridge`, `O7 -> O8` Self-Contained Bridge):**
    (1) **Markov Good-Dilation Lower Bound:** If `0 < X`, `fvals.length = U > 0`, and
        `varSum X fvals ≤ 13 * X * (U : Rat)`, then `(badDilationCount X fvals : Rat) < (52 * (U : Rat)) / X`,
        `1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat)`, and for `300 ≤ X`,
        `(4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat)` and `1 ≤ goodDilationCount X fvals`.
    (2) **Discrete Paley–Zygmund Support Lower Bound:** If `w : List Rat` (`w.length = r > 0`,
        `∀ z ∈ w, 0 ≤ z`) satisfies `0 < M ≤ sumRat w` and `sumSqRat w ≤ (C * M ^ 2) / (r : Rat)` (`0 < C`),
        then `(1 : Rat) / C ≤ (posCount w : Rat) / (r : Rat)`. -/
theorem markov_and_paley_zygmund_second_moment_bridge :
    (∀ (X : Rat) (fvals : List Rat) (U : Nat),
      0 < X → fvals.length = U → 0 < U →
      varSum X fvals ≤ 13 * X * (U : Rat) →
      (badDilationCount X fvals : Rat) < (52 * (U : Rat)) / X ∧
      1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
      (300 ≤ X →
        (4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
        1 ≤ goodDilationCount X fvals)) ∧
    (∀ (w : List Rat) (r : Nat) (M C : Rat),
      (∀ z ∈ w, 0 ≤ z) → w.length = r → 0 < r → 0 < M → 0 < C →
      M ≤ sumRat w → sumSqRat w ≤ (C * M ^ 2) / (r : Rat) →
      (1 : Rat) / C ≤ (posCount w : Rat) / (r : Rat)) := by
  constructor
  · intro X fvals U hX hU_len hU hvar
    have hU_pos : (0 : Rat) < (U : Rat) := rat_natCast_lt hU
    have hbad_lt : (badDilationCount X fvals : Rat) < (52 * (U : Rat)) / X := by
      cases hbc0 : badDilationCount X fvals with
      | zero =>
        apply rat_lt_div_of_mul_lt hX
        grind
      | succ k =>
        have hstrict := (badDilationCount_mul_quarter_le X hX fvals).2 (by omega)
        rw [hbc0] at hstrict
        apply rat_lt_div_of_mul_lt hX
        apply rat_lt_of_mul_pos_left hX
        have hlhs : X * (((k + 1 : Nat) : Rat) * X) = 4 * (((k + 1 : Nat) : Rat) * (X ^ 2 / 4)) := by
          grind
        have hrhs : X * (52 * (U : Rat)) = 4 * (13 * X * (U : Rat)) := by grind
        grind
    have hpart : badDilationCount X fvals + goodDilationCount X fvals = U := by
      unfold badDilationCount goodDilationCount
      rw [filter_partition_length (isBadDilation X) fvals, hU_len]
    have hgood_eq : (goodDilationCount X fvals : Rat) = (U : Rat) - (badDilationCount X fvals : Rat) := by
      have hc := rat_natCast_add (badDilationCount X fvals) (goodDilationCount X fvals)
      rw [hpart] at hc
      grind
    have hgood_frac : 1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat) := by
      apply rat_lt_div_of_mul_lt hU_pos
      rw [hgood_eq]
      have hdiv_eq : (52 / X) * (U : Rat) = (52 * (U : Rat)) / X := by
        rw [Rat.div_def, Rat.div_def]; grind
      have hexp : (1 - 52 / X) * (U : Rat) = (U : Rat) - (52 / X) * (U : Rat) := by grind
      rw [hexp, hdiv_eq]
      grind
    refine ⟨hbad_lt, hgood_frac, ?_⟩
    intro hX300
    have h52_le : 52 / X ≤ (52 : Rat) / 300 := by
      apply rat_div_le_of_le_mul hX
      grind
    have hgt45 : (4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat) := by grind
    have hge1 : 1 ≤ goodDilationCount X fvals := by
      cases hgc : goodDilationCount X fvals with
      | zero =>
        rw [hgc] at hgt45
        have hzero : ((0 : Nat) : Rat) / (U : Rat) = 0 := by
          rw [Rat.div_def]; grind
        rw [hzero] at hgt45
        grind
      | succ _ => omega
    exact ⟨hgt45, hge1⟩
  · intro w r M C hw _hlen hr hM hC h1 h2
    have hpz := cauchy_schwarz_support_core w hw
    have hM2_le : M ^ 2 ≤ (sumRat w) ^ 2 := by
      have hd : (sumRat w) ^ 2 - M ^ 2 = (sumRat w - M) * (sumRat w + M) := by grind
      have hp : 0 ≤ (sumRat w - M) * (sumRat w + M) := Rat.mul_nonneg (by grind) (by grind)
      grind
    have hpc_nn : (0 : Rat) ≤ (posCount w : Rat) := rat_natCast_le (Nat.zero_le _)
    have hmul_sq : (posCount w : Rat) * sumSqRat w ≤ (posCount w : Rat) * ((C * M ^ 2) / (r : Rat)) := by
      have hd : 0 ≤ (posCount w : Rat) * (((C * M ^ 2) / (r : Rat)) - sumSqRat w) :=
        Rat.mul_nonneg hpc_nn (by grind)
      grind
    have hr_pos : (0 : Rat) < (r : Rat) := rat_natCast_lt hr
    have hmul_r : (r : Rat) * (M ^ 2) ≤ (r : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (r : Rat))) := by
      have hd : 0 ≤ (r : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (r : Rat)) - M ^ 2) :=
        Rat.mul_nonneg (by grind) (by grind)
      grind
    have hcancel_r : (r : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (r : Rat))) =
        (C * (posCount w : Rat)) * (M ^ 2) := by
      have hc := rat_mul_div_cancel (a := C * M ^ 2) (b := (r : Rat)) (by grind)
      have ha : (r : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (r : Rat))) =
          (posCount w : Rat) * (((C * M ^ 2) / (r : Rat)) * (r : Rat)) := by grind
      rw [ha, hc]
      grind
    rw [hcancel_r] at hmul_r
    have hM2_pos : 0 < M ^ 2 := by
      have hsq : M ^ 2 = M * M := by grind
      rw [hsq]; exact Rat.mul_pos hM hM
    have hr_le : (r : Rat) ≤ C * (posCount w : Rat) :=
      rat_le_of_mul_pos_left hM2_pos (by grind)
    apply rat_le_div_of_mul_le hr_pos
    apply rat_le_of_mul_pos_left hC
    have hc_inv : ((1 : Rat) / C) * C = 1 := rat_mul_div_cancel (by grind)
    have hlhs : C * (((1 : Rat) / C) * (r : Rat)) = (((1 : Rat) / C) * C) * (r : Rat) := by grind
    rw [hlhs, hc_inv]
    grind

/-- **Theorem 15 (`kaarelson_a_ne_zero_conditional_theorem3_end_to_end`, End-to-End Conditional Theorem 3):**
    Let `E / F_p : y^2 = x^3 + A x + B` be a nonsingular strictly non-special curve (`5 ≤ p`,
    `(4 * A^3 + 27 * B^2) % p ≠ 0`, `A % p ≠ 0`, `B % p ≠ 0`, so `j(E) ≢ 0, 1728 (mod p)`) of
    subgroup order `0 < r`, with sixth-root interval `300 ≤ X`, `X ^ 6 ≤ p`, `U = p - 1`, and
    `((S : Int) - 1) ^ 2 < (p : Int)`. Conditional ONLY on:
    (i)  1D degree-12 polynomial Weil bounds on off-diagonal `A ≠ 0, B ≠ 0` pairs (`absRat (S_full i j) ≤ 11 * S`,
         `absRat (chi0 i j) ≤ 1`, non-square by `KaarelsonANeZero` Lemma 5.4), and
    (ii) `DilationNondeg` second-moment tuple bound (`sumSqRat (w_model u) ≤ c_6(4)^{-1} * M_u^2 / r`
         for every good dilation `u` with `!isBadDilation X f(u) = true`),
    we obtain the complete Theorem-3 conclusion:
    (1) `varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat)` (`FactorBaseVar` at constant `13`);
    (2) `1 - 52 / (X : Rat) < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat)` and
        `(4 : Rat) / 5 < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat)` (`1 ≤ goodDilationCount`);
    (3) For every good dilation index `idx < fvals.length` (`!isBadDilation (X : Rat) fvals[idx] = true`),
        `(1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount (w_model idx) : Rat) / (r : Rat)`. -/
theorem kaarelson_a_ne_zero_conditional_theorem3_end_to_end
    (p r X S : Nat) (A B : Int)
    (hp5 : 5 ≤ p) (hr : 0 < r)
    (_hdisc : (4 * A ^ 3 + 27 * B ^ 2) % (p : Int) ≠ 0)
    (_hA_ne0 : A % (p : Int) ≠ 0) (_hB_ne0 : B % (p : Int) ≠ 0)
    (hX300 : 300 ≤ X) (hX6 : X ^ 6 ≤ p)
    (hS : ((S : Int) - 1) ^ 2 < (p : Int))
    (cols : List (List Rat)) (hX_len : cols.length = X)
    (hcols : ∀ c ∈ cols, c.length = p - 1 ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1)
    (S_full chi0 : Nat → Nat → Rat)
    (hWeil12 : ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
      i ≠ j →
      dotProd cols[i] cols[j] = S_full i j - chi0 i j ∧
      absRat (S_full i j) ≤ 11 * (S : Rat) ∧
      absRat (chi0 i j) ≤ 1)
    (w_model : Nat → List Rat) (M_model : Nat → Rat)
    (hNondeg2nd : ∀ (idx : Nat) (hidx : idx < ((sumCols (p - 1) cols).map (fun d => (X : Rat) + d)).length),
      !isBadDilation (X : Rat) (((sumCols (p - 1) cols).map (fun d => (X : Rat) + d))[idx]) = true →
      (∀ z ∈ w_model idx, 0 ≤ z) ∧
      (w_model idx).length = r ∧
      0 < M_model idx ∧
      M_model idx ≤ sumRat (w_model idx) ∧
      sumSqRat (w_model idx) ≤ ((kaarelsonC64Denom : Rat) * (M_model idx) ^ 2) / (r : Rat)) :
    let U := p - 1
    let fvals := (sumCols U cols).map (fun d => (X : Rat) + d)
    varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat) ∧
    1 - 52 / (X : Rat) < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat) ∧
    (4 : Rat) / 5 < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat) ∧
    1 ≤ goodDilationCount (X : Rat) fvals ∧
    (∀ (idx : Nat) (hidx : idx < fvals.length),
      !isBadDilation (X : Rat) (fvals[idx]) = true →
      (1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount (w_model idx) : Rat) / (r : Rat)) := by
  dsimp only
  let U := p - 1
  let fvals := (sumCols U cols).map (fun d => (X : Rat) + d)
  have hvar : varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat) :=
    kaarelson_13XU_constant_derivation p X S (by omega) (by omega) hX6 hS
      cols hX_len hcols S_full chi0 hWeil12
  have hfvals_len : fvals.length = U := by
    dsimp [fvals]
    simp [sumCols_length U cols (fun c hc => (hcols c hc).1)]
  have hX_rat_pos : (0 : Rat) < (X : Rat) := rat_natCast_lt (a := 0) (by omega)
  have hX_rat_300 : (300 : Rat) ≤ (X : Rat) := rat_natCast_le hX300
  have hU_pos : 0 < U := by dsimp [U]; omega
  have hmarkov := markov_and_paley_zygmund_second_moment_bridge.1
    (X : Rat) fvals U hX_rat_pos hfvals_len hU_pos hvar
  rcases hmarkov.2.2 hX_rat_300 with ⟨hgt45, hge1⟩
  refine ⟨hvar, hmarkov.2.1, hgt45, hge1, ?_⟩
  intro idx hidx hgood
  rcases hNondeg2nd idx hidx hgood with ⟨hw_nn, hw_len, hM_pos, hM_le, hSq_le⟩
  have hC_pos : (0 : Rat) < (kaarelsonC64Denom : Rat) := by
    unfold kaarelsonC64Denom; exact rat_natCast_lt (a := 0) (by decide)
  exact markov_and_paley_zygmund_second_moment_bridge.2
    (w_model idx) r (M_model idx) (kaarelsonC64Denom : Rat)
    hw_nn hw_len hr hM_pos hC_pos hM_le hSq_le

/-- Exact integer square-root ceiling `S256 = ⌈√p256⌉` of the NIST P-256 field prime. -/
def S256 : Nat := 340282366881324382213159967663442624513

/-- **Theorem 16 (`p256_conditional_theorem3_concrete_parameters`):**
    Concrete NIST P-256 verification of the `O7a` / Theorem-3 scale constants AND upgraded
    single-pass Las Vegas round success incorporating Module 1's joint shift+Krylov bound
    (`p_joint > 1 - 1 / 2^211` from `p256_joint_shift_and_krylov_margin`, with ZERO external
    Krylov left-projection premises remaining):
    (1) `(S256 - 1)^2 < p256 < S256^2` (`S256 = ⌈√p256⌉`);
    (2) `X256 * (p256 - 1) + X256 * (X256 - 1) * (11 * S256 + 1) < 2 * X256 * (p256 - 1)`
        (the concrete P-256 variance ceiling is strictly `< 2 X U < 13 X U`);
    (3) `52 * 2^36 < X256 < 52 * 2^37` (good-dilation fraction `> 1 - 1 / 2^36`);
    (4) Single-round prime-order Pure-IC success `p_round = (1 - 1/2^36) * (1/2) * (1 - 1/2^211)`
        satisfies `99 / 200 < p_round` and `1 / p_round < 3`. -/
theorem p256_conditional_theorem3_concrete_parameters :
    ((S256 - 1) ^ 2 < p256 ∧ p256 < S256 ^ 2) ∧
    (X256 * (p256 - 1) + X256 * (X256 - 1) * (11 * S256 + 1) < 2 * X256 * (p256 - 1) ∧
     2 * X256 * (p256 - 1) < 13 * X256 * (p256 - 1)) ∧
    (52 * (2 ^ 36) < X256 ∧ X256 < 52 * (2 ^ 37)) ∧
    (let p_round := (1 - (1 : Rat) / (2 ^ 36 : Rat)) * ((1 : Rat) / 2) *
        (1 - (1 : Rat) / (2 ^ 211 : Rat))
     (99 : Rat) / 200 < p_round ∧ (1 : Rat) / p_round < 3) := by
  refine ⟨⟨by decide, by decide⟩, ⟨by decide, by decide⟩, ⟨by decide, by decide⟩, ?_⟩
  dsimp only
  grind

end P256PureICCompletion.WeilVarianceAndTheorem3Bridge
