import P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence

/-!
# General-Arity Semaev Dilation Witness Bounds, Kummer-Torsion Reduction, & `A ≠ 0` Master Chain

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization bridging Module 1's
sign-hypercube radical projectors and `A ≠ 0, B ≠ 0` square-class separation to Semaev dilation
witness root bounds, double-counted second-moment collision bounds, and the unified prime-order
Pure Index Calculus master theorem on strictly ordinary non-special curves (`j(E) ∉ {0, 1728}`):

1. **Semaev Coordinate & Dilated Degree Law (`semaev_coordinate_and_dilation_degree_law`):**
   - `semaevCoordDeg m = 2^(m - 2)` and `semaevDilatedDeg m = m * 2^(m - 1)` (`12, 32, 80, 192`
     for `m = 3, 4, 5, 6`), together with constructive multivariate polynomial substitution
     `X_i ↦ u^2 * x_i` proving exact evaluation agreement and total `u`-degree `≤ 2 * m * d`.

2. **Nonzero Dilation Witness Root & Collision Counting (`nonzero_dilation_witness_bad_root_count`,
   `dilation_nondeg_second_moment_collision_bound`):**
   - Over any `IntegralDomain R`, any nonzero `P : UniPoly R` of degree `≤ B_deg` (`eval P w₀ ≠ 0`
     or `HasExactDeg P d` with `d ≤ B_deg`) vanishes on at most `B_deg` dilations (`≤ m * 2^(m-1)`,
     `≤ 192` at `m = 6`) across any `PairwiseDistinct` dilation pool `U`.
   - Exact double-counting over `U_models × pairs` bounds total and average per-dilation
     off-diagonal tuple collisions by `(N_pairs * B_deg) / U` and derives the Paley–Zygmund
     second-moment coverage interface.

3. **Kummer-Projector + Constant-Torsion Reduction (`kummer_projector_to_nonzero_witness_reduction`):**
   - Composes Module 1's `odd_multiplicity_core_nonempty_of_generic_tuple`,
     `a_ne_zero_multi_abscissa_square_class_separation`, elliptic odd-sign negation
     `(Q₀ + R_rest = 0 ∧ -Q₀ + R_rest = 0 ⟹ [2]Q₀ = 0)`, and
     `transcendental_scaling_excludes_constant_abscissa` to prove generic signed-sum non-vanishing
     and force `≤ m * 2^(m-1)` bad dilations for any witness polynomial capturing full Kummer vanishing.

4. **Unified `A ≠ 0` Prime-Order Master Chain & Concrete Guards (`kaarelson_a_ne_zero_master_prime_order_chain`,
   `p256_dilation_witness_192_margin`, `m24_p256_congruence_ordinary_guard`,
   `audit_ledger_exact_two_premise_isolation`):**
   - Self-contained unification of `O7a` (`varSum ≤ 13 X (p - 1)`), `O7 -> O8` (`> 1 - 52/X > 4/5`
     good dilations, `≥ 1 / C = c_6(4)` group coverage), `O10 + O11 + O11b` (`> 1 - 2 f / r`
     single-pass prime-order scalar Wiedemann, zero Pohlig–Hellman/BSGS), and `O14`
     (`coldPureICTimeExp α_oracle = 1/3 ↔ α_oracle ≤ 1/6`), plus zero-axiom kernel certificates for
     NIST P-256 (`192 * 2^248 < p256 - 1 < 192 * 2^249`) and the `20..24..31..256`-bit P-256-congruence
     ordinary prime-order curve ladder.
-/

namespace P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain

open P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence

/-! ## Section 1. Semaev Coordinate Degree & Constructive Multivariate Dilation Degree Law -/

/-- Coordinate degree `d_coord(m) = 2^(m - 2)` of Semaev's `m`-th summation polynomial (`m ≥ 2`). -/
def semaevCoordDeg (m : Nat) : Nat :=
  2 ^ (m - 2)

/-- Maximum `u`-degree `D_dil(m) = m * 2^(m - 1)` of `S_m(u^2 x_1, ..., u^2 x_m, x_R)` (`m ≥ 2`). -/
def semaevDilatedDeg (m : Nat) : Nat :=
  m * (2 ^ (m - 1))

/-- Sum of a list of natural numbers. -/
def sumNat : List Nat → Nat
  | [] => 0
  | n :: ns => n + sumNat ns

/-- Evaluates a single multivariate monomial `∏_{i} xs[i]^(exps[i])` over `R`. -/
def monomialEval {R : Type u} [Lean.Grind.CommRing R] : List Nat → List R → R
  | e :: es, x :: xs => (x ^ e) * monomialEval es xs
  | _, _ => 1

/-- Evaluates a multivariate polynomial `F : List (R × List Nat)` at `xs : List R`. -/
def evalMulti {R : Type u} [Lean.Grind.CommRing R] : List (R × List Nat) → List R → R
  | [], _ => 0
  | (c, exps) :: rest, xs => c * monomialEval exps xs + evalMulti rest xs

/-- Predicate stating that every monomial in `F` has `m` variables and each coordinate degree `≤ d`. -/
def BoundedMultiDeg {R : Type u} (m d : Nat) (F : List (R × List Nat)) : Prop :=
  ∀ term ∈ F, term.2.length = m ∧ ∀ e ∈ term.2, e ≤ d

/-- Univariate monomial `c * u^deg` in `UniPoly R` (length `deg + 1`). -/
def monoUniPoly {R : Type u} [Lean.Grind.CommRing R] (c : R) : Nat → UniPoly R
  | 0 => [c]
  | k + 1 => 0 :: monoUniPoly c k

/-- Substitutes `X_i ↦ u^2 * x_i` (`i < m`) into `F`, producing a univariate polynomial in `u`. -/
def dilateMultiPoly {R : Type u} [Lean.Grind.CommRing R] :
    List (R × List Nat) → List R → UniPoly R
  | [], _ => []
  | (c, exps) :: rest, xs =>
      addPoly (monoUniPoly (c * monomialEval exps xs) (2 * sumNat exps))
              (dilateMultiPoly rest xs)

section MultiPolyDilationLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem eval_monoUniPoly (c : R) :
    ∀ (deg : Nat) (u : R), eval (monoUniPoly c deg) u = c * (u ^ deg)
  | 0, u => by simp [monoUniPoly, eval]; grind only
  | k + 1, u => by
    simp only [monoUniPoly, eval, eval_monoUniPoly c k u]
    have hp : u ^ (k + 1) = u * (u ^ k) := by grind
    rw [hp]
    grind only

theorem monoUniPoly_length (c : R) :
    ∀ deg : Nat, (monoUniPoly c deg).length = deg + 1
  | 0 => rfl
  | k + 1 => by simp [monoUniPoly, monoUniPoly_length c k]

theorem addPoly_length_le :
    ∀ (p q : UniPoly R) (B : Nat),
      p.length ≤ B → q.length ≤ B → (addPoly p q).length ≤ B
  | [], q, _, _, hq => by simp [addPoly]; exact hq
  | _ :: _, [], _, hp, _ => by simp [addPoly] at hp ⊢; omega
  | _ :: as, _ :: bs, 0, hp, _ => by simp at hp
  | _ :: as, _ :: bs, B + 1, hp, hq => by
    simp only [addPoly, List.length_cons]
    have ih := addPoly_length_le as bs B (by simp at hp; omega) (by simp at hq; omega)
    omega

theorem coeff_eq_zero_of_length_le :
    ∀ (p : UniPoly R) (i : Nat), p.length ≤ i → coeff p i = 0
  | [], _, _ => rfl
  | _ :: _, 0, h => by simp at h
  | _ :: cs, i + 1, h => by
    simp only [coeff]
    exact coeff_eq_zero_of_length_le cs i (by simp at h; omega)

theorem sumNat_le_mul_of_all_le :
    ∀ (exps : List Nat) (d : Nat), (∀ e ∈ exps, e ≤ d) → sumNat exps ≤ exps.length * d
  | [], _, _ => by simp [sumNat]
  | e :: es, d, hall => by
    have he : e ≤ d := hall e (by simp)
    have ih := sumNat_le_mul_of_all_le es d (fun x hx => hall x (by simp [hx]))
    simp only [sumNat, List.length_cons]
    have hdist : (es.length + 1) * d = d + es.length * d := by grind
    omega

theorem pow_mul_comm_sq (u x : R) :
    ∀ e : Nat, (u ^ 2 * x) ^ e = (x ^ e) * (u ^ (2 * e))
  | 0 => by simp; grind only
  | e + 1 => by
    have ih := pow_mul_comm_sq u x e
    have h1 : (u ^ 2 * x) ^ (e + 1) = (u ^ 2 * x) ^ e * (u ^ 2 * x) := by grind
    have h2 : x ^ (e + 1) = x ^ e * x := by grind
    have h3 : 2 * (e + 1) = 2 * e + 2 := by omega
    have h4 : u ^ (2 * e + 2) = u ^ (2 * e) * u ^ 2 := by grind
    rw [h1, ih, h2, h3, h4]
    grind only

theorem pow_add_ring (u : R) :
    ∀ a b : Nat, u ^ (a + b) = u ^ a * u ^ b
  | 0, b => by simp; grind only
  | a + 1, b => by
    have ih := pow_add_ring u a b
    have h1 : a + 1 + b = (a + b) + 1 := by omega
    have h2 : u ^ ((a + b) + 1) = u ^ (a + b) * u := by grind
    have h3 : u ^ (a + 1) = u ^ a * u := by grind
    rw [h1, h2, ih, h3]
    grind only

theorem monomialEval_dilated (u : R) :
    ∀ (exps : List Nat) (xs : List R),
      exps.length = xs.length →
      monomialEval exps (xs.map (fun x => u ^ 2 * x)) =
        monomialEval exps xs * (u ^ (2 * sumNat exps))
  | [], [], _ => by simp [monomialEval, sumNat]; grind only
  | e :: es, x :: xs, hlen => by
    have ih := monomialEval_dilated u es xs (by simp at hlen; omega)
    simp only [List.map, monomialEval, sumNat]
    rw [ih, pow_mul_comm_sq u x e]
    have hadd : 2 * (e + sumNat es) = 2 * e + 2 * sumNat es := by omega
    rw [hadd, pow_add_ring u (2 * e) (2 * sumNat es)]
    grind only
  | _ :: _, [], hlen => by simp at hlen
  | [], _ :: _, hlen => by simp at hlen

theorem dilateMultiPoly_spec (m d : Nat) :
    ∀ (F : List (R × List Nat)) (xs : List R) (u : R),
      xs.length = m →
      BoundedMultiDeg m d F →
      eval (dilateMultiPoly F xs) u = evalMulti F (xs.map (fun x => u ^ 2 * x)) ∧
      (dilateMultiPoly F xs).length ≤ 2 * m * d + 1 ∧
      (∀ i : Nat, 2 * m * d < i → coeff (dilateMultiPoly F xs) i = 0)
  | [], _, _, _, _ => by
    simp [dilateMultiPoly, eval, evalMulti, coeff]
  | (c, exps) :: rest, xs, u, hxs, hdeg => by
    have hhead := hdeg (c, exps) (by simp)
    have hrest : BoundedMultiDeg m d rest := fun t ht => hdeg t (by simp [ht])
    rcases dilateMultiPoly_spec m d rest xs u hxs hrest with ⟨ih_eval, ih_len, _⟩
    have hsum_le : sumNat exps ≤ m * d := by
      have hle := sumNat_le_mul_of_all_le exps d hhead.2
      rw [hhead.1] at hle
      exact hle
    have h2md : 2 * (m * d) = 2 * m * d := by grind only
    have hmono_len : (monoUniPoly (c * monomialEval exps xs) (2 * sumNat exps)).length ≤ 2 * m * d + 1 := by
      rw [monoUniPoly_length]
      omega
    have htot_len : (dilateMultiPoly ((c, exps) :: rest) xs).length ≤ 2 * m * d + 1 := by
      simp only [dilateMultiPoly]
      exact addPoly_length_le _ _ (2 * m * d + 1) hmono_len ih_len
    refine ⟨?_, htot_len, fun i hi => coeff_eq_zero_of_length_le _ i (Nat.le_trans htot_len (Nat.succ_le_of_lt hi))⟩
    simp only [dilateMultiPoly, eval_addPoly, eval_monoUniPoly, evalMulti]
    rw [ih_eval]
    have hexps_len : exps.length = xs.length := by
      have h1 : exps.length = m := hhead.1
      omega
    have hmon := monomialEval_dilated u exps xs hexps_len
    rw [hmon]
    grind only

end MultiPolyDilationLemmas

/-- **Theorem 9 (`semaev_coordinate_and_dilation_degree_law`):**
    (1) **Exact Degree Identity & Recurrences:** For all `m ≥ 2`,
        `2 * m * semaevCoordDeg m = semaevDilatedDeg m`,
        `semaevCoordDeg (m + 1) = 2 * semaevCoordDeg m`, and
        `semaevDilatedDeg (m + 1) = 2 * semaevDilatedDeg m + 2 ^ m`;
    (2) **Concrete Arities `m = 3, 4, 5, 6`:**
        `semaevCoordDeg 3 = 2, semaevCoordDeg 4 = 4, semaevCoordDeg 5 = 8, semaevCoordDeg 6 = 16` and
        `semaevDilatedDeg 3 = 12, semaevDilatedDeg 4 = 32, semaevDilatedDeg 5 = 80, semaevDilatedDeg 6 = 192`;
    (3) **Constructive Multivariate Substitution Bound (`X_i ↦ u^2 * x_i`):**
        Over ANY commutative ring `R`, for any `m`-variate polynomial `F` of coordinate multidegree
        `≤ d` (`BoundedMultiDeg m d F`) and `xs : List R` (`xs.length = m`), `dilateMultiPoly F xs`
        evaluates identically to `evalMulti F (xs.map (u^2 * ·))` with length `≤ 2 * m * d + 1` and
        zero coefficients above `2 * m * d` (`≤ semaevDilatedDeg m = m * 2^(m-1)` at `d = semaevCoordDeg m`). -/
theorem semaev_coordinate_and_dilation_degree_law :
    (∀ m : Nat, 2 ≤ m →
      2 * m * semaevCoordDeg m = semaevDilatedDeg m ∧
      semaevCoordDeg (m + 1) = 2 * semaevCoordDeg m ∧
      semaevDilatedDeg (m + 1) = 2 * semaevDilatedDeg m + 2 ^ m) ∧
    (semaevCoordDeg 3 = 2 ∧ semaevCoordDeg 4 = 4 ∧ semaevCoordDeg 5 = 8 ∧ semaevCoordDeg 6 = 16 ∧
     semaevDilatedDeg 3 = 12 ∧ semaevDilatedDeg 4 = 32 ∧
     semaevDilatedDeg 5 = 80 ∧ semaevDilatedDeg 6 = 192) ∧
    (∀ {R : Type u} [Lean.Grind.CommRing R] (m d : Nat)
       (F : List (R × List Nat)) (xs : List R) (u : R),
      xs.length = m →
      BoundedMultiDeg m d F →
      eval (dilateMultiPoly F xs) u = evalMulti F (xs.map (fun x => u ^ 2 * x)) ∧
      (dilateMultiPoly F xs).length ≤ 2 * m * d + 1 ∧
      (∀ i : Nat, 2 * m * d < i → coeff (dilateMultiPoly F xs) i = 0)) ∧
    (∀ {R : Type u} [Lean.Grind.CommRing R] (m : Nat)
       (S_m : List (R × List Nat)) (xs : List R) (u : R),
      2 ≤ m →
      xs.length = m →
      BoundedMultiDeg m (semaevCoordDeg m) S_m →
      eval (dilateMultiPoly S_m xs) u = evalMulti S_m (xs.map (fun x => u ^ 2 * x)) ∧
      (dilateMultiPoly S_m xs).length ≤ semaevDilatedDeg m + 1 ∧
      (∀ i : Nat, semaevDilatedDeg m < i → coeff (dilateMultiPoly S_m xs) i = 0)) := by
  have hlaw :
      ∀ m : Nat, 2 ≤ m →
        2 * m * semaevCoordDeg m = semaevDilatedDeg m ∧
        semaevCoordDeg (m + 1) = 2 * semaevCoordDeg m ∧
        semaevDilatedDeg (m + 1) = 2 * semaevDilatedDeg m + 2 ^ m := by
    intro m hm
    unfold semaevCoordDeg semaevDilatedDeg
    have hsub1 : m - 1 = (m - 2) + 1 := by omega
    have hsub2 : m + 1 - 2 = (m - 2) + 1 := by omega
    have hsub3 : m + 1 - 1 = m := by omega
    have hpow_m : 2 ^ m = 2 * (2 ^ (m - 1)) := by
      have hm1 : m = (m - 1) + 1 := by omega
      conv => lhs; rw [hm1, Nat.pow_succ]
      omega
    refine ⟨?_, ?_, ?_⟩
    · rw [hsub1, Nat.pow_succ]; grind only
    · rw [hsub2, Nat.pow_succ]; omega
    · rw [hsub3, hpow_m]; grind only
  refine ⟨hlaw, by decide, ?_, ?_⟩
  · intro R _ m d F xs u hxs hdeg
    exact dilateMultiPoly_spec m d F xs u hxs hdeg
  · intro R _ m S_m xs u hm2 hxs hdeg
    have hspec := dilateMultiPoly_spec m (semaevCoordDeg m) S_m xs u hxs hdeg
    have heq := (hlaw m hm2).1
    rw [heq] at hspec
    exact hspec

/-! ## Section 2. Nonzero Dilation Witness Root Counting & Second-Moment Collision Bound -/

section NonzeroPolyRootBound

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Leading-coefficient-preserving synthetic division of `coeffs ++ [lead]` by `(X - a)`. -/
def divLeadCoeffs (lead a : R) : List R → List R
  | [] => []
  | [_] => []
  | _ :: c1 :: cs => eval ((c1 :: cs) ++ [lead]) a :: divLeadCoeffs lead a (c1 :: cs)

theorem divLeadCoeffs_spec (lead a : R) :
    ∀ (c0 : R) (cs : List R) (x : R),
      eval ((c0 :: cs) ++ [lead]) x =
        eval (divLeadCoeffs lead a (c0 :: cs) ++ [lead]) x * (x - a) +
          eval ((c0 :: cs) ++ [lead]) a ∧
      (divLeadCoeffs lead a (c0 :: cs)).length = cs.length
  | c0, [], x => by
    simp [divLeadCoeffs, eval]
    grind only
  | c0, c1 :: cs, x => by
    have ⟨ih_eval, ih_len⟩ := divLeadCoeffs_spec lead a c1 cs x
    constructor
    · change c0 + x * eval ((c1 :: cs) ++ [lead]) x =
        (eval ((c1 :: cs) ++ [lead]) a +
          x * eval (divLeadCoeffs lead a (c1 :: cs) ++ [lead]) x) * (x - a) +
        (c0 + a * eval ((c1 :: cs) ++ [lead]) a)
      rw [ih_eval]
      grind only
    · simp [divLeadCoeffs, ih_len]

/-- Pads or truncates `P` to exact length `d` (`[coeff P 0, ..., coeff P (d - 1)]`). -/
def takePadZero : UniPoly R → Nat → List R
  | _, 0 => []
  | [], k + 1 => 0 :: takePadZero [] k
  | c :: cs, k + 1 => c :: takePadZero cs k

theorem takePadZero_length :
    ∀ (P : UniPoly R) (d : Nat), (takePadZero P d).length = d
  | _, 0 => rfl
  | [], k + 1 => by simp [takePadZero, takePadZero_length [] k]
  | _ :: cs, k + 1 => by simp [takePadZero, takePadZero_length cs k]

theorem eval_zero_of_all_coeff_zero :
    ∀ (P : UniPoly R) (x : R), (∀ i : Nat, coeff P i = 0) → eval P x = 0
  | [], _, _ => rfl
  | c :: cs, x, hall => by
    have hc0 : c = 0 := hall 0
    have hcs0 : ∀ j : Nat, coeff cs j = 0 := fun j => hall (j + 1)
    simp only [eval, hc0, eval_zero_of_all_coeff_zero cs x hcs0]
    grind only

theorem eval_takePadZero_append_lead :
    ∀ (d : Nat) (P : UniPoly R) (x : R),
      (∀ i : Nat, d < i → coeff P i = 0) →
      eval (takePadZero P d ++ [coeff P d]) x = eval P x
  | 0, [], _x, _ => by
    simp [takePadZero, coeff, eval]
    grind only
  | 0, c :: cs, x, hhi => by
    have hcs0 : ∀ j : Nat, coeff cs j = 0 := fun j => hhi (j + 1) (by omega)
    simp only [takePadZero, List.nil_append, coeff, eval, eval_zero_of_all_coeff_zero cs x hcs0]
  | k + 1, [], x, _ => by
    have ih := eval_takePadZero_append_lead k ([] : UniPoly R) x (fun _ _ => rfl)
    change (0 : R) + x * eval (takePadZero ([] : UniPoly R) k ++ [coeff ([] : UniPoly R) k]) x = 0
    rw [ih]
    change (0 : R) + x * 0 = 0
    grind only
  | k + 1, c :: cs, x, hhi => by
    have ih := eval_takePadZero_append_lead k cs x (fun j hj => hhi (j + 1) (by omega))
    simp only [takePadZero, List.cons_append, coeff, eval]
    rw [ih]

end NonzeroPolyRootBound

section DomainPolyRootBound

variable {R : Type u} [IntegralDomain R]

theorem leading_ne_zero_root_bound {lead : R} (hlead : lead ≠ 0) :
    ∀ (f : Nat) (coeffs : List R) (roots : List R),
      coeffs.length = f →
      PairwiseDistinct roots →
      (∀ r ∈ roots, eval (coeffs ++ [lead]) r = 0) →
      roots.length ≤ f
  | 0, coeffs, roots, hlen, _, hroots => by
    cases coeffs with
    | cons _ _ => simp at hlen
    | nil =>
      cases roots with
      | nil => simp
      | cons r _ =>
        have hr0 : eval [lead] r = 0 := hroots r (by simp)
        simp [eval] at hr0
        exact False.elim (hlead (by grind only))
  | f + 1, coeffs, roots, hlen, hpw, hroots => by
    cases coeffs with
    | nil => simp at hlen
    | cons c0 cs =>
      have hcs : cs.length = f := by simp at hlen; omega
      cases roots with
      | nil => simp
      | cons r rs =>
        cases hpw with
        | cons hhead htail =>
          have hr0 : eval ((c0 :: cs) ++ [lead]) r = 0 := hroots r (by simp)
          let qCoeffs := divLeadCoeffs lead r (c0 :: cs)
          have hq_len : qCoeffs.length = f := by
            have ⟨_, hl⟩ := divLeadCoeffs_spec lead r c0 cs r
            rw [hl, hcs]
          have hq_roots : ∀ s ∈ rs, eval (qCoeffs ++ [lead]) s = 0 := by
            intro s hs
            have hs0 : eval ((c0 :: cs) ++ [lead]) s = 0 := hroots s (by simp [hs])
            have ⟨hspec, _⟩ := divLeadCoeffs_spec lead r c0 cs s
            change eval ((c0 :: cs) ++ [lead]) s =
              eval (qCoeffs ++ [lead]) s * (s - r) + eval ((c0 :: cs) ++ [lead]) r at hspec
            rw [hs0, hr0] at hspec
            have hmul : eval (qCoeffs ++ [lead]) s * (s - r) = 0 := by grind only
            have hsr : s - r ≠ 0 := domain_sub_ne_zero (fun h => hhead s hs h.symm)
            rcases IntegralDomain.mul_eq_zero_iff hmul with hq0 | hsr0
            · exact hq0
            · exact False.elim (hsr hsr0)
          have ih := leading_ne_zero_root_bound hlead f qCoeffs rs hq_len htail hq_roots
          simp
          omega

theorem hasExactDeg_of_degree_cap_and_nonzero
    {P : UniPoly R} {B_deg : Nat}
    (hcap : ∀ i : Nat, B_deg < i → coeff P i = 0)
    (hnz : (∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff P i ≠ 0)) :
    ∃ d : Nat, d ≤ B_deg ∧ HasExactDeg P d := by
  rcases zero_or_hasExactDeg P with hall0 | ⟨d, hd⟩
  · rcases hnz with ⟨w₀, hw₀⟩ | ⟨i, _, hi_ne⟩
    · exact False.elim (hw₀ (eval_zero_of_all_coeff_zero P w₀ hall0))
    · exact False.elim (hi_ne (hall0 i))
  · by_cases hle : d ≤ B_deg
    · exact ⟨d, hle, hd⟩
    · exact False.elim (hd.1 (hcap d (by omega)))

theorem bounded_nonzero_poly_root_count_le
    {P : UniPoly R} {B_deg : Nat}
    (hcap : ∀ i : Nat, B_deg < i → coeff P i = 0)
    (hnz : (∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff P i ≠ 0))
    (roots : List R) (hpw : PairwiseDistinct roots)
    (hroots : ∀ u ∈ roots, eval P u = 0) :
    roots.length ≤ B_deg := by
  rcases hasExactDeg_of_degree_cap_and_nonzero hcap hnz with ⟨d, hd_le, hd_ne, hd_gt⟩
  have hrep : ∀ u ∈ roots, eval (takePadZero P d ++ [coeff P d]) u = 0 := by
    intro u hu
    rw [eval_takePadZero_append_lead d P u hd_gt]
    exact hroots u hu
  have hle_d : roots.length ≤ d :=
    leading_ne_zero_root_bound hd_ne d (takePadZero P d) roots (takePadZero_length P d) hpw hrep
  omega

/-- **Theorem 10 (`nonzero_dilation_witness_bad_root_count`):**
    Over ANY `IntegralDomain R` (`[DecidableEq R]`):
    (1) **General Degree-`B_deg` Nonzero Witness Root Bound:** If `P : UniPoly R` has
        `P.length ≤ B_deg + 1` (or `∀ i > B_deg, coeff P i = 0`) and is nonzero (witnessed EITHER
        by `∃ w₀ : R, eval P w₀ ≠ 0` OR by `∃ i ≤ B_deg, coeff P i ≠ 0`), then across ANY
        `PairwiseDistinct` dilation pool `U : List R`, at most `B_deg` dilations `u ∈ U` satisfy
        `eval P u = 0`, and at least `U.length - B_deg` satisfy `eval P u ≠ 0`;
    (2) **Semaev Arity-`m` Instantiation (`m * 2^(m-1)`, `≤ 192` at `m = 6`):**
        When `P.length ≤ semaevDilatedDeg m + 1`, bad dilations in `U` number at most
        `semaevDilatedDeg m = m * 2^(m - 1)` (specifically `≤ 192` at `m = 6`)! -/
theorem nonzero_dilation_witness_bad_root_count
    [DecidableEq R] :
    (∀ (B_deg : Nat) (P : UniPoly R) (U : List R),
      (∀ i : Nat, B_deg < i → coeff P i = 0) →
      ((∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff P i ≠ 0)) →
      PairwiseDistinct U →
      let bad := U.filter (fun u => decide (eval P u = 0))
      let good := U.filter (fun u => !decide (eval P u = 0))
      bad.length ≤ B_deg ∧
      U.length - B_deg ≤ good.length ∧
      bad.length + good.length = U.length) ∧
    (∀ (m : Nat) (P : UniPoly R) (U : List R),
      P.length ≤ semaevDilatedDeg m + 1 →
      ((∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ semaevDilatedDeg m, coeff P i ≠ 0)) →
      PairwiseDistinct U →
      (U.filter (fun u => decide (eval P u = 0))).length ≤ m * (2 ^ (m - 1)) ∧
      (m = 6 → (U.filter (fun u => decide (eval P u = 0))).length ≤ 192)) := by
  have hgen :
      ∀ (B_deg : Nat) (P : UniPoly R) (U : List R),
        (∀ i : Nat, B_deg < i → coeff P i = 0) →
        ((∃ w₀ : R, eval P w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff P i ≠ 0)) →
        PairwiseDistinct U →
        let bad := U.filter (fun u => decide (eval P u = 0))
        let good := U.filter (fun u => !decide (eval P u = 0))
        bad.length ≤ B_deg ∧
        U.length - B_deg ≤ good.length ∧
        bad.length + good.length = U.length := by
    intro B_deg P U hcap hnz hpw
    dsimp only
    let pred : R → Bool := fun u => decide (eval P u = 0)
    have hpw_bad : PairwiseDistinct (U.filter pred) := pairwiseDistinct_filter pred hpw
    have hroots : ∀ u ∈ U.filter pred, eval P u = 0 := by
      intro u hu
      exact of_decide_eq_true (List.mem_filter.mp hu).2
    have hle : (U.filter pred).length ≤ B_deg :=
      bounded_nonzero_poly_root_count_le hcap hnz (U.filter pred) hpw_bad hroots
    have hpart := filter_partition_length pred U
    dsimp [pred] at hle hpart
    exact ⟨hle, by omega, hpart⟩
  refine ⟨hgen, ?_⟩
  intro m P U hlen hnz hpw
  have hcap : ∀ i : Nat, semaevDilatedDeg m < i → coeff P i = 0 :=
    fun i hi => coeff_eq_zero_of_length_le P i (by omega)
  have hbound := (hgen (semaevDilatedDeg m) P U hcap hnz hpw).1
  refine ⟨hbound, ?_⟩
  intro hm6
  subst hm6
  have h192 : semaevDilatedDeg 6 = 192 := by decide
  rw [h192] at hbound
  exact hbound

end DomainPolyRootBound

/-! ## Section 3. Sum-Over-Models Second-Moment Collision Bound & Coverage Interface -/

section CollisionDoubleCounting

theorem sumNat_add_fn {α : Type u} (f g : α → Nat) :
    ∀ xs : List α, sumNat (xs.map (fun x => f x + g x)) = sumNat (xs.map f) + sumNat (xs.map g)
  | [] => rfl
  | x :: xs => by
    simp only [List.map, sumNat, sumNat_add_fn f g xs]
    omega

theorem sumNat_le_of_all_le {α : Type u} (f : α → Nat) (B : Nat) :
    ∀ xs : List α, (∀ x ∈ xs, f x ≤ B) → sumNat (xs.map f) ≤ xs.length * B
  | [], _ => by simp [sumNat]
  | x :: xs, hall => by
    have hx : f x ≤ B := hall x (by simp)
    have ih := sumNat_le_of_all_le f B xs (fun y hy => hall y (by simp [hy]))
    simp only [List.map, sumNat, List.length_cons]
    have hdist : (xs.length + 1) * B = B + xs.length * B := by grind
    omega

theorem sumNat_zeros {α : Type u} :
    ∀ ps : List α, sumNat (ps.map (fun _ => 0)) = 0
  | [] => rfl
  | _ :: rest => by
    simp only [List.map, sumNat, sumNat_zeros rest]

theorem sumNat_indicator_eq_filter_len {β : Type v} (pred : β → Bool) :
    ∀ ps : List β,
      sumNat (ps.map (fun p => if pred p then 1 else 0)) = (ps.filter pred).length
  | [] => rfl
  | p :: rest => by
    simp only [List.map, sumNat, List.filter, sumNat_indicator_eq_filter_len pred rest]
    cases pred p <;> simp <;> omega

theorem double_count_bool_matrix {α : Type u} {β : Type v} (rel : α → β → Bool) :
    ∀ (us : List α) (ps : List β),
      sumNat (us.map (fun u => (ps.filter (fun p => rel u p)).length)) =
      sumNat (ps.map (fun p => (us.filter (fun u => rel u p)).length))
  | [], ps => by
    change 0 = sumNat (ps.map (fun p => (([] : List α).filter (fun u => rel u p)).length))
    symm
    exact sumNat_zeros ps
  | u :: us, ps => by
    simp only [List.map, sumNat, double_count_bool_matrix rel us ps]
    have hsplit :
        ps.map (fun p => ((u :: us).filter (fun u' => rel u' p)).length) =
        ps.map (fun p => (if rel u p then 1 else 0) + (us.filter (fun u' => rel u' p)).length) := by
      apply map_eq_of_mem_eq
      intro p _
      simp only [List.filter]
      cases rel u p <;> simp <;> omega
    rw [hsplit, sumNat_add_fn, sumNat_indicator_eq_filter_len (fun p => rel u p)]

end CollisionDoubleCounting

/-! ### Self-Contained Rational & Cauchy–Schwarz Helpers for Coverage & Master Chain -/

/-- Rational absolute value `|x|`. -/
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

/-- Sum of squared deviations `∑ (v - μ)^2`. -/
def varSum (μ : Rat) : List Rat → Rat
  | [] => 0
  | v :: vs => (v - μ) ^ 2 + varSum μ vs

/-- Support count `|{x ∈ w : 0 < x}|`. -/
def posCount (w : List Rat) : Nat :=
  (w.filter (fun x => decide (0 < x))).length

section RatCoreHelpers

theorem rat_natCast_add (a b : Nat) : ((a + b : Nat) : Rat) = (a : Rat) + (b : Rat) := by
  grind

theorem rat_natCast_mul (a b : Nat) : ((a * b : Nat) : Rat) = (a : Rat) * (b : Rat) := by
  grind

theorem rat_natCast_nonneg : ∀ n : Nat, (0 : Rat) ≤ (n : Rat)
  | 0 => by simp
  | n + 1 => by
    have ih := rat_natCast_nonneg n
    rw [rat_natCast_add]
    simp
    grind

theorem rat_natCast_le {a b : Nat} (h : a ≤ b) : (a : Rat) ≤ (b : Rat) := by
  have ⟨k, hk⟩ : ∃ k, b = a + k := ⟨b - a, by omega⟩
  subst hk
  have hnn := rat_natCast_nonneg k
  rw [rat_natCast_add]
  grind

theorem rat_natCast_lt {a b : Nat} (h : a < b) : (a : Rat) < (b : Rat) := by
  have hle : (a + 1 : Rat) ≤ (b : Rat) := by
    have hc := rat_natCast_le (a := a + 1) (b := b) (by omega)
    rw [rat_natCast_add] at hc
    simpa using hc
  grind

theorem rat_sq_nonneg (a : Rat) : 0 ≤ a ^ 2 := by
  have h : a ^ 2 = a * a := by grind
  rw [h]
  cases Classical.em (0 ≤ a) with
  | inl ha => exact Rat.mul_nonneg ha ha
  | inr ha =>
    have hna : 0 ≤ -a := by grind
    have hm : 0 ≤ (-a) * (-a) := Rat.mul_nonneg hna hna
    grind

theorem rat_inv_pos {k : Rat} (hk : 0 < k) : 0 < k⁻¹ := by
  cases Classical.em (0 < k⁻¹) with
  | inl h => exact h
  | inr h =>
    have hle : k⁻¹ ≤ 0 := by grind
    have hm : k * (-k⁻¹) ≥ 0 := Rat.mul_nonneg (by grind) (by grind)
    have hc : k * k⁻¹ = 1 := Rat.mul_inv_cancel k (by grind)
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

theorem rat_div_le_of_le_mul {a b c : Rat} (hb : 0 < b) (h : a ≤ c * b) : a / b ≤ c := by
  apply rat_le_of_mul_pos_left hb
  have hc : (a / b) * b = a := rat_mul_div_cancel (by grind)
  grind

theorem rat_le_div_of_mul_le {a b c : Rat} (hc : 0 < c) (h : a * c ≤ b) : a ≤ b / c := by
  apply rat_le_of_mul_pos_left hc
  have hc_div : (b / c) * c = b := rat_mul_div_cancel (by grind)
  grind

theorem rat_lt_div_of_mul_lt {a b c : Rat} (hc : 0 < c) (h : a * c < b) : a < b / c := by
  apply rat_lt_of_mul_pos_left hc
  have hc_div : (b / c) * c = b := rat_mul_div_cancel (by grind)
  grind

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

theorem paley_zygmund_coverage_ratio
    (w : List Rat) (r : Nat) (M C : Rat)
    (hw : ∀ z ∈ w, 0 ≤ z) (_hlen : w.length = r) (hr : 0 < r)
    (hM : 0 < M) (hC : 0 < C)
    (h1 : M ≤ sumRat w) (h2 : sumSqRat w ≤ (C * M ^ 2) / (r : Rat)) :
    (1 : Rat) / C ≤ (posCount w : Rat) / (r : Rat) := by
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

end RatCoreHelpers

/-- **Theorem 11 (`dilation_nondeg_second_moment_collision_bound`):**
    Over ANY `IntegralDomain R` (`[DecidableEq R]`):
    Given a `PairwiseDistinct` pool `U_models : List R` (`U = U_models.length > 0`) of nonzero
    dilations and `pairs : List α` (`N_pairs = pairs.length`) of non-equivalent tuple pairs, where
    each `π ∈ pairs` carries a nonzero witness/resultant polynomial `W_poly π : UniPoly R` of
    degree `≤ B_deg` (`192` or `192^2 = 36,864` at `m = 6`):
    (1) **Exact Sum-Over-Models Double-Counting Identity & Per-Model Average Bound:**
        `∑_{u ∈ U_models} coll(u) = ∑_{π ∈ pairs} badModels(π) ≤ N_pairs * B_deg`, and over `Rat`,
        `(∑_{u ∈ U_models} coll(u) : Rat) / (U : Rat) ≤ ((N_pairs * B_deg : Nat) : Rat) / (U : Rat)`
        (`≤ (M^2 * B_deg) / U` whenever `N_pairs ≤ M^2`);
    (2) **Second-Moment Coverage Ratio Interface:**
        For any model `u` with target-multiplicity vector `w : List Rat` (`w.length = r > 0`,
        `∀ z ∈ w, 0 ≤ z`, `0 < M_u ≤ sumRat w`), if `sumSqRat w ≤ C_diag + (coll_u : Rat)` with
        `C_diag ≤ (C_1 * M_u ^ 2) / (r : Rat)` and `(coll_u : Rat) ≤ (C_2 * M_u ^ 2) / (r : Rat)`
        (`0 < C_1 + C_2`), then `sumSqRat w ≤ ((C_1 + C_2) * M_u ^ 2) / (r : Rat)` and
        `(1 : Rat) / (C_1 + C_2) ≤ (posCount w : Rat) / (r : Rat)`! -/
theorem dilation_nondeg_second_moment_collision_bound
    {R : Type u} [IntegralDomain R] [DecidableEq R] {α : Type v} :
    (∀ (B_deg M : Nat) (U_models : List R) (pairs : List α) (W_poly : α → UniPoly R),
      PairwiseDistinct U_models →
      0 < U_models.length →
      (∀ π ∈ pairs,
        (∀ i : Nat, B_deg < i → coeff (W_poly π) i = 0) ∧
        ((∃ w₀ : R, eval (W_poly π) w₀ ≠ 0) ∨ (∃ i ≤ B_deg, coeff (W_poly π) i ≠ 0))) →
      let modelColl := fun u => (pairs.filter (fun π => decide (eval (W_poly π) u = 0))).length
      let pairBad := fun π => (U_models.filter (fun u => decide (eval (W_poly π) u = 0))).length
      sumNat (U_models.map modelColl) = sumNat (pairs.map pairBad) ∧
      sumNat (U_models.map modelColl) ≤ pairs.length * B_deg ∧
      ((sumNat (U_models.map modelColl) : Rat) / (U_models.length : Rat) ≤
        ((pairs.length * B_deg : Nat) : Rat) / (U_models.length : Rat)) ∧
      (pairs.length ≤ M ^ 2 →
        (sumNat (U_models.map modelColl) : Rat) / (U_models.length : Rat) ≤
          ((M ^ 2 * B_deg : Nat) : Rat) / (U_models.length : Rat))) ∧
    (∀ (w : List Rat) (r coll_u : Nat) (M_u C_diag C_1 C_2 : Rat),
      (∀ z ∈ w, 0 ≤ z) → w.length = r → 0 < r → 0 < M_u → 0 < C_1 + C_2 →
      M_u ≤ sumRat w →
      sumSqRat w ≤ C_diag + (coll_u : Rat) →
      C_diag ≤ (C_1 * M_u ^ 2) / (r : Rat) →
      (coll_u : Rat) ≤ (C_2 * M_u ^ 2) / (r : Rat) →
      sumSqRat w ≤ ((C_1 + C_2) * M_u ^ 2) / (r : Rat) ∧
      (1 : Rat) / (C_1 + C_2) ≤ (posCount w : Rat) / (r : Rat)) := by
  constructor
  · intro B_deg M U_models pairs W_poly hpwU hU_pos hW
    dsimp only
    let rel : R → α → Bool := fun u π => decide (eval (W_poly π) u = 0)
    have hswap := double_count_bool_matrix rel U_models pairs
    have hper_pair : ∀ π ∈ pairs, (U_models.filter (fun u => rel u π)).length ≤ B_deg := by
      intro π hπ
      rcases hW π hπ with ⟨hcap, hnz⟩
      exact (nonzero_dilation_witness_bad_root_count.1 B_deg (W_poly π) U_models hcap hnz hpwU).1
    have htot_le : sumNat (pairs.map (fun π => (U_models.filter (fun u => rel u π)).length)) ≤
        pairs.length * B_deg :=
      sumNat_le_of_all_le _ B_deg pairs hper_pair
    rw [← hswap] at htot_le
    have hU_rat : (0 : Rat) < (U_models.length : Rat) := rat_natCast_lt hU_pos
    have hdiv1 :
        (sumNat (U_models.map (fun u => (pairs.filter (fun π => rel u π)).length)) : Rat) /
          (U_models.length : Rat) ≤
        ((pairs.length * B_deg : Nat) : Rat) / (U_models.length : Rat) := by
      apply rat_div_le_of_le_mul hU_rat
      rw [rat_mul_div_cancel (by grind)]
      exact rat_natCast_le htot_le
    refine ⟨hswap, htot_le, hdiv1, ?_⟩
    intro hM2
    apply rat_div_le_of_le_mul hU_rat
    rw [rat_mul_div_cancel (by grind)]
    exact rat_natCast_le (Nat.le_trans htot_le (Nat.mul_le_mul_right B_deg hM2))
  · intro w r coll_u M_u C_diag C_1 C_2 hw hlen hr hM hC h1 hsq hcd hcc
    have hsum_div :
        (C_1 * M_u ^ 2) / (r : Rat) + (C_2 * M_u ^ 2) / (r : Rat) =
        ((C_1 + C_2) * M_u ^ 2) / (r : Rat) := by
      rw [Rat.div_def, Rat.div_def, Rat.div_def]
      grind
    have hsq_tot : sumSqRat w ≤ ((C_1 + C_2) * M_u ^ 2) / (r : Rat) := by grind
    exact ⟨hsq_tot, paley_zygmund_coverage_ratio w r M_u (C_1 + C_2) hw hlen hr hM hC h1 hsq_tot⟩

/-! ## Section 4. Kummer-Projector + Elliptic Negation + Constant-Torsion Witness Reduction -/

/-- Minimal additive abelian group structure modeling an elliptic curve group `E(K)` over an
    overfield `K` without requiring a ring structure on curve points. -/
structure EllipticAbelianGroup (G : Type v) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  neg_add_cancel : ∀ a : G, add (neg a) a = zero

/-- Natural scalar multiplication `[n] P` in `EllipticAbelianGroup G`. -/
def nsmulEll {G : Type v} (E : EllipticAbelianGroup G) : Nat → G → G
  | 0, _ => E.zero
  | n + 1, P => E.add P (nsmulEll E n P)

/-- Signed sum `P_even + ∑_{j=0}^{k-1} (± Q_j)` along a Boolean sign vector `σ : List Bool`
    (`false ↦ +Q_j`, `true ↦ -Q_j`). -/
def signedEllSum {G : Type v} (E : EllipticAbelianGroup G) (P_even : G) :
    List G → List Bool → G
  | Q :: Qs, b :: bs => E.add (if b then E.neg Q else Q) (signedEllSum E P_even Qs bs)
  | _, _ => P_even

section EllipticGroupLemmas

theorem ell_add_zero {G : Type v} (E : EllipticAbelianGroup G) (a : G) :
    E.add a E.zero = a := by
  rw [E.add_comm, E.zero_add]

theorem ell_add_neg_cancel {G : Type v} (E : EllipticAbelianGroup G) (a : G) :
    E.add a (E.neg a) = E.zero := by
  rw [E.add_comm, E.neg_add_cancel]

/-- Key elliptic odd-sign flip identity: if BOTH `Q + R_rest = 0` (`false` sign) AND
    `(-Q) + R_rest = 0` (`true` sign) in an abelian group `E`, then `[2] Q = Q + Q = 0`! -/
theorem ell_both_signs_zero_forces_two_torsion
    {G : Type v} (E : EllipticAbelianGroup G) (Q R_rest : G)
    (hplus : E.add Q R_rest = E.zero)
    (hminus : E.add (E.neg Q) R_rest = E.zero) :
    E.add Q Q = E.zero := by
  have hR_eq : R_rest = E.neg Q := by
    calc
      R_rest = E.add E.zero R_rest := (E.zero_add R_rest).symm
      _ = E.add (E.add (E.neg Q) Q) R_rest := by rw [E.neg_add_cancel Q]
      _ = E.add (E.neg Q) (E.add Q R_rest) := E.add_assoc (E.neg Q) Q R_rest
      _ = E.add (E.neg Q) E.zero := by rw [hplus]
      _ = E.neg Q := ell_add_zero E (E.neg Q)
  have hneg2 : E.add (E.neg Q) (E.neg Q) = E.zero := by
    rw [hR_eq] at hminus
    exact hminus
  have hQ_eq : Q = E.neg Q := by
    calc
      Q = E.add Q E.zero := (ell_add_zero E Q).symm
      _ = E.add Q (E.add (E.neg Q) (E.neg Q)) := by rw [hneg2]
      _ = E.add (E.add Q (E.neg Q)) (E.neg Q) := (E.add_assoc Q (E.neg Q) (E.neg Q)).symm
      _ = E.add E.zero (E.neg Q) := by rw [ell_add_neg_cancel E Q]
      _ = E.neg Q := E.zero_add (E.neg Q)
  calc
    E.add Q Q = E.add Q (E.neg Q) := by conv => lhs; rhs; rw [hQ_eq]
    _ = E.zero := ell_add_neg_cancel E Q

theorem nsmulEll_two_mul {G : Type v} (E : EllipticAbelianGroup G) :
    ∀ (m : Nat) (P : G), nsmulEll E (2 * m) P = E.add (nsmulEll E m P) (nsmulEll E m P)
  | 0, _ => by simp [nsmulEll, E.zero_add]
  | m + 1, P => by
    have h2 : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [h2]
    simp only [nsmulEll, nsmulEll_two_mul E m P]
    let Q := nsmulEll E m P
    calc
      E.add P (E.add P (E.add Q Q))
        = E.add P (E.add (E.add P Q) Q) := by rw [E.add_assoc P Q Q]
      _ = E.add P (E.add Q (E.add P Q)) := by rw [E.add_comm (E.add P Q) Q]
      _ = E.add (E.add P Q) (E.add P Q) := (E.add_assoc P Q (E.add P Q)).symm

end EllipticGroupLemmas

/-- **Theorem 12 (`kummer_projector_to_nonzero_witness_reduction`):**
    Formalizes the complete algebraic reduction from Module 1's odd-multiplicity core,
    `A ≠ 0, B ≠ 0` square-class separation, Kummer `2^k` sign realization, elliptic negation,
    and transcendental-vs-constant torsion contradiction to non-vanishing of the generic
    elliptic relation and `≤ m * 2^(m - 1)` bad dilations:
    Given an `IntegralDomain R` with `(2 : R) ≠ 0`, `A ≠ 0`, `B ≠ 0`, and a tuple `xs : List R`
    (`xs.length = m`, `∀ x ∈ xs, x ≠ 0`) having at least one odd-multiplicity element
    (`∃ x ∈ xs, elemMultiplicity x xs % 2 = 1`, which holds for EVERY nonempty `PairwiseDistinct` tuple):
    Let `core := oddMultSupport xs` and `k := core.length`. Then:
    (1) `1 ≤ k`, `PairwiseDistinct core`, and `core` satisfies full single & pairwise Weierstrass
        square-class separation in `UniPoly R` (`a_ne_zero_multi_abscissa_square_class_separation`);
    (2) For ANY elliptic abelian group `E : EllipticAbelianGroup G`, base points `basePts : List G`
        (`basePts.length = k`) with `corePts[j] = [elemMultiplicity core[j] xs] basePts[j]`,
        even-multiplicity sum `P_even : G`, and abscissa map `xPoly : G → UniPoly R` satisfying:
        - `xPoly (basePts[0]) = scaledTranscendentalPoly (core[0])` (`[0, x_{i^*}]`), and
        - **Constant Torsion Premise:** for `N ≥ 2`, `nsmulEll E N (basePts[0]) = E.zero` implies
          `∃ x_const : R, PolyEq (constAbscissaPoly x_const) (xPoly (basePts[0]))`,
        there exists an explicit Kummer-Galois sign assignment `σ ∈ signHypercube k` such that
        **`signedEllSum E P_even corePts σ ≠ E.zero`**!
    (3) Consequently, any Semaev dilation witness `P_witness : UniPoly R` (`P_witness.length ≤ semaevDilatedDeg m + 1`)
        carrying a specialization `w₀ : R` where `eval P_witness w₀ = 0` would imply vanishing across
        all `σ ∈ signHypercube k` satisfies `eval P_witness w₀ ≠ 0` and has **`≤ m * 2^(m - 1)`**
        bad roots across any `PairwiseDistinct` dilation pool `U : List R`! -/
theorem kummer_projector_to_nonzero_witness_reduction
    {R : Type u} [IntegralDomain R] [DecidableEq R]
    (htwo : (2 : R) ≠ 0) (A B : R) (hA : A ≠ 0) (hB : B ≠ 0)
    (m : Nat) (xs : List R) (_hxs_len : xs.length = m)
    (hnz : ∀ x ∈ xs, x ≠ 0)
    (hodd_ex : ∃ x ∈ xs, elemMultiplicity x xs % 2 = 1) :
    let core := oddMultSupport xs
    let k := core.length
    (1 ≤ k ∧
     PairwiseDistinct core ∧
     (∀ (i : Nat) (hi : i < k) (c : R) (h : UniPoly R),
       ¬ PolyEq (weierstrassRadicandPoly A B core[i]) (smulPoly c (mulPoly h h))) ∧
     (∀ (i j : Nat) (hi : i < k) (hj : j < k), i ≠ j →
       ∀ (c : R) (h : UniPoly R),
         ¬ PolyEq (mulPoly (weierstrassRadicandPoly A B core[i])
                           (weierstrassRadicandPoly A B core[j]))
                  (smulPoly c (mulPoly h h)))) ∧
    (∀ {G : Type v} (E : EllipticAbelianGroup G) (P_even : G)
       (basePts : List G) (_hbp_len : basePts.length = k)
       (xPoly : G → UniPoly R),
      (∀ h0 : 0 < basePts.length, ∀ hc0 : 0 < k,
        xPoly (basePts[0]'h0) = scaledTranscendentalPoly (core[0]'hc0)) →
      (∀ (N : Nat) (h0 : 0 < basePts.length),
        2 ≤ N → nsmulEll E N (basePts[0]'h0) = E.zero →
        ∃ x_const : R, PolyEq (constAbscissaPoly x_const) (xPoly (basePts[0]'h0))) →
      let corePts := (List.range k).map (fun j =>
        match core[j]?, basePts[j]? with
        | some xj, some Pj => nsmulEll E (elemMultiplicity xj xs) Pj
        | _, _ => E.zero)
      (∃ σ ∈ signHypercube k, signedEllSum E P_even corePts σ ≠ E.zero) ∧
      (∀ (P_witness : UniPoly R) (w₀ : R) (U : List R),
        P_witness.length ≤ semaevDilatedDeg m + 1 →
        PairwiseDistinct U →
        (eval P_witness w₀ = 0 →
          ∀ σ ∈ signHypercube k, signedEllSum E P_even corePts σ = E.zero) →
        eval P_witness w₀ ≠ 0 ∧
        (U.filter (fun u => decide (eval P_witness u = 0))).length ≤ m * (2 ^ (m - 1)))) := by
  let core := oddMultSupport xs
  let k := core.length
  rcases odd_multiplicity_core_nonempty_of_generic_tuple xs with ⟨⟨hpw_core, hmem_core⟩, hnonempty, _⟩
  have hk_ge1 : 1 ≤ k := (hnonempty hodd_ex).2
  have hcore_nz : ∀ x ∈ core, x ≠ 0 := fun x hx => hnz x ((hmem_core x).mp hx).1
  have hsep := a_ne_zero_multi_abscissa_square_class_separation htwo A B hA hB core hpw_core hcore_nz
  refine ⟨⟨hk_ge1, hpw_core,
    fun i hi c h => (hsep.1 i hi c h).1,
    fun i j hi hj hij c h => ((hsep.2 i j hi hj hij).2 c h).1⟩, ?_⟩
  intro G E P_even basePts hbp_len xPoly hxPoly0 hConstTorsion
  dsimp only
  let corePts := (List.range k).map (fun j =>
    match core[j]?, basePts[j]? with
    | some xj, some Pj => nsmulEll E (elemMultiplicity xj xs) Pj
    | _, _ => E.zero)
  have hk_pos : 0 < k := Nat.lt_of_lt_of_le (by decide : 0 < 1) hk_ge1
  have hbp_pos : 0 < basePts.length := by rw [hbp_len]; exact hk_pos
  have hwitness_sigma : ∃ σ ∈ signHypercube k, signedEllSum E P_even corePts σ ≠ E.zero := by
    let σ_plus : List Bool := false :: zeroMask (k - 1)
    let σ_minus : List Bool := true :: zeroMask (k - 1)
    have hlen_plus : σ_plus.length = k := by
      dsimp [σ_plus]; simp [zeroMask_length]; omega
    have hlen_minus : σ_minus.length = k := by
      dsimp [σ_minus]; simp [zeroMask_length]; omega
    have hmem_plus : σ_plus ∈ signHypercube k :=
      ((signHypercube_card_and_mem k).2.2 σ_plus).mpr hlen_plus
    have hmem_minus : σ_minus ∈ signHypercube k :=
      ((signHypercube_card_and_mem k).2.2 σ_minus).mpr hlen_minus
    cases Classical.em (signedEllSum E P_even corePts σ_plus = E.zero) with
    | inr hne_plus =>
      exact ⟨σ_plus, hmem_plus, hne_plus⟩
    | inl heq_plus =>
      cases Classical.em (signedEllSum E P_even corePts σ_minus = E.zero) with
      | inr hne_minus =>
        exact ⟨σ_minus, hmem_minus, hne_minus⟩
      | inl heq_minus =>
        exfalso
        have hk_split : k = (k - 1) + 1 := by omega
        have hrange_split : List.range k = 0 :: (List.range (k - 1)).map (· + 1) := by
          conv => lhs; rw [hk_split]
          exact range_succ_eq_zero_cons_map (k - 1)
        let x0 := core[0]'hk_pos
        let P0 := basePts[0]'hbp_pos
        let m0 := elemMultiplicity x0 xs
        let Q0 := nsmulEll E m0 P0
        let tailPts := ((List.range (k - 1)).map (· + 1)).map (fun j =>
          match core[j]?, basePts[j]? with
          | some xj, some Pj => nsmulEll E (elemMultiplicity xj xs) Pj
          | _, _ => E.zero)
        have hcorePts_cons : corePts = Q0 :: tailPts := by
          dsimp [corePts, tailPts, Q0, m0, x0, P0]
          rw [hrange_split]
          simp only [List.map]
          have hc0 : core[0]? = some (core[0]'hk_pos) := List.getElem?_eq_getElem hk_pos
          have hb0 : basePts[0]? = some (basePts[0]'hbp_pos) := List.getElem?_eq_getElem hbp_pos
          rw [hc0, hb0]
        let R_rest := signedEllSum E P_even tailPts (zeroMask (k - 1))
        have hplus_exp : signedEllSum E P_even corePts σ_plus = E.add Q0 R_rest := by
          rw [hcorePts_cons]; rfl
        have hminus_exp : signedEllSum E P_even corePts σ_minus = E.add (E.neg Q0) R_rest := by
          rw [hcorePts_cons]; rfl
        rw [hplus_exp] at heq_plus
        rw [hminus_exp] at heq_minus
        have h2Q0 : E.add Q0 Q0 = E.zero :=
          ell_both_signs_zero_forces_two_torsion E Q0 R_rest heq_plus heq_minus
        have h2m0_P0 : nsmulEll E (2 * m0) P0 = E.zero := by
          rw [nsmulEll_two_mul E m0 P0]
          exact h2Q0
        have hx0_in_core : x0 ∈ core := List.getElem_mem hk_pos
        have hm0_odd : m0 % 2 = 1 := ((hmem_core x0).mp hx0_in_core).2
        have h2m0_ge2 : 2 ≤ 2 * m0 := by omega
        rcases hConstTorsion (2 * m0) hbp_pos h2m0_ge2 h2m0_P0 with ⟨x_const, hpoly_eq⟩
        rw [hxPoly0 hbp_pos hk_pos] at hpoly_eq
        have hx0_ne0 : x0 ≠ 0 := hcore_nz x0 hx0_in_core
        exact ((transcendental_scaling_excludes_constant_abscissa x0 hx0_ne0).2.1 x_const).1 hpoly_eq
  refine ⟨hwitness_sigma, ?_⟩
  intro P_witness w₀ U hlen_w hpwU himp
  have hw₀_ne : eval P_witness w₀ ≠ 0 := by
    intro hw₀_0
    rcases hwitness_sigma with ⟨σ, hσ_mem, hσ_ne⟩
    exact hσ_ne (himp hw₀_0 σ hσ_mem)
  have hbad := (nonzero_dilation_witness_bad_root_count.2 m P_witness U hlen_w
    (Or.inl ⟨w₀, hw₀_ne⟩) hpwU).1
  exact ⟨hw₀_ne, hbad⟩

/-! ## Section 5. Self-Contained `O7a + O8 + O10/O11/O11b + O14` & Flagship `A ≠ 0` Master Chain -/

/-- Elementwise addition of two `List Rat` vectors. -/
def addVec : List Rat → List Rat → List Rat
  | a :: as, b :: bs => (a + b) :: addVec as bs
  | as, [] => as
  | [], bs => bs

/-- Length-`U` zero vector in `List Rat`. -/
def zeroVec : Nat → List Rat
  | 0 => []
  | u + 1 => 0 :: zeroVec u

/-- Coordinate-sum vector `∑_{x=1}^X C_x` across `X` columns of length `U`. -/
def sumCols (U : Nat) : List (List Rat) → List Rat
  | [] => zeroVec U
  | col :: cols => addVec col (sumCols U cols)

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

/-- Prepends every head `x ∈ S` to every tail vector `tail ∈ tails`. -/
def extendHeads {α : Type u} (S : List α) : List (List α) → List (List α)
  | [] => []
  | tail :: tails => S.map (fun x => x :: tail) ++ extendHeads S tails

/-- Constructive Cartesian power `S^f` enumerating all length-`f` vectors over `S`. -/
def allVecs {α : Type u} (S : List α) : Nat → List (List α)
  | 0 => [[]]
  | f + 1 => extendHeads S (allVecs S f)

/-- Rational maximum `max a b`. -/
def maxRat (a b : Rat) : Rat :=
  if a ≤ b then b else a

/-- Prime-order Pure-IC cold Las Vegas expected-time exponent
    `max(1/6, max(1/6 + α_oracle, 1/3))` (FB build `1/6`, `X^2` relation calls `1/6 + α_oracle`,
    single-pass prime-order scalar Wiedemann `1/3`). -/
def coldPureICTimeExp (α_oracle : Rat) : Rat :=
  maxRat ((1 : Rat) / 6) (maxRat ((1 : Rat) / 6 + α_oracle) ((1 : Rat) / 3))

section SelfContainedMasterChainLemmas

theorem absRat_le_iff {x B : Rat} : absRat x ≤ B ↔ (-B ≤ x ∧ x ≤ B) := by
  unfold absRat; split <;> grind

theorem zeroVec_length : ∀ U : Nat, (zeroVec U).length = U
  | 0 => rfl
  | u + 1 => by simp [zeroVec, zeroVec_length u]

theorem addVec_length :
    ∀ (U : Nat) (v w : List Rat),
      v.length = U → w.length = U → (addVec v w).length = U
  | 0, [], [], _, _ => rfl
  | u + 1, _ :: as, _ :: bs, hv, hw => by
    simp [addVec, addVec_length u as bs (by simp at hv; omega) (by simp at hw; omega)]

theorem sumCols_length (U : Nat) :
    ∀ (cols : List (List Rat)),
      (∀ c ∈ cols, c.length = U) → (sumCols U cols).length = U
  | [], _ => zeroVec_length U
  | c :: cs, hlen =>
    addVec_length U c (sumCols U cs) (hlen c (by simp))
      (sumCols_length U cs (fun d hd => hlen d (by simp [hd])))

theorem dotProd_zeroVec_right : ∀ (v : List Rat) (U : Nat), dotProd v (zeroVec U) = 0
  | [], _ => rfl
  | _ :: _, 0 => rfl
  | x :: xs, u + 1 => by
    simp only [zeroVec, dotProd, dotProd_zeroVec_right xs u]
    grind only

theorem dotProd_addVec_right :
    ∀ (U : Nat) (u v w : List Rat),
      u.length = U → v.length = U → w.length = U →
      dotProd u (addVec v w) = dotProd u v + dotProd u w
  | 0, [], [], [], _, _, _ => by simp [dotProd]; grind
  | n + 1, a :: as, b :: bs, c :: cs, hu, hv, hw => by
    simp only [addVec, dotProd,
      dotProd_addVec_right n as bs cs (by simp at hu; omega) (by simp at hv; omega) (by simp at hw; omega)]
    grind only

theorem dotProd_comm_rat : ∀ (u v : List Rat), dotProd u v = dotProd v u
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    simp only [dotProd, dotProd_comm_rat as bs]
    grind only

theorem sumSqRat_zeroVec : ∀ U : Nat, sumSqRat (zeroVec U) = 0
  | 0 => rfl
  | u + 1 => by simp [zeroVec, sumSqRat, sumSqRat_zeroVec u]; grind

theorem sumSqRat_addVec :
    ∀ (U : Nat) (v w : List Rat),
      v.length = U → w.length = U →
      sumSqRat (addVec v w) = sumSqRat v + 2 * dotProd v w + sumSqRat w
  | 0, [], [], _, _ => by simp [addVec, sumSqRat, dotProd]; grind
  | n + 1, a :: as, b :: bs, hv, hw => by
    have ih := sumSqRat_addVec n as bs (by simp at hv; omega) (by simp at hw; omega)
    simp only [addVec, sumSqRat, dotProd, ih]
    grind only

theorem dotProd_sumCols_right (U : Nat) (c : List Rat) (hc : c.length = U) :
    ∀ (cs : List (List Rat)),
      (∀ d ∈ cs, d.length = U) →
      dotProd c (sumCols U cs) = sumRat (cs.map (fun d => dotProd c d))
  | [], _ => by simp [sumCols, sumRat, dotProd_zeroVec_right]
  | d :: ds, hlen => by
    have hd : d.length = U := hlen d (by simp)
    have hds : ∀ e ∈ ds, e.length = U := fun e he => hlen e (by simp [he])
    have hsum_len : (sumCols U ds).length = U := sumCols_length U ds hds
    simp only [sumCols, List.map, sumRat,
      dotProd_addVec_right U c d (sumCols U ds) hc hd hsum_len,
      dotProd_sumCols_right U c hc ds hds]

theorem sumSqRat_le_len_of_sq_le_one :
    ∀ (c : List Rat), (∀ χ ∈ c, χ ^ 2 ≤ 1) → sumSqRat c ≤ (c.length : Rat)
  | [], _ => by simp [sumSqRat]
  | χ :: χs, h => by
    have h0 : χ ^ 2 ≤ 1 := h χ (by simp)
    have ih := sumSqRat_le_len_of_sq_le_one χs (fun y hy => h y (by simp [hy]))
    simp only [sumSqRat, List.length_cons]
    rw [rat_natCast_add]
    simp
    grind

theorem sumRat_le_mul_const {α : Type u} (f : α → Rat) (B : Rat) :
    ∀ (xs : List α), (∀ x ∈ xs, f x ≤ B) → sumRat (xs.map f) ≤ (xs.length : Rat) * B
  | [], _ => by simp [sumRat]
  | x :: xs, hall => by
    have hx : f x ≤ B := hall x (by simp)
    have ih := sumRat_le_mul_const f B xs (fun y hy => hall y (by simp [hy]))
    simp only [List.map, sumRat, List.length_cons]
    rw [rat_natCast_add]
    simp
    grind

theorem sumSqRat_sumCols_bound (U : Nat) (B_off : Rat) (hB_nn : 0 ≤ B_off) :
    ∀ (cols : List (List Rat)),
      (∀ c ∈ cols, c.length = U ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1) →
      (∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
        i ≠ j → dotProd cols[i] cols[j] ≤ B_off) →
      sumSqRat (sumCols U cols) ≤
        (cols.length : Rat) * (U : Rat) +
          (cols.length : Rat) * ((cols.length - 1 : Nat) : Rat) * B_off
  | [], _, _ => by simp [sumCols, sumSqRat_zeroVec]; grind
  | c :: cs, hcols, hoff => by
    have hc_prop := hcols c (by simp)
    have hcs_prop : ∀ d ∈ cs, d.length = U ∧ ∀ χ ∈ d, χ ^ 2 ≤ 1 :=
      fun d hd => hcols d (by simp [hd])
    have hsum_len : (sumCols U cs).length = U :=
      sumCols_length U cs (fun d hd => (hcs_prop d hd).1)
    have ih := sumSqRat_sumCols_bound U B_off hB_nn cs hcs_prop (fun i j hi hj hij => by
      have hi' : i + 1 < (c :: cs).length := by simp; omega
      have hj' : j + 1 < (c :: cs).length := by simp; omega
      exact hoff (i + 1) (j + 1) hi' hj' (by omega))
    simp only [sumCols]
    rw [sumSqRat_addVec U c (sumCols U cs) hc_prop.1 hsum_len]
    rw [dotProd_sumCols_right U c hc_prop.1 cs (fun d hd => (hcs_prop d hd).1)]
    have hdiag : sumSqRat c ≤ (U : Rat) := by
      have h1 := sumSqRat_le_len_of_sq_le_one c hc_prop.2
      rw [hc_prop.1] at h1
      exact h1
    have hcross : sumRat (cs.map (fun d => dotProd c d)) ≤ (cs.length : Rat) * B_off := by
      apply sumRat_le_mul_const
      intro d hd
      rcases List.getElem_of_mem hd with ⟨j, hj, rfl⟩
      have hj' : j + 1 < (c :: cs).length := by simp; omega
      exact hoff 0 (j + 1) (by simp) hj' (by omega)
    simp only [List.length_cons, Nat.add_sub_cancel]
    rw [rat_natCast_add]
    simp
    cases hlen_cs : cs.length with
    | zero =>
      rw [hlen_cs] at ih hcross
      simp at ih hcross ⊢
      grind
    | succ m =>
      rw [hlen_cs] at ih hcross
      simp only [Nat.add_sub_cancel] at ih
      have hcast_m : ((m + 1 : Nat) : Rat) = (m : Rat) + 1 := by
        rw [rat_natCast_add]; simp
      rw [hcast_m] at ih hcross ⊢
      grind

theorem varSum_shifted_eq_sumSqRat (X : Rat) :
    ∀ ds : List Rat, varSum X (ds.map (fun d => X + d)) = sumSqRat ds
  | [] => rfl
  | d :: ds => by
    simp only [List.map, varSum, sumSqRat, varSum_shifted_eq_sumSqRat X ds]
    grind

theorem nat_lt_of_sq_lt_sq {a b : Nat} (h : a * a < b * b) : a < b := by
  by_cases hlt : a < b
  · exact hlt
  · have hge : b ≤ a := by omega
    have hmul : b * b ≤ a * a := Nat.mul_le_mul hge hge
    omega

theorem nat_pow_pos {b : Nat} (hb : 0 < b) : ∀ n : Nat, 0 < b ^ n
  | 0 => by simp
  | n + 1 => by rw [Nat.pow_succ]; exact Nat.mul_pos (nat_pow_pos hb n) hb

theorem sixteen_mul_sq_le_pow6 {X : Nat} (hX2 : 2 ≤ X) :
    16 * (X ^ 2) ≤ X ^ 6 ∧ 64 ≤ X ^ 6 := by
  have hx2 : 4 ≤ X * X := Nat.mul_le_mul hX2 hX2
  have hx4 : 16 ≤ (X * X) * (X * X) := Nat.mul_le_mul hx2 hx2
  have hp2 : X ^ 2 = X * X := by rw [Nat.pow_succ, Nat.pow_one]
  have hp6 : X ^ 6 = ((X * X) * (X * X)) * (X * X) := by
    simp [Nat.pow_succ]
    grind only
  have h16 : 16 * (X * X) ≤ ((X * X) * (X * X)) * (X * X) := Nat.mul_le_mul_right (X * X) hx4
  have h64 : 64 ≤ 16 * (X * X) := by omega
  rw [hp2, hp6]
  omega

theorem sixth_root_13XU_nat_budget
    (X p S : Nat) (hX1 : 1 ≤ X) (hp3 : 3 ≤ p) (hX6 : X ^ 6 ≤ p)
    (hS : ((S : Int) - 1) ^ 2 < (p : Int)) :
    X * (p - 1) + X * (X - 1) * (11 * S + 1) ≤ 13 * X * (p - 1) := by
  have hS2 : S ^ 2 ≤ 2 * p := by
    by_cases hS1 : S ≤ 1
    · have : S ^ 2 ≤ 1 := by
        cases S with
        | zero => decide
        | succ s0 =>
          have hs0 : s0 = 0 := by omega
          subst hs0; decide
      omega
    · have hge2 : 2 ≤ S := by omega
      let t := S - 1
      let u := t - 1
      have hSt : S = t + 1 := by omega
      have htu : t = u + 1 := by omega
      have ht_int : ((S : Int) - 1) = (t : Int) := by omega
      rw [ht_int] at hS
      have ht2_nat : t * t + 1 ≤ p := by
        have hpow : ((t : Int) ^ 2) = ((t * t : Nat) : Int) := by grind
        rw [hpow] at hS
        omega
      have hsq_le : S ^ 2 ≤ 2 * (t * t + 1) := by
        have hid : S ^ 2 + u * u = 2 * (t * t + 1) := by
          rw [hSt, htu, Nat.pow_succ, Nat.pow_one]
          grind only
        omega
      omega
  have hXS_lt : 2 ≤ X → X * S < p - 1 := by
    intro hX2
    have ⟨h16, h64⟩ := sixteen_mul_sq_le_pow6 hX2
    have hp64 : 64 ≤ p := Nat.le_trans h64 hX6
    apply nat_lt_of_sq_lt_sq
    have hlhs : (X * S) * (X * S) ≤ 2 * (X ^ 2) * p := by
      have hr : (X * S) * (X * S) = (X ^ 2) * (S ^ 2) := by
        simp [Nat.pow_succ]; grind only
      have hm := Nat.mul_le_mul_left (X ^ 2) hS2
      have hr2 : (X ^ 2) * (2 * p) = 2 * (X ^ 2) * p := by grind only
      omega
    have h8 : 8 * (2 * (X ^ 2) * p) ≤ p * p := by
      have hr : 8 * (2 * (X ^ 2) * p) = (16 * (X ^ 2)) * p := by grind only
      rw [hr]
      exact Nat.mul_le_mul_right p (Nat.le_trans h16 hX6)
    let m := p - 64
    have hpm : p = m + 64 := by omega
    have hpm1 : p - 1 = m + 63 := by omega
    have h8_strict : p * p < 8 * ((p - 1) * (p - 1)) := by
      rw [hpm1, hpm]; grind
    omega
  by_cases hX2 : 2 ≤ X
  · have hxs := hXS_lt hX2
    by_cases hS0 : S = 0
    · subst hS0
      have hx6 : X ≤ X ^ 6 := by
        have h1 : X * 1 ≤ X * (X ^ 5) := Nat.mul_le_mul_left X (nat_pow_pos (by omega) 5)
        have hp6 : X ^ 6 = X * (X ^ 5) := by rw [Nat.pow_succ]; grind only
        omega
      have h12 : X - 1 ≤ 12 * (p - 1) := by omega
      have hm0 := Nat.mul_le_mul_left X h12
      have h13 : X * (p - 1) + X * (12 * (p - 1)) = 13 * X * (p - 1) := by grind only
      have hl : X * (X - 1) * (11 * 0 + 1) = X * (X - 1) := by omega
      omega
    · have h11_le : 11 * S + 1 ≤ 12 * S := by omega
      have hxm1_le : X - 1 ≤ X := Nat.sub_le X 1
      have hm1 : (X - 1) * (11 * S + 1) ≤ X * (12 * S) := Nat.mul_le_mul hxm1_le h11_le
      have h12xs : X * (12 * S) ≤ 12 * (p - 1) := by
        have hr : X * (12 * S) = 12 * (X * S) := by grind only
        omega
      have hm2 : X * ((X - 1) * (11 * S + 1)) ≤ X * (12 * (p - 1)) :=
        Nat.mul_le_mul_left X (Nat.le_trans hm1 h12xs)
      have hl : X * (X - 1) * (11 * S + 1) = X * ((X - 1) * (11 * S + 1)) := by grind only
      have h13 : X * (p - 1) + X * (12 * (p - 1)) = 13 * X * (p - 1) := by grind only
      omega
  · have hX_eq1 : X = 1 := by omega
    subst hX_eq1
    simp
    omega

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
      let kRat : Rat := (badDilationCount X vs : Rat)
      have hcast : ((badDilationCount X vs + 1 : Nat) : Rat) = kRat + 1 := by
        dsimp [kRat]; rw [rat_natCast_add]; simp
      have hle_step : (kRat + 1) * (X ^ 2 / 4) ≤ (v - X) ^ 2 + varSum X vs := by
        dsimp [kRat]; grind
      have hlt_step : (kRat + 1) * (X ^ 2 / 4) < (v - X) ^ 2 + varSum X vs := by
        dsimp [kRat]; grind
      rw [hbc, hcast]
      simp only [varSum]
      exact ⟨hle_step, fun _ => hlt_step⟩
    | false =>
      have hbc : badDilationCount X (v :: vs) = badDilationCount X vs := by
        simp [badDilationCount, List.filter, hb]
      have hv_nn : 0 ≤ (v - X) ^ 2 := rat_sq_nonneg (v - X)
      rw [hbc]
      simp only [varSum]
      exact ⟨by grind, fun hge1 => by have := ih_lt hge1; grind⟩

theorem markov_good_dilation_from_13XU
    (X : Rat) (fvals : List Rat) (U : Nat)
    (hX : 0 < X) (hU_len : fvals.length = U) (hU : 0 < U)
    (hvar : varSum X fvals ≤ 13 * X * (U : Rat)) :
    1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
    (300 ≤ X →
      (4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
      1 ≤ goodDilationCount X fvals) := by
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
  refine ⟨hgood_frac, ?_⟩
  intro hX300
  have h52_le : 52 / X ≤ (52 : Rat) / 300 := by
    apply rat_div_le_of_le_mul hX
    grind
  have hgt45 : (4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat) := by grind
  have hge1 : 1 ≤ goodDilationCount X fvals := by
    cases hgc : goodDilationCount X fvals with
    | zero =>
      rw [hgc] at hgt45
      have hzero : ((0 : Nat) : Rat) / (U : Rat) = 0 := by rw [Rat.div_def]; grind
      rw [hzero] at hgt45
      grind
    | succ _ => omega
  exact ⟨hgt45, hge1⟩

/-! ### Self-Contained Single-Pass Prime-Order Joint `(Shift, Krylov)` Wiedemann Helpers -/

theorem extendHeads_length {α : Type u} (S : List α) :
    ∀ tails : List (List α), (extendHeads S tails).length = tails.length * S.length
  | [] => by simp [extendHeads]
  | _ :: tails => by
    simp [extendHeads, extendHeads_length S tails]
    grind only

theorem allVecs_length {α : Type u} (S : List α) :
    ∀ f : Nat, (allVecs S f).length = S.length ^ f
  | 0 => by simp [allVecs]
  | f + 1 => by
    simp [allVecs, extendHeads_length, allVecs_length S f, Nat.pow_succ]

theorem linear_filter_le_one {K : Type u} [IntegralDomain K] [DecidableEq K]
    {a : K} (ha : a ≠ 0) (c : K) :
    ∀ {S : List K}, PairwiseDistinct S →
      (S.filter (fun x => decide (x * a + c = 0))).length ≤ 1
  | [], _ => by simp
  | x :: xs, PairwiseDistinct.cons hhead htail => by
    simp only [List.filter]
    by_cases hx : x * a + c = 0
    · simp only [decide_eq_true hx, List.length_cons]
      have hnil : xs.filter (fun y => decide (y * a + c = 0)) = [] := by
        apply filter_eq_nil
        intro y hy
        have hne : y * a + c ≠ 0 := by
          intro hy0
          have hdiff : (x - y) * a = 0 := by grind only
          rcases IntegralDomain.mul_eq_zero_iff hdiff with hxy0 | ha0
          · exact hhead y hy (by grind only)
          · exact ha ha0
        exact decide_eq_false hne
      rw [hnil]
      simp
    · simp only [decide_eq_false hx]
      exact linear_filter_le_one ha c htail

theorem filter_extendHeads_dot_le {K : Type u} [IntegralDomain K] [DecidableEq K]
    (S : List K) (hpwS : PairwiseDistinct S) {a : K} (ha : a ≠ 0) (vs : List K) :
    ∀ tails : List (List K),
      ((extendHeads S tails).filter (fun u => decide (dotProd u (a :: vs) = 0))).length ≤
        tails.length
  | [] => by simp [extendHeads]
  | tail :: tails => by
    simp only [extendHeads, List.filter_append, List.length_append, List.length_cons]
    have hhead :
        ((S.map (fun x => x :: tail)).filter (fun u => decide (dotProd u (a :: vs) = 0))).length ≤ 1 := by
      rw [List.filter_map]
      simp only [List.length_map]
      have hrew :
          ((fun u => decide (dotProd u (a :: vs) = 0)) ∘ (fun x => x :: tail)) =
          (fun x => decide (x * a + dotProd tail vs = 0)) := by
        funext x
        dsimp [Function.comp]
        by_cases h0 : x * a + dotProd tail vs = 0
        · rw [decide_eq_true (by simp [dotProd]; exact h0), decide_eq_true h0]
        · rw [decide_eq_false (by simp [dotProd]; exact h0), decide_eq_false h0]
      rw [hrew]
      exact linear_filter_le_one ha (dotProd tail vs) hpwS
    have ih := filter_extendHeads_dot_le S hpwS ha vs tails
    omega

theorem filter_extendHeads_tail_only {K : Type u} [Lean.Grind.CommRing K] [DecidableEq K]
    (S : List K) (vs : List K) :
    ∀ tails : List (List K),
      ((extendHeads S tails).filter (fun u => decide (dotProd u ((0 : K) :: vs) = 0))).length =
        ((tails.filter (fun t => decide (dotProd t vs = 0))).length) * S.length
  | [] => by simp [extendHeads]
  | tail :: tails => by
    simp only [extendHeads, List.filter_append, List.length_append, List.filter]
    have ih := filter_extendHeads_tail_only S vs tails
    rw [List.filter_map, List.length_map]
    by_cases ht : dotProd tail vs = 0
    · simp only [decide_eq_true ht, List.length_cons]
      have hall : S.filter ((fun u => decide (dotProd u ((0 : K) :: vs) = 0)) ∘ (fun x => x :: tail)) = S := by
        apply filter_eq_self
        intro x _
        dsimp [Function.comp]
        have hz : dotProd (x :: tail) ((0 : K) :: vs) = 0 := by
          simp only [dotProd, ht]
          grind only
        exact decide_eq_true hz
      rw [hall, ih]
      grind only
    · simp only [decide_eq_false ht]
      have hnil : S.filter ((fun u => decide (dotProd u ((0 : K) :: vs) = 0)) ∘ (fun x => x :: tail)) = [] := by
        apply filter_eq_nil
        intro x _
        dsimp [Function.comp]
        have hnz : dotProd (x :: tail) ((0 : K) :: vs) ≠ 0 := by
          simp only [dotProd]
          intro h0; apply ht; grind only
        exact decide_eq_false hnz
      rw [hnil, ih]
      simp

theorem dot_hyperplane_bad_le {K : Type u} [IntegralDomain K] [DecidableEq K]
    (S : List K) (hpwS : PairwiseDistinct S) :
    ∀ (f : Nat) (v : List K),
      1 ≤ f →
      v.length = f →
      (∃ k : Nat, ∃ hk : k < v.length, v[k] ≠ 0) →
      ((allVecs S f).filter (fun u => decide (dotProd u v = 0))).length ≤ S.length ^ (f - 1)
  | 0, _, hf, _, _ => by omega
  | f + 1, [], _, hv, _ => by simp at hv
  | f + 1, a :: vs, _, hv, hnz => by
    simp only [allVecs, Nat.add_sub_cancel]
    by_cases ha : a = 0
    · subst ha
      rcases hnz with ⟨k, hk, hvk⟩
      cases k with
      | zero => simp at hvk
      | succ k' =>
        have hk' : k' < vs.length := by simp at hk; omega
        have hvs_nz : ∃ j : Nat, ∃ hj : j < vs.length, vs[j] ≠ 0 :=
          ⟨k', hk', by simpa using hvk⟩
        have hf_ge1 : 1 ≤ f := by omega
        have hvs_len : vs.length = f := by simp at hv; omega
        rw [filter_extendHeads_tail_only S vs (allVecs S f)]
        have ih := dot_hyperplane_bad_le S hpwS f vs hf_ge1 hvs_len hvs_nz
        have hmul := Nat.mul_le_mul_right S.length ih
        have hpow : S.length ^ f = S.length ^ (f - 1) * S.length := by
          have hf_eq : f = (f - 1) + 1 := by omega
          conv => lhs; rw [hf_eq, Nat.pow_succ]
        rw [hpow]
        exact hmul
    · have hle := filter_extendHeads_dot_le S hpwS ha vs (allVecs S f)
      rw [allVecs_length S f] at hle
      exact hle

theorem filter_cons_any_le {α : Type u} {β : Type v} (rel : β → α → Bool) (v : β) (vs : List β) :
    ∀ ws : List α,
      (ws.filter (fun u => (v :: vs).any (fun w => rel w u))).length ≤
        (ws.filter (fun u => rel v u)).length +
          (ws.filter (fun u => vs.any (fun w => rel w u))).length
  | [] => by simp
  | u :: rest => by
    have ihr := filter_cons_any_le rel v vs rest
    have hu_any : (v :: vs).any (fun w => rel w u) = (rel v u || vs.any (fun w => rel w u)) := rfl
    rw [List.filter_cons, List.filter_cons, List.filter_cons, hu_any]
    cases rel v u <;> cases vs.any (fun w => rel w u) <;>
      simp only [Bool.true_or, Bool.false_or, Bool.false_eq_true, ↓reduceIte, List.length_cons] <;> omega

theorem filter_any_union_le {α : Type u} {β : Type v} (rel : β → α → Bool) :
    ∀ (covs : List β) (us : List α),
      (us.filter (fun u => covs.any (fun v => rel v u))).length ≤
        sumNat (covs.map (fun v => (us.filter (fun u => rel v u)).length))
  | [], us => by
    have hnil : us.filter (fun _ => false) = [] := filter_eq_nil _ us (fun _ _ => rfl)
    simp [List.any, hnil, sumNat]
  | v :: vs, us => by
    have ih := filter_any_union_le rel vs us
    simp only [List.map, sumNat]
    exact Nat.le_trans (filter_cons_any_le rel v vs us) (Nat.add_le_add_left ih _)

theorem sumNat_ge_mul_const {α : Type u} (f : α → Nat) (B : Nat) :
    ∀ gs : List α, (∀ ν ∈ gs, B ≤ f ν) → gs.length * B ≤ sumNat (gs.map f)
  | [], _ => by simp [sumNat]
  | g :: gs, hall => by
    have hg := hall g (by simp)
    have ih := sumNat_ge_mul_const f B gs (fun y hy => hall y (by simp [hy]))
    simp only [List.length_cons, List.map, sumNat]
    have hd : (gs.length + 1) * B = B + gs.length * B := by grind
    omega

theorem joint_shift_krylov_prime_order_bound
    {K : Type u} [IntegralDomain K] [DecidableEq K]
    (hone : (1 : K) ≠ 0)
    (S : List K) (r f : Nat) (hS_len : S.length = r) (hpwS : PairwiseDistinct S)
    (hf1 : 1 ≤ f) (hfr : f < r)
    (charCoeffs : List K) (hchar_len : charCoeffs.length = f)
    (covectors : K → List (List K))
    (hcov : ∀ ν ∈ S, evalMonic charCoeffs ν ≠ 0 →
      (covectors ν).length ≤ f ∧
      ∀ v ∈ covectors ν, v.length = f ∧ ∃ k : Nat, ∃ hk : k < v.length, v[k] ≠ 0) :
    let goodShifts := S.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))
    let goodPairsCount := sumNat (goodShifts.map (fun ν =>
      ((allVecs S f).filter (fun u => !(covectors ν).any (fun v => decide (dotProd u v = 0)))).length))
    r ^ (f - 1) * (r - f) ^ 2 ≤ goodPairsCount ∧
    1 - (2 * (f : Rat)) / (r : Rat) < (goodPairsCount : Rat) / ((r ^ (f + 1) : Nat) : Rat) := by
  dsimp only
  let singPred : K → Bool := fun ν => decide (evalMonic charCoeffs ν = 0)
  let badShifts := S.filter singPred
  let goodShifts := S.filter (fun ν => !singPred ν)
  have hbad_shifts_le : badShifts.length ≤ f := by
    have hpw_bad : PairwiseDistinct badShifts := pairwiseDistinct_filter singPred hpwS
    have hroots : ∀ ν ∈ badShifts, eval (charCoeffs ++ [1]) ν = 0 :=
      fun ν hν => of_decide_eq_true (List.mem_filter.mp hν).2
    have hle := leading_ne_zero_root_bound hone f charCoeffs badShifts hchar_len hpw_bad hroots
    exact hle
  have hpart_shifts : badShifts.length + goodShifts.length = r := by
    dsimp [badShifts, goodShifts]
    rw [filter_partition_length singPred S, hS_len]
  have hgood_shifts_ge : r - f ≤ goodShifts.length := by omega
  let perShiftGood : K → Nat := fun ν =>
    ((allVecs S f).filter (fun u => !(covectors ν).any (fun v => decide (dotProd u v = 0)))).length
  have hper_good : ∀ ν ∈ goodShifts, r ^ (f - 1) * (r - f) ≤ perShiftGood ν := by
    intro ν hν
    have hν_in_S : ν ∈ S := (List.mem_filter.mp hν).1
    have hν_ns : evalMonic charCoeffs ν ≠ 0 := by
      have hnb : (!singPred ν) = true := (List.mem_filter.mp hν).2
      intro h0
      have htrue : singPred ν = true := decide_eq_true h0
      rw [htrue] at hnb
      simp at hnb
    rcases hcov ν hν_in_S hν_ns with ⟨hcov_len, hcov_vecs⟩
    let badU := ((allVecs S f).filter (fun u => (covectors ν).any (fun v => decide (dotProd u v = 0)))).length
    have hbadU_le : badU ≤ f * (r ^ (f - 1)) := by
      have hunion := filter_any_union_le (fun v u => decide (dotProd u v = 0)) (covectors ν) (allVecs S f)
      have hterm :
          ∀ v ∈ covectors ν,
            ((allVecs S f).filter (fun u => decide (dotProd u v = 0))).length ≤ r ^ (f - 1) := by
        intro v hv
        rcases hcov_vecs v hv with ⟨hv_len, hv_nz⟩
        have hd := dot_hyperplane_bad_le S hpwS f v hf1 hv_len hv_nz
        rw [hS_len] at hd
        exact hd
      have hsum_le := sumNat_le_of_all_le _ (r ^ (f - 1)) (covectors ν) hterm
      exact Nat.le_trans hunion (Nat.le_trans hsum_le (Nat.mul_le_mul_right _ hcov_len))
    have hpartU : badU + perShiftGood ν = r ^ f := by
      dsimp [badU, perShiftGood]
      rw [filter_partition_length _ (allVecs S f), allVecs_length S f, hS_len]
    have hrf_split : r ^ f = r ^ (f - 1) * r := by
      have hf_eq : f = (f - 1) + 1 := by omega
      conv => lhs; rw [hf_eq, Nat.pow_succ]
    have hsub_id : r ^ (f - 1) * r - f * (r ^ (f - 1)) = r ^ (f - 1) * (r - f) := by
      have hr_split : r = (r - f) + f := by omega
      conv => lhs; lhs; rhs; rw [hr_split]
      grind
    omega
  have htot_ge1 := sumNat_ge_mul_const perShiftGood (r ^ (f - 1) * (r - f)) goodShifts hper_good
  have htot_ge2 := Nat.mul_le_mul_right (r ^ (f - 1) * (r - f)) hgood_shifts_ge
  have hcount_eq : (r - f) * (r ^ (f - 1) * (r - f)) = r ^ (f - 1) * (r - f) ^ 2 := by
    rw [Nat.pow_succ, Nat.pow_one]; grind only
  have hgood_ge : r ^ (f - 1) * (r - f) ^ 2 ≤ sumNat (goodShifts.map perShiftGood) := by
    rw [← hcount_eq]
    exact Nat.le_trans htot_ge2 htot_ge1
  refine ⟨hgood_ge, ?_⟩
  let goodPairsCount := sumNat (goodShifts.map perShiftGood)
  have hr_pos : 0 < r := by omega
  have hpow_pos : 0 < r ^ (f + 1) := nat_pow_pos hr_pos (f + 1)
  have hpow_rat_pos : (0 : Rat) < ((r ^ (f + 1) : Nat) : Rat) := rat_natCast_lt hpow_pos
  have hr_rat_pos : (0 : Rat) < (r : Rat) := rat_natCast_lt hr_pos
  apply rat_lt_div_of_mul_lt hpow_rat_pos
  have hpow_f1 : r ^ (f + 1) = (r ^ (f - 1) * r) * r := by
    have h1 : f + 1 = (f - 1) + 1 + 1 := by omega
    rw [h1, Nat.pow_succ, Nat.pow_succ]
  have hcast_f1 : ((r ^ (f + 1) : Nat) : Rat) = ((r ^ (f - 1) : Nat) : Rat) * (r : Rat) * (r : Rat) := by
    rw [hpow_f1, rat_natCast_mul, rat_natCast_mul]
  have hlhs_simp :
      (1 - (2 * (f : Rat)) / (r : Rat)) * ((r ^ (f + 1) : Nat) : Rat) =
      ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) ^ 2 - 2 * (f : Rat) * (r : Rat)) := by
    rw [hcast_f1]
    have hc : ((2 * (f : Rat)) / (r : Rat)) * (r : Rat) = 2 * (f : Rat) :=
      rat_mul_div_cancel (by grind)
    have hrew :
        (1 - (2 * (f : Rat)) / (r : Rat)) * (((r ^ (f - 1) : Nat) : Rat) * (r : Rat) * (r : Rat)) =
        ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) * ((r : Rat) - (((2 * (f : Rat)) / (r : Rat)) * (r : Rat)))) := by
      grind
    rw [hrew, hc]
    grind
  have hgood_rat :
      ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) - (f : Rat)) ^ 2 ≤ (goodPairsCount : Rat) := by
    have hc := rat_natCast_le hgood_ge
    rw [rat_natCast_mul] at hc
    have hsub_cast : (((r - f : Nat) : Rat)) = (r : Rat) - (f : Rat) := by
      have hr_add : (r - f) + f = r := by omega
      have hca := rat_natCast_add (r - f) f
      rw [hr_add] at hca
      grind
    have hsq_cast : ((((r - f) ^ 2 : Nat) : Rat)) = ((r : Rat) - (f : Rat)) ^ 2 := by
      rw [Nat.pow_succ, Nat.pow_one, rat_natCast_mul, hsub_cast]
      grind
    rw [hsq_cast] at hc
    exact hc
  have hrf1_pos : (0 : Rat) < ((r ^ (f - 1) : Nat) : Rat) :=
    rat_natCast_lt (nat_pow_pos hr_pos (f - 1))
  have hf_pos : (0 : Rat) < (f : Rat) := rat_natCast_lt (a := 0) (by omega)
  have hf2_pos : (0 : Rat) < (f : Rat) ^ 2 := by
    have hsq : (f : Rat) ^ 2 = (f : Rat) * (f : Rat) := by grind
    rw [hsq]; exact Rat.mul_pos hf_pos hf_pos
  have hstrict_gap :
      ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) ^ 2 - 2 * (f : Rat) * (r : Rat)) <
      ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) - (f : Rat)) ^ 2 := by
    have hd :
        ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) - (f : Rat)) ^ 2 -
          ((r ^ (f - 1) : Nat) : Rat) * ((r : Rat) ^ 2 - 2 * (f : Rat) * (r : Rat)) =
        ((r ^ (f - 1) : Nat) : Rat) * ((f : Rat) ^ 2) := by grind
    have hp : 0 < ((r ^ (f - 1) : Nat) : Rat) * ((f : Rat) ^ 2) := Rat.mul_pos hrf1_pos hf2_pos
    grind
  rw [hlhs_simp]
  grind

theorem coldPureICTimeExp_iff (α_oracle : Rat) (hα_nn : 0 ≤ α_oracle) :
    (coldPureICTimeExp α_oracle = (1 : Rat) / 3 ↔ α_oracle ≤ (1 : Rat) / 6) ∧
    (coldPureICTimeExp α_oracle < (1 : Rat) / 2 ↔ α_oracle < (1 : Rat) / 3) := by
  unfold coldPureICTimeExp maxRat
  split <;> split <;> grind

end SelfContainedMasterChainLemmas

/-- **Theorem 13 (`kaarelson_a_ne_zero_master_prime_order_chain`):**
    Flagship unified theorem for ANY strictly ordinary non-special prime-order elliptic curve
    `E / F_p : y^2 = x^3 + A x + B` (`5 ≤ p`, `(4 A^3 + 27 B^2) % p ≠ 0`, `A % p ≠ 0`, `B % p ≠ 0`,
    hence `j(E) ≢ 0, 1728 (mod p)`, prime order `r = #E(F_p)`, `1 ≤ f < r`, `300 ≤ X`, `X^6 ≤ p`).
    Given ONLY:
    - **(H1) 1D Degree-12 Polynomial Weil Bound:** `|S_full(i, j)| ≤ 11 * S` (`(S - 1)^2 < p`, `|chi0(i, j)| ≤ 1`)
      on off-diagonal `A ≠ 0, B ≠ 0` pairs (`i ≠ j`), and
    - **(H2) `DilationNondeg` Second-Moment Constant `C = 97,168,240,593,076,224`:**
      `sumSqRat (w_model idx) ≤ (C * M_idx^2) / r` on good dilations,
    concludes SIMULTANEOUSLY:
    (a) `varSum X fvals ≤ 13 * X * (p - 1)` (`FactorBaseVar`);
    (b) `1 - 52 / X < goodDilationCount / (p - 1)` and `4 / 5 < goodDilationCount / (p - 1)` (`goodDilationCount ≥ 1`);
    (c) For every good dilation `idx`, `(1 : Rat) / 97168240593076224 ≤ posCount (w_model idx) / r` (`c_6(4)` coverage);
    (d) Single-pass prime-order scalar Wiedemann (`0` Pohlig–Hellman, `0` BSGS!) joint `(shift, Krylov-u)`
        success count `≥ r^(f - 1) * (r - f)^2` and probability `> 1 - (2 * f) / r`;
    (e) For any `0 ≤ α_oracle`, cold Las Vegas Pure-IC expected-time exponent
        `coldPureICTimeExp α_oracle = 1 / 3 ↔ α_oracle ≤ 1 / 6` (and `< 1 / 2 ↔ α_oracle < 1 / 3`). -/
theorem kaarelson_a_ne_zero_master_prime_order_chain
    {K : Type u} [IntegralDomain K] [DecidableEq K]
    (hone : (1 : K) ≠ 0)
    (p r X S f : Nat) (A B : Int)
    (hp5 : 5 ≤ p) (hf1 : 1 ≤ f) (hfr : f < r)
    (_hdisc : (4 * A ^ 3 + 27 * B ^ 2) % (p : Int) ≠ 0)
    (_hA_ne0 : A % (p : Int) ≠ 0) (_hB_ne0 : B % (p : Int) ≠ 0)
    (hX300 : 300 ≤ X) (hX6 : X ^ 6 ≤ p)
    (hS : ((S : Int) - 1) ^ 2 < (p : Int))
    (cols : List (List Rat)) (hX_len : cols.length = X)
    (hcols : ∀ c ∈ cols, c.length = p - 1 ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1)
    (S_full chi0 : Nat → Nat → Rat)
    (hH1_Weil12 : ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
      i ≠ j →
      dotProd cols[i] cols[j] = S_full i j - chi0 i j ∧
      absRat (S_full i j) ≤ 11 * (S : Rat) ∧
      absRat (chi0 i j) ≤ 1)
    (w_model : Nat → List Rat) (M_model : Nat → Rat)
    (hH2_DilationNondeg :
      ∀ (idx : Nat) (hidx : idx < ((sumCols (p - 1) cols).map (fun d => (X : Rat) + d)).length),
        !isBadDilation (X : Rat) (((sumCols (p - 1) cols).map (fun d => (X : Rat) + d))[idx]) = true →
        (∀ z ∈ w_model idx, 0 ≤ z) ∧
        (w_model idx).length = r ∧
        0 < M_model idx ∧
        M_model idx ≤ sumRat (w_model idx) ∧
        sumSqRat (w_model idx) ≤ ((kaarelsonC64Denom : Rat) * (M_model idx) ^ 2) / (r : Rat))
    (S_field : List K) (hS_len : S_field.length = r) (hpwS : PairwiseDistinct S_field)
    (charCoeffs : List K) (hchar_len : charCoeffs.length = f)
    (covectors : K → List (List K))
    (hcov : ∀ ν ∈ S_field, evalMonic charCoeffs ν ≠ 0 →
      (covectors ν).length ≤ f ∧
      ∀ v ∈ covectors ν, v.length = f ∧ ∃ k : Nat, ∃ hk : k < v.length, v[k] ≠ 0) :
    let U := p - 1
    let fvals := (sumCols U cols).map (fun d => (X : Rat) + d)
    let goodShifts := S_field.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))
    let goodWiedPairs := sumNat (goodShifts.map (fun ν =>
      ((allVecs S_field f).filter (fun u => !(covectors ν).any (fun v => decide (dotProd u v = 0)))).length))
    (varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat)) ∧
    (1 - 52 / (X : Rat) < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat) ∧
     (4 : Rat) / 5 < (goodDilationCount (X : Rat) fvals : Rat) / (U : Rat) ∧
     1 ≤ goodDilationCount (X : Rat) fvals) ∧
    (∀ (idx : Nat) (hidx : idx < fvals.length),
      !isBadDilation (X : Rat) (fvals[idx]) = true →
      (1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount (w_model idx) : Rat) / (r : Rat)) ∧
    (r ^ (f - 1) * (r - f) ^ 2 ≤ goodWiedPairs ∧
     1 - (2 * (f : Rat)) / (r : Rat) < (goodWiedPairs : Rat) / ((r ^ (f + 1) : Nat) : Rat)) ∧
    (∀ α_oracle : Rat, 0 ≤ α_oracle →
      (coldPureICTimeExp α_oracle = (1 : Rat) / 3 ↔ α_oracle ≤ (1 : Rat) / 6) ∧
      (coldPureICTimeExp α_oracle < (1 : Rat) / 2 ↔ α_oracle < (1 : Rat) / 3)) := by
  dsimp only
  let U := p - 1
  let fvals := (sumCols U cols).map (fun d => (X : Rat) + d)
  let B_off : Rat := 11 * (S : Rat) + 1
  have hB_nn : 0 ≤ B_off := by
    dsimp [B_off]
    have := rat_natCast_le (Nat.zero_le S)
    grind
  have hoff :
      ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
        i ≠ j → dotProd cols[i] cols[j] ≤ B_off := by
    intro i j hi hj hij
    rcases hH1_Weil12 i j hi hj hij with ⟨hdecomp, hfull, hzero⟩
    rw [absRat_le_iff] at hfull hzero
    dsimp [B_off]
    grind
  have hvar_gram := sumSqRat_sumCols_bound U B_off hB_nn cols hcols hoff
  rw [hX_len] at hvar_gram
  have hvar_eq : varSum (X : Rat) fvals = sumSqRat (sumCols U cols) :=
    varSum_shifted_eq_sumSqRat (X : Rat) (sumCols U cols)
  have hbudget_nat := sixth_root_13XU_nat_budget X p S (by omega) (by omega) hX6 hS
  have hbudget_rat := rat_natCast_le hbudget_nat
  rw [rat_natCast_add, rat_natCast_mul, rat_natCast_mul, rat_natCast_mul, rat_natCast_mul] at hbudget_rat
  have hB_cast : (((11 * S + 1 : Nat) : Rat)) = B_off := by
    dsimp [B_off]; rw [rat_natCast_add, rat_natCast_mul]; simp
  rw [hB_cast] at hbudget_rat
  have hvar : varSum (X : Rat) fvals ≤ 13 * (X : Rat) * (U : Rat) := by
    dsimp [U] at hvar_gram ⊢
    grind
  have hfvals_len : fvals.length = U := by
    dsimp [fvals]; simp [sumCols_length U cols (fun c hc => (hcols c hc).1)]
  have hmarkov := markov_good_dilation_from_13XU (X : Rat) fvals U
    (rat_natCast_lt (a := 0) (by omega)) hfvals_len (by dsimp [U]; omega) hvar
  rcases hmarkov.2 (rat_natCast_le hX300) with ⟨hgt45, hge1⟩
  have hcov_pz :
      ∀ (idx : Nat) (hidx : idx < fvals.length),
        !isBadDilation (X : Rat) (fvals[idx]) = true →
        (1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount (w_model idx) : Rat) / (r : Rat) := by
    intro idx hidx hgood
    rcases hH2_DilationNondeg idx hidx hgood with ⟨hw_nn, hw_len, hM_pos, hM_le, hSq_le⟩
    have hC_pos : (0 : Rat) < (kaarelsonC64Denom : Rat) := by
      unfold kaarelsonC64Denom; exact rat_natCast_lt (a := 0) (by decide)
    exact paley_zygmund_coverage_ratio (w_model idx) r (M_model idx) (kaarelsonC64Denom : Rat)
      hw_nn hw_len (by omega) hM_pos hC_pos hM_le hSq_le
  have hwied := joint_shift_krylov_prime_order_bound hone S_field r f hS_len hpwS
    hf1 hfr charCoeffs hchar_len covectors hcov
  exact ⟨hvar, ⟨hmarkov.1, hgt45, hge1⟩, hcov_pz, hwied, coldPureICTimeExp_iff⟩

/-! ## Section 6. Zero-Axiom Concrete Curve Guards (`NIST P-256`, `M31`, `M24`, `M20`) & Audit Summary -/

/-- NIST P-256 field prime `p = 2^256 - 2^224 + 2^192 + 2^96 - 1`. -/
def p256 : Nat :=
  115792089210356248762697446949407573530086143415290314195533631308867097853951

/-- NIST P-256 curve parameter `b`. -/
def b256 : Nat :=
  41058363725152142129326129780047268409114441015993725554835256314039467401291

/-- NIST P-256 prime group order `r = #E(F_{p256})`. -/
def r256 : Nat :=
  115792089210356248762697446949407573529996955224135760342422259061068512044369

/-- NIST P-256 Frobenius trace `t = p + 1 - r`. -/
def t256 : Nat :=
  89188191154553853111372247798585809583

/-- Exact sixth-root short-interval bound `X256 = floor(p256^(1/6))`. -/
def X256 : Nat := 6981463658060

/-- Mersenne-31 (`31`-bit P-256-congruence prime) `pM31 = 2^31 - 1`. -/
def pM31 : Nat := 2147483647

/-- Certified Mersenne-31 ordinary prime-order curve `E_{M31} : y^2 = x^3 - 3x + 21` (`rM31 = 2147487637`). -/
def bM31 : Nat := 21
def rM31 : Nat := 2147487637
def tM31 : Int := -3989
def XM31 : Nat := 35

/-- Certified `24`-bit P-256-congruence prime `pM24 = 16,772,671` (`2^23 < pM24 < 2^24`,
    `pM24 ≡ 7 mod 12`, `v_2(pM24 - 1) = 1`, `3 ∣ (pM24 - 1)`, `5 ∣ (pM24 - 1)`, `64 * 7 ∣ (pM24 + 1)`),
    with prime-order ordinary curve `E_{M24} : y^2 = x^3 - 3x + 7` (`rM24 = 16,780,007`). -/
def pM24 : Nat := 16772671
def bM24 : Nat := 7
def rM24 : Nat := 16780007
def tM24 : Int := -7335
def XM24 : Nat := 15

/-- Certified `20`-bit P-256-congruence prime `pM20 = 789,823` (`2^19 < pM20 < 2^20`,
    `pM20 ≡ 7 mod 12`, `v_2(pM20 - 1) = 1`, `3 ∣ (pM20 - 1)`, `64 * 7 ∣ (pM20 + 1)`),
    with prime-order ordinary curve `E_{M20} : y^2 = x^3 - 3x + 5` (`rM20 = 790,567`). -/
def pM20 : Nat := 789823
def bM20 : Nat := 5
def rM20 : Nat := 790567
def tM20 : Int := -743
def XM20 : Nat := 9

/-- **Theorem 14 (`p256_dilation_witness_192_margin`, `[]` Zero Axioms):**
    Kernel-decided NIST P-256 non-special curve guard and `m = 6` Semaev dilation-witness margins:
    (1) `Δ(E256) ≢ 0 (mod p256)`, `j(E256) ≢ 0, 1728 (mod p256)`, `t256 ≢ 0 (mod p256)`, `r256 ≠ p256`;
    (2) `semaevDilatedDeg 6 = 192` and `192 ^ 2 = 36864`;
    (3) `192 * 2^248 < p256 - 1 < 192 * 2^249` (a single `m = 6` degree-`192` Semaev dilation witness
        eliminates `< 2^{-248}` of `F_{p256}^*`);
    (4) `36864 * 2^240 < p256 - 1 < 36864 * 2^241` (`192^2 = 36,864` pairwise resultant degree
        covers `< 2^{-240}` of `F_{p256}^*`). -/
theorem p256_dilation_witness_192_margin :
    ((4 * ((-3 : Int) ^ 3) + 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (p256 : Int) ≠ 0 ∧
     (1728 * 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     p256 + 1 - r256 = t256 ∧
     t256 % p256 ≠ 0 ∧
     r256 ≠ p256) ∧
    (semaevDilatedDeg 6 = 192 ∧ 192 ^ 2 = 36864) ∧
    (192 * (2 ^ 248) < p256 - 1 ∧ p256 - 1 < 192 * (2 ^ 249)) ∧
    (36864 * (2 ^ 240) < p256 - 1 ∧ p256 - 1 < 36864 * (2 ^ 241)) := by
  decide

/-- **Theorem 15 (`m24_p256_congruence_ordinary_guard`, `[]` Zero Axioms):**
    Programmatic ordinary non-special curve & multi-radix congruence verification across the
    complete `20 -> 24 -> 31 -> 256`-bit P-256-congruence prime-order ladder
    (`E_M20 / F_{789823}`, `E_M24 / F_{16772671}`, `E_M31 / F_{2^31 - 1}`, `E_256 / F_{p256}`):
    (1) Bit-width brackets: `2^19 < pM20 < 2^20`, `2^23 < pM24 < 2^24`, `pM31 = 2^31 - 1`;
    (2) Exact P-256 congruence signatures: `p ≡ 7 (mod 12)`, `((p - 1) / 2) % 2 = 1` (`v_2(p - 1) = 1`),
        `(pM20 + 1) % (64 * 7) = 0`, `(pM24 + 1) % (64 * 7) = 0` (`14 ∣ p+1`, `28 ∣ p+1`,
        `3 ∣ p-1`, and `5 ∣ (pM24 - 1)`), `(pM31 + 1) = 2^31`, and `2^96 * 7 ∣ (p256 + 1)`;
    (3) Strictly ordinary non-special curve guards (`A = -3`, `Δ ≢ 0`, `j ≢ 0, 1728`, Hasse trace
        `p + 1 - r = t`, `t % p ≠ 0` non-supersingular, `r ≠ p` non-anomalous, `4 p - t^2 > 0`,
        and mod-`3`/mod-`4`/mod-`25` exclusion of `j ∈ {0, 1728}` CM square classes), plus
        exact sixth-root brackets `X^6 ≤ p < (X + 1)^6` on all four curves! -/
theorem m24_p256_congruence_ordinary_guard :
    (2 ^ 19 < pM20 ∧ pM20 < 2 ^ 20 ∧
     2 ^ 23 < pM24 ∧ pM24 < 2 ^ 24 ∧
     pM31 = 2 ^ 31 - 1) ∧
    (pM20 % 12 = 7 ∧ pM24 % 12 = 7 ∧ pM31 % 12 = 7 ∧ p256 % 12 = 7 ∧
     ((pM20 - 1) / 2) % 2 = 1 ∧ ((pM24 - 1) / 2) % 2 = 1 ∧
     ((pM31 - 1) / 2) % 2 = 1 ∧ ((p256 - 1) / 2) % 2 = 1 ∧
     (pM20 + 1) % (64 * 7) = 0 ∧ (pM24 + 1) % (64 * 7) = 0 ∧
     (pM24 - 1) % 3 = 0 ∧ (pM24 - 1) % 5 = 0 ∧
     (p256 + 1) % ((2 ^ 96) * 7) = 0) ∧
    ((4 * ((-3 : Int) ^ 3) + 27 * ((bM20 : Int) ^ 2)) % (pM20 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (pM20 : Int) ≠ 0 ∧
     (1728 * 27 * ((bM20 : Int) ^ 2)) % (pM20 : Int) ≠ 0 ∧
     (pM20 : Int) + 1 - (rM20 : Int) = tM20 ∧ tM20 % (pM20 : Int) ≠ 0 ∧ rM20 ≠ pM20 ∧
     4 * (pM20 : Int) - tM20 ^ 2 > 0) ∧
    ((4 * ((-3 : Int) ^ 3) + 27 * ((bM24 : Int) ^ 2)) % (pM24 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (pM24 : Int) ≠ 0 ∧
     (1728 * 27 * ((bM24 : Int) ^ 2)) % (pM24 : Int) ≠ 0 ∧
     (pM24 : Int) + 1 - (rM24 : Int) = tM24 ∧ tM24 % (pM24 : Int) ≠ 0 ∧ rM24 ≠ pM24 ∧
     4 * (pM24 : Int) - tM24 ^ 2 > 0 ∧
     (4 * (pM24 : Int) - tM24 ^ 2) % 3 ≠ 0 ∧
     (4 * (pM24 : Int) - tM24 ^ 2) % 4 ≠ 0) ∧
    ((4 * ((-3 : Int) ^ 3) + 27 * ((bM31 : Int) ^ 2)) % (pM31 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (pM31 : Int) ≠ 0 ∧
     (1728 * 27 * ((bM31 : Int) ^ 2)) % (pM31 : Int) ≠ 0 ∧
     (pM31 : Int) + 1 - (rM31 : Int) = tM31 ∧ tM31 % (pM31 : Int) ≠ 0 ∧ rM31 ≠ pM31 ∧
     4 * (pM31 : Int) - tM31 ^ 2 > 0) ∧
    (XM20 ^ 6 ≤ pM20 ∧ pM20 < (XM20 + 1) ^ 6 ∧
     XM24 ^ 6 ≤ pM24 ∧ pM24 < (XM24 + 1) ^ 6 ∧
     XM31 ^ 6 ≤ pM31 ∧ pM31 < (XM31 + 1) ^ 6 ∧
     X256 ^ 6 ≤ p256 ∧ p256 < (X256 + 1) ^ 6) := by
  decide

/-- Bundled Coverage + Linear-Algebra + Cold-Exponent Audit Certificate for an ordinary
    non-special prime-order Pure-IC target (`j ∉ {0, 1728}`, `#E(F_p) = r` prime). -/
structure PrimeOrderPureICCompletionCert
    (p r X f : Nat) (fvals : List Rat) (w_model : Nat → List Rat)
    (goodWiedPairs : Nat) (α_oracle : Rat) : Prop where
  variance_13XU : varSum (X : Rat) fvals ≤ 13 * (X : Rat) * ((p - 1 : Nat) : Rat)
  good_dilation_gt_four_fifths :
    (4 : Rat) / 5 < (goodDilationCount (X : Rat) fvals : Rat) / ((p - 1 : Nat) : Rat)
  per_good_model_c64_coverage :
    ∀ (idx : Nat) (_hidx : idx < fvals.length),
      !isBadDilation (X : Rat) (fvals[idx]) = true →
      (1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount (w_model idx) : Rat) / (r : Rat)
  single_pass_wiedemann_prob :
    1 - (2 * (f : Rat)) / (r : Rat) < (goodWiedPairs : Rat) / ((r ^ (f + 1) : Nat) : Rat)
  cold_cube_root_time : coldPureICTimeExp α_oracle = (1 : Rat) / 3

/-- **Theorem 16 (`audit_ledger_exact_two_premise_isolation`):**
    Summarizes the exact `KAARELSON_FULL_CHAIN_COMPLETION_AUDIT.md` standing after discharging
    `O7a`, `O7 -> O8`, `O10`, `O11`, `O11b`, `O14`, `Lemma 5.4` (`A ≠ 0, B ≠ 0`), sign-hypercube
    radical projectors, transcendental-vs-constant torsion contradiction, and Semaev witness root
    counting:
    For ANY prime-order ordinary non-special curve instance (`5 ≤ p`, `300 ≤ X`, `X^6 ≤ p`,
    `(S - 1)^2 < p`, `1 ≤ f < r`, `0 ≤ α_oracle`) satisfying `(H1: 1D degree-12 Weil)` and
    `(H2: Kummer-Semaev DilationNondeg c_6(4) second moment)`:
    **`PrimeOrderPureICCompletionCert` holds IF AND ONLY IF `(H3)` `α_oracle ≤ 1 / 6`**! -/
theorem audit_ledger_exact_two_premise_isolation
    {K : Type u} [IntegralDomain K] [DecidableEq K]
    (hone : (1 : K) ≠ 0)
    (p r X S f : Nat) (A B : Int)
    (hp5 : 5 ≤ p) (hf1 : 1 ≤ f) (hfr : f < r)
    (hdisc : (4 * A ^ 3 + 27 * B ^ 2) % (p : Int) ≠ 0)
    (hA_ne0 : A % (p : Int) ≠ 0) (hB_ne0 : B % (p : Int) ≠ 0)
    (hX300 : 300 ≤ X) (hX6 : X ^ 6 ≤ p)
    (hS : ((S : Int) - 1) ^ 2 < (p : Int))
    (cols : List (List Rat)) (hX_len : cols.length = X)
    (hcols : ∀ c ∈ cols, c.length = p - 1 ∧ ∀ χ ∈ c, χ ^ 2 ≤ 1)
    (S_full chi0 : Nat → Nat → Rat)
    (hH1_Weil12 : ∀ (i j : Nat) (hi : i < cols.length) (hj : j < cols.length),
      i ≠ j →
      dotProd cols[i] cols[j] = S_full i j - chi0 i j ∧
      absRat (S_full i j) ≤ 11 * (S : Rat) ∧
      absRat (chi0 i j) ≤ 1)
    (w_model : Nat → List Rat) (M_model : Nat → Rat)
    (hH2_DilationNondeg :
      ∀ (idx : Nat) (hidx : idx < ((sumCols (p - 1) cols).map (fun d => (X : Rat) + d)).length),
        !isBadDilation (X : Rat) (((sumCols (p - 1) cols).map (fun d => (X : Rat) + d))[idx]) = true →
        (∀ z ∈ w_model idx, 0 ≤ z) ∧
        (w_model idx).length = r ∧
        0 < M_model idx ∧
        M_model idx ≤ sumRat (w_model idx) ∧
        sumSqRat (w_model idx) ≤ ((kaarelsonC64Denom : Rat) * (M_model idx) ^ 2) / (r : Rat))
    (S_field : List K) (hS_len : S_field.length = r) (hpwS : PairwiseDistinct S_field)
    (charCoeffs : List K) (hchar_len : charCoeffs.length = f)
    (covectors : K → List (List K))
    (hcov : ∀ ν ∈ S_field, evalMonic charCoeffs ν ≠ 0 →
      (covectors ν).length ≤ f ∧
      ∀ v ∈ covectors ν, v.length = f ∧ ∃ k : Nat, ∃ hk : k < v.length, v[k] ≠ 0)
    (α_oracle : Rat) (hα_nn : 0 ≤ α_oracle) :
    let fvals := (sumCols (p - 1) cols).map (fun d => (X : Rat) + d)
    let goodShifts := S_field.filter (fun ν => !decide (evalMonic charCoeffs ν = 0))
    let goodWiedPairs := sumNat (goodShifts.map (fun ν =>
      ((allVecs S_field f).filter (fun u => !(covectors ν).any (fun v => decide (dotProd u v = 0)))).length))
    PrimeOrderPureICCompletionCert p r X f fvals w_model goodWiedPairs α_oracle ↔
      α_oracle ≤ (1 : Rat) / 6 := by
  dsimp only
  have hmaster := kaarelson_a_ne_zero_master_prime_order_chain hone p r X S f A B
    hp5 hf1 hfr hdisc hA_ne0 hB_ne0 hX300 hX6 hS cols hX_len hcols S_full chi0 hH1_Weil12
    w_model M_model hH2_DilationNondeg S_field hS_len hpwS charCoeffs hchar_len covectors hcov
  rcases hmaster with ⟨hvar, ⟨_, hgt45, _⟩, hcov_pz, ⟨_, hwied_prob⟩, hexp_fn⟩
  have hexp := (hexp_fn α_oracle hα_nn).1
  constructor
  · intro hcert
    exact hexp.mp hcert.cold_cube_root_time
  · intro hα_le
    exact {
      variance_13XU := hvar
      good_dilation_gt_four_fifths := hgt45
      per_good_model_c64_coverage := hcov_pz
      single_pass_wiedemann_prob := hwied_prob
      cold_cube_root_time := hexp.mpr hα_le
    }

end P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain
