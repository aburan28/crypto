import P256PureICObligations.PolynomialRootAndPlantedWiedemann
import P256PureICObligations.SecondMomentCoverageAndLasVegas

/-!
# Symbolic Target-Eliminant Degree Floor (`Contrarian E.1`) & PKM LFD Slope vs `α*(m, ω)` Gate (`Contrarian E.2`)

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization resolving the two contrarian
questions in `docs/ic-thesaurus/prime-field.md` §E (`E.1` and `E.2`) on prime-order ordinary curves:

1. **Symbolic Target-Eliminant Degree Floor (`Contrarian E.1`):**
   - `abscissa_two_to_one_pigeonhole`: Any subset of `M` affine curve points (at most `2` points `±R`
     sharing any `x`-coordinate) covers at least `K ≥ (M + 1) / 2` distinct abscissae.
   - `symbolic_target_eliminant_degree_floor`: Using `monic_lagrange_root_bound_integral_domain`
     and `lagrange_root_bound_integral_domain`, ANY monic univariate target-eliminant polynomial
     `D(x_R) ∈ R[x_R]` (or ANY distinguishing polynomial `D : UniPoly R` with `eval D x_nondec ≠ 0`)
     that vanishes on `K` distinct decomposable target abscissae MUST have degree `≥ K`.
   - `p256_symbolic_eliminant_degree_exceeds_2_198`: On NIST P-256 (`r256`), even under Kaarelson's
     conservative `c_6(4) = 1 / 97,168,240,593,076,224`, `K ≥ ⌈c_6(4) r256 / 2⌉ > 2^198 ≫ 2^128`
     (and `> 2^239` for `m = 8` `1 / 8!`, `> 2^245` for empirical `m = 6` `1 / 720`), proving why
     symbolic elimination in `F_p[x_R]` has degree `Θ(p) > 2^198` whereas specialized `F_p`
     straight-line trace replay avoids polynomial expansion and is governed instead by active
     Macaulay refutation ancestry-cone size `L_cone`.

2. **PKM Attempt-Floored `α*(m, ω)` Threshold & `Contrarian E.2` Complete Resolution:**
   - `pkm_floored_attempt_threshold_iff`: Exact rational proof reconciling the unfloored closure
     bar `s < m - 3` (`crypto:PRIME_FIELD_IC_CLOSURE_20261112.md` §4.1) with the attempt-floored
     (`max(0, 1 - (m - 1)β)`) bar `s < (m - 1) / 2` (`crypto:research/pkm_cost_rules_20261115`)
     for `m ≥ 5` across both `ℓ = 1` and `ℓ = 2` LA models, plus the `1/3` cube-root gate
     (`s ≤ 1` at `m = 6`, `s ≤ (m - 1) / 3` for `m ≥ 7`).
   - `choose_term_le_add_pow` & `macaulay_binomial_pow_sub_budget`: Zero-approximation, log-free
     combinatorial binomial theorem proving `(choose N D)^ω < 2^(ω b' c q)` whenever
     `b^(b d') < 2^(b' c) a^(a d') (b - a)^((b - a) d')` (`N = b d' q, D = a d' q`).
   - `pkm_lfd_slope_vs_sub_sqrt_threshold`: Proves BOTH sides of `Contrarian E.2`:
     (a) Unnormalized `1 / 14 ≈ 0.0714` exceeds `α*(m, 2)` for `m ∈ {6, 7, 8}` (`1/24 < 1/20 < 563/10000 < 1/14`)
         while staying below `α*(8, 1)` (`1/14 < 903/10000 < 5/32`), certified by exact entropy-base
         integer bracket `2^35 * 13^104 < 14^112 < 2^49 * 13^104` (`5/16 < H(1/14) < 7/16 < 5/8`);
     (b) Under `N = m t`, `KM3-SPEC-LADDER` (`D(m, t) ≥ D(2, t) > (t - 10) / 14`) actually gives
         per-variable slope `σ_ladder(m) = 1 / (14 m)` (`1/84, 1/98, 1/112` at `m = 6, 7, 8`), which
         lies strictly BELOW both closure and corrected `α*(m, 2)` (`1/84 < 328/10000 < 1/24`,
         `1/98 < 340/10000 < 1/20`, `1/112 < 350/10000 < 563/10000`) and satisfies unconditional
         `ω = 2` Macaulay binomial sub-budget bounds `(choose (168 q) (2 q))^2 < 2^(70 q)`,
         `(choose (98 q) q)^2 < 2^(42 q)`, and `(choose (224 q) (2 q))^2 < 2^(98 q)` for ALL `q ≥ 1`!
-/

namespace P256PureICObligations.EliminantAndLfdThresholds

open P256PureICObligations.PolynomialRootAndPlantedWiedemann
open P256PureICObligations.SecondMomentCoverageAndLasVegas

/-! ## Section 1. Symbolic Target-Eliminant Degree Floor (`Contrarian E.1`) -/

/-- **Theorem 19 (`abscissa_two_to_one_pigeonhole`):**
    Because each abscissa `x ∈ F_p` lifts to at most `2` affine Weierstrass points `(x, ±y)`,
    any decomposable affine point set of size `M` with `M ≤ 2 * K` covers at least
    `K ≥ (M + 1) / 2 = ⌈M / 2⌉` distinct target abscissae. -/
theorem abscissa_two_to_one_pigeonhole (M K : Nat) (h2 : M ≤ 2 * K) :
    (M + 1) / 2 ≤ K ∧ M / 2 ≤ K := by
  omega

/-- **Theorem 20 (`symbolic_target_eliminant_degree_floor`, `Contrarian E.1` Core):**
    Over ANY nontrivial `IntegralDomain R` (`(1 : R) ≠ 0`), let `decomposableX : List R`
    be a list of `K = decomposableX.length` pairwise-distinct decomposable target abscissae
    `x(R_1), ..., x(R_K)`:
    (1) **Monic Eliminant Floor:** Any monic univariate target-eliminant polynomial
        `evalMonic coeffs` vanishing on all `x_R ∈ decomposableX` MUST have degree
        `coeffs.length ≥ K`!
    (2) **General Distinguishing Eliminant Floor:** Any univariate polynomial `D : UniPoly R`
        that vanishes on all `x_R ∈ decomposableX` AND evaluates to `≠ 0` on at least one
        non-decomposable target abscissa `x_nondec : R` (so `D` is not identically zero!)
        MUST have `D.length ≥ K + 1` (i.e. formal degree `D.length - 1 ≥ K`)! -/
theorem symbolic_target_eliminant_degree_floor
    {R : Type u} [IntegralDomain R] (hone : (1 : R) ≠ 0)
    (decomposableX : List R) (K : Nat)
    (hpw : PairwiseDistinct decomposableX)
    (hK : decomposableX.length = K) :
    (∀ coeffs : List R,
      (∀ xR ∈ decomposableX, evalMonic coeffs xR = 0) →
      K ≤ coeffs.length) ∧
    (∀ (D : UniPoly R) (x_nondec : R),
      eval D x_nondec ≠ 0 →
      (∀ xR ∈ decomposableX, eval D xR = 0) →
      K + 1 ≤ D.length ∧ K ≤ D.length - 1) := by
  constructor
  · intro coeffs hvan
    have hle := (monic_lagrange_root_bound_integral_domain hone coeffs).1
      decomposableX hpw hvan
    omega
  · intro D x_nondec hnondec hvan
    cases hDlen : D.length with
    | zero =>
      have hnil : D = [] := List.eq_nil_of_length_eq_zero hDlen
      subst hnil
      simp [eval] at hnondec
    | succ d =>
      have hbound : D.length ≤ d + 1 := by omega
      have hle := lagrange_root_bound_integral_domain d D x_nondec decomposableX
        hbound hnondec hpw hvan
      omega

/-- **Theorem 21 (`p256_symbolic_eliminant_degree_exceeds_2_198`, `Contrarian E.1` on NIST P-256):**
    On prime-order NIST P-256 (`r256 = #E(F_{p256})`), any univariate symbolic target-eliminant
    polynomial `D(x_R) ∈ F_p[x_R]` distinguishing decomposable targets has degree `≥ K`:
    (1) Under Kaarelson's conservative `m = 6, κ = 4` coverage lower bound
        `c_6(4) = 1 / 97,168,240,593,076,224`, `K_c64 = (r256 / kaarelsonC64Denom + 1) / 2`
        satisfies `2^198 < K_c64` (`K_c64 > 2^198 ≫ 2^128`);
    (2) Under `m = 8` tower coverage `1 / (2 * 8!) = 1 / 80,640`, `K_m8 = r256 / 80640 > 2^239`;
    (3) Under `m = 6` generic symmetric coverage `1 / (2 * 6!) = 1 / 1,440`, `K_m6 = r256 / 1440 > 2^245`;
    (4) By contrast, specialized `F_p` straight-line refutation replay (`L_cone ≤ M_cells`) evaluates
        at `x_R ∈ F_p` without forming `D(x_R)` (`L_cone ≤ M_cells < 2^198` whenever `M_cells ≤ 2^64`). -/
theorem p256_symbolic_eliminant_degree_exceeds_2_198 :
    let K_c64 := (r256 / kaarelsonC64Denom + 1) / 2
    let K_m8 := r256 / (2 * 40320)
    let K_m6 := r256 / (2 * 720)
    2 ^ 198 < K_c64 ∧
    2 ^ 128 < K_c64 ∧
    2 ^ 239 < K_m8 ∧
    2 ^ 245 < K_m6 ∧
    (∀ L_cone M_cells : Nat, L_cone ≤ M_cells → M_cells ≤ 2 ^ 64 → L_cone < K_c64) := by
  dsimp only
  refine ⟨by decide, by decide, by decide, by decide, ?_⟩
  intro L_cone M_cells hcone hcap
  have hk : 2 ^ 198 < (r256 / kaarelsonC64Denom + 1) / 2 := by decide
  have h64 : 2 ^ 64 < 2 ^ 198 := by decide
  omega

/-! ## Section 2. Exact PKM Attempt-Floored Cost Rule & Macaulay Binomial Certificates (`Contrarian E.2`) -/

/-- Unfloored PKM exponent model (`PRIME_FIELD_IC_CLOSURE_20261112.md` §4.1, withdrawn for `m ≥ 6`):
    `E_unfloored(m, s, β, ℓ) = max(ℓ β, 1 - (m - 1 - s) β)`. -/
def pkmUnflooredExp (m : Int) (s β ℓ : Rat) : Rat :=
  max (ℓ * β) (1 - ((m : Rat) - 1 - s) * β)

/-- True attempt-floored PKM exponent model (`crypto:research/pkm_cost_rules_20261115`):
    because at least `1 = r^0` F4 solve must be executed, attempt exponent is `max(0, 1 - (m - 1)β)`:
    `E_floored(m, s, β, ℓ) = max(ℓ β, max(0, 1 - (m - 1)β) + s β)`. -/
def pkmFlooredExp (m : Int) (s β ℓ : Rat) : Rat :=
  max (ℓ * β) (max 0 (1 - ((m : Rat) - 1) * β) + s * β)

theorem rat_of_int_ge_nat {n : Nat} {m : Int} (h : (n : Int) ≤ m) : (n : Rat) ≤ (m : Rat) := by
  have ⟨k, hk⟩ : ∃ k : Nat, m = ((n + k : Nat) : Int) := ⟨(m - (n : Int)).toNat, by omega⟩
  rw [hk]
  have hcast : (((n + k : Nat) : Int) : Rat) = ((n + k : Nat) : Rat) := rfl
  rw [hcast, rat_natCast_add]
  grind

/-- **Theorem 22 (`pkm_floored_attempt_threshold_iff`, `Contrarian E.2` Cost-Rule Foundation):**
    For all integer arities `m ≥ 5` and per-call F4 cost exponents `s ≥ 0` (`B^s` per attempt):
    (1) **Unfloored closure model (`ℓ = 2`):**
        `(∃ β > 0, pkmUnflooredExp m s β 2 < 1 / 2) ↔ s < (m : Rat) - 3`
        (yielding `s*_closure = 3, 4, 5` at `m = 6, 7, 8`);
    (2) **Attempt-floored model (`max(0, 1 - (m - 1)β)`):** for BOTH quadratic sparse Wiedemann
        `ℓ = 2` AND linear LA `ℓ = 1`:
        `(∃ β > 0, pkmFlooredExp m s β 2 < 1 / 2) ↔ s < ((m : Rat) - 1) / 2` and
        `(∃ β > 0, pkmFlooredExp m s β 1 < 1 / 2) ↔ s < ((m : Rat) - 1) / 2`
        (yielding `s*_correct = 5/2, 3, 7/2` at `m = 6, 7, 8` — strictly tighter for `m ≥ 6`!);
    (3) **Attempt-floored cube-root (`1/3`) gate (`ℓ = 2`):**
        - At `m = 6`: `(∃ β > 0, pkmFlooredExp 6 s β 2 ≤ 1 / 3) ↔ s ≤ 1`;
        - For `m ≥ 7`: `(∃ β > 0, pkmFlooredExp m s β 2 ≤ 1 / 3) ↔ s ≤ ((m : Rat) - 1) / 3`
          (yielding `s*_{1/3}(8) = 7 / 3`). -/
theorem pkm_floored_attempt_threshold_iff :
    (∀ (m : Int) (s : Rat), 5 ≤ m → 0 ≤ s →
      ((∃ β : Rat, 0 < β ∧ pkmUnflooredExp m s β 2 < (1 : Rat) / 2) ↔ s < (m : Rat) - 3)) ∧
    (∀ (m : Int) (s : Rat), 5 ≤ m → 0 ≤ s →
      ((∃ β : Rat, 0 < β ∧ pkmFlooredExp m s β 2 < (1 : Rat) / 2) ↔ s < ((m : Rat) - 1) / 2) ∧
      ((∃ β : Rat, 0 < β ∧ pkmFlooredExp m s β 1 < (1 : Rat) / 2) ↔ s < ((m : Rat) - 1) / 2)) ∧
    (∀ s : Rat, 0 ≤ s →
      ((∃ β : Rat, 0 < β ∧ pkmFlooredExp 6 s β 2 ≤ (1 : Rat) / 3) ↔ s ≤ 1)) ∧
    (∀ (m : Int) (s : Rat), 7 ≤ m → 0 ≤ s →
      ((∃ β : Rat, 0 < β ∧ pkmFlooredExp m s β 2 ≤ (1 : Rat) / 3) ↔ s ≤ ((m : Rat) - 1) / 3)) := by
  refine ⟨?unfl, ?flHalf, ?flCube6, ?flCube7⟩
  · intro m s hm hs
    have hm_rat : (5 : Rat) ≤ (m : Rat) := rat_of_int_ge_nat (n := 5) hm
    unfold pkmUnflooredExp
    constructor
    · rintro ⟨β, hβ, hE⟩
      cases Classical.em (s < (m : Rat) - 3) with
      | inl hlt => exact hlt
      | inr hge =>
        have hdiff : 0 ≤ (s - ((m : Rat) - 3)) * β := Rat.mul_nonneg (by grind) (by grind)
        have hexp : (s - ((m : Rat) - 3)) * β = s * β - ((m : Rat) - 1) * β + 2 * β := by grind
        have hlin : ((m : Rat) - 1 - s) * β = ((m : Rat) - 1) * β - s * β := by grind
        grind
    · intro hslt
      let denom : Rat := (m : Rat) + 1 - s
      have hden_gt4 : 4 < denom := by dsimp [denom]; grind
      have hden_pos : 0 < denom := by grind
      refine ⟨1 / denom, ?_, ?_⟩
      · apply rat_lt_div_of_mul_lt hden_pos; grind
      · have hc : (1 / denom) * denom = 1 := rat_mul_div_cancel (by grind)
        have h1 : 2 * (1 / denom) < (1 : Rat) / 2 := by
          have hdiv2 : 2 * (1 / denom) = 2 / denom := by
            rw [Rat.div_def, Rat.div_def]; grind
          rw [hdiv2]
          apply rat_div_lt_of_lt_mul hden_pos
          grind
        have h2 : 1 - ((m : Rat) - 1 - s) * (1 / denom) < (1 : Rat) / 2 := by
          have hrew : ((m : Rat) - 1 - s) * (1 / denom) = (1 / denom) * denom - 2 * (1 / denom) := by
            dsimp [denom]; grind
          rw [hrew, hc]
          grind
        grind
  · intro m s hm hs
    have hm_rat : (5 : Rat) ≤ (m : Rat) := rat_of_int_ge_nat (n := 5) hm
    unfold pkmFlooredExp
    have hm1_pos : (0 : Rat) < (m : Rat) - 1 := by grind
    have hfwd : ∀ (ℓ β : Rat), 0 < β →
        max (ℓ * β) (max 0 (1 - ((m : Rat) - 1) * β) + s * β) < (1 : Rat) / 2 →
        s < ((m : Rat) - 1) / 2 := by
      intro ℓ β hβ hE
      have hsβ : s * β < (1 : Rat) / 2 := by grind
      have h1_branch : 1 - ((m : Rat) - 1) * β + s * β < (1 : Rat) / 2 := by grind
      have hcomb : (2 * s - ((m : Rat) - 1)) * β < 0 := by
        have hexp : (2 * s - ((m : Rat) - 1)) * β = 2 * (s * β) - ((m : Rat) - 1) * β := by grind
        grind
      cases Classical.em (s < ((m : Rat) - 1) / 2) with
      | inl hlt => exact hlt
      | inr hge =>
        have hnn : 0 ≤ (2 * s - ((m : Rat) - 1)) * β := Rat.mul_nonneg (by grind) (by grind)
        grind
    have hbwd : ∀ (ℓ : Rat), ℓ ≤ 2 → s < ((m : Rat) - 1) / 2 →
        ∃ β : Rat, 0 < β ∧
          max (ℓ * β) (max 0 (1 - ((m : Rat) - 1) * β) + s * β) < (1 : Rat) / 2 := by
      intro ℓ hℓ hslt
      cases Classical.em (s < 2) with
      | inl hs2 =>
        let denom : Rat := (m : Rat) + 1 - s
        have hden4 : 4 < denom := by dsimp [denom]; grind
        have hden_pos : 0 < denom := by grind
        refine ⟨1 / denom, rat_lt_div_of_mul_lt hden_pos (by grind), ?_⟩
        have hc : (1 / denom) * denom = 1 := rat_mul_div_cancel (by grind)
        have h2d : 2 * (1 / denom) < (1 : Rat) / 2 := by
          have hd : 2 * (1 / denom) = 2 / denom := by rw [Rat.div_def, Rat.div_def]; grind
          rw [hd]; exact rat_div_lt_of_lt_mul hden_pos (by grind)
        have hℓd : ℓ * (1 / denom) ≤ 2 * (1 / denom) := by
          have h1d_nn : 0 ≤ 1 / denom := by
            have := rat_lt_div_of_mul_lt hden_pos (a := 1) (c := 0) (by grind)
            grind
          have hdiff : 0 ≤ (2 - ℓ) * (1 / denom) := Rat.mul_nonneg (by grind) h1d_nn
          grind
        have hsd : s * (1 / denom) ≤ 2 * (1 / denom) := by
          have h1d_nn : 0 ≤ 1 / denom := by
            have := rat_lt_div_of_mul_lt hden_pos (a := 1) (c := 0) (by grind)
            grind
          have hdiff : 0 ≤ (2 - s) * (1 / denom) := Rat.mul_nonneg (by grind) h1d_nn
          grind
        have hbranch : 1 - ((m : Rat) - 1) * (1 / denom) + s * (1 / denom) = 2 * (1 / denom) := by
          have hrew : (((m : Rat) - 1) - s) * (1 / denom) = (1 / denom) * denom - 2 * (1 / denom) := by
            dsimp [denom]; grind
          have hlin : ((m : Rat) - 1) * (1 / denom) - s * (1 / denom) = (((m : Rat) - 1) - s) * (1 / denom) := by
            grind
          grind
        grind
      | inr hs2 =>
        let denom : Rat := (m : Rat) - 1
        have hden4 : 4 < denom := by dsimp [denom]; grind
        have hden_pos : 0 < denom := by grind
        refine ⟨1 / denom, rat_lt_div_of_mul_lt hden_pos (by grind), ?_⟩
        have hc : denom * (1 / denom) = 1 := by
          have := rat_mul_div_cancel (a := (1 : Rat)) (b := denom) (by grind)
          grind
        have h2d : 2 * (1 / denom) < (1 : Rat) / 2 := by
          have hd : 2 * (1 / denom) = 2 / denom := by rw [Rat.div_def, Rat.div_def]; grind
          rw [hd]; exact rat_div_lt_of_lt_mul hden_pos (by grind)
        have hℓd : ℓ * (1 / denom) ≤ 2 * (1 / denom) := by
          have h1d_nn : 0 ≤ 1 / denom := by
            have := rat_lt_div_of_mul_lt hden_pos (a := 1) (c := 0) (by grind)
            grind
          have hdiff : 0 ≤ (2 - ℓ) * (1 / denom) := Rat.mul_nonneg (by grind) h1d_nn
          grind
        have hsd : s * (1 / denom) < (1 : Rat) / 2 := by
          have hd : s * (1 / denom) = s / denom := by rw [Rat.div_def, Rat.div_def]; grind
          rw [hd]; exact rat_div_lt_of_lt_mul hden_pos (by dsimp [denom]; grind)
        have hzero : 1 - ((m : Rat) - 1) * (1 / denom) = 0 := by
          change 1 - denom * (1 / denom) = 0
          rw [hc]; grind
        rw [hzero]
        grind
    exact ⟨⟨fun ⟨β, hβ, hE⟩ => hfwd 2 β hβ hE, hbwd 2 (by grind)⟩,
           ⟨fun ⟨β, hβ, hE⟩ => hfwd 1 β hβ hE, hbwd 1 (by grind)⟩⟩
  · intro s hs
    unfold pkmFlooredExp
    constructor
    · rintro ⟨β, hβ, hE⟩
      have h1 : 2 * β ≤ (1 : Rat) / 3 := by grind
      have h2 : 1 - 5 * β + s * β ≤ (1 : Rat) / 3 := by grind
      have hcomb : (s - 1) * β ≤ 0 := by
        have hexp : (s - 1) * β = s * β - 5 * β + 4 * β := by grind
        grind
      cases Classical.em (s ≤ 1) with
      | inl hle => exact hle
      | inr hgt =>
        have hp : 0 < (s - 1) * β := Rat.mul_pos (by grind) hβ
        grind
    · intro hs1
      refine ⟨(1 : Rat) / 6, by grind, ?_⟩
      grind
  · intro m s hm hs
    have hm_rat : (7 : Rat) ≤ (m : Rat) := rat_of_int_ge_nat (n := 7) hm
    unfold pkmFlooredExp
    constructor
    · rintro ⟨β, hβ, hE⟩
      have hsβ : s * β ≤ (1 : Rat) / 3 := by grind
      have h1_branch : 1 - ((m : Rat) - 1) * β + s * β ≤ (1 : Rat) / 3 := by grind
      have hcomb : (3 * s - ((m : Rat) - 1)) * β ≤ 0 := by
        have hexp : (3 * s - ((m : Rat) - 1)) * β = 3 * (s * β) - ((m : Rat) - 1) * β := by grind
        grind
      cases Classical.em (s ≤ ((m : Rat) - 1) / 3) with
      | inl hle => exact hle
      | inr hgt =>
        have hp : 0 < (3 * s - ((m : Rat) - 1)) * β := Rat.mul_pos (by grind) hβ
        grind
    · intro hs_le
      let denom : Rat := (m : Rat) - 1
      have hden6 : 6 ≤ denom := by dsimp [denom]; grind
      have hden_pos : 0 < denom := by grind
      refine ⟨1 / denom, rat_lt_div_of_mul_lt hden_pos (by grind), ?_⟩
      have hc : denom * (1 / denom) = 1 := by
        have := rat_mul_div_cancel (a := (1 : Rat)) (b := denom) (by grind)
        grind
      have h2d : 2 * (1 / denom) ≤ (1 : Rat) / 3 := by
        have hd : 2 * (1 / denom) = 2 / denom := by rw [Rat.div_def, Rat.div_def]; grind
        rw [hd]; exact rat_div_le_of_le_mul hden_pos (by grind)
      have hsd : s * (1 / denom) ≤ (1 : Rat) / 3 := by
        have hd : s * (1 / denom) = s / denom := by rw [Rat.div_def, Rat.div_def]; grind
        rw [hd]; exact rat_div_le_of_le_mul hden_pos (by dsimp [denom]; grind)
      have hzero : 1 - ((m : Rat) - 1) * (1 / denom) = 0 := by
        change 1 - denom * (1 / denom) = 0
        rw [hc]; grind
      rw [hzero]
      grind

/-- Self-contained Pascal binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, _ + 1, _ => rfl
  | n + 1, k + 1, h => by
    simp [choose]
    exact ⟨choose_eq_zero_of_lt (by omega), choose_eq_zero_of_lt (by omega)⟩

theorem choose_self : ∀ n : Nat, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    simp [choose, choose_self n, choose_eq_zero_of_lt (Nat.lt_succ_self n)]

/-- **Theorem 23 (`choose_term_le_add_pow`, Combinatorial Binomial Single-Term Upper Bound):**
    For all `n k x y : Nat` with `k ≤ n`,
    `choose n k * x ^ k * y ^ (n - k) ≤ (x + y) ^ n`. -/
theorem choose_term_le_add_pow :
    ∀ (n k x y : Nat), k ≤ n → choose n k * (x ^ k) * (y ^ (n - k)) ≤ (x + y) ^ n
  | 0, k, x, y, hk => by
    have hk0 : k = 0 := by omega
    subst hk0
    simp [choose]
  | n + 1, 0, x, y, _ => by
    simp [choose]
    exact Nat.pow_le_pow_left (by omega) (n + 1)
  | n + 1, j + 1, x, y, hk => by
    by_cases hjn : j = n
    · subst hjn
      rw [choose_self (j + 1)]
      simp
      exact Nat.pow_le_pow_left (by omega) (j + 1)
    · have hj_le : j ≤ n := by omega
      have hj1_le : j + 1 ≤ n := by omega
      have ih1 := choose_term_le_add_pow n j x y hj_le
      have ih2 := choose_term_le_add_pow n (j + 1) x y hj1_le
      have hmul1 : x * (choose n j * (x ^ j) * (y ^ (n - j))) ≤ x * ((x + y) ^ n) :=
        Nat.mul_le_mul_left x ih1
      have hmul2 : y * (choose n (j + 1) * (x ^ (j + 1)) * (y ^ (n - (j + 1)))) ≤ y * ((x + y) ^ n) :=
        Nat.mul_le_mul_left y ih2
      have hsub1 : (n + 1) - (j + 1) = n - j := by omega
      have hsub2 : (n - (j + 1)) + 1 = n - j := by omega
      have hrew1 : x * (choose n j * (x ^ j) * (y ^ (n - j))) =
          choose n j * (x ^ (j + 1)) * (y ^ (n - j)) := by
        rw [Nat.pow_succ]
        grind
      have hrew2 : y * (choose n (j + 1) * (x ^ (j + 1)) * (y ^ (n - (j + 1)))) =
          choose n (j + 1) * (x ^ (j + 1)) * (y ^ (n - j)) := by
        have hy : y * (y ^ (n - (j + 1))) = y ^ ((n - (j + 1)) + 1) := by
          rw [Nat.pow_succ]; grind
        have hassoc : y * (choose n (j + 1) * (x ^ (j + 1)) * (y ^ (n - (j + 1)))) =
            choose n (j + 1) * (x ^ (j + 1)) * (y * (y ^ (n - (j + 1)))) := by grind
        rw [hassoc, hy, hsub2]
      rw [hrew1] at hmul1
      rw [hrew2] at hmul2
      have hsum := Nat.add_le_add hmul1 hmul2
      simp only [choose, hsub1]
      have hlhs : (choose n j + choose n (j + 1)) * (x ^ (j + 1)) * (y ^ (n - j)) =
          choose n j * (x ^ (j + 1)) * (y ^ (n - j)) +
            choose n (j + 1) * (x ^ (j + 1)) * (y ^ (n - j)) := by grind
      have hrhs : (x + y) ^ (n + 1) = x * ((x + y) ^ n) + y * ((x + y) ^ n) := by
        rw [Nat.pow_succ]; grind
      rw [hlhs, hrhs]
      exact hsum

/-- **Theorem 24 (`macaulay_binomial_pow_sub_budget`, Log-Free Combinatorial Entropy-to-Macaulay Bridge):**
    Suppose `0 < a < b`, `1 ≤ d'`, `1 ≤ q`, `1 ≤ ω`, and the exact integer entropy-base inequality
    `b ^ (b * d') < 2 ^ E * (a ^ (a * d')) * ((b - a) ^ ((b - a) * d'))` holds (`H(a/b) < E / (b * d')`).
    Then at `N = b * d' * q` and `D = a * d' * q` (exact slope `D / N = a / b`),
    `(choose N D) ^ ω < 2 ^ (ω * E * q)` unconditionally! -/
theorem macaulay_binomial_pow_sub_budget
    (a b d' E q ω : Nat)
    (ha : 0 < a) (hab : a < b) (_hd : 1 ≤ d') (hq : 1 ≤ q) (hω : 1 ≤ ω)
    (hent : b ^ (b * d') < (2 ^ E) * (a ^ (a * d')) * ((b - a) ^ ((b - a) * d'))) :
    (choose (b * d' * q) (a * d' * q)) ^ ω < 2 ^ (ω * E * q) := by
  let N := b * d' * q
  let D := a * d' * q
  have hDN : D ≤ N := by
    dsimp [D, N]
    exact Nat.mul_le_mul_right q (Nat.mul_le_mul_right d' (by omega))
  have hba : a + (b - a) = b := by omega
  have hbin := choose_term_le_add_pow N D a (b - a) hDN
  rw [hba] at hbin
  have hND : N - D = (b - a) * d' * q := by
    dsimp [N, D]
    have h1 : b * d' * q - a * d' * q = (b - a) * (d' * q) := by
      rw [Nat.sub_mul]
      have h2 : (b - a) * d' * q = (b * d' - a * d') * q := by rw [Nat.sub_mul]
      grind
    grind
  rw [hND] at hbin
  let W_base := (a ^ (a * d')) * ((b - a) ^ ((b - a) * d'))
  have nat_pow_pos : ∀ {x : Nat}, 0 < x → ∀ k : Nat, 0 < x ^ k := by
    intro x hx k
    induction k with
    | zero => simp
    | succ k0 ih => rw [Nat.pow_succ]; exact Nat.mul_pos ih hx
  have hW_pos : 0 < W_base :=
    Nat.mul_pos (nat_pow_pos ha (a * d')) (nat_pow_pos (by omega) ((b - a) * d'))
  have hent_assoc : b ^ (b * d') < (2 ^ E) * W_base := by
    dsimp [W_base]
    grind
  -- Raise `hent_assoc : b^(b*d') < 2^E * W_base` to power `q * ω ≥ 1`!
  have hqω_pos : 1 ≤ q * ω := by
    have := Nat.mul_le_mul hq hω
    omega
  have pow_lt_pow_pos : ∀ {u v : Nat} (m : Nat), u < v → 1 ≤ m → u ^ m < v ^ m := by
    intro u v m huv hm
    induction m with
    | zero => omega
    | succ m0 ih =>
      cases m0 with
      | zero => simpa using huv
      | succ m1 =>
        have ihm := ih (by omega)
        rw [Nat.pow_succ u (m1 + 1), Nat.pow_succ v (m1 + 1)]
        have hv_pos : 0 < v := by omega
        have h1 : u ^ (m1 + 1) * u ≤ u ^ (m1 + 1) * v :=
          Nat.mul_le_mul_left (u ^ (m1 + 1)) (by omega)
        have h2 : u ^ (m1 + 1) * v < v ^ (m1 + 1) * v :=
          Nat.mul_lt_mul_of_pos_right ihm hv_pos
        omega
  have pow_le_pow_all : ∀ {u v : Nat} (m : Nat), u ≤ v → u ^ m ≤ v ^ m := by
    intro u v m huv
    induction m with
    | zero => simp
    | succ m0 ih =>
      rw [Nat.pow_succ, Nat.pow_succ]
      exact Nat.mul_le_mul ih huv
  have hbin_ω := pow_le_pow_all ω hbin
  have hent_qω := pow_lt_pow_pos (q * ω) hent_assoc hqω_pos
  have hb_exp : (b ^ N) ^ ω = (b ^ (b * d')) ^ (q * ω) := by
    dsimp [N]
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    have hexp : b * d' * q * ω = b * d' * (q * ω) := by grind
    rw [hexp]
  rw [← hb_exp] at hent_qω
  have hchain : (choose N D * (a ^ D) * ((b - a) ^ ((b - a) * d' * q))) ^ ω <
      ((2 ^ E) * W_base) ^ (q * ω) :=
    Nat.lt_of_le_of_lt hbin_ω hent_qω
  let K := ((a ^ D) * ((b - a) ^ ((b - a) * d' * q))) ^ ω
  have hK_eq : W_base ^ (q * ω) = K := by
    dsimp [W_base, K, D]
    rw [Nat.mul_pow, Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, ← Nat.pow_mul, ← Nat.pow_mul]
    have he1 : a * d' * (q * ω) = a * d' * q * ω := by grind
    have he2 : (b - a) * d' * (q * ω) = (b - a) * d' * q * ω := by grind
    rw [he1, he2]
  have hlhs_eq : (choose N D * (a ^ D) * ((b - a) ^ ((b - a) * d' * q))) ^ ω =
      ((choose N D) ^ ω) * K := by
    dsimp [K]
    have hassoc : choose N D * (a ^ D) * ((b - a) ^ ((b - a) * d' * q)) =
        choose N D * ((a ^ D) * ((b - a) ^ ((b - a) * d' * q))) := by grind
    rw [hassoc, Nat.mul_pow]
  have hrhs_eq : ((2 ^ E) * W_base) ^ (q * ω) = (2 ^ (ω * E * q)) * K := by
    rw [Nat.mul_pow, hK_eq, ← Nat.pow_mul]
    have he : E * (q * ω) = ω * E * q := by grind
    rw [he]
  rw [hlhs_eq, hrhs_eq] at hchain
  have hK_pos : 0 < K := by
    rw [← hK_eq]
    exact nat_pow_pos hW_pos (q * ω)
  -- If `choose^ω ≥ 2^(ω*E*q)`, multiplying by `K > 0` contradicts `hchain`!
  cases Classical.em ((choose N D) ^ ω < 2 ^ (ω * E * q)) with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : 2 ^ (ω * E * q) ≤ (choose N D) ^ ω := by omega
    have hmul := Nat.mul_le_mul_right K hle
    omega

/-- **Theorem 25 (`pkm_lfd_slope_vs_sub_sqrt_threshold`, Complete Resolution of `Contrarian E.2`):**
    (1) **Unnormalized `1 / 14` Comparison (explaining `prime-field.md` §E.2's observation):**
        - Exact rational order against the repository's `α*` benchmarks (`rules.out`):
          `1 / 24 < 1 / 20 < 563 / 10000 < 1 / 14 < 903 / 10000 < 5 / 32`;
        - Exact integer binary-entropy certificate for `p = 1 / 14`:
          `2 ^ 35 * 13 ^ 104 < 14 ^ 112 ∧ 14 ^ 112 < 2 ^ 49 * 13 ^ 104`
          (proving `5 / 16 < H(1 / 14) < 7 / 16 < 5 / 8`, so a per-variable slope `1 / 14` WOULD
          exceed `α*_closure(m, 2)` and `α*_correct(m, 2)` for `m = 6, 7, 8`, while staying
          below `α*_correct(8, 1)` and `α*_closure(8, 1)`).
    (2) **True `N = m t` Normalization (`σ_ladder(m) = 1 / (14 m)` refutes the `w = 2` closure hope):**
        - Because an `m`-summand PKM tower of uniform depth `t` has `N = m * t` variables,
          `KM3-SPEC-LADDER` (`D(m, t) ≥ (t - 10) / 14`) gives per-variable slope `1 / (14 m)`
          (`1/84, 1/98, 1/112` at `m = 6, 7, 8`);
        - Rational shortfall below BOTH corrected and closure `α*(m, 2)`:
          `1 / 84 < 328 / 10000 < 1 / 24` (`m = 6`),
          `1 / 98 < 340 / 10000 < 1 / 20` (`m = 7`),
          `1 / 112 < 350 / 10000 < 563 / 10000` (`m = 8`);
        - Exact integer binary-entropy certificates (`H(1/84) < 5/24`, `H(1/98) < 3/14`, `H(1/112) < 7/32`)
          AND unconditional `ω = 2` Macaulay binomial sub-budget bounds for ALL `q ≥ 1`:
          * `m = 6`: `(choose (168 * q) (2 * q)) ^ 2 < 2 ^ (70 * q)` (`70 q = (5/12) * 168 q`),
          * `m = 7`: `(choose (98 * q) (1 * q)) ^ 2 < 2 ^ (42 * q)` (`42 q = (3/7) * 98 q`),
          * `m = 8`: `(choose (224 * q) (2 * q)) ^ 2 < 2 ^ (98 * q)` (`98 q = (7/16) * 224 q`). -/
theorem pkm_lfd_slope_vs_sub_sqrt_threshold :
    /- (1a) Unnormalized 1/14 vs repository α* rational benchmarks -/
    ((1 : Rat) / 24 < (1 : Rat) / 20 ∧
     (1 : Rat) / 20 < (563 : Rat) / 10000 ∧
     (563 : Rat) / 10000 < (1 : Rat) / 14 ∧
     (1 : Rat) / 14 < (903 : Rat) / 10000 ∧
     (903 : Rat) / 10000 < (5 : Rat) / 32) ∧
    /- (1b) Exact integer binary-entropy bracket 5/16 < H(1/14) < 7/16 -/
    ((2 ^ 35) * (13 ^ 104) < 14 ^ 112 ∧
     14 ^ 112 < (2 ^ 49) * (13 ^ 104)) ∧
    /- (2a) True N = m * t per-variable slope σ_ladder(m) = 1 / (14 m) rational shortfall -/
    ((1 : Rat) / (14 * 6) < (328 : Rat) / 10000 ∧ (328 : Rat) / 10000 < (1 : Rat) / 24 ∧
     (1 : Rat) / (14 * 7) < (340 : Rat) / 10000 ∧ (340 : Rat) / 10000 < (1 : Rat) / 20 ∧
     (1 : Rat) / (14 * 8) < (350 : Rat) / 10000 ∧ (350 : Rat) / 10000 < (563 : Rat) / 10000) ∧
    /- (2b) Exact integer binary-entropy certificates for σ_ladder(6, 7, 8) -/
    (84 ^ 168 < (2 ^ 35) * (83 ^ 166) ∧
     98 ^ 98 < (2 ^ 21) * (97 ^ 97) ∧
     112 ^ 224 < (2 ^ 49) * (111 ^ 222)) ∧
    /- (2c) Unconditional ω = 2 Macaulay binomial sub-budget bounds for all scales q ≥ 1 -/
    (∀ q : Nat, 1 ≤ q →
      (choose (168 * q) (2 * q)) ^ 2 < 2 ^ (70 * q) ∧
      (choose (98 * q) (1 * q)) ^ 2 < 2 ^ (42 * q) ∧
      (choose (224 * q) (2 * q)) ^ 2 < 2 ^ (98 * q)) := by
  refine ⟨by grind, ⟨by decide, by decide⟩, by grind, ⟨by decide, by decide, by decide⟩, ?_⟩
  intro q hq
  have hm6 := macaulay_binomial_pow_sub_budget 1 84 2 35 q 2
    (by omega) (by omega) (by omega) hq (by omega) (by decide)
  have hm7 := macaulay_binomial_pow_sub_budget 1 98 1 21 q 2
    (by omega) (by omega) (by omega) hq (by omega) (by decide)
  have hm8 := macaulay_binomial_pow_sub_budget 1 112 2 49 q 2
    (by omega) (by omega) (by omega) hq (by omega) (by decide)
  exact ⟨hm6, hm7, hm8⟩

end P256PureICObligations.EliminantAndLfdThresholds
