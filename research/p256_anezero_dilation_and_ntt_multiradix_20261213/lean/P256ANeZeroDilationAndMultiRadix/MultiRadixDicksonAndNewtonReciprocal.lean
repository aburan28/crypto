import P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence
import P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain

/-!
# Multi-Radix Dickson Composition, Even-Fiber Quotient Parity, & Newton-Reciprocal Division

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization certifying the algebraic,
combinatorial, and subquadratic polynomial-division foundations of Round 3 (`R3_1`, `R3_2`) and
Round 4 (`R4_1`, `R4_2`) Pure Index Calculus algorithms on strictly ordinary non-special curves
(`j(E) ∉ {0, 1728}`):

1. **General First-Kind Dickson Monicity & Multi-Radix Composition Commutativity:**
   - `dickson_first_kind_explicit_and_monic`: constructs `dicksonEval d z` and `dicksonPoly d : UniPoly R`
     (`D_0 = 2, D_1 = z, D_{d+2} = z D_{d+1} - D_d`), proves exact closed forms for
     `D_2, D_3, D_4, D_7, D_8`, and proves inductively that `D_d(z) - c_top` is monic of exact
     degree `d` for all `d ≥ 1` (bounding distinct fiber roots by `≤ d` over any `IntegralDomain`).
   - `dickson_multiradix_composition_commutes`: proves over ANY `CommRing R` that
     `D_2(D_4(z)) = D_4(D_2(z)) = D_2(D_2(D_2(z))) = D_8(z)`, `D_3(D_3(z)) = D_9(z)`,
     `D_2(D_7(z)) = D_7(D_2(z)) = D_{14}(z)`, and `D_4(D_4(z)) = D_2(D_2(D_4(z))) = D_{16}(z)`,
     certifying identical algebraic root fibers across all ordered factorizations of fixed `|V|`.

2. **Prefix Pole-Weight Terminal Invariance, Macaulay Inflation, & P-256 `|V|=14` Quotient Bridge:**
   - `pole_weight_multiradix_terminal_invariance`: `poleWeight radices 0 = 1`, step homogeneity
     `poleWeight radices ℓ * radices[ℓ] = poleWeight radices (ℓ + 1)`, and terminal invariance
     `poleWeight radices radices.length = listProd radices = V`.
   - `unweighted_grevlex_multiradix_macaulay_inflation`: strict binomial monotonicity
     `choose (m * L₁ + D) D < choose (m * L₂ + D) D` (and with `+ n_free`) whenever `1 ≤ m, 1 ≤ D, L₁ < L₂`.
   - `intermediate_p256_fiber_14_quotient_bridge` (`[]` zero axioms): kernel-decides `14 ∣ (p256 + 1)`,
     `28 ∣ (p256 + 1)`, exact Artinian symmetric dimensions `28 < 3003 < 8008` at `m = 6` and
     `56 < 2002 < 3276 < 4368` at `m = 5`, and the exact integer ratio `3 * choose 16 6 = 8 * choose 14 6`
     (`choose 16 6 / choose 14 6 = 8 / 3`).

3. **Even-Fiber Quotient Parity Divisor Laws & Subquadratic Newton-Reciprocal Division:**
   - `even_paired_fiber_parity_vanishing`: proves `(a + b)(a + c)(b + c) = s_1 s_2 - s_3`, root
     characterization `s_3 - s_1 s_2 = 0 ↔ (a + b = 0 ∨ a + c = 0 ∨ b + c = 0)`, AND constructive
     even-polynomial division parity laws `s_1 ∣ r_1` (`mod Z^2 - s_1 Z + s_2`) and
     `(s_3 - s_1 s_2) ∣ q_1` (`mod Z^3 - s_1 Z^2 + s_2 Z - s_3`) over ANY `CommRing R`.
   - `newton_reciprocal_step_quadratic_convergence`: `1 - f * (g * (2 - f * g)) = (1 - f * g)^2`
     over any `CommRing R`, plus `Z^k ∣ E ⟹ Z^{2k} ∣ (1 - f * g')` (both untruncated and `mod Z^{2k}`
     truncated) and `2^t` multi-step convergence on `UniPoly R`.
   - `newton_reciprocal_poly_div_rem_spec`: proves polynomial reversal multiplication identity
     `rev_{n-d}(Q) * rev_d(M) = rev_n(Q * M)`, strict degree `< d` (`R_trunc.length = d`) of
     `F(Z) - Q(Z) M(Z)` whenever `Z^{n-d+1} ∣ (rev_n(F) - rev_{n-d}(Q) * rev_d(M))`, and
     constructive quotient-remainder recovery from a `mod Z^{n-d+1}` reciprocal of `rev_d(M)`.
-/

namespace P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal

open P256ANeZeroDilationAndMultiRadix.RadicalProjectorAndANeZeroIndependence
open P256ANeZeroDilationAndMultiRadix.GeneralArityDilationNondegMasterChain

/-! ## Section 1. First-Kind Dickson Polynomials `D_d(z)`, Monicity, & Multi-Radix Commutativity -/

/-- Scalar evaluation of the first-kind Dickson polynomial `D_d(z, 1)` over `R`:
    `D_0(z) = 2`, `D_1(z) = z`, `D_{d+2}(z) = z * D_{d+1}(z) - D_d(z)`. -/
def dicksonEval {R : Type u} [Lean.Grind.CommRing R] : Nat → R → R
  | 0, _ => 2
  | 1, z => z
  | d + 2, z => z * dicksonEval (d + 1) z - dicksonEval d z

/-- Coefficient-wise polynomial subtraction on `UniPoly R`. -/
def subPoly {R : Type u} [Lean.Grind.CommRing R] : UniPoly R → UniPoly R → UniPoly R
  | [], q => q.map (fun c => -c)
  | p, [] => p
  | a :: as, b :: bs => (a - b) :: subPoly as bs

/-- First-kind Dickson polynomial `D_d(Z) ∈ R[Z]` as an explicit `UniPoly R`. -/
def dicksonPoly {R : Type u} [Lean.Grind.CommRing R] : Nat → UniPoly R
  | 0 => [2]
  | 1 => [0, 1]
  | d + 2 => subPoly (0 :: dicksonPoly (d + 1)) (dicksonPoly d)

/-- Subtracts `c_top` from the constant term of a non-empty lower-coefficient list. -/
def subConstMonic {R : Type u} [Lean.Grind.CommRing R] (c_top : R) : List R → List R
  | [] => []
  | c0 :: cs => (c0 - c_top) :: cs

/-- Multi-radix Dickson tower evaluation along a radix sequence `[d_0, d_1, ..., d_{L-1}]`:
    `z_{ℓ+1} = D_{d_ℓ}(z_ℓ)`. -/
def evalMultiRadixTower {R : Type u} [Lean.Grind.CommRing R] : List Nat → R → R
  | [], z => z
  | d :: ds, z => evalMultiRadixTower ds (dicksonEval d z)

section DicksonPolyLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem eval_neg_map :
    ∀ (q : UniPoly R) (z : R), eval (q.map (fun c => -c)) z = - eval q z
  | [], _ => by simp [eval]; grind only
  | c :: cs, z => by
    simp only [List.map, eval, eval_neg_map cs z]
    grind only

theorem eval_subPoly :
    ∀ (p q : UniPoly R) (z : R), eval (subPoly p q) z = eval p z - eval q z
  | [], q, z => by simp [subPoly, eval, eval_neg_map]; grind only
  | _ :: _, [], _ => by simp [subPoly, eval]; grind only
  | a :: as, b :: bs, z => by
    simp only [subPoly, eval, eval_subPoly as bs z]
    grind only

theorem coeff_neg_map :
    ∀ (q : UniPoly R) (i : Nat), coeff (q.map (fun c => -c)) i = - coeff q i
  | [], _ => by simp [coeff]; grind only
  | _ :: _, 0 => by simp [coeff]
  | _ :: cs, i + 1 => by
    simp only [List.map, coeff]
    exact coeff_neg_map cs i

theorem coeff_subPoly :
    ∀ (p q : UniPoly R) (i : Nat), coeff (subPoly p q) i = coeff p i - coeff q i
  | [], q, i => by simp [subPoly, coeff, coeff_neg_map]; grind only
  | _ :: _, [], i => by cases i <;> simp [subPoly, coeff] <;> grind only
  | _ :: _, _ :: _, 0 => by simp [subPoly, coeff]
  | _ :: as, _ :: bs, i + 1 => by simp [subPoly, coeff, coeff_subPoly as bs i]

theorem subPoly_append_lead_of_le :
    ∀ (N low : List R) (lead : R),
      low.length ≤ N.length →
      (subPoly N low).length = N.length ∧
      (subPoly N low) ++ [lead] = subPoly (N ++ [lead]) low
  | N, [], lead, _ => by
    cases N <;> simp [subPoly]
  | [], _ :: _, _, hle => by
    simp at hle
  | _ :: ns, _ :: ls, lead, hle => by
    have ⟨ih_len, ih_app⟩ := subPoly_append_lead_of_le ns ls lead (by simp at hle; omega)
    simp only [subPoly, List.length_cons, List.cons_append, ih_len, ih_app]
    exact ⟨trivial, trivial⟩

theorem dicksonPoly_eval_eq :
    ∀ (d : Nat) (z : R), eval (dicksonPoly d) z = dicksonEval d z
  | 0, _ => by simp [dicksonPoly, dicksonEval, eval]; grind only
  | 1, z => by simp [dicksonPoly, dicksonEval, eval]; grind only
  | d + 2, z => by
    simp only [dicksonPoly, dicksonEval, eval_subPoly, eval,
      dicksonPoly_eval_eq (d + 1) z, dicksonPoly_eval_eq d z]
    grind only

theorem dicksonPoly_len_and_monic_pair :
    ∀ d : Nat,
      ((dicksonPoly (R := R) d).length = d + 1 ∧
       (1 ≤ d → ∃ low : List R, low.length = d ∧ dicksonPoly (R := R) d = low ++ [1])) ∧
      ((dicksonPoly (R := R) (d + 1)).length = d + 2 ∧
       ∃ low1 : List R, low1.length = d + 1 ∧ dicksonPoly (R := R) (d + 1) = low1 ++ [1])
  | 0 => by
    refine ⟨⟨by simp [dicksonPoly], fun h => by omega⟩, ⟨by simp [dicksonPoly], ?_⟩⟩
    exact ⟨[0], rfl, rfl⟩
  | d + 1 => by
    rcases dicksonPoly_len_and_monic_pair d with ⟨⟨hlen_d, _⟩, ⟨hlen_d1, low1, hlow1_len, hlow1_eq⟩⟩
    refine ⟨⟨hlen_d1, fun _ => ⟨low1, hlow1_len, hlow1_eq⟩⟩, ?_⟩
    let N : List R := 0 :: low1
    have hN_len : N.length = d + 2 := by dsimp [N]; simp [hlow1_len]
    have hle : (dicksonPoly (R := R) d).length ≤ N.length := by omega
    have ⟨hsub_len, hsub_app⟩ := subPoly_append_lead_of_le N (dicksonPoly (R := R) d) (1 : R) hle
    have hpoly_d2 : dicksonPoly (R := R) (d + 2) = (subPoly N (dicksonPoly (R := R) d)) ++ [1] := by
      simp only [dicksonPoly]
      rw [hlow1_eq]
      change subPoly (N ++ [1]) (dicksonPoly (R := R) d) = (subPoly N (dicksonPoly (R := R) d)) ++ [1]
      exact hsub_app.symm
    refine ⟨?_, subPoly N (dicksonPoly (R := R) d), ?_, hpoly_d2⟩
    · rw [hpoly_d2, List.length_append, hsub_len, hN_len]; rfl
    · rw [hsub_len, hN_len]

theorem subConstMonic_spec (c_top : R) :
    ∀ (low : List R) (z : R),
      1 ≤ low.length →
      (subConstMonic c_top low).length = low.length ∧
      evalMonic (subConstMonic c_top low) z = evalMonic low z - c_top
  | [], _, h => by simp at h
  | c0 :: cs, z, _ => by
    simp only [subConstMonic, List.length_cons, evalMonic, List.cons_append, eval]
    exact ⟨trivial, by grind only⟩

theorem dicksonEval_closed_2_to_8 (z : R) :
    dicksonEval 2 z = z ^ 2 - 2 ∧
    dicksonEval 3 z = z ^ 3 - 3 * z ∧
    dicksonEval 4 z = z ^ 4 - 4 * z ^ 2 + 2 ∧
    dicksonEval 5 z = z ^ 5 - 5 * z ^ 3 + 5 * z ∧
    dicksonEval 6 z = z ^ 6 - 6 * z ^ 4 + 9 * z ^ 2 - 2 ∧
    dicksonEval 7 z = z ^ 7 - 7 * z ^ 5 + 14 * z ^ 3 - 7 * z ∧
    dicksonEval 8 z = z ^ 8 - 8 * z ^ 6 + 20 * z ^ 4 - 16 * z ^ 2 + 2 := by
  have h2 : dicksonEval 2 z = z ^ 2 - 2 := by
    simp [dicksonEval]; grind
  have h3 : dicksonEval 3 z = z ^ 3 - 3 * z := by
    change z * dicksonEval 2 z - dicksonEval 1 z = z ^ 3 - 3 * z
    rw [h2]; simp [dicksonEval]; grind
  have h4 : dicksonEval 4 z = z ^ 4 - 4 * z ^ 2 + 2 := by
    change z * dicksonEval 3 z - dicksonEval 2 z = z ^ 4 - 4 * z ^ 2 + 2
    rw [h3, h2]; grind
  have h5 : dicksonEval 5 z = z ^ 5 - 5 * z ^ 3 + 5 * z := by
    change z * dicksonEval 4 z - dicksonEval 3 z = z ^ 5 - 5 * z ^ 3 + 5 * z
    rw [h4, h3]; grind
  have h6 : dicksonEval 6 z = z ^ 6 - 6 * z ^ 4 + 9 * z ^ 2 - 2 := by
    change z * dicksonEval 5 z - dicksonEval 4 z = z ^ 6 - 6 * z ^ 4 + 9 * z ^ 2 - 2
    rw [h5, h4]; grind
  have h7 : dicksonEval 7 z = z ^ 7 - 7 * z ^ 5 + 14 * z ^ 3 - 7 * z := by
    change z * dicksonEval 6 z - dicksonEval 5 z = z ^ 7 - 7 * z ^ 5 + 14 * z ^ 3 - 7 * z
    rw [h6, h5]; grind
  have h8 : dicksonEval 8 z = z ^ 8 - 8 * z ^ 6 + 20 * z ^ 4 - 16 * z ^ 2 + 2 := by
    change z * dicksonEval 7 z - dicksonEval 6 z = z ^ 8 - 8 * z ^ 6 + 20 * z ^ 4 - 16 * z ^ 2 + 2
    rw [h7, h6]; grind
  exact ⟨h2, h3, h4, h5, h6, h7, h8⟩

theorem dicksonEval_closed_9_to_14 (z : R) :
    dicksonEval 9 z = z ^ 9 - 9 * z ^ 7 + 27 * z ^ 5 - 30 * z ^ 3 + 9 * z ∧
    dicksonEval 14 z =
      z ^ 14 - 14 * z ^ 12 + 77 * z ^ 10 - 210 * z ^ 8 +
        294 * z ^ 6 - 196 * z ^ 4 + 49 * z ^ 2 - 2 := by
  rcases dicksonEval_closed_2_to_8 z with ⟨_, _, _, _, _, h7, h8⟩
  have h9 : dicksonEval 9 z = z ^ 9 - 9 * z ^ 7 + 27 * z ^ 5 - 30 * z ^ 3 + 9 * z := by
    change z * dicksonEval 8 z - dicksonEval 7 z = _
    rw [h8, h7]; grind
  have h10 : dicksonEval 10 z = z ^ 10 - 10 * z ^ 8 + 35 * z ^ 6 - 50 * z ^ 4 + 25 * z ^ 2 - 2 := by
    change z * dicksonEval 9 z - dicksonEval 8 z = _
    rw [h9, h8]; grind
  have h11 : dicksonEval 11 z = z ^ 11 - 11 * z ^ 9 + 44 * z ^ 7 - 77 * z ^ 5 + 55 * z ^ 3 - 11 * z := by
    change z * dicksonEval 10 z - dicksonEval 9 z = _
    rw [h10, h9]; grind
  have h12 : dicksonEval 12 z =
      z ^ 12 - 12 * z ^ 10 + 54 * z ^ 8 - 112 * z ^ 6 + 105 * z ^ 4 - 36 * z ^ 2 + 2 := by
    change z * dicksonEval 11 z - dicksonEval 10 z = _
    rw [h11, h10]; grind
  have h13 : dicksonEval 13 z =
      z ^ 13 - 13 * z ^ 11 + 65 * z ^ 9 - 156 * z ^ 7 + 182 * z ^ 5 - 91 * z ^ 3 + 13 * z := by
    change z * dicksonEval 12 z - dicksonEval 11 z = _
    rw [h12, h11]; grind
  have h14 : dicksonEval 14 z =
      z ^ 14 - 14 * z ^ 12 + 77 * z ^ 10 - 210 * z ^ 8 +
        294 * z ^ 6 - 196 * z ^ 4 + 49 * z ^ 2 - 2 := by
    change z * dicksonEval 13 z - dicksonEval 12 z = _
    rw [h13, h12]; grind
  exact ⟨h9, h14⟩

end DicksonPolyLemmas

/-- **Theorem 17 (`dickson_first_kind_explicit_and_monic`):**
    (1) **Explicit Closed Forms (`CommRing R`):** Over ANY commutative ring `R`,
        `eval (dicksonPoly d) z = dicksonEval d z` for all `d : Nat`, with
        `D_2(z) = z^2 - 2`, `D_3(z) = z^3 - 3 z`, `D_4(z) = z^4 - 4 z^2 + 2`,
        `D_7(z) = z^7 - 7 z^5 + 14 z^3 - 7 z`, and
        `D_8(z) = z^8 - 8 z^6 + 20 z^4 - 16 z^2 + 2`;
    (2) **Inductive Monic Degree-`d` Representation (`d ≥ 1`):** For every `d ≥ 1` and `c_top : R`,
        there exists an explicit lower-coefficient list `fiberCoeffs : List R` of exact length `d`
        such that `∀ z : R, evalMonic fiberCoeffs z = dicksonEval d z - c_top` (so `D_d(z) - c_top`
        is monic of exact degree `d`);
    (3) **Root-Fiber Cardinality Bound (`IntegralDomain R`, `(1 : R) ≠ 0`):** Every `PairwiseDistinct`
        root list `fiber : List R` solving `dicksonEval d z = c_top` (`1 ≤ d`) satisfies `fiber.length ≤ d`. -/
theorem dickson_first_kind_explicit_and_monic :
    (∀ {R : Type u} [Lean.Grind.CommRing R] (z : R),
      (∀ d : Nat, eval (dicksonPoly d) z = dicksonEval d z) ∧
      dicksonEval 2 z = z ^ 2 - 2 ∧
      dicksonEval 3 z = z ^ 3 - 3 * z ∧
      dicksonEval 4 z = z ^ 4 - 4 * z ^ 2 + 2 ∧
      dicksonEval 7 z = z ^ 7 - 7 * z ^ 5 + 14 * z ^ 3 - 7 * z ∧
      dicksonEval 8 z = z ^ 8 - 8 * z ^ 6 + 20 * z ^ 4 - 16 * z ^ 2 + 2) ∧
    (∀ {R : Type u} [Lean.Grind.CommRing R] (d : Nat) (c_top : R),
      1 ≤ d →
      ∃ fiberCoeffs : List R,
        fiberCoeffs.length = d ∧
        ∀ z : R, evalMonic fiberCoeffs z = dicksonEval d z - c_top) ∧
    (∀ {R : Type u} [IntegralDomain R], (1 : R) ≠ 0 →
      ∀ (d : Nat) (c_top : R) (fiber : List R),
        1 ≤ d →
        PairwiseDistinct fiber →
        (∀ z ∈ fiber, dicksonEval d z = c_top) →
        fiber.length ≤ d) := by
  have hmonic :
      ∀ {R : Type u} [Lean.Grind.CommRing R] (d : Nat) (c_top : R),
        1 ≤ d →
        ∃ fiberCoeffs : List R,
          fiberCoeffs.length = d ∧
          ∀ z : R, evalMonic fiberCoeffs z = dicksonEval d z - c_top := by
    intro R _ d c_top hd1
    rcases (dicksonPoly_len_and_monic_pair (R := R) d).1.2 hd1 with ⟨low, hlow_len, hlow_eq⟩
    have hge1 : 1 ≤ low.length := by omega
    refine ⟨subConstMonic c_top low, ?_, ?_⟩
    · rw [(subConstMonic_spec c_top low 0 hge1).1, hlow_len]
    · intro z
      rw [(subConstMonic_spec c_top low z hge1).2]
      unfold evalMonic
      rw [← hlow_eq, dicksonPoly_eval_eq d z]
  refine ⟨?_, hmonic, ?_⟩
  · intro R _ z
    rcases dicksonEval_closed_2_to_8 z with ⟨h2, h3, h4, _, _, h7, h8⟩
    exact ⟨fun d => dicksonPoly_eval_eq d z, h2, h3, h4, h7, h8⟩
  · intro R _ hone d c_top fiber hd1 hpw hroots
    rcases hmonic d c_top hd1 with ⟨fiberCoeffs, hflen, hfeval⟩
    apply leading_ne_zero_root_bound hone d fiberCoeffs fiber hflen hpw
    intro z hz
    change evalMonic fiberCoeffs z = 0
    rw [hfeval z, hroots z hz]
    grind only

/-- **Theorem 18 (`dickson_multiradix_composition_commutes`):**
    Over ANY commutative ring `R`, for ALL `z, c_top : R`:
    (1) **Radix-`8` Commutativity:**
        `D_2(D_4(z)) = D_8(z)`, `D_4(D_2(z)) = D_8(z)`, and `D_2(D_2(D_2(z))) = D_8(z)`;
    (2) **Radix-`9` Composition:**
        `D_3(D_3(z)) = D_9(z) = z^9 - 9 z^7 + 27 z^5 - 30 z^3 + 9 z`;
    (3) **Radix-`14` Mixed Even-Odd Commutativity:**
        `D_2(D_7(z)) = D_{14}(z)`, `D_7(D_2(z)) = D_{14}(z)`, and
        `D_{14}(z) = z^{14} - 14 z^{12} + 77 z^{10} - 210 z^8 + 294 z^6 - 196 z^4 + 49 z^2 - 2`;
    (4) **Exact Algebraic Root-Fiber Equivalence Across Multi-Radix Factorizations:**
        - `[2, 2, 2]`, `[2, 4]`, `[4, 2]`, and `[8]` define identical root sets `{z : tower(z) = c_top}`;
        - `[2, 7]`, `[7, 2]`, and `[14]` define identical root sets `{z : tower(z) = c_top}`;
        - `[2, 2, 2, 2]`, `[2, 2, 4]`, `[4, 2, 2]`, and `[4, 4]` define identical root sets! -/
theorem dickson_multiradix_composition_commutes
    {R : Type u} [Lean.Grind.CommRing R] (z c_top : R) :
    (dicksonEval 2 (dicksonEval 4 z) = dicksonEval 8 z ∧
     dicksonEval 4 (dicksonEval 2 z) = dicksonEval 8 z ∧
     dicksonEval 2 (dicksonEval 2 (dicksonEval 2 z)) = dicksonEval 8 z) ∧
    (dicksonEval 3 (dicksonEval 3 z) = dicksonEval 9 z ∧
     dicksonEval 9 z = z ^ 9 - 9 * z ^ 7 + 27 * z ^ 5 - 30 * z ^ 3 + 9 * z) ∧
    (dicksonEval 2 (dicksonEval 7 z) = dicksonEval 14 z ∧
     dicksonEval 7 (dicksonEval 2 z) = dicksonEval 14 z ∧
     dicksonEval 14 z =
       z ^ 14 - 14 * z ^ 12 + 77 * z ^ 10 - 210 * z ^ 8 +
         294 * z ^ 6 - 196 * z ^ 4 + 49 * z ^ 2 - 2) ∧
    ((evalMultiRadixTower [2, 2, 2] z = c_top ↔ dicksonEval 8 z = c_top) ∧
     (evalMultiRadixTower [2, 4] z = c_top ↔ dicksonEval 8 z = c_top) ∧
     (evalMultiRadixTower [4, 2] z = c_top ↔ dicksonEval 8 z = c_top) ∧
     (evalMultiRadixTower [2, 7] z = c_top ↔ dicksonEval 14 z = c_top) ∧
     (evalMultiRadixTower [7, 2] z = c_top ↔ dicksonEval 14 z = c_top) ∧
     (evalMultiRadixTower [2, 2, 2, 2] z = c_top ↔ evalMultiRadixTower [4, 4] z = c_top) ∧
     (evalMultiRadixTower [2, 2, 4] z = c_top ↔ evalMultiRadixTower [4, 4] z = c_top) ∧
     (evalMultiRadixTower [4, 2, 2] z = c_top ↔ evalMultiRadixTower [4, 4] z = c_top)) := by
  have h24 : dicksonEval 2 (dicksonEval 4 z) = dicksonEval 8 z := by
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 4 z)).1,
        (dicksonEval_closed_2_to_8 z).2.2.1,
        (dicksonEval_closed_2_to_8 z).2.2.2.2.2.2]
    grind only
  have h42 : dicksonEval 4 (dicksonEval 2 z) = dicksonEval 8 z := by
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 2 z)).2.2.1,
        (dicksonEval_closed_2_to_8 z).1,
        (dicksonEval_closed_2_to_8 z).2.2.2.2.2.2]
    grind only
  have h22_4 : ∀ w : R, dicksonEval 2 (dicksonEval 2 w) = dicksonEval 4 w := by
    intro w
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 2 w)).1,
        (dicksonEval_closed_2_to_8 w).1,
        (dicksonEval_closed_2_to_8 w).2.2.1]
    grind only
  have h222 : dicksonEval 2 (dicksonEval 2 (dicksonEval 2 z)) = dicksonEval 8 z := by
    rw [h22_4 (dicksonEval 2 z), h42]
  have h33 : dicksonEval 3 (dicksonEval 3 z) = dicksonEval 9 z := by
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 3 z)).2.1,
        (dicksonEval_closed_2_to_8 z).2.1,
        (dicksonEval_closed_9_to_14 z).1]
    grind only
  have h27 : dicksonEval 2 (dicksonEval 7 z) = dicksonEval 14 z := by
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 7 z)).1,
        (dicksonEval_closed_2_to_8 z).2.2.2.2.2.1,
        (dicksonEval_closed_9_to_14 z).2]
    grind only
  have h72 : dicksonEval 7 (dicksonEval 2 z) = dicksonEval 14 z := by
    rw [(dicksonEval_closed_2_to_8 (dicksonEval 2 z)).2.2.2.2.2.1,
        (dicksonEval_closed_2_to_8 z).1,
        (dicksonEval_closed_9_to_14 z).2]
    grind only
  have h28_44 : dicksonEval 2 (dicksonEval 8 z) = dicksonEval 4 (dicksonEval 4 z) := by
    rw [← h24, h22_4 (dicksonEval 4 z)]
  refine ⟨⟨h24, h42, h222⟩,
          ⟨h33, (dicksonEval_closed_9_to_14 z).1⟩,
          ⟨h27, h72, (dicksonEval_closed_9_to_14 z).2⟩, ?_⟩
  simp only [evalMultiRadixTower]
  rw [h222, h42, h24, h72, h27, h28_44, h22_4 z]
  exact ⟨Iff.rfl, Iff.rfl, Iff.rfl, Iff.rfl, Iff.rfl, Iff.rfl, Iff.rfl, Iff.rfl⟩

/-! ## Section 2. Multi-Radix Pole-Weight Invariance, Macaulay Inflation, & P-256 `|V|=14` Bridge -/

/-- Product of a list of natural numbers. -/
def listProd : List Nat → Nat
  | [] => 1
  | d :: ds => d * listProd ds

/-- Prefix pole weight `w_ℓ = ∏_{j < ℓ} radices[j]` (`poleWeight radices 0 = 1`,
    `poleWeight radices L = V`) of a weighted multi-radix Riemann–Roch / Dickson tower. -/
def poleWeight (radices : List Nat) (ℓ : Nat) : Nat :=
  listProd (radices.take ℓ)

theorem listProd_append :
    ∀ (as bs : List Nat), listProd (as ++ bs) = listProd as * listProd bs
  | [], _ => by simp [listProd]
  | a :: as, bs => by
    simp only [List.cons_append, listProd, listProd_append as bs]
    grind only

theorem take_succ_eq_take_append_getElem :
    ∀ (xs : List Nat) (ℓ : Nat) (hℓ : ℓ < xs.length),
      xs.take (ℓ + 1) = xs.take ℓ ++ [xs[ℓ]'hℓ]
  | [], _, hℓ => by simp at hℓ
  | x :: _, 0, _ => rfl
  | x :: xs, ℓ + 1, hℓ => by
    simp only [List.take, List.getElem_cons_succ, List.cons_append]
    rw [take_succ_eq_take_append_getElem xs ℓ (by simp at hℓ; omega)]

theorem listProd_pos_of_all_ge_one :
    ∀ (xs : List Nat), (∀ d ∈ xs, 1 ≤ d) → 1 ≤ listProd xs
  | [], _ => by simp [listProd]
  | d :: ds, hall => by
    have hd : 1 ≤ d := hall d (by simp)
    have ih := listProd_pos_of_all_ge_one ds (fun y hy => hall y (by simp [hy]))
    simp only [listProd]
    have hm : 1 * 1 ≤ d * listProd ds := Nat.mul_le_mul hd ih
    omega

/-- **Theorem 19 (`pole_weight_multiradix_terminal_invariance`):**
    For ANY radix sequence `radices : List Nat`:
    (1) `poleWeight radices 0 = 1`;
    (2) **Step Homogeneity:** For every `ℓ < radices.length`,
        `poleWeight radices ℓ * radices[ℓ] = poleWeight radices (ℓ + 1)`;
    (3) **Terminal Invariance:** `poleWeight radices radices.length = listProd radices` (hence any
        two ordered multi-radix factorizations `radices₁, radices₂` with `listProd radices₁ = V`
        and `listProd radices₂ = V` share identical terminal pole weight `V`);
    (4) **Positivity & Strict Step Growth:** `(∀ d ∈ radices, 1 ≤ d) → ∀ ℓ, 1 ≤ poleWeight radices ℓ`,
        and `(∀ d ∈ radices, 2 ≤ d) → ∀ (ℓ : Nat) (hℓ : ℓ < radices.length), poleWeight radices ℓ < poleWeight radices (ℓ + 1)`. -/
theorem pole_weight_multiradix_terminal_invariance (radices : List Nat) :
    poleWeight radices 0 = 1 ∧
    (∀ (ℓ : Nat) (_hℓ : ℓ < radices.length),
      poleWeight radices ℓ * radices[ℓ] = poleWeight radices (ℓ + 1)) ∧
    poleWeight radices radices.length = listProd radices ∧
    (∀ (radices₂ : List Nat) (V : Nat),
      listProd radices = V → listProd radices₂ = V →
      poleWeight radices radices.length = V ∧ poleWeight radices₂ radices₂.length = V) ∧
    ((∀ d ∈ radices, 1 ≤ d) → ∀ ℓ : Nat, 1 ≤ poleWeight radices ℓ) ∧
    ((∀ d ∈ radices, 2 ≤ d) →
      ∀ (ℓ : Nat) (_hℓ : ℓ < radices.length),
        poleWeight radices ℓ < poleWeight radices (ℓ + 1)) := by
  have hstep :
      ∀ (ℓ : Nat) (hℓ : ℓ < radices.length),
        poleWeight radices ℓ * radices[ℓ] = poleWeight radices (ℓ + 1) := by
    intro ℓ hℓ
    unfold poleWeight
    rw [take_succ_eq_take_append_getElem radices ℓ hℓ, listProd_append]
    simp [listProd]
  have hterm : poleWeight radices radices.length = listProd radices := by
    unfold poleWeight
    rw [List.take_length]
  have hterm_any : ∀ rs : List Nat, poleWeight rs rs.length = listProd rs := by
    intro rs; unfold poleWeight; rw [List.take_length]
  refine ⟨rfl, hstep, hterm, ?_, ?_, ?_⟩
  · intro radices₂ V h1 h2
    rw [hterm, hterm_any radices₂, h1, h2]
    exact ⟨rfl, rfl⟩
  · intro hall ℓ
    unfold poleWeight
    apply listProd_pos_of_all_ge_one
    intro d hd
    exact hall d (List.mem_of_mem_take hd)
  · intro hall2 ℓ hℓ
    rw [← hstep ℓ hℓ]
    have hw_pos : 1 ≤ poleWeight radices ℓ := by
      unfold poleWeight
      apply listProd_pos_of_all_ge_one
      intro d hd
      have h2 := hall2 d (List.mem_of_mem_take hd)
      omega
    have hd2 : 2 ≤ radices[ℓ] := hall2 radices[ℓ] (List.getElem_mem hℓ)
    have hm : poleWeight radices ℓ * 2 ≤ poleWeight radices ℓ * radices[ℓ] :=
      Nat.mul_le_mul_left _ hd2
    omega

/-- Self-contained Pascal binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_pos_of_le : ∀ {n k : Nat}, k ≤ n → 1 ≤ choose n k
  | _, 0, _ => by simp [choose]
  | 0, _ + 1, h => by omega
  | n + 1, k + 1, h => by
    simp only [choose]
    have ih := choose_pos_of_le (n := n) (k := k) (by omega)
    omega

theorem choose_strict_mono_upper {D : Nat} (hD : 1 ≤ D) :
    ∀ {n₁ n₂ : Nat}, D - 1 ≤ n₁ → n₁ < n₂ → choose n₁ D < choose n₂ D := by
  intro n₁ n₂ hn1 hlt
  have ⟨δ, hδ⟩ : ∃ δ : Nat, n₂ = n₁ + (δ + 1) := ⟨n₂ - n₁ - 1, by omega⟩
  subst hδ
  induction δ with
  | zero =>
    have hD_split : D = (D - 1) + 1 := by omega
    conv => lhs; rw [hD_split]
    conv => rhs; rw [Nat.add_one, hD_split]
    simp only [choose]
    have hpos : 1 ≤ choose n₁ (D - 1) := choose_pos_of_le hn1
    omega
  | succ δ ih =>
    have hprev : choose n₁ D < choose (n₁ + (δ + 1)) D := ih (by omega)
    have hD_split : D = (D - 1) + 1 := by omega
    have hstep : choose (n₁ + (δ + 1)) D < choose (n₁ + (δ + 1) + 1) D := by
      conv => lhs; rw [hD_split]
      conv => rhs; rw [hD_split]
      simp only [choose]
      have hpos : 1 ≤ choose (n₁ + (δ + 1)) (D - 1) := choose_pos_of_le (by omega)
      omega
    have hassoc : n₁ + (δ + 1 + 1) = n₁ + (δ + 1) + 1 := by omega
    rw [hassoc]
    omega

/-- **Theorem 20 (`unweighted_grevlex_multiradix_macaulay_inflation`):**
    Strict Macaulay column inflation under finer multi-radix tower factorizations at unweighted
    degree `D ≥ 1` and arity `m ≥ 1`:
    (1) Whenever `1 ≤ m`, `1 ≤ D`, and `L₁ < L₂` (e.g. `Radix_(8)` `L₁ = 1` vs `Radix_(2,2,2)` `L₂ = 3`,
        or `Radix_(4,4)` `L₁ = 2` vs `Radix_(2,2,2,2)` `L₂ = 4`),
        `choose (m * L₁ + D) D < choose (m * L₂ + D) D`, and for every shared intermediate-variable
        count `n_free : Nat`, `choose (m * L₁ + n_free + D) D < choose (m * L₂ + n_free + D) D`;
    (2) Concrete `|V| = 8` (`m = 3, D = 6`) and `|V| = 16` (`m = 4, D = 7`) Macaulay ladders:
        `choose (3 * 1 + 6) 6 = 84 < choose (3 * 2 + 6) 6 = 924 < choose (3 * 3 + 6) 6 = 5005` and
        `choose (4 * 2 + 7) 7 = 6435 < choose (4 * 3 + 7) 7 = 50388 < choose (4 * 4 + 7) 7 = 245157`. -/
theorem unweighted_grevlex_multiradix_macaulay_inflation :
    (∀ (m D L₁ L₂ n_free : Nat),
      1 ≤ m → 1 ≤ D → L₁ < L₂ →
      choose (m * L₁ + D) D < choose (m * L₂ + D) D ∧
      choose (m * L₁ + n_free + D) D < choose (m * L₂ + n_free + D) D) ∧
    (choose (3 * 1 + 6) 6 = 84 ∧
     choose (3 * 2 + 6) 6 = 924 ∧
     choose (3 * 3 + 6) 6 = 5005 ∧
     choose (4 * 2 + 7) 7 = 6435 ∧
     choose (4 * 3 + 7) 7 = 50388 ∧
     choose (4 * 4 + 7) 7 = 245157) := by
  refine ⟨?_, by decide⟩
  intro m D L₁ L₂ n_free hm1 hD1 hL
  have hm_lt : m * L₁ < m * L₂ := by
    have ⟨δ, hδ⟩ : ∃ δ : Nat, L₂ = L₁ + (δ + 1) := ⟨L₂ - L₁ - 1, by omega⟩
    subst hδ
    have hexp : m * (L₁ + (δ + 1)) = m * L₁ + m * (δ + 1) := by grind only
    have hm_pos : 1 ≤ m * (δ + 1) := by
      have h1 : 1 * 1 ≤ m * (δ + 1) := Nat.mul_le_mul hm1 (by omega)
      omega
    omega
  refine ⟨choose_strict_mono_upper hD1 (by omega) (by omega),
          choose_strict_mono_upper hD1 (by omega) (by omega)⟩

/-- **Theorem 21 (`intermediate_p256_fiber_14_quotient_bridge`, `[]` Zero Axioms):**
    Kernel-decided NIST P-256 (`secp256r1`) multi-radix fiber-`14` and fiber-`28` divisibility and
    Artinian symmetric quotient dimension bridge (`m = 5, 6`):
    (1) `14 ∣ (p256 + 1)` and `28 ∣ (p256 + 1)` (with ordinary non-special curve check `Δ ≢ 0, j ≢ 0, 1728`);
    (2) At `m = 6`: `choose 8 6 = 28 < choose 14 6 = 3003 < choose 16 6 = 8008`, with exact integer
        ratio **`3 * choose 16 6 = 8 * choose 14 6`** (`8008 / 3003 = 8 / 3` exactly, saving `2.667×`
        symmetric quotient dimension relative to `|V_4| = 16` while enlarging `|V| = 8 -> 14`);
    (3) At `m = 5` & `|V| = 28, m = 3`: `choose 8 5 = 56 < choose 14 5 = 2002 < choose 28 3 = 3276 < choose 16 5 = 4368`,
        with exact integer ratio **`11 * choose 16 5 = 24 * choose 14 5`** (`4368 / 2002 = 24 / 11`). -/
theorem intermediate_p256_fiber_14_quotient_bridge :
    ((p256 + 1) % 14 = 0 ∧
     (p256 + 1) % 28 = 0 ∧
     (4 * ((-3 : Int) ^ 3) + 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (p256 : Int) ≠ 0 ∧
     (1728 * 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0) ∧
    (choose 8 6 = 28 ∧
     choose 14 6 = 3003 ∧
     choose 16 6 = 8008 ∧
     choose 8 6 < choose 14 6 ∧
     choose 14 6 < choose 16 6 ∧
     3 * choose 16 6 = 8 * choose 14 6) ∧
    (choose 8 5 = 56 ∧
     choose 14 5 = 2002 ∧
     choose 28 3 = 3276 ∧
     choose 16 5 = 4368 ∧
     choose 8 5 < choose 14 5 ∧
     choose 14 5 < choose 28 3 ∧
     choose 28 3 < choose 16 5 ∧
     11 * choose 16 5 = 24 * choose 14 5) := by
  decide

/-! ## Section 3. Even-Paired Fiber Parity Divisor Laws (`s_1 ∣ r_1` and `(s_3 - s_1 s_2) ∣ q_1`) -/

section EvenFiberParity

/-- Evaluates an even univariate polynomial `E(Z) = ∑_{j=0}^m c_j Z^{2 j}` represented by its
    `Z^2`-coefficients `evenCoeffs = [c_0, c_1, ..., c_m]`. -/
def evalEvenPoly {R : Type u} [Lean.Grind.CommRing R] (evenCoeffs : List R) (Z : R) : R :=
  eval evenCoeffs (Z ^ 2)

/-- Constructive quotient-remainder of `evalEvenPoly evenCoeffs Z` modulo `Z^2 - s_1 Z + s_2`,
    returning `(Q_2, r1_tilde, r0)` such that
    `evalEvenPoly evenCoeffs Z = Q_2 * (Z^2 - s_1 Z + s_2) + (s_1 * r1_tilde) * Z + r0`. -/
def evenModQuadDiv {R : Type u} [Lean.Grind.CommRing R] (s1 s2 Z : R) :
    List R → R × R × R
  | [] => (0, 0, 0)
  | c :: cs =>
      let (q_hi, u, v) := evenModQuadDiv s1 s2 Z cs
      let q_step := (s1 * u) * Z + (s1 ^ 2 * u + v)
      (Z ^ 2 * q_hi + q_step,
       u * (s1 ^ 2 - s2) + v,
       c - s2 * (s1 ^ 2 * u + v))

/-- Constructive quotient-remainder of `evalEvenPoly evenCoeffs Z` modulo
    `Z^3 - s_1 Z^2 + s_2 Z - s_3`, returning `(Q_3, q2, q1_tilde, q0)` such that
    `evalEvenPoly evenCoeffs Z = Q_3 * (Z^3 - s_1 Z^2 + s_2 Z - s_3) + q2 * Z^2 + ((s3 - s1 * s2) * q1_tilde) * Z + q0`! -/
def evenModCubicDiv {R : Type u} [Lean.Grind.CommRing R] (s1 s2 s3 Z : R) :
    List R → R × R × R × R
  | [] => (0, 0, 0, 0)
  | c :: cs =>
      let (q_hi, q2, q1_t, q0) := evenModCubicDiv s1 s2 s3 Z cs
      let Δ3 := s3 - s1 * s2
      let q_step := q2 * Z + q2 * s1 + Δ3 * q1_t
      (Z ^ 2 * q_hi + q_step,
       q2 * (s1 ^ 2 - s2) + s1 * Δ3 * q1_t + q0,
       q2 - s2 * q1_t,
       c + q2 * s1 * s3 + s3 * Δ3 * q1_t)

theorem evenModQuadDiv_spec {R : Type u} [Lean.Grind.CommRing R] (s1 s2 Z : R) :
    ∀ evenCoeffs : List R,
      let (Q2, r1_tilde, r0) := evenModQuadDiv s1 s2 Z evenCoeffs
      evalEvenPoly evenCoeffs Z =
        Q2 * (Z ^ 2 - s1 * Z + s2) + (s1 * r1_tilde) * Z + r0
  | [] => by simp [evenModQuadDiv, evalEvenPoly, eval]; grind only
  | c :: cs => by
    have ih := evenModQuadDiv_spec s1 s2 Z cs
    rcases heq : evenModQuadDiv s1 s2 Z cs with ⟨q_hi, u, v⟩
    rw [heq] at ih
    dsimp only at ih
    simp only [evenModQuadDiv, heq, evalEvenPoly, eval]
    unfold evalEvenPoly at ih
    rw [ih]
    grind only

theorem evenModCubicDiv_spec {R : Type u} [Lean.Grind.CommRing R] (s1 s2 s3 Z : R) :
    ∀ evenCoeffs : List R,
      let (Q3, q2, q1_tilde, q0) := evenModCubicDiv s1 s2 s3 Z evenCoeffs
      evalEvenPoly evenCoeffs Z =
        Q3 * (Z ^ 3 - s1 * Z ^ 2 + s2 * Z - s3) +
          q2 * Z ^ 2 + ((s3 - s1 * s2) * q1_tilde) * Z + q0
  | [] => by simp [evenModCubicDiv, evalEvenPoly, eval]; grind only
  | c :: cs => by
    have ih := evenModCubicDiv_spec s1 s2 s3 Z cs
    rcases heq : evenModCubicDiv s1 s2 s3 Z cs with ⟨q_hi, q2, q1_t, q0⟩
    rw [heq] at ih
    dsimp only at ih
    simp only [evenModCubicDiv, heq, evalEvenPoly, eval]
    unfold evalEvenPoly at ih
    rw [ih]
    grind only

end EvenFiberParity

/-- **Theorem 22 (`even_paired_fiber_parity_vanishing`, Certifying `R3_1`/`R4_1` `sylvester_resultant.rs`):**
    (1) **Elementary Symmetric Opposite-Pair Identities (`CommRing R`):**
        - For opposite pairs `(a, -a)`, `a + (-a) = 0`;
        - For any triple `(a, b, c)` with `s_1 = a + b + c`, `s_2 = a b + a c + b c`, `s_3 = a b c`,
          `(a + b) * (a + c) * (b + c) = s_1 * s_2 - s_3` and
          `s_3 - s_1 * s_2 = - ((a + b) * (a + c) * (b + c))`;
    (2) **Exact Opposite-Pair Vanishing Criterion (`IntegralDomain R`):**
        `(a * b * c) - (a + b + c) * (a * b + a * c + b * c) = 0 ↔ (a + b = 0 ∨ a + c = 0 ∨ b + c = 0)`;
    (3) **Universal Even-Polynomial Parity Divisor Laws (`CommRing R`):**
        For EVERY even polynomial `E(Z) = evalEvenPoly evenCoeffs Z = ∑_j c_j Z^{2 j}`:
        - `E(-Z) = E(Z)`;
        - Modulo `Z^2 - s_1 Z + s_2`, `s_1` divides the linear remainder coefficient `r_1(s_1, s_2)`
          identically (`E(Z) = Q_2 * (Z^2 - s_1 Z + s_2) + (s_1 * r1_tilde) * Z + r_0`);
        - Modulo `Z^3 - s_1 Z^2 + s_2 Z - s_3`, `(s_3 - s_1 * s_2)` divides the linear remainder
          coefficient `q_1(s_1, s_2, s_3)` identically
          (`E(Z) = Q_3 * (Z^3 - s_1 Z^2 + s_2 Z - s_3) + q_2 * Z^2 + ((s_3 - s_1 * s_2) * q1_tilde) * Z + q_0`)! -/
theorem even_paired_fiber_parity_vanishing :
    (∀ {R : Type u} [Lean.Grind.CommRing R] (a b c : R),
      a + (-a) = 0 ∧
      (let s1 := a + b + c
       let s2 := a * b + a * c + b * c
       let s3 := a * b * c
       (a + b) * (a + c) * (b + c) = s1 * s2 - s3 ∧
       s3 - s1 * s2 = - ((a + b) * (a + c) * (b + c)))) ∧
    (∀ {R : Type u} [IntegralDomain R] (a b c : R),
      let s1 := a + b + c
      let s2 := a * b + a * c + b * c
      let s3 := a * b * c
      s3 - s1 * s2 = 0 ↔ (a + b = 0 ∨ a + c = 0 ∨ b + c = 0)) ∧
    (∀ {R : Type u} [Lean.Grind.CommRing R] (evenCoeffs : List R) (s1 s2 s3 Z : R),
      evalEvenPoly evenCoeffs (-Z) = evalEvenPoly evenCoeffs Z ∧
      (let (Q2, r1_tilde, r0) := evenModQuadDiv s1 s2 Z evenCoeffs
       evalEvenPoly evenCoeffs Z =
         Q2 * (Z ^ 2 - s1 * Z + s2) + (s1 * r1_tilde) * Z + r0) ∧
      (let (Q3, q2, q1_tilde, q0) := evenModCubicDiv s1 s2 s3 Z evenCoeffs
       evalEvenPoly evenCoeffs Z =
         Q3 * (Z ^ 3 - s1 * Z ^ 2 + s2 * Z - s3) +
           q2 * Z ^ 2 + ((s3 - s1 * s2) * q1_tilde) * Z + q0)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro R _ a b c
    exact ⟨by grind only, by grind only, by grind only⟩
  · intro R _ a b c
    dsimp only
    have hid : a * b * c - (a + b + c) * (a * b + a * c + b * c) =
        - (((a + b) * (a + c)) * (b + c)) := by grind only
    rw [hid]
    constructor
    · intro h0
      have hprod : ((a + b) * (a + c)) * (b + c) = 0 := by grind only
      rcases IntegralDomain.mul_eq_zero_iff hprod with habc | hbc
      · rcases IntegralDomain.mul_eq_zero_iff habc with hab | hac
        · exact Or.inl hab
        · exact Or.inr (Or.inl hac)
      · exact Or.inr (Or.inr hbc)
    · rintro (hab | hac | hbc) <;> grind only
  · intro R _ evenCoeffs s1 s2 s3 Z
    have heven : evalEvenPoly evenCoeffs (-Z) = evalEvenPoly evenCoeffs Z := by
      unfold evalEvenPoly
      have hsq : (-Z) ^ 2 = Z ^ 2 := by grind only
      rw [hsq]
    exact ⟨heven, evenModQuadDiv_spec s1 s2 Z evenCoeffs,
           evenModCubicDiv_spec s1 s2 s3 Z evenCoeffs⟩

/-! ## Section 4. Newton Reciprocal Iteration & Reversal Quotient-Remainder Correctness -/

/-- Predicate `Z^k ∣ P(Z)` on `UniPoly R`: all coefficients of degree `< k` vanish. -/
def divisibleByPowZ {R : Type u} [Lean.Grind.CommRing R] (k : Nat) (P : UniPoly R) : Prop :=
  ∀ i : Nat, i < k → coeff P i = 0

/-- Untruncated Newton reciprocal step `g' = g * (2 - f * g)` in `UniPoly R`. -/
def newtonRecipStep {R : Type u} [Lean.Grind.CommRing R] (f g : UniPoly R) : UniPoly R :=
  mulPoly g (subPoly [2] (mulPoly f g))

/-- Truncated (`mod Z^{2k}`) Newton reciprocal step `takePadZero (g * (2 - f * g)) (2 * k)`. -/
def newtonRecipStepTrunc {R : Type u} [Lean.Grind.CommRing R]
    (k : Nat) (f g : UniPoly R) : UniPoly R :=
  takePadZero (newtonRecipStep f g) (2 * k)

/-- Iterated `t`-step truncated Newton reciprocal starting from `g_0 = [1]` (`coeff f 0 = 1`),
    achieving precision `mod Z^{2^t}`. -/
def newtonRecipIter {R : Type u} [Lean.Grind.CommRing R] (f : UniPoly R) : Nat → UniPoly R
  | 0 => [1]
  | t + 1 => newtonRecipStepTrunc (2 ^ t) f (newtonRecipIter f t)

/-- Degree-`N` polynomial reversal `rev_N(P)(Z) = ∑_{j=0}^N (coeff P (N - j)) * Z^j`. -/
def revPoly {R : Type u} [Lean.Grind.CommRing R] (N : Nat) (P : UniPoly R) : UniPoly R :=
  (List.range (N + 1)).map (fun j => coeff P (N - j))

section NewtonAndReversalLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem coeff_takePadZero :
    ∀ (P : UniPoly R) (B i : Nat),
      coeff (takePadZero P B) i = if i < B then coeff P i else 0
  | _, 0, _ => by simp [takePadZero, coeff]
  | [], _ + 1, 0 => by simp [takePadZero, coeff]
  | _ :: _, _ + 1, 0 => by simp [takePadZero, coeff]
  | [], k + 1, i + 1 => by
    simp only [takePadZero, coeff, coeff_takePadZero [] k i]
    by_cases hlt : i < k
    · have hlt1 : i + 1 < k + 1 := by omega
      simp [hlt, hlt1]
    · have hlt1 : ¬ (i + 1 < k + 1) := by omega
      simp [hlt, hlt1]
  | _ :: cs, k + 1, i + 1 => by
    simp only [takePadZero, coeff, coeff_takePadZero cs k i]
    by_cases hlt : i < k
    · have hlt1 : i + 1 < k + 1 := by omega
      simp [hlt, hlt1]
    · have hlt1 : ¬ (i + 1 < k + 1) := by omega
      simp [hlt, hlt1]

theorem coeff_mulPoly_congr_below {p1 p2 q1 q2 : UniPoly R} {K : Nat}
    (hp : ∀ j < K, coeff p1 j = coeff p2 j)
    (hq : ∀ j < K, coeff q1 j = coeff q2 j) :
    ∀ i < K, coeff (mulPoly p1 q1) i = coeff (mulPoly p2 q2) i := by
  intro i hi
  rw [coeff_mulPoly_eq_cauchy, coeff_mulPoly_eq_cauchy]
  unfold cauchyCoeff
  apply congrArg sumList
  apply map_eq_of_mem_eq
  intro j hj
  have hj_le : j ≤ i := by have := List.mem_range.mp hj; omega
  rw [hp j (by omega), hq (i - j) (by omega)]

theorem divisibleByPowZ_mul {E1 E2 : UniPoly R} {k1 k2 : Nat}
    (h1 : divisibleByPowZ k1 E1) (h2 : divisibleByPowZ k2 E2) :
    divisibleByPowZ (k1 + k2) (mulPoly E1 E2) := by
  intro i hi
  rw [coeff_mulPoly_eq_cauchy]
  unfold cauchyCoeff
  apply sumList_map_zero
  intro j hj_mem
  have hj_le : j ≤ i := by have := List.mem_range.mp hj_mem; omega
  by_cases hj : j < k1
  · rw [h1 j hj]; grind only
  · rw [h2 (i - j) (by omega)]; grind only

theorem coeff_mul_const_left (c : R) (p : UniPoly R) (i : Nat) :
    coeff (mulPoly [c] p) i = c * coeff p i := by
  simp only [mulPoly, coeff_addPoly, coeff_smulPoly]
  cases i with
  | zero => simp [coeff]; grind only
  | succ j => simp [coeff]; grind only

theorem coeff_mul_one_left (p : UniPoly R) (i : Nat) :
    coeff (mulPoly [1] p) i = coeff p i := by
  rw [coeff_mul_const_left 1 p i]
  grind only

theorem polyEq_mul_comm (p q : UniPoly R) :
    PolyEq (mulPoly p q) (mulPoly q p) := by
  intro n
  rw [coeff_mulPoly_eq_cauchy, coeff_mulPoly_eq_cauchy]
  unfold cauchyCoeff
  have hrev_sum :
      ∀ (N : Nat) (F : Nat → R),
        sumList ((List.range (N + 1)).map F) =
        sumList ((List.range (N + 1)).map (fun j => F (N - j))) := by
    intro N
    induction N with
    | zero => intro F; have hr : List.range 1 = [0] := rfl; simp [hr, sumList]
    | succ M ih =>
      intro F
      conv => lhs; rw [List.range_succ, List.map_append, sumList_append]
      conv => rhs; rw [range_succ_eq_zero_cons_map (M + 1)]
      simp only [List.map, sumList, Nat.sub_zero, List.map_map]
      have htail :
          (List.range (M + 1)).map ((fun j => F (M + 1 - j)) ∘ (· + 1)) =
          (List.range (M + 1)).map (fun j => F (M - j)) := by
        apply map_eq_of_mem_eq
        intro j _
        dsimp [Function.comp]
        have hs : M + 1 - (j + 1) = M - j := by omega
        rw [hs]
      rw [htail, ← ih F]
      grind only
  rw [hrev_sum n (fun j => coeff p j * coeff q (n - j))]
  apply congrArg sumList
  apply map_eq_of_mem_eq
  intro j hj
  have hj_le : j ≤ n := by have := List.mem_range.mp hj; omega
  have hsub : n - (n - j) = j := by omega
  rw [hsub]
  grind only

theorem polyEq_mul_assoc_add_distr :
    (∀ (a b c : UniPoly R), PolyEq (mulPoly a (addPoly b c)) (addPoly (mulPoly a b) (mulPoly a c))) ∧
    (∀ (a b c : UniPoly R), PolyEq (mulPoly a (subPoly b c)) (subPoly (mulPoly a b) (mulPoly a c))) ∧
    (∀ (a b c : UniPoly R), PolyEq (mulPoly (mulPoly a b) c) (mulPoly a (mulPoly b c))) := by
  have hadd_r :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly a (addPoly b c)) (addPoly (mulPoly a b) (mulPoly a c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, addPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly, coeff_addPoly]
      cases i with
      | zero =>
        simp [coeff_smulPoly, coeff_addPoly, coeff]
        grind only
      | succ j =>
        simp only [coeff_smulPoly, coeff_addPoly, coeff, ih j]
        grind only
  have hsub_r :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly a (subPoly b c)) (subPoly (mulPoly a b) (mulPoly a c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, subPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly, coeff_addPoly, coeff_subPoly]
      cases i with
      | zero =>
        simp [coeff_smulPoly, coeff_subPoly, coeff]
        grind only
      | succ j =>
        simp only [coeff_smulPoly, coeff_subPoly, coeff, ih j]
        grind only
  have hadd_l :
      ∀ (a b c : UniPoly R) (i : Nat),
        coeff (mulPoly (addPoly a b) c) i = coeff (addPoly (mulPoly a c) (mulPoly b c)) i := by
    intro a b c i
    rw [polyEq_mul_comm (addPoly a b) c i, hadd_r c a b i, coeff_addPoly, coeff_addPoly,
        polyEq_mul_comm c a i, polyEq_mul_comm c b i]
  have hsmul_l :
      ∀ (s : R) (a b : UniPoly R) (i : Nat),
        coeff (mulPoly (smulPoly s a) b) i = s * coeff (mulPoly a b) i := by
    intro s a b
    induction a with
    | nil => intro i; simp [smulPoly, mulPoly, coeff]; grind only
    | cons x xs ih =>
      intro i
      change coeff (addPoly (smulPoly (s * x) b) (0 :: mulPoly (smulPoly s xs) b)) i =
        s * coeff (addPoly (smulPoly x b) (0 :: mulPoly xs b)) i
      rw [coeff_addPoly, coeff_addPoly, coeff_smulPoly, coeff_smulPoly]
      cases i with
      | zero => simp [coeff]; grind only
      | succ j =>
        simp only [coeff, ih j]
        grind only
  have hassoc :
      ∀ (a b c : UniPoly R), PolyEq (mulPoly (mulPoly a b) c) (mulPoly a (mulPoly b c)) := by
    intro a b c
    induction a with
    | nil => intro i; simp [mulPoly, coeff]
    | cons x xs ih =>
      intro i
      simp only [mulPoly]
      rw [hadd_l (smulPoly x b) (0 :: mulPoly xs b) c i, coeff_addPoly, coeff_addPoly,
          hsmul_l x b c i, ← coeff_smulPoly x (mulPoly b c) i]
      simp only [mulPoly]
      cases i with
      | zero => simp [coeff_addPoly, coeff_smulPoly, coeff]; grind only
      | succ j =>
        simp only [coeff_addPoly, coeff_smulPoly, coeff, ih j]
        grind only
  exact ⟨hadd_r, hsub_r, hassoc⟩

theorem newton_recip_polyEq_sq (f g : UniPoly R) :
    let E := subPoly [1] (mulPoly f g)
    PolyEq (subPoly [1] (mulPoly f (newtonRecipStep f g))) (mulPoly E E) := by
  dsimp only
  intro i
  rcases polyEq_mul_assoc_add_distr (R := R) with ⟨_, hsub_r, hassoc⟩
  unfold newtonRecipStep
  have hfg : coeff (mulPoly f (mulPoly g (subPoly [2] (mulPoly f g)))) i =
      coeff (mulPoly (mulPoly f g) (subPoly [2] (mulPoly f g))) i :=
    (hassoc f g (subPoly [2] (mulPoly f g)) i).symm
  let P := mulPoly f g
  change coeff (subPoly [1] (mulPoly f (mulPoly g (subPoly [2] P)))) i =
    coeff (mulPoly (subPoly [1] P) (subPoly [1] P)) i
  rw [coeff_subPoly, hfg, hsub_r P [2] P i, coeff_subPoly,
      polyEq_mul_comm P [2] i, coeff_mul_const_left 2 P i]
  rw [hsub_r (subPoly [1] P) [1] P i, coeff_subPoly,
      polyEq_mul_comm (subPoly [1] P) [1] i, coeff_mul_const_left 1 (subPoly [1] P) i,
      coeff_subPoly,
      polyEq_mul_comm (subPoly [1] P) P i, hsub_r P [1] P i, coeff_subPoly,
      polyEq_mul_comm P [1] i, coeff_mul_const_left 1 P i]
  grind only

theorem newton_recip_trunc_step_divisible {f g : UniPoly R} {k : Nat}
    (hk : divisibleByPowZ k (subPoly [1] (mulPoly f g))) :
    divisibleByPowZ (2 * k) (subPoly [1] (mulPoly f (newtonRecipStep f g))) ∧
    divisibleByPowZ (2 * k) (subPoly [1] (mulPoly f (newtonRecipStepTrunc k f g))) := by
  let E := subPoly [1] (mulPoly f g)
  have hE2 : divisibleByPowZ (k + k) (mulPoly E E) := divisibleByPowZ_mul hk hk
  have h2k : 2 * k = k + k := by omega
  have huntrunc : divisibleByPowZ (2 * k) (subPoly [1] (mulPoly f (newtonRecipStep f g))) := by
    intro i hi
    rw [newton_recip_polyEq_sq f g i]
    exact hE2 i (by omega)
  refine ⟨huntrunc, ?_⟩
  intro i hi
  have hcong :
      coeff (mulPoly f (newtonRecipStepTrunc k f g)) i =
      coeff (mulPoly f (newtonRecipStep f g)) i := by
    apply coeff_mulPoly_congr_below (K := 2 * k) (fun _ _ => rfl) ?_ i hi
    intro j hj
    unfold newtonRecipStepTrunc
    rw [coeff_takePadZero]
    simp [hj]
  rw [coeff_subPoly, hcong, ← coeff_subPoly]
  exact huntrunc i hi

theorem newtonRecipIter_spec (f : UniPoly R) (hf0 : coeff f 0 = 1) :
    ∀ t : Nat, divisibleByPowZ (2 ^ t) (subPoly [1] (mulPoly f (newtonRecipIter f t)))
  | 0 => by
    intro i hi
    have hi0 : i = 0 := by omega
    subst hi0
    simp only [newtonRecipIter]
    rw [coeff_subPoly, polyEq_mul_comm f [1] 0, coeff_mul_const_left 1 f 0, hf0]
    simp [coeff]
    grind only
  | t + 1 => by
    have ih := newtonRecipIter_spec f hf0 t
    have hstep := (newton_recip_trunc_step_divisible ih).2
    have hpow : 2 * (2 ^ t) = 2 ^ (t + 1) := by rw [Nat.pow_succ]; omega
    rw [hpow] at hstep
    simpa [newtonRecipIter] using hstep

/-! ### Reversal Polynomial Algebra Lemmas -/

theorem revPoly_length (N : Nat) (P : UniPoly R) :
    (revPoly N P).length = N + 1 := by
  simp [revPoly]

theorem coeff_getElem_of_lt :
    ∀ (xs : List R) (i : Nat) (hi : i < xs.length), coeff xs i = xs[i]'hi
  | [], _, hi => by simp at hi
  | _ :: _, 0, _ => rfl
  | _ :: cs, i + 1, hi => by
    simp only [coeff, List.getElem_cons_succ]
    exact coeff_getElem_of_lt cs i (by simp at hi; omega)

theorem getElem_range :
    ∀ (m j : Nat) (hj : j < (List.range m).length), (List.range m)[j]'hj = j
  | 0, _, hj => by simp at hj
  | m + 1, j, hj => by
    have hj_lt : j < m + 1 := by simp at hj; exact hj
    by_cases hjm : j < m
    · have hl : j < (List.range m).length := by simp; exact hjm
      have happ : (List.range (m + 1))[j]'hj = (List.range m)[j]'hl := by
        simp only [List.range_succ]
        rw [List.getElem_append_left hl]
      rw [happ]
      exact getElem_range m j hl
    · have hjeq : j = m := by omega
      subst hjeq
      have hlen : (List.range j).length = j := List.length_range
      simp only [List.range_succ]
      rw [List.getElem_append_right (by omega)]
      simp [hlen]

theorem coeff_revPoly (N : Nat) (P : UniPoly R) (j : Nat) :
    coeff (revPoly N P) j = if j ≤ N then coeff P (N - j) else 0 := by
  by_cases hle : j ≤ N
  · have hlt : j < (revPoly N P).length := by rw [revPoly_length]; omega
    rw [coeff_getElem_of_lt (revPoly N P) j hlt]
    simp only [revPoly, List.getElem_map]
    have hr_lt : j < (List.range (N + 1)).length := by simp; omega
    rw [getElem_range (N + 1) j hr_lt]
    simp [hle]
  · have hlen_le : (revPoly N P).length ≤ j := by rw [revPoly_length]; omega
    rw [coeff_eq_zero_of_length_le (revPoly N P) j hlen_le]
    simp [hle]

theorem revPoly_mul_polyEq :
    ∀ (dA dB : Nat) (A B : UniPoly R),
      (∀ i : Nat, dA < i → coeff A i = 0) →
      (∀ i : Nat, dB < i → coeff B i = 0) →
      PolyEq (mulPoly (revPoly dA A) (revPoly dB B)) (revPoly (dA + dB) (mulPoly A B))
  | 0, dB, A, B, hA, hB => by
    intro k
    have hmulA : ∀ m : Nat, coeff (mulPoly A B) m = coeff A 0 * coeff B m := by
      intro m
      rw [coeff_mulPoly_eq_cauchy]
      unfold cauchyCoeff
      rw [range_succ_eq_zero_cons_map m]
      simp only [List.map, sumList, Nat.sub_zero, List.map_map]
      have hz : sumList ((List.range m).map ((fun j => coeff A j * coeff B (m - j)) ∘ (· + 1))) = 0 := by
        apply sumList_map_zero
        intro j _
        dsimp [Function.comp]
        rw [hA (j + 1) (by omega)]
        grind only
      rw [hz]
      grind only
    have hrev0 : revPoly 0 A = [coeff A 0] := rfl
    rw [hrev0, coeff_mul_const_left (coeff A 0) (revPoly dB B) k,
        Nat.zero_add, coeff_revPoly, coeff_revPoly]
    by_cases hk : k ≤ dB
    · simp [hk, hmulA (dB - k)]
    · simp [hk]; grind only
  | dA + 1, dB, A, B, hA, hB => by
    let A_tail : UniPoly R := match A with | [] => [] | _ :: as => as
    have hcoeff_tail : ∀ j : Nat, coeff A (j + 1) = coeff A_tail j := by
      intro j
      cases A with
      | nil => simp [A_tail, coeff]
      | cons _ _ => simp [A_tail, coeff]
    have hAtail_cap : ∀ i : Nat, dA < i → coeff A_tail i = 0 := by
      intro i hi
      rw [← hcoeff_tail i]
      exact hA (i + 1) (by omega)
    have ih := revPoly_mul_polyEq dA dB A_tail B hAtail_cap hB
    intro k
    have hA_decomp : PolyEq A (addPoly [coeff A 0] (0 :: A_tail)) := by
      intro j
      cases j with
      | zero => simp [coeff_addPoly, coeff]; grind only
      | succ m =>
        simp only [coeff_addPoly, coeff]
        rw [hcoeff_tail m]
        grind only
    have hmul_decomp :
        coeff (mulPoly A B) =
        coeff (addPoly (mulPoly [coeff A 0] B) (mulPoly (0 :: A_tail) B)) := by
      funext m
      rcases polyEq_mul_assoc_add_distr (R := R) with ⟨hadd_r, _, _⟩
      rw [polyEq_mul_comm A B m,
          coeff_mulPoly_congr_below (K := m + 1) (fun _ _ => rfl) (fun j _ => hA_decomp j) m (by omega),
          hadd_r B [coeff A 0] (0 :: A_tail) m,
          coeff_addPoly, coeff_addPoly,
          polyEq_mul_comm B [coeff A 0] m,
          polyEq_mul_comm B (0 :: A_tail) m]
    have hrev_split :
        PolyEq (revPoly (dA + 1) A)
               (addPoly (revPoly dA A_tail) (monoUniPoly (coeff A 0) (dA + 1))) := by
      intro j
      rw [coeff_addPoly, coeff_revPoly, coeff_revPoly]
      have hmono_coeff :
          ∀ (c : R) (deg idx : Nat),
            coeff (monoUniPoly c deg) idx = if idx = deg then c else 0 := by
        intro c deg
        induction deg with
        | zero =>
          intro idx; cases idx <;> simp [monoUniPoly, coeff]
        | succ dg ih_m =>
          intro idx
          cases idx with
          | zero => simp [monoUniPoly, coeff]
          | succ id0 =>
            simp only [monoUniPoly, coeff, ih_m id0]
            by_cases he : id0 = dg
            · subst he; simp
            · simp [he]
      rw [hmono_coeff (coeff A 0) (dA + 1) j]
      by_cases hj_le : j ≤ dA
      · have hj1 : j ≤ dA + 1 := by omega
        have hj_ne : j ≠ dA + 1 := by omega
        have hsub : dA + 1 - j = (dA - j) + 1 := by omega
        simp [hj_le, hj1, hj_ne, hsub, hcoeff_tail (dA - j)]
        grind only
      · by_cases hjeq : j = dA + 1
        · subst hjeq
          have hnot : ¬ (dA + 1 ≤ dA) := by omega
          simp [hnot]
          grind only
        · have hn1 : ¬ (j ≤ dA + 1) := by omega
          simp [hj_le, hjeq, hn1]
          grind only
    rcases polyEq_mul_assoc_add_distr (R := R) with ⟨hadd_r, _, _⟩
    have hlhs :
        coeff (mulPoly (revPoly (dA + 1) A) (revPoly dB B)) k =
        coeff (mulPoly (revPoly dA A_tail) (revPoly dB B)) k +
          coeff (mulPoly (monoUniPoly (coeff A 0) (dA + 1)) (revPoly dB B)) k := by
      rw [polyEq_mul_comm (revPoly (dA + 1) A) (revPoly dB B) k,
          coeff_mulPoly_congr_below (K := k + 1) (fun _ _ => rfl) (fun j _ => hrev_split j) k (by omega),
          hadd_r (revPoly dB B) (revPoly dA A_tail) (monoUniPoly (coeff A 0) (dA + 1)) k,
          coeff_addPoly,
          polyEq_mul_comm (revPoly dB B) (revPoly dA A_tail) k,
          polyEq_mul_comm (revPoly dB B) (monoUniPoly (coeff A 0) (dA + 1)) k]
    rw [hlhs, ih k]
    have hshift_mul :
        ∀ (c : R) (deg : Nat) (Q : UniPoly R) (idx : Nat),
          coeff (mulPoly (monoUniPoly c deg) Q) idx =
            if deg ≤ idx then c * coeff Q (idx - deg) else 0 := by
      intro c deg
      induction deg with
      | zero =>
        intro Q idx
        simp [monoUniPoly, coeff_mul_const_left]
      | succ dg ih_s =>
        intro Q idx
        simp only [monoUniPoly, mulPoly, smulPoly]
        have hsm0 : ∀ m : Nat, coeff (List.map (fun x => (0 : R) * x) Q) m = 0 := by
          intro m
          change coeff (smulPoly (0 : R) Q) m = 0
          rw [coeff_smulPoly]
          grind only
        rw [coeff_addPoly, hsm0 idx]
        cases idx with
        | zero => simp [coeff]; grind only
        | succ id0 =>
          simp only [coeff, ih_s Q id0]
          by_cases hle : dg ≤ id0
          · have hle1 : dg + 1 ≤ id0 + 1 := by omega
            have hsub : id0 + 1 - (dg + 1) = id0 - dg := by omega
            simp [hle, hle1, hsub]
            grind only
          · have hle1 : ¬ (dg + 1 ≤ id0 + 1) := by omega
            simp [hle, hle1]
            grind only
    rw [hshift_mul (coeff A 0) (dA + 1) (revPoly dB B) k]
    rw [coeff_revPoly (dA + dB) (mulPoly A_tail B) k,
        coeff_revPoly (dA + 1 + dB) (mulPoly A B) k]
    by_cases hk_top : k ≤ dA + 1 + dB
    · simp only [hk_top, ↓reduceIte]
      have hm_eq := congrFun hmul_decomp (dA + 1 + dB - k)
      rw [hm_eq, coeff_addPoly, coeff_mul_const_left]
      have h0_cons :
          ∀ m : Nat, coeff (mulPoly (0 :: A_tail) B) m =
            if m = 0 then 0 else coeff (mulPoly A_tail B) (m - 1) := by
        intro m
        simp only [mulPoly, coeff_addPoly, coeff_smulPoly]
        cases m with
        | zero => simp [coeff]; grind only
        | succ m0 => simp [coeff]; grind only
      rw [h0_cons (dA + 1 + dB - k)]
      by_cases hk1 : k ≤ dA + dB
      · simp only [hk1, ↓reduceIte]
        have hnz : dA + 1 + dB - k ≠ 0 := by omega
        have hsub1 : dA + 1 + dB - k - 1 = dA + dB - k := by omega
        simp only [hnz, ↓reduceIte, hsub1]
        by_cases hge : dA + 1 ≤ k
        · simp only [hge, ↓reduceIte, coeff_revPoly]
          have hsub_le : k - (dA + 1) ≤ dB := by omega
          have hsub2 : dB - (k - (dA + 1)) = dA + 1 + dB - k := by omega
          simp [hsub_le, hsub2]
          grind only
        · simp only [hge, ↓reduceIte]
          have hB0 : coeff B (dA + 1 + dB - k) = 0 := hB _ (by omega)
          rw [hB0]
          grind only
      · have hk_eq : k = dA + 1 + dB := by omega
        subst hk_eq
        simp only [hk1, ↓reduceIte, Nat.sub_self]
        have hge : dA + 1 ≤ dA + 1 + dB := by omega
        have hsub_dB : dA + 1 + dB - (dA + 1) = dB := by omega
        simp [hge, hsub_dB, coeff_revPoly]
        grind only
    · simp only [hk_top, ↓reduceIte]
      have hk1 : ¬ (k ≤ dA + dB) := by omega
      have hge : dA + 1 ≤ k := by omega
      have hgt_dB : ¬ (k - (dA + 1) ≤ dB) := by omega
      simp [hk1, hge, coeff_revPoly, hgt_dB]
      grind only

end NewtonAndReversalLemmas

/-- **Theorem 23 (`newton_reciprocal_step_quadratic_convergence`, Certifying `R4_1` Newton Reciprocal):**
    Over ANY commutative ring `R`:
    (1) **Universal Ring Quadratic-Convergence Identity:** For any elements `f g E : R` with
        `f * g = 1 - E`, setting `g' = g * (2 - f * g)` yields `1 - f * g' = E ^ 2`;
    (2) **`UniPoly R` Error Squaring & Evaluation Identity:** For any `f g : UniPoly R` and
        `E := subPoly [1] (mulPoly f g)`,
        `PolyEq (subPoly [1] (mulPoly f (newtonRecipStep f g))) (mulPoly E E)` and
        `1 - eval f z * eval (newtonRecipStep f g) z = (1 - eval f z * eval g z) ^ 2`;
    (3) **Precision Doubling (`Z^k ∣ E ⟹ Z^{2k} ∣ (1 - f * g')`, Both Untruncated & `mod Z^{2k}` Truncated):**
        If `divisibleByPowZ k (subPoly [1] (mulPoly f g))`, then BOTH `newtonRecipStep f g` AND
        `newtonRecipStepTrunc k f g` (`length = 2 * k`) achieve `divisibleByPowZ (2 * k)`;
    (4) **`2^t`-Precision Multi-Step Guarantee:** Whenever `coeff f 0 = 1`, `newtonRecipIter f t`
        achieves `divisibleByPowZ (2 ^ t) (subPoly [1] (mulPoly f (newtonRecipIter f t)))` for all `t : Nat`! -/
theorem newton_reciprocal_step_quadratic_convergence
    {R : Type u} [Lean.Grind.CommRing R] :
    (∀ (f g E : R), f * g = 1 - E →
      let g' := g * (2 - f * g)
      1 - f * g' = E ^ 2) ∧
    (∀ (f g : UniPoly R) (z : R),
      let E := subPoly [1] (mulPoly f g)
      PolyEq (subPoly [1] (mulPoly f (newtonRecipStep f g))) (mulPoly E E) ∧
      1 - eval f z * eval (newtonRecipStep f g) z = (1 - eval f z * eval g z) ^ 2) ∧
    (∀ (k : Nat) (f g : UniPoly R),
      divisibleByPowZ k (subPoly [1] (mulPoly f g)) →
      divisibleByPowZ (2 * k) (subPoly [1] (mulPoly f (newtonRecipStep f g))) ∧
      divisibleByPowZ (2 * k) (subPoly [1] (mulPoly f (newtonRecipStepTrunc k f g))) ∧
      (newtonRecipStepTrunc k f g).length = 2 * k) ∧
    (∀ (f : UniPoly R) (t : Nat),
      coeff f 0 = 1 →
      divisibleByPowZ (2 ^ t) (subPoly [1] (mulPoly f (newtonRecipIter f t)))) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro f g E hfg
    dsimp only
    grind only
  · intro f g z
    dsimp only
    refine ⟨newton_recip_polyEq_sq f g, ?_⟩
    unfold newtonRecipStep
    rw [eval_mulPoly, eval_subPoly, eval_mulPoly]
    simp [eval]
    grind only
  · intro k f g hk
    rcases newton_recip_trunc_step_divisible hk with ⟨h1, h2⟩
    exact ⟨h1, h2, takePadZero_length _ (2 * k)⟩
  · intro f t hf0
    exact newtonRecipIter_spec f hf0 t

/-- **Theorem 24 (`newton_reciprocal_poly_div_rem_spec`, Certifying `R4_1` Reciprocal Division):**
    Over ANY commutative ring `R`, for any polynomials `F M Q : UniPoly R` and degrees `d ≤ n`
    with `∀ i > n, coeff F i = 0`, `∀ i > d, coeff M i = 0`, and `∀ i > n - d, coeff Q i = 0`:
    (1) **Monic Reversal Unit Property & Reversal Product Law:**
        If `coeff M d = 1` (`M` monic of degree `d`), then `coeff (revPoly d M) 0 = 1` (enabling
        Newton reciprocal iteration from `[1]`), and
        `PolyEq (mulPoly (revPoly (n - d) Q) (revPoly d M)) (revPoly n (mulPoly Q M))`;
    (2) **Reciprocal Remainder Degree `< d` Theorem:**
        If `divisibleByPowZ (n - d + 1) (subPoly (revPoly n F) (mulPoly (revPoly (n - d) Q) (revPoly d M)))`,
        then for `R_rem := subPoly F (mulPoly Q M)` and `R_trunc := takePadZero R_rem d`:
        - `∀ i ≥ d, coeff R_rem i = 0` (every coefficient of `F - Q * M` at degree `≥ d` vanishes!),
        - `R_trunc.length = d` (`R_trunc.length ≤ d`, strict polynomial degree `< d`),
        - `PolyEq R_trunc R_rem`, `PolyEq F (addPoly (mulPoly Q M) R_trunc)`, and
        - `∀ z : R, eval F z = eval Q z * eval M z + eval R_trunc z`;
    (3) **Constructive Newton-Reciprocal Quotient Formula:**
        Given ANY `invRevM : UniPoly R` with
        `divisibleByPowZ (n - d + 1) (subPoly [1] (mulPoly (revPoly d M) invRevM))`, defining
        `Q_rec := revPoly (n - d) (takePadZero (mulPoly (revPoly n F) invRevM) (n - d + 1))`
        automatically satisfies `Q_rec.length = n - d + 1` and
        `divisibleByPowZ (n - d + 1) (subPoly (revPoly n F) (mulPoly (revPoly (n - d) Q_rec) (revPoly d M)))`,
        producing the exact degree-`< d` remainder `R_trunc := takePadZero (subPoly F (mulPoly Q_rec M)) d`! -/
theorem newton_reciprocal_poly_div_rem_spec
    {R : Type u} [Lean.Grind.CommRing R] :
    (∀ (n d : Nat) (M Q : UniPoly R),
      d ≤ n →
      (∀ i : Nat, d < i → coeff M i = 0) →
      (∀ i : Nat, n - d < i → coeff Q i = 0) →
      (coeff M d = 1 → coeff (revPoly d M) 0 = 1) ∧
      PolyEq (mulPoly (revPoly (n - d) Q) (revPoly d M)) (revPoly n (mulPoly Q M))) ∧
    (∀ (n d : Nat) (F M Q : UniPoly R),
      d ≤ n →
      (∀ i : Nat, n < i → coeff F i = 0) →
      (∀ i : Nat, d < i → coeff M i = 0) →
      (∀ i : Nat, n - d < i → coeff Q i = 0) →
      divisibleByPowZ (n - d + 1)
        (subPoly (revPoly n F) (mulPoly (revPoly (n - d) Q) (revPoly d M))) →
      let R_rem := subPoly F (mulPoly Q M)
      let R_trunc := takePadZero R_rem d
      (∀ i : Nat, d ≤ i → coeff R_rem i = 0) ∧
      R_trunc.length = d ∧
      R_trunc.length ≤ d ∧
      PolyEq R_trunc R_rem ∧
      PolyEq F (addPoly (mulPoly Q M) R_trunc) ∧
      (∀ z : R, eval F z = eval Q z * eval M z + eval R_trunc z)) ∧
    (∀ (n d : Nat) (F M invRevM : UniPoly R),
      d ≤ n →
      (∀ i : Nat, n < i → coeff F i = 0) →
      (∀ i : Nat, d < i → coeff M i = 0) →
      divisibleByPowZ (n - d + 1) (subPoly [1] (mulPoly (revPoly d M) invRevM)) →
      let Q_rec := revPoly (n - d) (takePadZero (mulPoly (revPoly n F) invRevM) (n - d + 1))
      let R_trunc := takePadZero (subPoly F (mulPoly Q_rec M)) d
      Q_rec.length = n - d + 1 ∧
      R_trunc.length = d ∧
      PolyEq F (addPoly (mulPoly Q_rec M) R_trunc) ∧
      (∀ z : R, eval F z = eval Q_rec z * eval M z + eval R_trunc z)) := by
  have hpart1 :
      ∀ (n d : Nat) (M Q : UniPoly R),
        d ≤ n →
        (∀ i : Nat, d < i → coeff M i = 0) →
        (∀ i : Nat, n - d < i → coeff Q i = 0) →
        (coeff M d = 1 → coeff (revPoly d M) 0 = 1) ∧
        PolyEq (mulPoly (revPoly (n - d) Q) (revPoly d M)) (revPoly n (mulPoly Q M)) := by
    intro n d M Q hdn hM hQ
    refine ⟨?_, ?_⟩
    · intro hmon
      rw [coeff_revPoly]
      simp [hmon]
    · have hmul_rev := revPoly_mul_polyEq (n - d) d Q M hQ hM
      have hadd_eq : n - d + d = n := by omega
      rw [hadd_eq] at hmul_rev
      exact hmul_rev
  have hpart2 :
      ∀ (n d : Nat) (F M Q : UniPoly R),
        d ≤ n →
        (∀ i : Nat, n < i → coeff F i = 0) →
        (∀ i : Nat, d < i → coeff M i = 0) →
        (∀ i : Nat, n - d < i → coeff Q i = 0) →
        divisibleByPowZ (n - d + 1)
          (subPoly (revPoly n F) (mulPoly (revPoly (n - d) Q) (revPoly d M))) →
        let R_rem := subPoly F (mulPoly Q M)
        let R_trunc := takePadZero R_rem d
        (∀ i : Nat, d ≤ i → coeff R_rem i = 0) ∧
        R_trunc.length = d ∧
        R_trunc.length ≤ d ∧
        PolyEq R_trunc R_rem ∧
        PolyEq F (addPoly (mulPoly Q M) R_trunc) ∧
        (∀ z : R, eval F z = eval Q z * eval M z + eval R_trunc z) := by
    intro n d F M Q hdn hF hM hQ hdiv
    dsimp only
    let R_rem := subPoly F (mulPoly Q M)
    let R_trunc := takePadZero R_rem d
    have hQM_cap : ∀ i : Nat, n < i → coeff (mulPoly Q M) i = 0 := by
      intro i hi
      rw [coeff_mulPoly_eq_cauchy]
      unfold cauchyCoeff
      apply sumList_map_zero
      intro j _
      by_cases hj : n - d < j
      · rw [hQ j hj]; grind only
      · rw [hM (i - j) (by omega)]; grind only
    have hR_zero : ∀ i : Nat, d ≤ i → coeff R_rem i = 0 := by
      intro i hi
      by_cases hin : i ≤ n
      · let k := n - i
        have hk_lt : k < n - d + 1 := by dsimp [k]; omega
        have hk_le_n : k ≤ n := by dsimp [k]; omega
        have h0 := hdiv k hk_lt
        have hrev_mul := (hpart1 n d M Q hdn hM hQ).2 k
        rw [coeff_subPoly, hrev_mul, coeff_revPoly, coeff_revPoly] at h0
        simp only [hk_le_n, ↓reduceIte] at h0
        have hnk : n - k = i := by dsimp [k]; omega
        rw [hnk] at h0
        dsimp [R_rem]
        rw [coeff_subPoly]
        exact h0
      · dsimp [R_rem]
        rw [coeff_subPoly, hF i (by omega), hQM_cap i (by omega)]
        grind only
    have htrunc_eq : PolyEq R_trunc R_rem := by
      intro i
      dsimp [R_trunc]
      rw [coeff_takePadZero]
      by_cases hlt : i < d
      · simp [hlt]
      · simp [hlt, hR_zero i (by omega)]
    have hF_polyEq : PolyEq F (addPoly (mulPoly Q M) R_trunc) := by
      intro i
      rw [coeff_addPoly, htrunc_eq i]
      dsimp [R_rem]
      rw [coeff_subPoly]
      grind only
    have heval_trunc_eq : ∀ z : R, eval R_trunc z = eval R_rem z := by
      intro z
      have hdiff_zero : ∀ i : Nat, coeff (subPoly R_trunc R_rem) i = 0 := by
        intro i
        rw [coeff_subPoly, htrunc_eq i]
        grind only
      have he0 := eval_zero_of_all_coeff_zero (subPoly R_trunc R_rem) z hdiff_zero
      rw [eval_subPoly] at he0
      grind only
    refine ⟨hR_zero, takePadZero_length R_rem d, Nat.le_of_eq (takePadZero_length R_rem d),
            htrunc_eq, hF_polyEq, ?_⟩
    intro z
    rw [heval_trunc_eq z]
    dsimp [R_rem]
    rw [eval_subPoly, eval_mulPoly]
    grind only
  refine ⟨hpart1, hpart2, ?_⟩
  intro n d F M invRevM hdn hF hM hinv
  dsimp only
  let K := n - d + 1
  let Q_rev := takePadZero (mulPoly (revPoly n F) invRevM) K
  let Q_rec := revPoly (n - d) Q_rev
  have hQ_len : Q_rec.length = n - d + 1 := revPoly_length (n - d) Q_rev
  have hQ_cap : ∀ i : Nat, n - d < i → coeff Q_rec i = 0 :=
    fun i hi => coeff_eq_zero_of_length_le Q_rec i (by rw [hQ_len]; omega)
  have hrev_Qrec_below : ∀ k < K, coeff (revPoly (n - d) Q_rec) k = coeff (mulPoly (revPoly n F) invRevM) k := by
    intro k hk
    have hk_le : k ≤ n - d := by dsimp [K] at hk; omega
    dsimp [Q_rec]
    rw [coeff_revPoly (n - d) (revPoly (n - d) Q_rev) k]
    simp only [hk_le, ↓reduceIte]
    rw [coeff_revPoly (n - d) Q_rev (n - d - k)]
    have hsub_le : n - d - k ≤ n - d := by omega
    have hsub_sub : n - d - (n - d - k) = k := by omega
    simp only [hsub_le, ↓reduceIte, hsub_sub]
    dsimp [Q_rev]
    rw [coeff_takePadZero]
    simp [hk]
  have hdiv_Qrec :
      divisibleByPowZ K (subPoly (revPoly n F) (mulPoly (revPoly (n - d) Q_rec) (revPoly d M))) := by
    intro k hk
    have hcong :
        coeff (mulPoly (revPoly (n - d) Q_rec) (revPoly d M)) k =
        coeff (mulPoly (mulPoly (revPoly n F) invRevM) (revPoly d M)) k :=
      coeff_mulPoly_congr_below (K := K) hrev_Qrec_below (fun _ _ => rfl) k hk
    rcases polyEq_mul_assoc_add_distr (R := R) with ⟨_, hsub_r, hassoc⟩
    rw [coeff_subPoly, hcong,
        hassoc (revPoly n F) invRevM (revPoly d M) k,
        coeff_mulPoly_congr_below (K := k + 1) (fun _ _ => rfl)
          (fun j _ => polyEq_mul_comm invRevM (revPoly d M) j) k (by omega)]
    have h1_F : coeff (revPoly n F) k = coeff (mulPoly (revPoly n F) [1]) k := by
      rw [polyEq_mul_comm (revPoly n F) [1] k, coeff_mul_const_left 1 (revPoly n F) k]
      grind only
    conv => lhs; lhs; rw [h1_F]
    rw [← coeff_subPoly, ← hsub_r (revPoly n F) [1] (mulPoly (revPoly d M) invRevM) k]
    have hzero_mul :
        divisibleByPowZ (0 + K)
          (mulPoly (revPoly n F) (subPoly [1] (mulPoly (revPoly d M) invRevM))) :=
      divisibleByPowZ_mul (fun _ h0 => by omega) hinv
    rw [Nat.zero_add] at hzero_mul
    exact hzero_mul k hk
  have hspec := hpart2 n d F M Q_rec hdn hF hM hQ_cap hdiv_Qrec
  exact ⟨hQ_len, hspec.2.1, hspec.2.2.2.2.1, hspec.2.2.2.2.2⟩

end P256ANeZeroDilationAndMultiRadix.MultiRadixDicksonAndNewtonReciprocal
