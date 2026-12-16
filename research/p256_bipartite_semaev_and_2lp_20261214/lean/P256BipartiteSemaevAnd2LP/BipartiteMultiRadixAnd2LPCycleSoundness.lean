import P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant

/-!
# Bipartite Disjoint Multi-Radix Gains & `2-LP` Signed Cycle-Graph Elimination Soundness

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization certifying Round-5's
bipartite disjoint multi-radix factor bases and `2`-Large-Prime (`2-LP`) signed cycle-graph
filtering in Pure Index Calculus on strictly ordinary non-special curves (`j(E) ∉ {0, 1728}`):

1. **Bipartite Disjoint Multi-Radix Combinatorial & Subtree-Degree Collapse Laws:**
   - `bipartite_disjoint_fiber_dedup_strict_gain`: for all `k ≥ 1` and `V ≥ 2 k`,
     `choose (2 * k) k * choose V (2 * k) < choose V k * choose V k`, plus exact `k = 3` ratios
     `choose 8 3 ^ 2 = 112 * choose 8 6 = 3136` and `choose 14 3 ^ 2 = 132496 > 44 * choose 14 6`.
   - `bipartite_equal_budget_subtree_degree_collapse`: for all `k ≥ 2` and `V ≥ k`, splitting
     budget `2 V` into two disjoint `V`-fibers shrinks subtree eliminant degree by strictly more
     than `2^k` (`2^k * choose V k < choose (2 * V) k`), with `choose 16 3 = 10 * choose 8 3` and
     `13 * choose 28 3 = 117 * choose 14 3` (`3276 = 9 * 364`).
   - `asymmetric_odd_arity_3_2_p256_balance_and_gain` (`[]` zero axioms): certifies NIST P-256
     ordinary non-special invariants, `14, 28, 32, 56, 112 ∣ (p256 + 1)`, exact `3B + 2L` degree
     matching `(14, 28)`, `(16, 32)`, `(14, 56)`, and signed tuple yield ratios (`> 68×` at
     `(14, 28)` and `= 280× > 279×` at `(14, 56)`).
   - `bipartite_signed_rows_no_parity_hyperplane_mod_odd_prime`: over any `IntegralDomain R` with
     `(2 : R) ≠ 0`, flipping a single sign `s_0 : +1 ↦ -1` shifts the bipartite parity covector
     dot product by `(2 : R) ≠ 0`, and explicit signed `(k, k)` rows achieve `-(2 : R) ≠ 0` for
     every `k ≥ 1`.

2. **`2-LP` Left-Kernel Soundness, Constructive Even/Odd Signed Cycles, & `2`-Core Peeling:**
   - `two_lp_left_kernel_eliminates_large_primes_soundness`: over any `CommRing R`, any weight
     vector `w` in the left kernel of the large-prime incidence matrix `η` produces an exact
     pure-`B` discrete-log relation holding for ALL large-prime values `L_0, ..., L_{f_L - 1} ∈ R`.
   - `signed_two_edge_and_even_cycle_elimination_constructive`: constructive nonzero
     `L`-annihilating weight vectors over any `CommRing R` (`(1 : R) ≠ 0`) for signed 2-edge
     collisions and arbitrary even-length signed cycles (`t ≥ 1`).
   - `signed_odd_cycle_two_invertible_anchor_elimination`: over any `CommRing R` with
     `inv2 * (2 : R) = 1`, signed odd cycles isolate `(2 : R) * L_{v_0}` (uniquely recovering
     `L_{v_0}` via `inv2`), and two odd cycles sharing an anchor or connected by a signed path
     eliminate ALL `L`-unknowns into a pure-`B` relation.
   - `two_core_peeling_preserves_l_kernel_and_backsub`: degree-1 leaf peeling with unit incidence
     `u` (`u_inv * u = 1`) forces `w_{e^*} = 0` on every `L`-annihilating weight vector (exact
     `2`-core kernel preservation) and uniquely back-substitutes `L_{v^*}`.
-/

namespace P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness

open P256BipartiteSemaevAnd2LP.ExplicitSemaevAndHomomorphicResultant

/-! ## Section 1. Factorials, Falling Factorials, Binomials, & NIST P-256 Bipartite Combinatorics -/

/-- Self-contained Pascal binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- Self-contained factorial `fact m = m!`. -/
def fact : Nat → Nat
  | 0 => 1
  | m + 1 => (m + 1) * fact m

/-- Self-contained falling factorial `fallFact n m = ∏_{j=0}^{m-1} (n - j)`. -/
def fallFact : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, m + 1 => (n + 1) * fallFact n m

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

section FallingFactorialLemmas

theorem choose_one : ∀ n : Nat, choose n 1 = n
  | 0 => rfl
  | n + 1 => by
    change choose n 0 + choose n 1 = n + 1
    rw [choose_one n]
    simp [choose]
    omega

theorem choose_succ_mul :
    ∀ (n m : Nat), (m + 1) * choose (n + 1) (m + 1) = (n + 1) * choose n m
  | 0, 0 => rfl
  | 0, _ + 1 => by simp [choose]
  | n + 1, 0 => by
    simp only [choose]
    rw [choose_one n]
    simp
    omega
  | n + 1, k + 1 => by
    have ih1 := choose_succ_mul n k
    have ih2 := choose_succ_mul n (k + 1)
    change (k + 2) * (choose (n + 1) (k + 1) + choose (n + 1) (k + 2)) =
      (n + 2) * (choose n k + choose n (k + 1))
    have hsplit :
        (k + 2) * (choose (n + 1) (k + 1) + choose (n + 1) (k + 2)) =
          (k + 1) * choose (n + 1) (k + 1) + choose (n + 1) (k + 1) +
          (k + 2) * choose (n + 1) (k + 2) := by
      grind only
    rw [hsplit, ih1, ih2]
    change (n + 1) * choose n k + (choose n k + choose n (k + 1)) + (n + 1) * choose n (k + 1) =
      (n + 2) * (choose n k + choose n (k + 1))
    grind only

theorem choose_mul_fact_eq_fallFact :
    ∀ (n m : Nat), choose n m * fact m = fallFact n m
  | _, 0 => by simp [choose, fact, fallFact]
  | 0, _ + 1 => by simp [choose, fallFact]
  | n + 1, m + 1 => by
    calc
      choose (n + 1) (m + 1) * fact (m + 1)
        = ((m + 1) * choose (n + 1) (m + 1)) * fact m := by
          simp only [fact]; grind only
      _ = ((n + 1) * choose n m) * fact m := by rw [choose_succ_mul n m]
      _ = (n + 1) * (choose n m * fact m) := by grind only
      _ = (n + 1) * fallFact n m := by rw [choose_mul_fact_eq_fallFact n m]
      _ = fallFact (n + 1) (m + 1) := rfl

theorem fallFact_self : ∀ m : Nat, fallFact m m = fact m
  | 0 => rfl
  | m + 1 => by simp only [fallFact, fact, fallFact_self m]

theorem fallFact_add :
    ∀ (n a b : Nat), fallFact n (a + b) = fallFact n a * fallFact (n - a) b
  | n, 0, b => by simp [fallFact]
  | 0, a + 1, b => by
    have h : a + 1 + b = (a + b) + 1 := by omega
    rw [h]
    simp [fallFact]
  | n + 1, a + 1, b => by
    have hadd : a + 1 + b = (a + b) + 1 := by omega
    rw [hadd]
    simp only [fallFact, Nat.add_sub_add_right]
    rw [fallFact_add n a b]
    grind only

theorem fallFact_pos_of_le : ∀ {n m : Nat}, m ≤ n → 1 ≤ fallFact n m
  | _, 0, _ => by simp [fallFact]
  | 0, _ + 1, h => by omega
  | n + 1, m + 1, h => by
    simp only [fallFact]
    have ih := fallFact_pos_of_le (n := n) (m := m) (by omega)
    have hm : 1 * 1 ≤ (n + 1) * fallFact n m := Nat.mul_le_mul (by omega) ih
    omega

theorem fallFact_lt_succ :
    ∀ {r n : Nat}, r + 1 ≤ n → fallFact n (r + 1) < fallFact (n + 1) (r + 1)
  | 0, n, _ => by
    cases n with
    | zero => simp [fallFact]
    | succ n' => simp [fallFact]
  | k + 1, 0, h => by omega
  | k + 1, n' + 1, h => by
    have ih := fallFact_lt_succ (r := k) (n := n') (by omega)
    have hpos := fallFact_pos_of_le (n := n' + 1) (m := k + 1) (by omega)
    change (n' + 1) * fallFact n' (k + 1) < (n' + 2) * fallFact (n' + 1) (k + 1)
    have h1 : (n' + 1) * fallFact n' (k + 1) < (n' + 1) * fallFact (n' + 1) (k + 1) :=
      Nat.mul_lt_mul_of_pos_left ih (by omega)
    have h2 : (n' + 1) * fallFact (n' + 1) (k + 1) < (n' + 2) * fallFact (n' + 1) (k + 1) := by
      have hexp : (n' + 2) * fallFact (n' + 1) (k + 1) =
          (n' + 1) * fallFact (n' + 1) (k + 1) + fallFact (n' + 1) (k + 1) := by grind only
      omega
    exact Nat.lt_trans h1 h2

theorem fallFact_strict_mono {m : Nat} (hm : 1 ≤ m) :
    ∀ {n₁ n₂ : Nat}, m ≤ n₁ → n₁ < n₂ → fallFact n₁ m < fallFact n₂ m := by
  intro n₁ n₂ hn1 hlt
  have ⟨r, hr⟩ : ∃ r : Nat, m = r + 1 := ⟨m - 1, by omega⟩
  subst hr
  have ⟨δ, hδ⟩ : ∃ δ : Nat, n₂ = n₁ + (δ + 1) := ⟨n₂ - n₁ - 1, by omega⟩
  subst hδ
  induction δ with
  | zero =>
    exact fallFact_lt_succ hn1
  | succ δ ih =>
    have hprev := ih (by omega)
    have hstep : fallFact (n₁ + (δ + 1)) (r + 1) < fallFact (n₁ + (δ + 1) + 1) (r + 1) :=
      fallFact_lt_succ (by omega)
    have hassoc : n₁ + (δ + 1 + 1) = n₁ + (δ + 1) + 1 := by omega
    rw [hassoc]
    omega

theorem nat_lt_of_mul_lt_mul_right {a b c : Nat} (h : a * c < b * c) : a < b := by
  by_cases hlt : a < b
  · exact hlt
  · have hle : b * c ≤ a * c := Nat.mul_le_mul_right c (by omega)
    omega

theorem fallFact_two (x : Nat) : fallFact (x + 2) 2 = (x + 2) * (x + 1) := by
  have hx : x + 2 = (x + 1) + 1 := rfl
  rw [hx]
  simp [fallFact]

theorem pow_two_mul_fallFact_lt_double :
    ∀ (d V : Nat), d + 2 ≤ V → 2 ^ (d + 2) * fallFact V (d + 2) < fallFact (2 * V) (d + 2)
  | 0, V, hV => by
    have ⟨u, hu⟩ : ∃ u : Nat, V = u + 2 := ⟨V - 2, by omega⟩
    subst hu
    have hdouble : 2 * (u + 2) = (2 * u + 2) + 2 := by omega
    rw [hdouble, fallFact_two u, fallFact_two (2 * u + 2)]
    have hp4 : 2 ^ (0 + 2) = 4 := rfl
    rw [hp4]
    have hgap : (2 * u + 2 + 2) * (2 * u + 2 + 1) = 4 * ((u + 2) * (u + 1)) + (2 * u + 4) := by
      grind only
    omega
  | m + 1, V, hV => by
    have ⟨V₁, hV1⟩ : ∃ V₁ : Nat, V = V₁ + 1 := ⟨V - 1, by omega⟩
    subst hV1
    have ih := pow_two_mul_fallFact_lt_double m V₁ (by omega)
    have hmono : fallFact (2 * V₁) (m + 2) < fallFact (2 * V₁ + 1) (m + 2) :=
      fallFact_lt_succ (by omega)
    have hlt_inner : 2 ^ (m + 2) * fallFact V₁ (m + 2) < fallFact (2 * V₁ + 1) (m + 2) := by
      omega
    have hlhs :
        2 ^ (m + 1 + 2) * fallFact (V₁ + 1) (m + 1 + 2) =
          (2 * V₁ + 2) * (2 ^ (m + 2) * fallFact V₁ (m + 2)) := by
      have hp : m + 1 + 2 = (m + 2) + 1 := by omega
      rw [hp, Nat.pow_succ]
      simp only [fallFact]
      grind only
    have hrhs :
        fallFact (2 * (V₁ + 1)) (m + 1 + 2) =
          (2 * V₁ + 2) * fallFact (2 * V₁ + 1) (m + 2) := by
      have hp : m + 1 + 2 = (m + 2) + 1 := by omega
      have hd : 2 * (V₁ + 1) = (2 * V₁ + 1) + 1 := by omega
      rw [hp, hd]
      rfl
    rw [hlhs, hrhs]
    exact Nat.mul_lt_mul_of_pos_left hlt_inner (by omega)

end FallingFactorialLemmas

/-- **Theorem 9 (`bipartite_disjoint_fiber_dedup_strict_gain`):**
    (1) **General Strict Bipartite Deduplication Gain (`k ≥ 1, V ≥ 2 k`):**
        `choose (2 * k) k * choose V (2 * k) < choose V k * choose V k`
        (disjoint `k + k` bipartite fibers on two `V`-sets strictly beat deduplicated `2 k`-subsets
        of a single `V`-set, even before accounting for the `choose (2 k) k` split redundancy);
    (2) **Exact `k = 3` (`m = 6`) Ratios on `|V| = 8` and `|V| = 14`:**
        `choose 8 3 ^ 2 = 112 * choose 8 6` (`= 3,136`) and
        `choose 14 3 ^ 2 = 132496` with `44 * choose 14 6 < choose 14 3 ^ 2`. -/
theorem bipartite_disjoint_fiber_dedup_strict_gain :
    (∀ (k V : Nat), 1 ≤ k → 2 * k ≤ V →
      choose (2 * k) k * choose V (2 * k) < choose V k * choose V k) ∧
    (choose 8 3 ^ 2 = 112 * choose 8 6 ∧
     112 * choose 8 6 = 3136 ∧
     choose 14 3 ^ 2 = 132496 ∧
     44 * choose 14 6 < choose 14 3 ^ 2) := by
  refine ⟨?_, by decide⟩
  intro k V hk1 h2kV
  have h2k_split : 2 * k = k + k := by omega
  have h2k_sub : 2 * k - k = k := by omega
  have hcentral : choose (2 * k) k * (fact k * fact k) = fact (2 * k) := by
    calc
      choose (2 * k) k * (fact k * fact k)
        = (choose (2 * k) k * fact k) * fact k := by grind only
      _ = fallFact (2 * k) k * fallFact k k := by
          rw [choose_mul_fact_eq_fallFact, fallFact_self]
      _ = fallFact (2 * k) k * fallFact (2 * k - k) k := by
          rw [h2k_sub]
      _ = fallFact (2 * k) (k + k) := (fallFact_add (2 * k) k k).symm
      _ = fact (2 * k) := by rw [← h2k_split, fallFact_self]
  have hlhs :
      (choose (2 * k) k * choose V (2 * k)) * (fact k * fact k) =
        fallFact V k * fallFact (V - k) k := by
    calc
      (choose (2 * k) k * choose V (2 * k)) * (fact k * fact k)
        = choose V (2 * k) * (choose (2 * k) k * (fact k * fact k)) := by grind only
      _ = choose V (2 * k) * fact (2 * k) := by rw [hcentral]
      _ = fallFact V (2 * k) := choose_mul_fact_eq_fallFact V (2 * k)
      _ = fallFact V (k + k) := by rw [h2k_split]
      _ = fallFact V k * fallFact (V - k) k := fallFact_add V k k
  have hrhs :
      (choose V k * choose V k) * (fact k * fact k) =
        fallFact V k * fallFact V k := by
    calc
      (choose V k * choose V k) * (fact k * fact k)
        = (choose V k * fact k) * (choose V k * fact k) := by grind only
      _ = fallFact V k * fallFact V k := by rw [choose_mul_fact_eq_fallFact]
  have hff_lt : fallFact (V - k) k < fallFact V k :=
    fallFact_strict_mono hk1 (by omega) (by omega)
  have hff_pos : 1 ≤ fallFact V k := fallFact_pos_of_le (by omega)
  have hprod_lt :
      (choose (2 * k) k * choose V (2 * k)) * (fact k * fact k) <
      (choose V k * choose V k) * (fact k * fact k) := by
    rw [hlhs, hrhs]
    exact Nat.mul_lt_mul_of_pos_left hff_lt (by omega)
  exact nat_lt_of_mul_lt_mul_right hprod_lt

/-- **Theorem 10 (`bipartite_equal_budget_subtree_degree_collapse`):**
    (1) **General Subtree Eliminant Degree Collapse (`k ≥ 2, V ≥ k`):**
        Splitting a total factor-base budget `2 V` into two disjoint `V`-fibers shrinks each
        subtree's `1D` eliminant degree by strictly more than `2^k`:
        `2 ^ k * choose V k < choose (2 * V) k`;
    (2) **Exact `k = 3` (`m = 6`) Degree Ratios:**
        `choose 16 3 = 560 = 10 * choose 8 3` (`560` vs `56`) and
        `13 * choose 28 3 = 117 * choose 14 3` (`choose 28 3 = 3276 = 9 * 364`). -/
theorem bipartite_equal_budget_subtree_degree_collapse :
    (∀ (k V : Nat), 2 ≤ k → k ≤ V →
      2 ^ k * choose V k < choose (2 * V) k) ∧
    (choose 16 3 = 560 ∧
     choose 8 3 = 56 ∧
     choose 16 3 = 10 * choose 8 3 ∧
     choose 28 3 = 3276 ∧
     choose 14 3 = 364 ∧
     choose 28 3 = 9 * choose 14 3 ∧
     13 * choose 28 3 = 117 * choose 14 3) := by
  refine ⟨?_, by decide⟩
  intro k V hk2 hkV
  have ⟨d, hd⟩ : ∃ d : Nat, k = d + 2 := ⟨k - 2, by omega⟩
  subst hd
  have hff := pow_two_mul_fallFact_lt_double d V hkV
  have hmul :
      (2 ^ (d + 2) * choose V (d + 2)) * fact (d + 2) <
      choose (2 * V) (d + 2) * fact (d + 2) := by
    have hl : (2 ^ (d + 2) * choose V (d + 2)) * fact (d + 2) =
        2 ^ (d + 2) * (choose V (d + 2) * fact (d + 2)) := by grind only
    rw [hl, choose_mul_fact_eq_fallFact V (d + 2), choose_mul_fact_eq_fallFact (2 * V) (d + 2)]
    exact hff
  exact nat_lt_of_mul_lt_mul_right hmul

/-- **Theorem 11 (`asymmetric_odd_arity_3_2_p256_balance_and_gain`, `[]` Zero Axioms):**
    Kernel-decided NIST P-256 (`secp256r1`) ordinary non-special curve guard, multi-radix fiber
    divisibility (`14, 28, 32, 56, 112 ∣ (p256 + 1)`), and `3B + 2L` (`m = 5`) degree-balance and
    signed-tuple yield certificate:
    (1) `Δ(E256) ≢ 0`, `j(E256) ≢ 0, 1728 (mod p256)`, `t256 ≢ 0`, `r256 ≠ p256`;
    (2) `14 ∣ (p256 + 1)`, `28 ∣ (p256 + 1)`, `32 ∣ (p256 + 1)`, `56 ∣ (p256 + 1)`, `112 ∣ (p256 + 1)`;
    (3) Degree matching: `(14, 28)` (`choose 14 3 = 364`, `choose 28 2 = 378`),
        `(16, 32)` (`choose 16 3 = 560`, `choose 32 2 = 496`), and
        `(14, 56)` (`choose 14 3 = 364`, `choose 56 2 = 1540`);
    (4) Signed tuple expansion relative to single-fiber `m = 5` (`2^5 * choose 14 5 = 64,064`):
        `2^3 * choose 14 3 * (2^2 * choose 28 2) = 4,402,944 > 68 * (2^5 * choose 14 5)` and
        `2^3 * choose 14 3 * (2^2 * choose 56 2) = 17,937,920 = 280 * (2^5 * choose 14 5) > 279 * (2^5 * choose 14 5)`. -/
theorem asymmetric_odd_arity_3_2_p256_balance_and_gain :
    ((4 * ((-3 : Int) ^ 3) + 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (p256 : Int) ≠ 0 ∧
     (1728 * 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     p256 + 1 - r256 = t256 ∧
     t256 % p256 ≠ 0 ∧
     r256 ≠ p256) ∧
    ((p256 + 1) % 14 = 0 ∧
     (p256 + 1) % 28 = 0 ∧
     (p256 + 1) % 32 = 0 ∧
     (p256 + 1) % 56 = 0 ∧
     (p256 + 1) % 112 = 0) ∧
    (choose 14 3 = 364 ∧
     choose 28 2 = 378 ∧
     choose 16 3 = 560 ∧
     choose 32 2 = 496 ∧
     choose 56 2 = 1540 ∧
     2 ^ 5 * choose 14 5 = 64064) ∧
    (2 ^ 3 * choose 14 3 * (2 ^ 2 * choose 28 2) = 4402944 ∧
     68 * (2 ^ 5 * choose 14 5) < 2 ^ 3 * choose 14 3 * (2 ^ 2 * choose 28 2) ∧
     2 ^ 3 * choose 14 3 * (2 ^ 2 * choose 56 2) = 17937920 ∧
     2 ^ 3 * choose 14 3 * (2 ^ 2 * choose 56 2) = 280 * (2 ^ 5 * choose 14 5) ∧
     279 * (2 ^ 5 * choose 14 5) < 2 ^ 3 * choose 14 3 * (2 ^ 2 * choose 56 2)) := by
  decide

/-! ## Section 2. Bipartite Signed-Row Parity Non-Vanishing & `2-LP` Cycle-Graph Soundness -/

/-- Bipartite parity covector `[+1, ..., +1 (V_A times), -1, ..., -1 (V_B times)]`. -/
def bipartiteParityCovec {R : Type u} [Lean.Grind.CommRing R] (V_A V_B : Nat) : List R :=
  List.replicate V_A (1 : R) ++ List.replicate V_B (-1 : R)

/-- Dot product of the bipartite parity covector against a signed `(k_A, k_B)` row with active
    sign lists `sA` on `A` and `sB` on `B`: `∑_{s ∈ sA} s - ∑_{t ∈ sB} t`. -/
def bipartiteParityDot {R : Type u} [Lean.Grind.CommRing R] (sA sB : List R) : R :=
  sumList sA - sumList sB

section BipartiteParityLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem dotProd_append :
    ∀ (u1 u2 v1 v2 : List R),
      u1.length = v1.length →
      dotProd (u1 ++ u2) (v1 ++ v2) = dotProd u1 v1 + dotProd u2 v2
  | [], u2, [], v2, _ => by simp [dotProd]; grind only
  | _ :: _, _, [], _, h => by simp at h
  | [], _, _ :: _, _, h => by simp at h
  | a :: as, u2, b :: bs, v2, h => by
    simp only [List.cons_append, dotProd,
      dotProd_append as u2 bs v2 (by simp at h; omega)]
    grind only

theorem dotProd_replicate_one :
    ∀ (row : List R), dotProd (List.replicate row.length (1 : R)) row = sumList row
  | [] => rfl
  | x :: xs => by
    simp only [List.length_cons, List.replicate_succ, dotProd, sumList,
      dotProd_replicate_one xs]
    grind only

theorem dotProd_replicate_neg_one :
    ∀ (row : List R), dotProd (List.replicate row.length (-1 : R)) row = - sumList row
  | [] => by simp [dotProd, sumList]; grind only
  | x :: xs => by
    simp only [List.length_cons, List.replicate_succ, dotProd, sumList,
      dotProd_replicate_neg_one xs]
    grind only

theorem sumList_replicate_one_sub :
    ∀ m : Nat, sumList (List.replicate m (1 : R)) - sumList (List.replicate (m + 1) (1 : R)) = -(1 : R)
  | 0 => by simp [sumList]; grind only
  | m + 1 => by
    have ih := sumList_replicate_one_sub m
    simp only [List.replicate_succ, sumList] at ih ⊢
    grind only

theorem neg_eq_zero_of_commRing {a : R} (h : -a = 0) : a = 0 := by
  calc
    a = -(-a) := by grind only
    _ = -(0 : R) := by rw [h]
    _ = 0 := by grind only

end BipartiteParityLemmas

/-- **Theorem 12 (`bipartite_signed_rows_no_parity_hyperplane_mod_odd_prime`):**
    Rules out bipartite parity-hyperplane rank deficiency over `ℤ/rℤ` (`r` odd prime) or ANY
    `IntegralDomain R` with `(2 : R) ≠ 0`:
    (1) **Full Covector Formula:** For any block vectors `rowA` (`length = V_A`) and `rowB`
        (`length = V_B`), `dotProd (bipartiteParityCovec V_A V_B) (rowA ++ rowB) = sumList rowA - sumList rowB`;
    (2) **Single-Sign Flip Sensitivity:** Flipping `s_0 : +1 ↦ -1` on the `A`-side shifts
        `bipartiteParityDot` by `(2 : R) ≠ 0`, so at least one of the two sign-neighbor rows has
        nonzero parity dot product (`¬ (dot(+1 :: sTail, sB) = 0 ∧ dot(-1 :: sTail, sB) = 0)`);
    (3) **Universal Non-Vanishing `(k, k)` Signed Witness (`k ≥ 1`):** For EVERY `k ≥ 1`, the
        explicit `{±1}`-signed `(k, k)` row `sA = (-1) :: replicate (k - 1) 1`,
        `sB = replicate k 1` satisfies `bipartiteParityDot sA sB = -(2 : R) ≠ 0` (independent of
        whether `char(R)` divides `k`). -/
theorem bipartite_signed_rows_no_parity_hyperplane_mod_odd_prime
    {R : Type u} [IntegralDomain R] (htwo : (2 : R) ≠ 0) :
    (∀ (V_A V_B : Nat) (rowA rowB : List R),
      rowA.length = V_A → rowB.length = V_B →
      dotProd (bipartiteParityCovec V_A V_B) (rowA ++ rowB) = sumList rowA - sumList rowB) ∧
    (∀ (sTail sB : List R),
      bipartiteParityDot ((1 : R) :: sTail) sB - bipartiteParityDot ((-1 : R) :: sTail) sB = (2 : R) ∧
      ¬ (bipartiteParityDot ((1 : R) :: sTail) sB = 0 ∧
         bipartiteParityDot ((-1 : R) :: sTail) sB = 0)) ∧
    (∀ k : Nat, 1 ≤ k →
      let sA : List R := (-1 : R) :: List.replicate (k - 1) (1 : R)
      let sB : List R := List.replicate k (1 : R)
      sA.length = k ∧
      sB.length = k ∧
      (∀ s ∈ sA, s = (1 : R) ∨ s = (-1 : R)) ∧
      (∀ s ∈ sB, s = (1 : R) ∨ s = (-1 : R)) ∧
      bipartiteParityDot sA sB = -(2 : R) ∧
      bipartiteParityDot sA sB ≠ 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro V_A V_B rowA rowB hA hB
    subst hA; subst hB
    unfold bipartiteParityCovec
    rw [dotProd_append _ _ _ _ (by simp), dotProd_replicate_one, dotProd_replicate_neg_one]
    grind only
  · intro sTail sB
    have hdiff :
        bipartiteParityDot ((1 : R) :: sTail) sB -
          bipartiteParityDot ((-1 : R) :: sTail) sB = (2 : R) := by
      unfold bipartiteParityDot sumList
      grind only
    refine ⟨hdiff, ?_⟩
    rintro ⟨hp0, hm0⟩
    rw [hp0, hm0] at hdiff
    exact htwo (by rw [← hdiff]; grind only)
  · intro k hk1
    dsimp only
    have ⟨m, hm⟩ : ∃ m : Nat, k = m + 1 := ⟨k - 1, by omega⟩
    subst hm
    simp only [Nat.add_sub_cancel]
    have hdot :
        bipartiteParityDot ((-1 : R) :: List.replicate m (1 : R))
          (List.replicate (m + 1) (1 : R)) = -(2 : R) := by
      unfold bipartiteParityDot
      change (-1 : R) + sumList (List.replicate m (1 : R)) -
          sumList (List.replicate (m + 1) (1 : R)) = -(2 : R)
      have hsub := sumList_replicate_one_sub (R := R) m
      grind only
    refine ⟨by simp, by simp, ?_, ?_, hdot, ?_⟩
    · intro s hs
      rcases List.mem_cons.mp hs with rfl | hrep
      · exact Or.inr rfl
      · exact Or.inl (List.eq_of_mem_replicate hrep)
    · intro s hs
      exact Or.inl (List.eq_of_mem_replicate hs)
    · rw [hdot]
      intro hneg0
      exact htwo (neg_eq_zero_of_commRing hneg0)

/-! ### Finite-Range Sums/Products & `2-LP` Signed Cycle-Graph Elimination -/

/-- Sum `∑_{i=0}^{N-1} fn i` over a commutative ring `R`. -/
def sumRange {R : Type u} [Lean.Grind.CommRing R] (N : Nat) (fn : Nat → R) : R :=
  sumList ((List.range N).map fn)

/-- Product `∏_{i=0}^{N-1} fn i` over a commutative ring `R`. -/
def prodRange {R : Type u} [Lean.Grind.CommRing R] : Nat → (Nat → R) → R
  | 0, _ => 1
  | n + 1, fn => prodRange n fn * fn n

section SumRangeLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem sumRange_zero (fn : Nat → R) : sumRange 0 fn = 0 := rfl

theorem sumRange_succ (N : Nat) (fn : Nat → R) :
    sumRange (N + 1) fn = sumRange N fn + fn N := by
  unfold sumRange
  rw [List.range_succ, List.map_append, sumList_append]
  simp [sumList]
  grind only

theorem sumRange_zero_fn (N : Nat) (fn : Nat → R) (hz : ∀ i < N, fn i = 0) :
    sumRange N fn = 0 := by
  apply sumList_map_zero
  intro i hi
  exact hz i (List.mem_range.mp hi)

theorem sumRange_congr (N : Nat) (f g : Nat → R) (h : ∀ i < N, f i = g i) :
    sumRange N f = sumRange N g := by
  unfold sumRange
  apply congrArg sumList
  apply map_eq_of_mem_eq
  intro i hi
  exact h i (List.mem_range.mp hi)

theorem sumRange_add (N : Nat) (f g : Nat → R) :
    sumRange N (fun i => f i + g i) = sumRange N f + sumRange N g :=
  sumList_add_fn (List.range N) f g

theorem sumRange_smul_left (N : Nat) (c : R) (fn : Nat → R) :
    sumRange N (fun i => c * fn i) = c * sumRange N fn :=
  sumList_map_smul c fn (List.range N)

theorem sumRange_smul_right (N : Nat) (fn : Nat → R) (c : R) :
    sumRange N (fun i => fn i * c) = sumRange N fn * c := by
  calc
    sumRange N (fun i => fn i * c)
      = sumRange N (fun i => c * fn i) := sumRange_congr N _ _ (fun _ _ => by grind only)
    _ = c * sumRange N fn := sumRange_smul_left N c fn
    _ = sumRange N fn * c := by grind only

theorem sumRange_swap (M N : Nat) (F : Nat → Nat → R) :
    sumRange M (fun i => sumRange N (fun j => F i j)) =
      sumRange N (fun j => sumRange M (fun i => F i j)) := by
  induction M with
  | zero =>
    rw [sumRange_zero]
    symm
    exact sumRange_zero_fn N _ (fun _ _ => rfl)
  | succ m ih =>
    rw [sumRange_succ, ih]
    symm
    calc
      sumRange N (fun j => sumRange (m + 1) (fun i => F i j))
        = sumRange N (fun j => sumRange m (fun i => F i j) + F m j) :=
          sumRange_congr N _ _ (fun _ _ => sumRange_succ m _)
      _ = sumRange N (fun j => sumRange m (fun i => F i j)) + sumRange N (fun j => F m j) :=
          sumRange_add N _ _

theorem sumRange_single {N k : Nat} (val : R) (hk : k < N) :
    sumRange N (fun i => if i = k then val else 0) = val :=
  sumList_indicator_mem val (pairwiseDistinct_range N) (List.mem_range.mpr hk)

end SumRangeLemmas

/-- **Theorem 13 (`two_lp_left_kernel_eliminates_large_primes_soundness`):**
    Over ANY commutative ring `R`, given `K` linear discrete-log relations
    `a_e + b_e * x = ∑_{i < f_S} c_{e, i} * ℓ_i + ∑_{v < f_L} η_{e, v} * L_v` (`e < K`)
    and ANY weight vector `w : Nat → R` in the left kernel of the large-prime block `η`
    (`∀ v < f_L, ∑_{e < K} w_e * η_{e, v} = 0`):
    (1) **Exact Pure-`B` Eliminated Relation:**
        `(∑_{e < K} w_e * a_e) + (∑_{e < K} w_e * b_e) * x = ∑_{i < f_S} (∑_{e < K} w_e * c_{e, i}) * ℓ_i`;
    (2) **Universal Large-Prime Independence:** For EVERY assignment `L' : Nat → R` of the
        `f_L` unknown large-prime logarithms, `∑_{e < K} w_e * (∑_{v < f_L} η_{e, v} * L'_v) = 0`. -/
theorem two_lp_left_kernel_eliminates_large_primes_soundness
    {R : Type u} [Lean.Grind.CommRing R]
    (K f_S f_L : Nat)
    (a b : Nat → R) (c η : Nat → Nat → R)
    (x : R) (ℓ L : Nat → R)
    (hrels : ∀ e < K,
      a e + b e * x =
        sumRange f_S (fun i => c e i * ℓ i) + sumRange f_L (fun v => η e v * L v))
    (w : Nat → R)
    (hker : ∀ v < f_L, sumRange K (fun e => w e * η e v) = 0) :
    (sumRange K (fun e => w e * a e) + sumRange K (fun e => w e * b e) * x =
      sumRange f_S (fun i => sumRange K (fun e => w e * c e i) * ℓ i)) ∧
    (∀ L' : Nat → R,
      sumRange K (fun e => w e * sumRange f_L (fun v => η e v * L' v)) = 0) := by
  have hvan_any :
      ∀ L' : Nat → R,
        sumRange K (fun e => w e * sumRange f_L (fun v => η e v * L' v)) = 0 := by
    intro L'
    have hpush :
        sumRange K (fun e => w e * sumRange f_L (fun v => η e v * L' v)) =
          sumRange K (fun e => sumRange f_L (fun v => (w e * η e v) * L' v)) := by
      apply sumRange_congr
      intro e _
      rw [← sumRange_smul_left]
      exact sumRange_congr f_L _ _ (fun _ _ => by grind only)
    rw [hpush, sumRange_swap]
    apply sumRange_zero_fn
    intro v hv
    rw [sumRange_smul_right, hker v hv]
    grind only
  refine ⟨?_, hvan_any⟩
  have hlhs :
      sumRange K (fun e => w e * a e) + sumRange K (fun e => w e * b e) * x =
        sumRange K (fun e => w e * (a e + b e * x)) := by
    rw [← sumRange_smul_right, ← sumRange_add]
    exact sumRange_congr K _ _ (fun _ _ => by grind only)
  have hrhs_rel :
      sumRange K (fun e => w e * (a e + b e * x)) =
        sumRange K (fun e => w e * sumRange f_S (fun i => c e i * ℓ i)) +
        sumRange K (fun e => w e * sumRange f_L (fun v => η e v * L v)) := by
    rw [← sumRange_add]
    apply sumRange_congr
    intro e he
    rw [hrels e he]
    grind only
  have hsmall :
      sumRange K (fun e => w e * sumRange f_S (fun i => c e i * ℓ i)) =
        sumRange f_S (fun i => sumRange K (fun e => w e * c e i) * ℓ i) := by
    have hpush :
        sumRange K (fun e => w e * sumRange f_S (fun i => c e i * ℓ i)) =
          sumRange K (fun e => sumRange f_S (fun i => (w e * c e i) * ℓ i)) := by
      apply sumRange_congr
      intro e _
      rw [← sumRange_smul_left]
      exact sumRange_congr f_S _ _ (fun _ _ => by grind only)
    rw [hpush, sumRange_swap]
    exact sumRange_congr f_S _ _ (fun i _ => sumRange_smul_right K (fun e => w e * c e i) (ℓ i))
  rw [hlhs, hrhs_rel, hsmall, hvan_any L]
  grind only

/-- Incidence of signed cycle edge `e < m` connecting `v e` (sign `sL e`) and `v ((e + 1) % m)`
    (sign `sR e`). -/
def cycleIncidence {R : Type u} [Lean.Grind.CommRing R]
    (m : Nat) (v : Nat → Nat) (sL sR : Nat → R) (e u : Nat) : R :=
  (if u = v e then sL e else 0) + (if u = v ((e + 1) % m) then sR e else 0)

/-- Constructive sign-propagating cycle weight `w_0 = 1`, `w_{e+1} = - w_e * sR_e * sL_{e+1}`. -/
def cycleWeight {R : Type u} [Lean.Grind.CommRing R] (sL sR : Nat → R) : Nat → R
  | 0 => 1
  | e + 1 => - (cycleWeight sL sR e * sR e * sL (e + 1))

/-- Constructive anchor-normalized odd-cycle weight `sL_0 * cycleWeight sL sR e`. -/
def oddAnchorWeight {R : Type u} [Lean.Grind.CommRing R] (sL sR : Nat → R) (e : Nat) : R :=
  sL 0 * cycleWeight sL sR e

/-- Incidence of signed path edge `j` connecting `p j` (sign `pL j`) and `p (j + 1)` (sign `pR j`). -/
def pathIncidence {R : Type u} [Lean.Grind.CommRing R]
    (p : Nat → Nat) (pL pR : Nat → R) (j u : Nat) : R :=
  (if u = p j then pL j else 0) + (if u = p (j + 1) then pR j else 0)

/-- Constructive path-cancellation weight `u_0 = - pL_0`, `u_{j+1} = - u_j * pR_j * pL_{j+1}`. -/
def pathWeight {R : Type u} [Lean.Grind.CommRing R] (pL pR : Nat → R) : Nat → R
  | 0 => - pL 0
  | j + 1 => - (pathWeight pL pR j * pR j * pL (j + 1))

/-- Terminal path sign `τ` produced at `p r` after cancelling `p 0, ..., p_{r-1}`. -/
def pathTermSign {R : Type u} [Lean.Grind.CommRing R] (r : Nat) (pL pR : Nat → R) : R :=
  match r with
  | 0 => 1
  | k + 1 => pathWeight pL pR k * pR k

section SignedCycleTelescopingLemmas

variable {R : Type u} [Lean.Grind.CommRing R]

theorem open_chain_telescope (v : Nat → Nat) (sL sR : Nat → R) (u : Nat) :
    ∀ (k : Nat),
      (∀ e ≤ k, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) →
      sumRange (k + 1) (fun e =>
        cycleWeight sL sR e * ((if u = v e then sL e else 0) + (if u = v (e + 1) then sR e else 0))) =
      (if u = v 0 then sL 0 else 0) + (if u = v (k + 1) then cycleWeight sL sR k * sR k else 0)
  | 0, _ => by
    rw [sumRange_succ, sumRange_zero]
    simp [cycleWeight]
    grind only
  | k + 1, hsigns => by
    have ih := open_chain_telescope v sL sR u k (fun e he => hsigns e (by omega))
    rw [sumRange_succ, ih]
    have hsL : (sL (k + 1)) ^ 2 = 1 := (hsigns (k + 1) (Nat.le_refl _)).1
    have hcancel :
        cycleWeight sL sR k * sR k + cycleWeight sL sR (k + 1) * sL (k + 1) = 0 := by
      simp only [cycleWeight]
      calc
        cycleWeight sL sR k * sR k + -(cycleWeight sL sR k * sR k * sL (k + 1)) * sL (k + 1)
          = cycleWeight sL sR k * sR k * (1 - (sL (k + 1)) ^ 2) := by grind only
        _ = 0 := by rw [hsL]; grind only
    by_cases hu1 : u = v (k + 1)
    · simp only [hu1, ↓reduceIte]
      have hmid :
          cycleWeight sL sR k * sR k +
            cycleWeight sL sR (k + 1) * (sL (k + 1) + if v (k + 1) = v (k + 2) then sR (k + 1) else 0) =
          (cycleWeight sL sR k * sR k + cycleWeight sL sR (k + 1) * sL (k + 1)) +
            (if v (k + 1) = v (k + 2) then cycleWeight sL sR (k + 1) * sR (k + 1) else 0) := by
        by_cases h12 : v (k + 1) = v (k + 2) <;> simp [h12] <;> grind only
      have hassoc :
          (if v (k + 1) = v 0 then sL 0 else 0) + cycleWeight sL sR k * sR k +
            cycleWeight sL sR (k + 1) * (sL (k + 1) + if v (k + 1) = v (k + 2) then sR (k + 1) else 0) =
          (if v (k + 1) = v 0 then sL 0 else 0) +
            (cycleWeight sL sR k * sR k +
              cycleWeight sL sR (k + 1) * (sL (k + 1) + if v (k + 1) = v (k + 2) then sR (k + 1) else 0)) := by
        grind only
      rw [hassoc, hmid, hcancel]
      grind only
    · simp only [hu1, ↓reduceIte]
      by_cases hu2 : u = v (k + 2) <;> simp [hu2] <;> grind only

theorem cycleWeight_monodromy (sL sR : Nat → R) :
    ∀ (k : Nat),
      (∀ e ≤ k, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) →
      (cycleWeight sL sR k * sR k) * sL 0 =
        ((-1 : R) ^ k) * prodRange (k + 1) (fun e => sL e * sR e)
  | 0, _ => by
    simp [cycleWeight, prodRange]
    grind only
  | k + 1, hsigns => by
    have ih := cycleWeight_monodromy sL sR k (fun e he => hsigns e (by omega))
    calc
      (cycleWeight sL sR (k + 1) * sR (k + 1)) * sL 0
        = (-1 : R) * ((cycleWeight sL sR k * sR k) * sL 0) * (sL (k + 1) * sR (k + 1)) := by
          simp only [cycleWeight]; grind only
      _ = (-1 : R) * (((-1 : R) ^ k) * prodRange (k + 1) (fun e => sL e * sR e)) *
            (sL (k + 1) * sR (k + 1)) := by rw [ih]
      _ = ((-1 : R) ^ (k + 1)) * prodRange (k + 2) (fun e => sL e * sR e) := by
          simp only [prodRange]; grind only

theorem universal_signed_cycle_residual (m : Nat) (hm : 2 ≤ m)
    (v : Nat → Nat) (sL sR : Nat → R)
    (hsigns : ∀ e < m, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) (u : Nat) :
    sumRange m (fun e => cycleWeight sL sR e * cycleIncidence m v sL sR e u) =
      if u = v 0 then
        (1 + ((-1 : R) ^ (m - 1)) * prodRange m (fun e => sL e * sR e)) * sL 0
      else 0 := by
  have ⟨n, hn⟩ : ∃ n : Nat, m = n + 2 := ⟨m - 2, by omega⟩
  subst hn
  have hsub_n : n + 2 - 1 = n + 1 := by omega
  rw [hsub_n]
  have hsplit :
      sumRange (n + 2) (fun e => cycleWeight sL sR e * cycleIncidence (n + 2) v sL sR e u) =
        sumRange (n + 1) (fun e =>
          cycleWeight sL sR e * ((if u = v e then sL e else 0) + (if u = v (e + 1) then sR e else 0))) +
        cycleWeight sL sR (n + 1) *
          ((if u = v (n + 1) then sL (n + 1) else 0) + (if u = v 0 then sR (n + 1) else 0)) := by
    rw [sumRange_succ]
    have hhead :
        sumRange (n + 1) (fun e => cycleWeight sL sR e * cycleIncidence (n + 2) v sL sR e u) =
        sumRange (n + 1) (fun e =>
          cycleWeight sL sR e * ((if u = v e then sL e else 0) + (if u = v (e + 1) then sR e else 0))) := by
      apply sumRange_congr
      intro e he
      unfold cycleIncidence
      have hmod : (e + 1) % (n + 2) = e + 1 := Nat.mod_eq_of_lt (by omega)
      rw [hmod]
    have hlast_mod : (n + 1 + 1) % (n + 2) = 0 := by
      have heq : n + 1 + 1 = n + 2 := by omega
      rw [heq, Nat.mod_self]
    rw [hhead]
    unfold cycleIncidence
    rw [hlast_mod]
  rw [hsplit, open_chain_telescope v sL sR u n (fun e he => hsigns e (by omega))]
  have hsL_last : (sL (n + 1)) ^ 2 = 1 := (hsigns (n + 1) (by omega)).1
  have hsL0 : (sL 0) ^ 2 = 1 := (hsigns 0 (by omega)).1
  have hcancel_last :
      cycleWeight sL sR n * sR n + cycleWeight sL sR (n + 1) * sL (n + 1) = 0 := by
    simp only [cycleWeight]
    calc
      cycleWeight sL sR n * sR n + -(cycleWeight sL sR n * sR n * sL (n + 1)) * sL (n + 1)
        = cycleWeight sL sR n * sR n * (1 - (sL (n + 1)) ^ 2) := by grind only
      _ = 0 := by rw [hsL_last]; grind only
  have hmono := cycleWeight_monodromy sL sR (n + 1) (fun e he => hsigns e (by omega))
  have hclose :
      cycleWeight sL sR (n + 1) * sR (n + 1) =
        (((-1 : R) ^ (n + 1)) * prodRange (n + 2) (fun e => sL e * sR e)) * sL 0 := by
    calc
      cycleWeight sL sR (n + 1) * sR (n + 1)
        = (cycleWeight sL sR (n + 1) * sR (n + 1)) * ((sL 0) ^ 2) := by rw [hsL0]; grind only
      _ = ((cycleWeight sL sR (n + 1) * sR (n + 1)) * sL 0) * sL 0 := by grind only
      _ = (((-1 : R) ^ (n + 1)) * prodRange (n + 2) (fun e => sL e * sR e)) * sL 0 := by rw [hmono]
  by_cases hu_last : u = v (n + 1)
  · simp only [hu_last, ↓reduceIte]
    by_cases hu0 : v (n + 1) = v 0
    · simp only [hu0, ↓reduceIte]
      calc
        sL 0 + cycleWeight sL sR n * sR n + cycleWeight sL sR (n + 1) * (sL (n + 1) + sR (n + 1))
          = sL 0 + (cycleWeight sL sR n * sR n + cycleWeight sL sR (n + 1) * sL (n + 1)) +
              cycleWeight sL sR (n + 1) * sR (n + 1) := by grind only
        _ = (1 + ((-1 : R) ^ (n + 1)) * prodRange (n + 2) (fun e => sL e * sR e)) * sL 0 := by
          rw [hcancel_last, hclose]; grind only
    · simp only [hu0, ↓reduceIte]
      calc
        0 + cycleWeight sL sR n * sR n + cycleWeight sL sR (n + 1) * (sL (n + 1) + 0)
          = cycleWeight sL sR n * sR n + cycleWeight sL sR (n + 1) * sL (n + 1) := by grind only
        _ = 0 := hcancel_last
  · simp only [hu_last, ↓reduceIte]
    by_cases hu0 : u = v 0
    · simp only [hu0, ↓reduceIte]
      calc
        sL 0 + 0 + cycleWeight sL sR (n + 1) * (0 + sR (n + 1))
          = sL 0 + cycleWeight sL sR (n + 1) * sR (n + 1) := by grind only
        _ = (1 + ((-1 : R) ^ (n + 1)) * prodRange (n + 2) (fun e => sL e * sR e)) * sL 0 := by
          rw [hclose]; grind only
    · simp only [hu0, ↓reduceIte]
      grind only

theorem prodRange_const_one :
    ∀ (N : Nat) (fn : Nat → R), (∀ e < N, fn e = 1) → prodRange N fn = 1
  | 0, _, _ => rfl
  | n + 1, fn, h => by
    simp only [prodRange, prodRange_const_one n fn (fun e he => h e (by omega)),
      h n (by omega)]
    grind only

theorem prodRange_even_neg_one :
    ∀ (t : Nat) (fn : Nat → R), (∀ e < 2 * t, fn e = -1) → prodRange (2 * t) fn = 1
  | 0, _, _ => rfl
  | t + 1, fn, h => by
    have heq : 2 * (t + 1) = (2 * t) + 2 := by omega
    rw [heq]
    simp only [prodRange]
    rw [prodRange_even_neg_one t fn (fun e he => h e (by omega)),
        h (2 * t) (by omega), h (2 * t + 1) (by omega)]
    grind only

theorem neg_one_pow_even : ∀ t : Nat, ((-1 : R) ^ (2 * t)) = 1
  | 0 => by grind only
  | t + 1 => by
    have heq : 2 * (t + 1) = 2 * t + 2 := by omega
    rw [heq]
    have hp : (-1 : R) ^ (2 * t + 2) = ((-1 : R) ^ (2 * t)) * ((-1 : R) ^ 2) := by grind only
    rw [hp, neg_one_pow_even t]
    grind only

theorem neg_one_pow_odd : ∀ t : Nat, 1 ≤ t → ((-1 : R) ^ (2 * t - 1)) = -1
  | 0, h => by omega
  | t + 1, _ => by
    have heq : 2 * (t + 1) - 1 = 2 * t + 1 := by omega
    have hp : (-1 : R) ^ (2 * t + 1) = ((-1 : R) ^ (2 * t)) * (-1 : R) := by grind only
    rw [heq, hp, neg_one_pow_even t]
    grind only

theorem path_chain_telescope (p : Nat → Nat) (pL pR : Nat → R) (u : Nat) :
    ∀ (k : Nat),
      (∀ j ≤ k, (pL j) ^ 2 = 1 ∧ (pR j) ^ 2 = 1) →
      sumRange (k + 1) (fun j => pathWeight pL pR j * pathIncidence p pL pR j u) =
        (if u = p 0 then -(1 : R) else 0) + (if u = p (k + 1) then pathWeight pL pR k * pR k else 0)
  | 0, hsigns => by
    rw [sumRange_succ, sumRange_zero]
    unfold pathWeight pathIncidence
    have hp0 : -pL 0 * pL 0 = -(1 : R) := by
      have hs := (hsigns 0 (Nat.le_refl _)).1
      calc
        -pL 0 * pL 0 = -((pL 0) ^ 2) := by grind only
        _ = -(1 : R) := by rw [hs]
    by_cases h0 : u = p 0
    · simp only [h0, ↓reduceIte]
      by_cases h01 : p 0 = p 1 <;> simp only [h01, ↓reduceIte] <;> grind
    · simp only [h0, ↓reduceIte]
      by_cases h1 : u = p 1 <;> simp only [h1, ↓reduceIte] <;> grind only
  | k + 1, hsigns => by
    have ih := path_chain_telescope p pL pR u k (fun j hj => hsigns j (by omega))
    rw [sumRange_succ, ih]
    unfold pathIncidence
    have hpL : (pL (k + 1)) ^ 2 = 1 := (hsigns (k + 1) (Nat.le_refl _)).1
    have hcancel :
        pathWeight pL pR k * pR k + pathWeight pL pR (k + 1) * pL (k + 1) = 0 := by
      simp only [pathWeight]
      calc
        pathWeight pL pR k * pR k + -(pathWeight pL pR k * pR k * pL (k + 1)) * pL (k + 1)
          = pathWeight pL pR k * pR k * (1 - (pL (k + 1)) ^ 2) := by grind only
        _ = 0 := by rw [hpL]; grind only
    by_cases hu1 : u = p (k + 1)
    · simp only [hu1, ↓reduceIte]
      have hmid :
          pathWeight pL pR k * pR k +
            pathWeight pL pR (k + 1) * (pL (k + 1) + if p (k + 1) = p (k + 2) then pR (k + 1) else 0) =
          (pathWeight pL pR k * pR k + pathWeight pL pR (k + 1) * pL (k + 1)) +
            (if p (k + 1) = p (k + 2) then pathWeight pL pR (k + 1) * pR (k + 1) else 0) := by
        by_cases h12 : p (k + 1) = p (k + 2) <;> simp [h12] <;> grind only
      have hassoc :
          (if p (k + 1) = p 0 then -(1 : R) else 0) + pathWeight pL pR k * pR k +
            pathWeight pL pR (k + 1) * (pL (k + 1) + if p (k + 1) = p (k + 2) then pR (k + 1) else 0) =
          (if p (k + 1) = p 0 then -(1 : R) else 0) +
            (pathWeight pL pR k * pR k +
              pathWeight pL pR (k + 1) * (pL (k + 1) + if p (k + 1) = p (k + 2) then pR (k + 1) else 0)) := by
        grind only
      rw [hassoc, hmid, hcancel]
      grind only
    · simp only [hu1, ↓reduceIte]
      by_cases hu2 : u = p (k + 2) <;> simp [hu2] <;> grind only

end SignedCycleTelescopingLemmas

/-- **Theorem 14 (`signed_two_edge_and_even_cycle_elimination_constructive`):**
    Constructive nonzero `L`-annihilating weight vectors over ANY commutative ring `R`
    (`(1 : R) ≠ 0`):
    (1) **Signed 2-Edge Collision (`v_0`):** Given two edges with signs `η_1, η_2 ∈ {±1}`
        (`η_1^2 = 1, η_2^2 = 1`) on `v_0`, weights `w_0 = 1 ≠ 0` and `w_1 = -(η_1 * η_2)` satisfy
        `w_0 * (if u = v_0 then η_1 else 0) + w_1 * (if u = v_0 then η_2 else 0) = 0` for all `u`;
    (2) **General Even-Length Signed Cycle (`2 * t` edges, `t ≥ 1`):**
        - For ANY arbitrary edge-endpoint signs `(sL e, sR e) ∈ {±1}^2`, `cycleWeight sL sR` has
          `cycleWeight sL sR 0 = (1 : R) ≠ 0` and evaluates on ALL vertices `u` to
          `if u = v 0 then (1 - prodRange (2 * t) (fun e => sL e * sR e)) * sL 0 else 0`;
        - Consequently, whenever the cycle is sign-balanced (`prodRange (2 * t) (fun e => sL e * sR e) = 1`,
          which holds unconditionally for arbitrary edge signs `s_e ∈ {±1}` in BOTH additive
          `sL e = s_e, sR e = s_e` and subtractive `sL e = s_e, sR e = -s_e` `2-LP` graphs),
          `cycleWeight sL sR` annihilates ALL large-prime vertices (`= 0` for every `u : Nat`). -/
theorem signed_two_edge_and_even_cycle_elimination_constructive
    {R : Type u} [Lean.Grind.CommRing R] (hone : (1 : R) ≠ 0) :
    (∀ (v0 : Nat) (η1 η2 : R),
      η1 ^ 2 = 1 → η2 ^ 2 = 1 →
      let w0 : R := 1
      let w1 : R := -(η1 * η2)
      w0 ≠ 0 ∧
      ∀ u : Nat,
        w0 * (if u = v0 then η1 else 0) + w1 * (if u = v0 then η2 else 0) = 0) ∧
    (∀ (t : Nat), 1 ≤ t →
      ∀ (v : Nat → Nat) (sL sR : Nat → R),
        (∀ e < 2 * t, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) →
        cycleWeight sL sR 0 ≠ 0 ∧
        (∀ u : Nat,
          sumRange (2 * t) (fun e => cycleWeight sL sR e * cycleIncidence (2 * t) v sL sR e u) =
            if u = v 0 then (1 - prodRange (2 * t) (fun e => sL e * sR e)) * sL 0 else 0) ∧
        (prodRange (2 * t) (fun e => sL e * sR e) = 1 →
          ∀ u : Nat,
            sumRange (2 * t) (fun e => cycleWeight sL sR e * cycleIncidence (2 * t) v sL sR e u) = 0) ∧
        ((∀ e < 2 * t, sL e = sR e) ∨ (∀ e < 2 * t, sR e = - sL e) →
          ∀ u : Nat,
            sumRange (2 * t) (fun e => cycleWeight sL sR e * cycleIncidence (2 * t) v sL sR e u) = 0)) := by
  refine ⟨?_, ?_⟩
  · intro v0 η1 η2 _ hη2
    dsimp only
    refine ⟨hone, ?_⟩
    intro u
    by_cases hu : u = v0
    · simp only [hu, ↓reduceIte]
      calc
        1 * η1 + -(η1 * η2) * η2 = η1 * (1 - η2 ^ 2) := by grind only
        _ = 0 := by rw [hη2]; grind only
    · simp [hu]; grind only
  · intro t ht1 v sL sR hsigns
    have hm2 : 2 ≤ 2 * t := by omega
    have hres_fn :
        ∀ u : Nat,
          sumRange (2 * t) (fun e => cycleWeight sL sR e * cycleIncidence (2 * t) v sL sR e u) =
            if u = v 0 then (1 - prodRange (2 * t) (fun e => sL e * sR e)) * sL 0 else 0 := by
      intro u
      rw [universal_signed_cycle_residual (2 * t) hm2 v sL sR hsigns u,
          neg_one_pow_odd t ht1]
      by_cases hu : u = v 0 <;> simp [hu] <;> grind only
    have hbal_zero :
        prodRange (2 * t) (fun e => sL e * sR e) = 1 →
        ∀ u : Nat,
          sumRange (2 * t) (fun e => cycleWeight sL sR e * cycleIncidence (2 * t) v sL sR e u) = 0 := by
      intro hprod u
      rw [hres_fn u, hprod]
      by_cases hu : u = v 0 <;> simp [hu] <;> grind only
    refine ⟨hone, hres_fn, hbal_zero, ?_⟩
    intro hmodel
    apply hbal_zero
    rcases hmodel with hsame | hopp
    · apply prodRange_const_one
      intro e he
      rw [← hsame e he]
      have hs := (hsigns e he).1
      grind only
    · apply prodRange_even_neg_one
      intro e he
      rw [hopp e he]
      have hs := (hsigns e he).1
      calc
        sL e * -sL e = -((sL e) ^ 2) := by grind only
        _ = -1 := by rw [hs]

/-- **Theorem 15 (`signed_odd_cycle_two_invertible_anchor_elimination`):**
    Over ANY commutative ring `R` where `2` is invertible (`inv2 * (2 : R) = 1`, e.g. `ℤ/rℤ` for
    any odd prime `r`):
    (1) **Odd-Cycle `(2 : R) * L_{v_0}` Isolation & Unique `inv2` Anchor Recovery:**
        On any odd cycle of length `m = 2 * t + 1` (`t ≥ 1`) with `(sL e)^2 = (sR e)^2 = 1` and
        `prodRange (2 * t + 1) (fun e => sL e * sR e) = 1` (e.g. `sL e = sR e ∈ {±1}`),
        `oddAnchorWeight sL sR` has `oddAnchorWeight sL sR 0 = sL 0` (unit!) and satisfies
        `∑_{e < 2t+1} oddAnchorWeight sL sR e * cycleIncidence ... e u = (if u = v 0 then (2 : R) else 0)`
        for ALL `u : Nat`; multiplying by `inv2` isolates `(if u = v 0 then (1 : R) else 0)`!
    (2) **Two Odd Cycles Connected by a Signed Path (`r = 0` Shared Anchor OR `r ≥ 1` Path):**
        Combining Cycle 1 (`m_1 = 2 t_1 + 1` anchored at `v_1 0 = p 0`), an `r`-edge signed path
        `p_0 -> p_1 -> ... -> p_r` (`r ≥ 0`, with `v_1 0 = v_2 0` when `r = 0`, or `p 0 = v_1 0`
        and `p r = v_2 0` when `r ≥ 1`), and Cycle 2 (`m_2 = 2 t_2 + 1` anchored at `v_2 0`) yields
        an explicit nonzero weight combination (`w_first = inv2 * sL1 0 ≠ 0` whenever `(1 : R) ≠ 0`)
        whose net large-prime incidence vanishes identically (`= 0`) at EVERY vertex `u : Nat`. -/
theorem signed_odd_cycle_two_invertible_anchor_elimination
    {R : Type u} [Lean.Grind.CommRing R]
    (hone : (1 : R) ≠ 0) (inv2 : R) (hinv2 : inv2 * (2 : R) = 1) :
    (∀ (t : Nat), 1 ≤ t →
      ∀ (v : Nat → Nat) (sL sR : Nat → R),
        (∀ e < 2 * t + 1, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) →
        prodRange (2 * t + 1) (fun e => sL e * sR e) = 1 →
        (inv2 * oddAnchorWeight sL sR 0) ≠ 0 ∧
        (∀ u : Nat,
          sumRange (2 * t + 1)
            (fun e => oddAnchorWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) =
          if u = v 0 then (2 : R) else 0) ∧
        (∀ u : Nat,
          sumRange (2 * t + 1)
            (fun e => (inv2 * oddAnchorWeight sL sR e) * cycleIncidence (2 * t + 1) v sL sR e u) =
          if u = v 0 then (1 : R) else 0)) ∧
    (∀ (t1 t2 r : Nat), 1 ≤ t1 → 1 ≤ t2 →
      ∀ (v1 v2 p : Nat → Nat) (sL1 sR1 sL2 sR2 pL pR : Nat → R),
        (∀ e < 2 * t1 + 1, (sL1 e) ^ 2 = 1 ∧ (sR1 e) ^ 2 = 1) →
        prodRange (2 * t1 + 1) (fun e => sL1 e * sR1 e) = 1 →
        (∀ e < 2 * t2 + 1, (sL2 e) ^ 2 = 1 ∧ (sR2 e) ^ 2 = 1) →
        prodRange (2 * t2 + 1) (fun e => sL2 e * sR2 e) = 1 →
        (∀ j < r, (pL j) ^ 2 = 1 ∧ (pR j) ^ 2 = 1) →
        (r = 0 → v1 0 = v2 0) →
        (1 ≤ r → p 0 = v1 0 ∧ p r = v2 0) →
        let τ := pathTermSign r pL pR
        (inv2 * oddAnchorWeight sL1 sR1 0) ≠ 0 ∧
        ∀ u : Nat,
          sumRange (2 * t1 + 1)
            (fun e => (inv2 * oddAnchorWeight sL1 sR1 e) * cycleIncidence (2 * t1 + 1) v1 sL1 sR1 e u) +
          sumRange r
            (fun j => pathWeight pL pR j * pathIncidence p pL pR j u) +
          sumRange (2 * t2 + 1)
            (fun e => (-(τ * inv2) * oddAnchorWeight sL2 sR2 e) *
              cycleIncidence (2 * t2 + 1) v2 sL2 sR2 e u) = 0) := by
  have hsingle :
      ∀ (t : Nat), 1 ≤ t →
        ∀ (v : Nat → Nat) (sL sR : Nat → R),
          (∀ e < 2 * t + 1, (sL e) ^ 2 = 1 ∧ (sR e) ^ 2 = 1) →
          prodRange (2 * t + 1) (fun e => sL e * sR e) = 1 →
          (inv2 * oddAnchorWeight sL sR 0) ≠ 0 ∧
          (∀ u : Nat,
            sumRange (2 * t + 1)
              (fun e => oddAnchorWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) =
            if u = v 0 then (2 : R) else 0) ∧
          (∀ u : Nat,
            sumRange (2 * t + 1)
              (fun e => (inv2 * oddAnchorWeight sL sR e) * cycleIncidence (2 * t + 1) v sL sR e u) =
            if u = v 0 then (1 : R) else 0) := by
    intro t ht1 v sL sR hsigns hprod
    have hsL0 : (sL 0) ^ 2 = 1 := (hsigns 0 (by omega)).1
    have hnz : inv2 * oddAnchorWeight sL sR 0 ≠ 0 := by
      intro h0
      have hunit : (inv2 * oddAnchorWeight sL sR 0) * ((2 : R) * sL 0) = 1 := by
        unfold oddAnchorWeight cycleWeight
        calc
          (inv2 * (sL 0 * 1)) * ((2 : R) * sL 0)
            = (inv2 * (2 : R)) * ((sL 0) ^ 2) := by grind only
          _ = 1 := by rw [hinv2, hsL0]; grind only
      rw [h0] at hunit
      exact hone (by grind only)
    have h2 :
        ∀ u : Nat,
          sumRange (2 * t + 1)
            (fun e => oddAnchorWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) =
          if u = v 0 then (2 : R) else 0 := by
      intro u
      have hpull :
          sumRange (2 * t + 1)
            (fun e => oddAnchorWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) =
          sL 0 * sumRange (2 * t + 1)
            (fun e => cycleWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) := by
        rw [← sumRange_smul_left]
        unfold oddAnchorWeight
        exact sumRange_congr _ _ _ (fun _ _ => by grind only)
      rw [hpull, universal_signed_cycle_residual (2 * t + 1) (by omega) v sL sR hsigns u]
      have hsub : 2 * t + 1 - 1 = 2 * t := by omega
      rw [hsub, neg_one_pow_even t, hprod]
      by_cases hu : u = v 0
      · simp only [hu, ↓reduceIte]
        calc
          sL 0 * ((1 + 1 * 1) * sL 0) = (2 : R) * ((sL 0) ^ 2) := by grind only
          _ = (2 : R) := by rw [hsL0]; grind only
      · simp [hu]; grind only
    refine ⟨hnz, h2, ?_⟩
    intro u
    have hpull :
        sumRange (2 * t + 1)
          (fun e => (inv2 * oddAnchorWeight sL sR e) * cycleIncidence (2 * t + 1) v sL sR e u) =
        inv2 * sumRange (2 * t + 1)
          (fun e => oddAnchorWeight sL sR e * cycleIncidence (2 * t + 1) v sL sR e u) := by
      rw [← sumRange_smul_left]
      exact sumRange_congr _ _ _ (fun _ _ => by grind only)
    rw [hpull, h2 u]
    by_cases hu : u = v 0
    · simp only [hu, ↓reduceIte, hinv2]
    · simp [hu]; grind only
  refine ⟨hsingle, ?_⟩
  intro t1 t2 r ht1 ht2 v1 v2 p sL1 sR1 sL2 sR2 pL pR hs1 hp1 hs2 hp2 hsp hr0 hr1
  dsimp only
  rcases hsingle t1 ht1 v1 sL1 sR1 hs1 hp1 with ⟨hnz1, _, hunit1⟩
  rcases hsingle t2 ht2 v2 sL2 sR2 hs2 hp2 with ⟨_, htwo2, _⟩
  refine ⟨hnz1, ?_⟩
  intro u
  rw [hunit1 u]
  have hc2 :
      sumRange (2 * t2 + 1)
        (fun e => (-(pathTermSign r pL pR * inv2) * oddAnchorWeight sL2 sR2 e) *
          cycleIncidence (2 * t2 + 1) v2 sL2 sR2 e u) =
      if u = v2 0 then -(pathTermSign r pL pR) else 0 := by
    have hpull :
        sumRange (2 * t2 + 1)
          (fun e => (-(pathTermSign r pL pR * inv2) * oddAnchorWeight sL2 sR2 e) *
            cycleIncidence (2 * t2 + 1) v2 sL2 sR2 e u) =
        (-(pathTermSign r pL pR * inv2)) * sumRange (2 * t2 + 1)
          (fun e => oddAnchorWeight sL2 sR2 e * cycleIncidence (2 * t2 + 1) v2 sL2 sR2 e u) := by
      rw [← sumRange_smul_left]
      exact sumRange_congr _ _ _ (fun _ _ => by grind only)
    rw [hpull, htwo2 u]
    by_cases hu2 : u = v2 0
    · simp only [hu2, ↓reduceIte]
      calc
        -(pathTermSign r pL pR * inv2) * (2 : R)
          = -(pathTermSign r pL pR * (inv2 * (2 : R))) := by grind only
        _ = -(pathTermSign r pL pR) := by rw [hinv2]; grind only
    · simp [hu2]; grind only
  rw [hc2]
  cases r with
  | zero =>
    have hv12 : v1 0 = v2 0 := hr0 rfl
    rw [hv12, sumRange_zero]
    unfold pathTermSign
    by_cases hu : u = v2 0 <;> simp [hu] <;> grind only
  | succ k =>
    rcases hr1 (by omega) with ⟨hp_start, hp_end⟩
    rw [path_chain_telescope p pL pR u k (fun j hj => hsp j (by omega)), hp_start, hp_end]
    unfold pathTermSign
    by_cases hu1 : u = v1 0 <;> by_cases hu2 : u = v2 0 <;> simp [hu1, hu2] <;> grind only

/-- **Theorem 16 (`two_core_peeling_preserves_l_kernel_and_backsub`):**
    Certifies `2`-core leaf peeling and back-substitution over ANY commutative ring `R`:
    Suppose large-prime vertex `v_star < f_L` appears in relation `e_star < K` with unit incidence
    `u : R` (`u_inv * u = 1`, e.g. `u ∈ {±1}`) and has incidence `0` in every other relation
    `e < K` (`e ≠ e_star → η e v_star = 0`):
    (1) **Exact `2`-Core Kernel Preservation:** Every `L`-annihilating weight vector `w`
        (`∀ v < f_L, ∑_{e < K} w_e * η_{e, v} = 0`) satisfies `w e_star = 0`, and conversely any
        weight vector `w` with `w e_star = 0` that annihilates all `v ≠ v_star` annihilates ALL
        `v < f_L`;
    (2) **Unique Back-Substitution of `L v_star`:** Whenever `(x, ℓ, L)` satisfies relation `e_star`,
        `L v_star` equals the explicit closed formula
        `u_inv * (a e_star + b e_star * x - ∑_{i < f_S} c_{e_star, i} ℓ_i - ∑_{v < f_L, v ≠ v_star} η_{e_star, v} L_v)`,
        and any two assignments `L₁, L₂` agreeing on `v ≠ v_star` that both satisfy relation `e_star`
        satisfy `L₁ v_star = L₂ v_star`. -/
theorem two_core_peeling_preserves_l_kernel_and_backsub
    {R : Type u} [Lean.Grind.CommRing R]
    (K f_S f_L e_star v_star : Nat)
    (he_star : e_star < K) (hv_star : v_star < f_L)
    (η : Nat → Nat → R) (u u_inv : R)
    (hunit : u_inv * u = 1)
    (hinc_star : η e_star v_star = u)
    (hinc_other : ∀ e < K, e ≠ e_star → η e v_star = 0) :
    (∀ w : Nat → R,
      ((∀ v < f_L, sumRange K (fun e => w e * η e v) = 0) → w e_star = 0) ∧
      ((w e_star = 0 ∧ ∀ v < f_L, v ≠ v_star → sumRange K (fun e => w e * η e v) = 0) →
        ∀ v < f_L, sumRange K (fun e => w e * η e v) = 0)) ∧
    (∀ (a b : Nat → R) (c : Nat → Nat → R) (x : R) (ℓ L : Nat → R),
      a e_star + b e_star * x =
        sumRange f_S (fun i => c e_star i * ℓ i) + sumRange f_L (fun v => η e_star v * L v) →
      L v_star =
        u_inv * (a e_star + b e_star * x -
          sumRange f_S (fun i => c e_star i * ℓ i) -
          sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v))) ∧
    (∀ (a b : Nat → R) (c : Nat → Nat → R) (x : R) (ℓ L1 L2 : Nat → R),
      (∀ v < f_L, v ≠ v_star → L1 v = L2 v) →
      a e_star + b e_star * x =
        sumRange f_S (fun i => c e_star i * ℓ i) + sumRange f_L (fun v => η e_star v * L1 v) →
      a e_star + b e_star * x =
        sumRange f_S (fun i => c e_star i * ℓ i) + sumRange f_L (fun v => η e_star v * L2 v) →
      L1 v_star = L2 v_star) := by
  have hcol_eval :
      ∀ w : Nat → R, sumRange K (fun e => w e * η e v_star) = w e_star * u := by
    intro w
    have hrew :
        sumRange K (fun e => w e * η e v_star) =
          sumRange K (fun e => if e = e_star then w e_star * u else 0) := by
      apply sumRange_congr
      intro e he
      by_cases heq : e = e_star
      · subst heq; simp [hinc_star]
      · simp [heq, hinc_other e he heq]; grind only
    rw [hrew]
    exact sumRange_single (w e_star * u) he_star
  have hback :
      ∀ (a b : Nat → R) (c : Nat → Nat → R) (x : R) (ℓ L : Nat → R),
        a e_star + b e_star * x =
          sumRange f_S (fun i => c e_star i * ℓ i) + sumRange f_L (fun v => η e_star v * L v) →
        L v_star =
          u_inv * (a e_star + b e_star * x -
            sumRange f_S (fun i => c e_star i * ℓ i) -
            sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v)) := by
    intro a b c x ℓ L hrel
    have hsplit_L :
        sumRange f_L (fun v => η e_star v * L v) =
          u * L v_star + sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v) := by
      calc
        sumRange f_L (fun v => η e_star v * L v)
          = sumRange f_L (fun v =>
              (if v = v_star then u * L v_star else 0) +
              (if v = v_star then 0 else η e_star v * L v)) := by
            apply sumRange_congr
            intro v _
            by_cases hv : v = v_star
            · subst hv; simp [hinc_star]; grind only
            · simp [hv]; grind only
        _ = sumRange f_L (fun v => if v = v_star then u * L v_star else 0) +
            sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v) :=
            sumRange_add f_L _ _
        _ = u * L v_star + sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v) := by
            rw [sumRange_single (u * L v_star) hv_star]
    rw [hsplit_L] at hrel
    have hiso :
        u * L v_star =
          a e_star + b e_star * x -
            sumRange f_S (fun i => c e_star i * ℓ i) -
            sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L v) := by
      grind only
    rw [← hiso]
    calc
      L v_star = (u_inv * u) * L v_star := by rw [hunit]; grind only
      _ = u_inv * (u * L v_star) := by grind only
  refine ⟨?_, hback, ?_⟩
  · intro w
    constructor
    · intro hker
      have hv0 := hker v_star hv_star
      rw [hcol_eval w] at hv0
      calc
        w e_star = w e_star * (u * u_inv) := by
          have hu2 : u * u_inv = 1 := by grind only
          rw [hu2]; grind only
        _ = (w e_star * u) * u_inv := by grind only
        _ = 0 := by rw [hv0]; grind only
    · rintro ⟨hw0, hrest⟩ v hv
      by_cases heq : v = v_star
      · subst heq
        rw [hcol_eval w, hw0]
        grind only
      · exact hrest v hv heq
  · intro a b c x ℓ L1 L2 hagree hrel1 hrel2
    rw [hback a b c x ℓ L1 hrel1, hback a b c x ℓ L2 hrel2]
    have hrest_eq :
        sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L1 v) =
        sumRange f_L (fun v => if v = v_star then 0 else η e_star v * L2 v) := by
      apply sumRange_congr
      intro v hv
      by_cases heq : v = v_star
      · simp [heq]
      · simp [heq, hagree v hv heq]
    rw [hrest_eq]

end P256BipartiteSemaevAnd2LP.BipartiteMultiRadixAnd2LPCycleSoundness
