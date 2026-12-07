import Mathlib.Tactic

/-!
Algebraic obligations for Protocol 014.  The statements below certify the
Dickson/Newton recurrence, its denominator-cleared homogeneous form, and the
product-one/trace-two implication used by the pair-pencil candidate.  They do
not certify the polynomial implementation, empirical witness sets, operation
counts, or an ECDLP complexity claim.
-/

namespace PairPencilDickson

variable {K : Type*} [Field K]

def dicksonPair (S P : K) : Nat → K × K
  | 0 => (2, S)
  | n + 1 =>
      let previous := dicksonPair S P n
      (previous.2, S * previous.2 - P * previous.1)

def dickson (S P : K) (n : Nat) : K := (dicksonPair S P n).1

theorem dicksonPair_roots (alpha beta : K) : ∀ n,
    dicksonPair (alpha + beta) (alpha * beta) n =
      (alpha ^ n + beta ^ n, alpha ^ (n + 1) + beta ^ (n + 1)) := by
  intro n
  induction n with
  | zero =>
      apply Prod.ext
      · simp [dicksonPair]
        ring
      · simp [dicksonPair]
  | succ n ih =>
      simp only [dicksonPair, ih]
      apply Prod.ext
      · simp
      · ring

theorem dickson_roots (alpha beta : K) (n : Nat) :
    dickson (alpha + beta) (alpha * beta) n = alpha ^ n + beta ^ n := by
  simpa [dickson] using congrArg Prod.fst (dicksonPair_roots alpha beta n)

def homogeneousPair (L M C : K) : Nat → K × K
  | 0 => (2, -M)
  | n + 1 =>
      let previous := homogeneousPair L M C n
      (previous.2, (-M) * previous.2 - C * L * previous.1)

def homogeneousDickson (L M C : K) (n : Nat) : K :=
  (homogeneousPair L M C n).1

theorem homogeneousPair_eq_scaled
    (L M C S P : K) (hM : -M = L * S) (hC : C = L * P) : ∀ n,
    homogeneousPair L M C n =
      (L ^ n * dickson S P n, L ^ (n + 1) * dickson S P (n + 1)) := by
  intro n
  induction n with
  | zero =>
      simp [homogeneousPair, dickson, dicksonPair, hM]
  | succ n ih =>
      simp only [homogeneousPair, ih]
      apply Prod.ext
      · simp
      · rw [hM, hC]
        simp only [dickson, dicksonPair]
        ring

theorem homogeneousDickson_eq_scaled
    (L M C S P : K) (hM : -M = L * S) (hC : C = L * P) (n : Nat) :
    homogeneousDickson L M C n = L ^ n * dickson S P n := by
  simpa [homogeneousDickson] using
    congrArg Prod.fst (homogeneousPair_eq_scaled L M C S P hM hC n)

theorem product_one_trace_two (z w : K)
    (hprod : z * w = 1) (htrace : z + w = 2) : z = 1 ∧ w = 1 := by
  have hfactor : (z - 1) * (w - 1) = 0 := by
    calc
      (z - 1) * (w - 1) = z * w - (z + w) + 1 := by ring
      _ = 0 := by rw [hprod, htrace]; ring
  rcases mul_eq_zero.mp hfactor with hz | hw
  · have hz1 : z = 1 := sub_eq_zero.mp hz
    constructor
    · exact hz1
    · rw [hz1] at hprod
      simpa using hprod
  · have hw1 : w = 1 := sub_eq_zero.mp hw
    constructor
    · rw [hw1] at hprod
      simpa using hprod
    · exact hw1

theorem nth_powers_one_of_product_and_dickson
    (alpha beta : K) (n : Nat)
    (hprod : (alpha * beta) ^ n = 1)
    (htrace : dickson (alpha + beta) (alpha * beta) n = 2) :
    alpha ^ n = 1 ∧ beta ^ n = 1 := by
  apply product_one_trace_two (alpha ^ n) (beta ^ n)
  · simpa [mul_pow] using hprod
  · rw [← dickson_roots alpha beta n]
    exact htrace

#print axioms dicksonPair_roots
#print axioms dickson_roots
#print axioms homogeneousPair_eq_scaled
#print axioms homogeneousDickson_eq_scaled
#print axioms product_one_trace_two
#print axioms nth_powers_one_of_product_and_dickson

end PairPencilDickson
