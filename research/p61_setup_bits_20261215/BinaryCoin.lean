import Mathlib.Algebra.Order.Archimedean.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SetupBits.Coin

/-- A fair bit selects either this terminal outcome or continuation.
At both endpoints we keep the continuation branch. -/
def digit (p : ℚ) : ℚ := if p < 1/2 then 0 else 1

def step (p : ℚ) : ℚ := 2*p - digit p

def residue (p : ℚ) : ℕ → ℚ
  | 0 => p
  | n+1 => residue (step p) n

/-- Probability already accepted after at most n bits. -/
def cut (p : ℚ) : ℕ → ℚ
  | 0 => 0
  | n+1 => (digit p + cut (step p) n) / 2

def reject (p : ℚ) : ℕ → ℚ
  | 0 => 0
  | n+1 => (1 - digit p + reject (step p) n) / 2

def tail : ℕ → ℚ
  | 0 => 1
  | n+1 => tail n / 2

/-- One bit on every nonempty budget, then the residual budget on one child. -/
def bits : ℕ → ℚ
  | 0 => 0
  | n+1 => 1 + bits n / 2

theorem bounded (p : ℚ) (n : ℕ) (lo : 0 ≤ p) (hi : p ≤ 1) :
    0 ≤ residue p n ∧ residue p n ≤ 1 := by
  induction n generalizing p with
  | zero => exact ⟨lo, hi⟩
  | succ n ih =>
    apply ih (step p) <;> unfold step digit <;> split <;> linarith

theorem exactTail (n : ℕ) : tail n = (1/2 : ℚ)^n := by
  induction n with
  | zero => simp [tail]
  | succ n ih => rw [tail, ih, pow_succ]; ring

theorem exactBits (n : ℕ) : bits n = 2*(1-tail n) := by
  induction n with
  | zero => simp [bits, tail]
  | succ n ih => rw [bits, ih, tail]; ring

theorem exactCut (p : ℚ) (n : ℕ) : cut p n + tail n * residue p n = p := by
  induction n generalizing p with
  | zero => simp [cut, tail, residue]
  | succ n ih =>
    have h := ih (step p)
    rw [cut, tail, residue]
    calc
      _ = (digit p + (cut (step p) n + tail n * residue (step p) n)) / 2 := by ring
      _ = p := by rw [h, step]; ring

theorem total (p : ℚ) (n : ℕ) : cut p n + reject p n + tail n = 1 := by
  induction n generalizing p with
  | zero => simp [cut, reject, tail]
  | succ n ih =>
    rw [cut, reject, tail]
    linarith [ih (step p)]

theorem probabilities (p : ℚ) (n : ℕ) : 0 ≤ cut p n ∧ 0 ≤ reject p n ∧ 0 ≤ tail n := by
  induction n generalizing p with
  | zero => simp [cut, reject, tail]
  | succ n ih =>
    obtain ⟨a,b,c⟩ := ih (step p)
    have d : 0 ≤ digit p ∧ digit p ≤ 1 := by unfold digit; split <;> norm_num
    rw [cut, reject, tail]
    exact ⟨by linarith, by linarith, by linarith⟩

/-- Unresolved mass bounds the acceptance error, even for p = 0 or 1. -/
theorem error (p : ℚ) (n : ℕ) (lo : 0 ≤ p) (hi : p ≤ 1) :
    0 ≤ p - cut p n ∧ p - cut p n ≤ tail n := by
  have t := (probabilities p n).2.2
  obtain ⟨a,b⟩ := bounded p n lo hi
  rw [show p - cut p n = tail n * residue p n by linarith [exactCut p n]]
  exact ⟨mul_nonneg t a, mul_le_of_le_one_right t b⟩

/-- One cutoff works for all subsequent depths and every probability.
The probability of nontermination tends to zero, and the expected cost to two bits. -/
theorem limits (ε : ℚ) (pos : 0 < ε) : ∃ N : ℕ, ∀ n ≥ N,
    tail n < ε ∧ (0 ≤ 2 - bits n ∧ 2 - bits n < ε) ∧
    ∀ p : ℚ, 0 ≤ p → p ≤ 1 →
      (0 ≤ p - cut p n ∧ p - cut p n < ε) ∧
      (0 ≤ 1 - p - reject p n ∧ 1 - p - reject p n < ε) := by
  obtain ⟨N,hN⟩ := exists_pow_lt_of_lt_one (show 0 < ε/2 by linarith)
    (show (1/2 : ℚ) < 1 by norm_num)
  refine ⟨N, fun n hn => ?_⟩
  have h : tail n < ε/2 := by
    rw [exactTail]
    exact lt_of_le_of_lt (pow_le_pow_of_le_one (by norm_num) (by norm_num) hn) hN
  have nn := (probabilities 0 n).2.2
  refine ⟨by linarith, ?_, fun p lo hi => ?_⟩
  · rw [exactBits]
    constructor <;> linarith
  · obtain ⟨a,b⟩ := error p n lo hi
    have all := total p n
    exact ⟨⟨a, by linarith⟩, ⟨by linarith, by linarith⟩⟩

end SetupBits.Coin

#print axioms SetupBits.Coin.bounded
#print axioms SetupBits.Coin.exactTail
#print axioms SetupBits.Coin.exactBits
#print axioms SetupBits.Coin.exactCut
#print axioms SetupBits.Coin.total
#print axioms SetupBits.Coin.probabilities
#print axioms SetupBits.Coin.error
#print axioms SetupBits.Coin.limits
