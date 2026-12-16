import Source
import Simulation

namespace CostBridge
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib Factoring.Aux.SProg

/-- Three times the fee of the literals with indices strictly below n. -/
def total (n : ℕ) := n * (n-1) * (n+4)

theorem step (n : ℕ) : total (n+1) = total n + 3*(n*(n+3)) := by
  cases n with
  | zero => rfl
  | succ m => simp only [total, Nat.add_sub_cancel]; ring

theorem mono {a b : ℕ} (ab : a ≤ b) : total a ≤ total b := by
  induction ab with
  | refl => exact le_rfl
  | step _ ih => rw [step]; exact ih.trans (Nat.le_add_right _ _)

/-- Characterize the source syntax at positive indices. No condition on
index zero or on any answer-producing command is needed. -/
def Shape (o : ℕ) (D leaf : ℕ → Cmd) : Prop :=
  ∀ k, D (k+1) = .seq (.setK (o+22) k) (.ifLt o (o+22) (D k) (leaf k))

theorem selection {o : ℕ} {D leaf : ℕ → Cmd} (shape : Shape o D leaf)
    (T : ℕ) (st : St) (valid : st.sc o < T) :
    total T ≤ total (st.sc o) + 3 * sourceFee (D T) st := by
  induction T generalizing st with
  | zero => omega
  | succ k ih =>
    have same : (st.setSc (o+22) k).sc o = st.sc o := by
      simp [St.setSc, Function.update_of_ne]
    rw [step, shape k, sourceFee, sourceFee, Cmd.run_setK, sourceFee]
    simp only [same, St.setSc_sc, Function.update_self]
    by_cases lt : st.sc o < k
    · rw [ite_eq_left lt]
      have h := ih (st.setSc (o+22) k) (by rwa [same])
      rw [same] at h
      omega
    · rw [ite_eq_right lt]
      have h : total k = total (st.sc o) := congrArg total (by omega)
      omega

def guard (o T : ℕ) (D : ℕ → Cmd) (after long : Cmd) : Cmd :=
  .seq (.setK (o+22) T) (.ifLt o (o+22) (.seq (D T) after) long)

theorem guarded {o : ℕ} {D leaf : ℕ → Cmd} (shape : Shape o D leaf)
    (T : ℕ) (after long : Cmd) (st : St) (valid : st.sc o < T) :
    total (T+1) ≤ total (st.sc o) + 3 * sourceFee (guard o T D after long) st := by
  have same : (st.setSc (o+22) T).sc o = st.sc o := by
    simp [St.setSc, Function.update_of_ne]
  have h := selection shape T (st.setSc (o+22) T) (by rwa [same])
  rw [same] at h
  rw [step, guard, sourceFee, sourceFee, Cmd.run_setK, sourceFee]
  have eq : (st.setSc (o+22) T).sc (o+22) = T := by simp [St.setSc]
  rw [same, eq, ite_eq_left valid, sourceFee]
  dsimp only
  omega

/-- The two gates may reject to arbitrary outputs. Every part of the
front end, including parsing and framing, has unrestricted source code. -/
structure Front where
  check : Cmd
  reject : Cmd
  parse : Cmd
  lengthTest : Cmd
  overlong : Cmd
  prepare : Cmd
  frame : Cmd

def Front.wrap (f : Front) (tail : Cmd) : Cmd :=
  .seq f.check (.ifZero 10 f.reject (.seq f.parse
    (.seq f.lengthTest (.ifZero 3 f.overlong (.seq f.prepare (.seq f.frame tail))))))

def next (c : Cmd) (s : St) := (Cmd.run c s).1

def Front.passed (f : Front) (s : St) : St := next f.lengthTest (next f.parse (next f.check s))

def Front.ready (f : Front) (s : St) : St := next f.frame (next f.prepare (f.passed s))

theorem front (f : Front) (tail : Cmd) (st : St)
    (first : (next f.check st).sc 10 ≠ 0) (second : (f.passed st).sc 3 ≠ 0) :
    sourceFee tail (f.ready st) ≤ sourceFee (f.wrap tail) st := by
  unfold Front.ready Front.passed next at *
  rw [Front.wrap, sourceFee, sourceFee, ite_eq_right first, sourceFee, sourceFee,
      sourceFee, ite_eq_right second, sourceFee, sourceFee]
  omega

def threshold : ℕ := 54698721961685319700451426304
def minimum : ℕ := 54551950417017657492652473411136197066278322188710886167748612297582611913737652632160

theorem finite :
    threshold = max (18*7^2 + 3*7 + 1) (4*(1544832*7)^4) ∧ 376 < threshold ∧
    total (threshold+1) = total 376 + 3*minimum := by decide

/-- The gate obligations concern the actual source state, not time,
the number of visits or the correctness of a single lookup answer. -/
theorem sourceBound (f : Front) {D leaf : ℕ → Cmd} (shape : Shape 1400 D leaf)
    (after long : Cmd) (xs : List Bool)
    (first : (next f.check (St.init xs)).sc 10 ≠ 0)
    (second : (f.passed (St.init xs)).sc 3 ≠ 0)
    (short : (f.ready (St.init xs)).sc 1400 ≤ 376) :
    minimum ≤ fee (wrapFn (f.wrap (guard 1400 threshold D after long)) 2)
      (startingMemory xs) := by
  refine le_trans ?_ (wrapper _ _ _)
  refine le_trans ?_ (front _ _ _ first second)
  have h := guarded shape threshold after long _ (lt_of_le_of_lt short finite.2.1)
  have e := finite.2.2
  have m := mono short
  omega

end CostBridge
#print axioms CostBridge.step
#print axioms CostBridge.mono
#print axioms CostBridge.selection
#print axioms CostBridge.guarded
#print axioms CostBridge.front
#print axioms CostBridge.finite
#print axioms CostBridge.sourceBound
