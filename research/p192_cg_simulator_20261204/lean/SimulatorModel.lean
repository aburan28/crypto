/-
# The model instantiation: `hsucc` grounded, the grid bound assembled

`SimulatorBound.simulator_bound` proves the counting theorem from two
hypotheses: `hbad` (per coin sequence, the bad predicate holds for at
most `K` scalars — Lemma D's fiber arithmetic) and `hsucc` (success
implies a coincidence or a blind match of the coin-measurable output
— Lemma C's coupling).

This file grounds `hsucc` for the model and assembles the full grid
bound in core Lean 4:

- `coincFreeB`: a computable Bool mirror of `CoincidenceFree`
  (`coincFreeB_iff`: they agree), so the bad predicate of the counting
  theorem is a decision procedure;
- `succB`/`badB`/`outVal`: the model's success, bad, and output
  functions — coins `ω` (a fresh-token source), adversary `adv`, final
  guess `guess : List Token → Nat`, the run from `SimulatorRun`:
  success = the guess after the TRUE process's transcript at scalar
  `u` equals `u`; output = the guess after the MASTER process's
  transcript (D-free by construction — `eqvMaster` ignores the
  scalar);
- `hsucc_model`: **exactly the counting theorem's `hsucc` hypothesis**
  — success at `u` implies a coincidence at `u` or the master output
  equals `u`. On the coincidence-free event, `run_coupling_model`
  makes the true and master transcripts identical, so the guess is
  the master's D-free value and matching `u` is the blind match; off
  the event, it is the coincidence;
- `simulator_bound_model`: the assembled grid bound — over
  (coins x scalars), successes number at most `(K + 1) * |Ωs|`, with
  `hbad` the single remaining hypothesis (the K-bound on coincidence
  counts, i.e. Lemma D's linear-condition decomposition of `badB`).
-/
import SimulatorBound
import SimulatorRun

namespace SimulatorModel

open SimulatorLemmaC
open SimulatorRun

variable {Ω Token : Type}

/-! ## The bad predicate, computably -/

/-- Bool mirror of `CoincidenceFree`: every same-curve pair with equal
values is a duplicate pair, and only zero labels vanish. -/
def coincFreeB (N u : Nat) (L : List Tri) : Bool :=
  L.all (fun x => L.all (fun y =>
      decide (x.c = y.c ∧ val N u x = val N u y → x.a = y.a ∧ x.b = y.b)))
  && L.all (fun x =>
      decide (val N u x = 0 → x.a % N = 0 ∧ x.b % N = 0))

/-- The mirror agrees with the Prop. -/
theorem coincFreeB_iff (N u : Nat) (L : List Tri) :
    coincFreeB N u L = true ↔ CoincidenceFree N u L := by
  constructor
  · intro h
    have hpair := (Bool.and_eq_true _ _).mp h
    constructor
    · intro x hx y hy hp
      have hd := of_decide_eq_true
        (List.all_eq_true.mp (List.all_eq_true.mp hpair.1 x hx) y hy)
      exact hd hp
    · intro x hx hv
      have hd := of_decide_eq_true ((List.all_eq_true.mp hpair.2) x hx)
      exact hd hv
  · intro h
    obtain ⟨h1, h2⟩ := h
    refine (Bool.and_eq_true _ _).mpr
      ⟨List.all_eq_true.mpr ?_, List.all_eq_true.mpr ?_⟩
    · intro x hx
      refine List.all_eq_true.mpr ?_
      intro y hy
      exact decide_eq_true (h1 x hx y hy)
    · intro x hx
      exact decide_eq_true (h2 x hx)

/-- The model's bad predicate: a coincidence at `u` (independent of
the coins — labels and scalar only). -/
def badB (N : Nat) (L : List Tri) (u : Nat) : Bool :=
    !coincFreeB N u L

theorem badB_true_iff (N : Nat) (L : List Tri) (u : Nat) :
    badB N L u = true ↔ ¬ CoincidenceFree N u L := by
  constructor
  · intro h hcf
    have htrue : coincFreeB N u L = true := (coincFreeB_iff N u L).mpr hcf
    simp [badB, htrue] at h
  · intro h
    have hfalse : coincFreeB N u L = false := by
      cases hb : coincFreeB N u L with
      | false => rfl
      | true => exact absurd ((coincFreeB_iff N u L).mp hb) h
    simp [badB, hfalse]

/-! ## The model's success and output -/

/-- Success: the final guess after the TRUE process's transcript at
scalar `u` equals `u`. -/
def succB (N : Nat) (coinsOf : Ω → Nat → Token) (adv : List Token → Tri)
    (guess : List Token → Nat) (fuel : Nat) (ω : Ω) (u : Nat) : Bool :=
  decide (guess (run (eqvTrue N u) (coinsOf ω) adv fuel) = u)

/-- The coin-measurable output: the final guess after the MASTER
process's transcript — D-free by construction (`eqvMaster` ignores
the scalar). -/
def outVal (coinsOf : Ω → Nat → Token) (adv : List Token → Tri)
    (guess : List Token → Nat) (fuel : Nat) (ω : Ω) : Nat :=
  guess (run eqvMaster (coinsOf ω) adv fuel)

/-! ## `hsucc` grounded -/

/-- **The counting theorem's `hsucc` hypothesis, for the model**:
success at `u` implies a coincidence at `u` or a blind match of the
master output. On the coincidence-free event the true and master
transcripts coincide (`run_coupling_model`), so the guess equals the
master's D-free value and matching `u` IS the blind match; off the
event it is the coincidence. -/
theorem hsucc_model (N : Nat) (coinsOf : Ω → Nat → Token)
    (adv : List Token → Tri) (guess : List Token → Nat) (fuel : Nat)
    (L : List Tri) (hadv : ∀ ts, adv ts ∈ L) (ω : Ω) (u : Nat)
    (hs : succB N coinsOf adv guess fuel ω u = true) :
    badB N L u = true ∨ outVal coinsOf adv guess fuel ω = u := by
  by_cases hcf : CoincidenceFree N u L
  · right
    have h : guess (run (eqvTrue N u) (coinsOf ω) adv fuel) = u :=
      of_decide_eq_true hs
    rw [run_coupling_model N u L (coinsOf ω) adv hcf hadv fuel] at h
    exact h
  · left
    exact (badB_true_iff N L u).mpr hcf

/-! ## The assembled grid bound -/

/-- **The simulator bound for the model**: over the full
(coins x scalars) grid, successes number at most `(K + 1) * |Ωs|`,
given `hbad` — per coin sequence, at most `K` scalars suffer a
coincidence. `hbad` is the single remaining hypothesis (Lemma D's
linear-condition decomposition of `badB`). -/
theorem simulator_bound_model (N : Nat) (coinsOf : Ω → Nat → Token)
    (adv : List Token → Tri) (guess : List Token → Nat) (fuel : Nat)
    (L : List Tri) (hadv : ∀ ts, adv ts ∈ L)
    (Ωs : List Ω) (Us : List Nat) (K : Nat) (hU : Us.Nodup)
    (hbad : ∀ ω ∈ Ωs, Us.countP (fun u => badB N L u) ≤ K) :
    (SimulatorBound.grid Ωs Us).countP
        (fun p => succB N coinsOf adv guess fuel p.1 p.2)
      ≤ (K + 1) * Ωs.length :=
  SimulatorBound.simulator_bound (outVal coinsOf adv guess fuel)
    (fun _ u => badB N L u) (fun ω u => succB N coinsOf adv guess fuel ω u)
    Ωs Us K hU hbad
    (fun ω _ u _ hs => hsucc_model N coinsOf adv guess fuel L hadv ω u hs)

end SimulatorModel
