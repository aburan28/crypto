/-
# The adaptive run-induction for Lemma C

`SimulatorLemmaC.coupling` proves the per-step merge agreement
NON-adaptively: one fixed label list, the whole assignment compared at
once. PROOF.md's Lemma C needs the adaptive form: an adversary that
consumes the token transcript step-by-step and chooses its next query
as a function of the tokens seen so far.

The deterministic content of that run induction is finitary and is
what this file proves in core Lean 4:

- `step`/`runAux`/`run`: the adaptive loop — at each step the
  adversary's next query is `adv transcript-so-far`; it receives the
  token of the first earlier accumulator match under `eqv`, else a
  fresh token (index = accumulator length) from the SHARED `fresh`
  sequence — the coupled coins;
- `step_mem`: the accumulator's entries stay inside the query
  universe `L0` when the adversary queries inside `L0`;
- `runAux_congr` (**the adaptive coupling**): if the adversary
  unconditionally queries inside a list `L0`, and two equivalences
  agree pairwise on `L0`, then the two processes produce the IDENTICAL
  full transcript — induction on the step count, each step reusing
  the find-congruence on the accumulator (whose entries all stay in
  `L0`);
- the model corollary `run_coupling_model`: with `eqvTrue N u`
  (Lemma B's merge rule) vs `eqvMaster` (duplicates) on a
  `CoincidenceFree N u` label list, the true and master adaptive
  transcripts coincide — the run induction of PROOF.md's Lemma C on
  the no-coincidence event `G_u`.

What still remains toward `hsucc` is only the final probabilistic
step: relating the master process's success probability to the
`1/(N-1)` term over the coin space (the counting is already
machine-checked as `SimulatorBound.probability_corollary`); the
adversary's run itself is now fully grounded deterministically.
-/
import SimulatorLemmaC

namespace SimulatorRun

open SimulatorLemmaC

section Generic

variable {T Token : Type}

/-- One step: query `q` gets the token of the first earlier
accumulator match under `eqv`, else a fresh token from the shared
sequence. -/
def step (eqv : T → T → Bool) (fresh : Nat → Token) (q : T)
    (acc : List (T × Token)) : List (T × Token) :=
  match acc.find? (fun p => eqv q p.1) with
  | some (_, tok) => acc ++ [(q, tok)]
  | none => acc ++ [(q, fresh acc.length)]

/-- The adaptive run: `fuel` steps, each query chosen by the adversary
from the transcript so far. Returns the accumulator; the TRANSCRIPT is
its token projection. -/
def runAux (eqv : T → T → Bool) (fresh : Nat → Token)
    (adv : List Token → T) : Nat → List (T × Token) → List (T × Token)
  | 0, acc => acc
  | fuel + 1, acc =>
      runAux eqv fresh adv fuel (step eqv fresh (adv (acc.map Prod.snd)) acc)

/-- The adaptive token transcript. -/
def run (eqv : T → T → Bool) (fresh : Nat → Token)
    (adv : List Token → T) (fuel : Nat) : List Token :=
  (runAux eqv fresh adv fuel []).map Prod.snd

/-- The accumulator's entries stay inside the query universe `L0`
when the adversary queries inside `L0` and the accumulator starts
there. -/
private theorem step_mem (eqv : T → T → Bool) (fresh : Nat → Token)
    (L0 : List T) (q : T) (hq : q ∈ L0) :
    ∀ (acc : List (T × Token)), (∀ p ∈ acc, p.1 ∈ L0) →
      ∀ r ∈ step eqv fresh q acc, r.1 ∈ L0 := by
  intro acc hacc r hr
  unfold step at hr
  cases h : acc.find? (fun p => eqv q p.1) with
  | some p =>
      have hr' : r ∈ acc ++ [(q, p.2)] := by rw [h] at hr; exact hr
      rcases List.mem_append.mp hr' with hm | hm
      · exact hacc r hm
      · rw [List.mem_singleton.mp hm]
        exact hq
  | none =>
      have hr' : r ∈ acc ++ [(q, fresh acc.length)] := by rw [h] at hr; exact hr
      rcases List.mem_append.mp hr' with hm | hm
      · exact hacc r hm
      · rw [List.mem_singleton.mp hm]
        exact hq

/-- **The adaptive coupling**: an adversary that unconditionally
queries inside `L0`, run against two equivalences that agree pairwise
on `L0`, produces the IDENTICAL full accumulator — the deterministic
run induction of Lemma C. -/
theorem runAux_congr (eqv1 eqv2 : T → T → Bool) (fresh : Nat → Token)
    (adv : List Token → T) (L0 : List T)
    (hp : ∀ x ∈ L0, ∀ y ∈ L0, eqv1 x y = eqv2 x y)
    (hadv : ∀ ts, adv ts ∈ L0) :
    ∀ (fuel : Nat) (acc : List (T × Token)), (∀ p ∈ acc, p.1 ∈ L0) →
      runAux eqv1 fresh adv fuel acc = runAux eqv2 fresh adv fuel acc := by
  intro fuel
  induction fuel with
  | zero => intro _ _; rfl
  | succ n ih =>
    intro acc hacc
    have hq : adv (acc.map Prod.snd) ∈ L0 := hadv _
    have hfind : acc.find? (fun p => eqv1 (adv (acc.map Prod.snd)) p.1)
        = acc.find? (fun p => eqv2 (adv (acc.map Prod.snd)) p.1) :=
      find?_congr _ _ acc (fun p hp' =>
        hp _ hq p.1 (hacc p hp'))
    have hstep : step eqv1 fresh (adv (acc.map Prod.snd)) acc
        = step eqv2 fresh (adv (acc.map Prod.snd)) acc := by
      unfold step
      rw [hfind]
    show runAux eqv1 fresh adv n (step eqv1 fresh (adv (acc.map Prod.snd)) acc)
        = runAux eqv2 fresh adv n (step eqv2 fresh (adv (acc.map Prod.snd)) acc)
    rw [hstep]
    exact ih (step eqv2 fresh (adv (acc.map Prod.snd)) acc)
      (step_mem eqv2 fresh L0 _ hq acc hacc)

/-- Transcript form of the adaptive coupling. -/
theorem run_congr (eqv1 eqv2 : T → T → Bool) (fresh : Nat → Token)
    (adv : List Token → T) (L0 : List T)
    (hp : ∀ x ∈ L0, ∀ y ∈ L0, eqv1 x y = eqv2 x y)
    (hadv : ∀ ts, adv ts ∈ L0) (fuel : Nat) :
    run eqv1 fresh adv fuel = run eqv2 fresh adv fuel := by
  simp only [run]
  rw [runAux_congr eqv1 eqv2 fresh adv L0 hp hadv fuel [] (by
    intro p hp; exact absurd hp (by simp))]

end Generic

/-! ## The model corollary -/

/-- **Lemma C, adaptive form**: an adversary querying only inside a
coincidence-free label list produces the same token transcript
against the true process (merge by Lemma B's rule) and the master
process (merge by duplicates) — PROOF.md's run induction on the
no-coincidence event `G_u`. -/
theorem run_coupling_model (N u : Nat) (L : List Tri)
    (fresh : Nat → Token) (adv : List Token → Tri)
    (hcf : CoincidenceFree N u L)
    (hadv : ∀ ts, adv ts ∈ L) (fuel : Nat) :
    run (eqvTrue N u) fresh adv fuel = run eqvMaster fresh adv fuel :=
  run_congr _ _ fresh adv L (eqv_pairwise N u L hcf) hadv fuel

end SimulatorRun
