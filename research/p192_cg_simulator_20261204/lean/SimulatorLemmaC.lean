/-
# Lemma C: the coupling core for token transcripts

PROOF.md's Lemma C (the coupling): on the no-coincidence event `G_d`,
the true oracle process (tokens merged by point equality — by Lemma B,
same curve ∧ equal formal value under `d`) and the master process
(tokens merged by exact duplicate labels) produce the SAME token
transcript, so the adversary — a function of the transcript only —
makes identical decisions and its output is `D`-free.

This file proves the coupling's combinatorial core in core Lean 4:

- `assignAux`/`assign`: a generic token-assignment fold — each element
  reuses the token of the first earlier match under an equivalence
  `eqv`, else takes a fresh token (the same `fresh` function for both
  processes, i.e. coupled coin sequences);
- `find?_congr` and `assignAux_congr`: two equivalences that agree
  pairwise on a list (and on the accumulator's elements) induce the
  IDENTICAL assignment — the pointwise coupling for non-adaptive
  transcripts;
- the model instantiation: `Tri` (curve, label pair), `eqvTrue N u`
  (same curve ∧ equal value under `u` — Lemma B's token rule),
  `eqvMaster` (exact duplicates), and `CoincidenceFree N u` (no
  non-duplicate same-curve pair with equal values under `u`, and no
  vanishing non-zero label) — exactly PROOF.md's `G_u`;
- `coupling`: on a coincidence-free label list, the true and master
  token assignments coincide.

The remaining piece toward `hsucc` is the adaptive run-induction (an
adversary consuming the transcript step-by-step) on top of this
per-step merge agreement; Lemmas A, B, D and the counting core are
already machine-checked in the sibling files.
-/
import SimulatorGame

namespace SimulatorLemmaC

/-! ## Generic token assignment -/

section Generic

variable {T Token : Type}


/-- Token assignment fold: each element reuses the token of the first
accumulator entry it matches under `eqv`, else appends a fresh token
(indexed by the accumulator length). Returns the extended assignment in
order. -/
def assignAux (eqv : T → T → Bool) (fresh : Nat → Token) :
    List T → List (T × Token) → List (T × Token)
  | [], acc => acc
  | x :: xs, acc =>
      match acc.find? (fun p => eqv x p.1) with
      | some (_, tok) => assignAux eqv fresh xs (acc ++ [(x, tok)])
      | none => assignAux eqv fresh xs (acc ++ [(x, fresh acc.length)])

/-- The token transcript: the assigned tokens in list order. -/
def assign (eqv : T → T → Bool) (fresh : Nat → Token) (L : List T) :
    List Token :=
    (assignAux eqv fresh L []).map Prod.snd

theorem find?_congr {α : Type} (p q : α → Bool) (l : List α)
    (h : ∀ x ∈ l, p x = q x) : l.find? p = l.find? q := by
  induction l with
  | nil => rfl
  | cons a as ih =>
    have h' : ∀ x ∈ as, p x = q x := fun x hx => h x (List.mem_cons_of_mem _ hx)
    have ih' := ih h'
    have ha := h a List.mem_cons_self
    have : List.find? p (a :: as) = List.find? q (a :: as) := by
      simp only [List.find?_cons]
      split <;> split <;> simp_all
    exact this

/-- **The pointwise coupling (non-adaptive)**: two equivalences that
agree pairwise on all elements of `L0` induce the identical assignment
on any sublist, with any accumulator whose entries come from `L0`. -/
theorem assignAux_congr (eqv1 eqv2 : T → T → Bool) (fresh : Nat → Token)
    (L0 : List T)
    (hp : ∀ x ∈ L0, ∀ y ∈ L0, eqv1 x y = eqv2 x y) :
    ∀ (L : List T) (acc : List (T × Token)), (∀ x ∈ L, x ∈ L0) →
      (∀ p ∈ acc, p.1 ∈ L0) →
      assignAux eqv1 fresh L acc = assignAux eqv2 fresh L acc := by
  intro L
  induction L with
  | nil => intro _ _ _; rfl
  | cons x xs ih =>
    intro acc hL hacc
    have hx : x ∈ L0 := hL x List.mem_cons_self
    have hxs : ∀ y ∈ xs, y ∈ L0 := fun y hy => hL y (List.mem_cons_of_mem _ hy)
    have haccL0 : ∀ q ∈ acc ++ [(x, fresh acc.length)], q.1 ∈ L0 := by
      intro q hq
      rcases List.mem_append.mp hq with hm | hm
      · exact hacc q hm
      · rw [List.mem_singleton.mp hm]
        exact hx
    have hfind : acc.find? (fun p => eqv1 x p.1)
        = acc.find? (fun p => eqv2 x p.1) :=
      find?_congr _ _ acc (fun p hp' => hp x hx p.1 (hacc p hp'))
    show (match acc.find? (fun p => eqv1 x p.1) with
            | some (_, tok) => assignAux eqv1 fresh xs (acc ++ [(x, tok)])
            | none => assignAux eqv1 fresh xs (acc ++ [(x, fresh acc.length)]))
        = (match acc.find? (fun p => eqv2 x p.1) with
            | some (_, tok) => assignAux eqv2 fresh xs (acc ++ [(x, tok)])
            | none => assignAux eqv2 fresh xs (acc ++ [(x, fresh acc.length)]))
    rw [hfind]
    cases h : acc.find? (fun p => eqv2 x p.1) with
    | some p =>
        have himg : ∀ q ∈ acc ++ [(x, p.2)], q.1 ∈ L0 := by
          intro q hq
          rcases List.mem_append.mp hq with hm | hm
          · exact hacc q hm
          · rw [List.mem_singleton.mp hm]
            exact hx
        show assignAux eqv1 fresh xs (acc ++ [(x, p.2)])
            = assignAux eqv2 fresh xs (acc ++ [(x, p.2)])
        rw [ih (acc ++ [(x, p.2)]) hxs himg]
    | none =>
        show assignAux eqv1 fresh xs (acc ++ [(x, fresh acc.length)])
            = assignAux eqv2 fresh xs (acc ++ [(x, fresh acc.length)])
        rw [ih (acc ++ [(x, fresh acc.length)]) hxs haccL0]

/-- Token transcripts agree under pairwise equivalence (sublist form). -/
theorem assign_congr (eqv1 eqv2 : T → T → Bool) (fresh : Nat → Token)
    (L : List T)
    (hp : ∀ x ∈ L, ∀ y ∈ L, eqv1 x y = eqv2 x y) :
    assign eqv1 fresh L = assign eqv2 fresh L := by
  simp only [assign]
  have := assignAux_congr eqv1 eqv2 fresh L hp L []
    (fun x hx => hx) (by intro p hp; exact absurd hp (by simp))
  exact congrArg _ this

end Generic

/-! ## The model instantiation -/

/-- A handle's D-free data: curve index and label pair. -/
structure Tri where
  c : Nat
  a : Nat
  b : Nat

/-- The formal value of a triple under scalar `u` (mod `N`). -/
def val (N u : Nat) (t : Tri) : Nat := (t.a + t.b * u) % N

/-- The TRUE process's merge rule (Lemma B): same curve and equal
formal value under `u`. -/
def eqvTrue (N u : Nat) (x y : Tri) : Bool :=
  decide (x.c = y.c ∧ val N u x = val N u y)

/-- The MASTER process's merge rule: exact duplicates. -/
def eqvMaster (x y : Tri) : Bool :=
  decide (x.c = y.c ∧ x.a = y.a ∧ x.b = y.b)

/-- PROOF.md's `G_u`: no non-duplicate same-curve pair with equal
values under `u`, and no vanishing non-zero label. -/
def CoincidenceFree (N u : Nat) (L : List Tri) : Prop :=
  (∀ x ∈ L, ∀ y ∈ L, x.c = y.c ∧ val N u x = val N u y →
      x.a = y.a ∧ x.b = y.b)
  ∧ (∀ x ∈ L, val N u x = 0 → x.a % N = 0 ∧ x.b % N = 0)

/-- On a coincidence-free list, the two merge rules agree pairwise —
the combinatorial heart of Lemma C. -/
theorem eqv_pairwise (N u : Nat) (L : List Tri)
    (hcf : CoincidenceFree N u L) :
    ∀ x ∈ L, ∀ y ∈ L, eqvTrue N u x y = eqvMaster x y := by
  intro x hx y hy
  by_cases hdup : x.c = y.c ∧ x.a = y.a ∧ x.b = y.b
  · -- duplicates: same labels, so same curve and same value under u
    have hc : x.c = y.c := hdup.1
    have hv : val N u x = val N u y := by
      unfold val
      rw [hdup.2.1, hdup.2.2]
    simp only [eqvTrue, eqvMaster, hc, hv, hdup.2.1, hdup.2.2]
    simp
  · -- not duplicates: coincidence-freeness forces value inequality
    -- (or different curves), so neither rule fires
    by_cases hc : x.c = y.c
    · by_cases hv : val N u x = val N u y
      · exact absurd ⟨hc, hcf.1 x hx y hy ⟨hc, hv⟩⟩ hdup
      · unfold eqvTrue eqvMaster
        have h1 : decide (x.c = y.c ∧ val N u x = val N u y) = false := by
          simp [hc, hv]
        have h2 : decide (x.c = y.c ∧ x.a = y.a ∧ x.b = y.b) = false := by
          simp [hdup]
        rw [h1, h2]
    · unfold eqvTrue eqvMaster
      have h1 : decide (x.c = y.c ∧ val N u x = val N u y) = false := by
        simp [hc]
      have h2 : decide (x.c = y.c ∧ x.a = y.a ∧ x.b = y.b) = false := by
        simp [hc]
      rw [h1, h2]

/-- **Lemma C, coupling (non-adaptive)**: on a coincidence-free label
list, the true process's token transcript (merge by Lemma B's rule)
equals the master process's (merge by duplicates) — the two processes
consume the coupled fresh-token sequence identically. -/
theorem coupling (N u : Nat) (L : List Tri) (fresh : Nat → Token)
    (hcf : CoincidenceFree N u L) :
    assign (eqvTrue N u) fresh L = assign eqvMaster fresh L :=
  assign_congr _ _ fresh L (eqv_pairwise N u L hcf)

end SimulatorLemmaC
