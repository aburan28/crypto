import MachineRuntimeL76Compute
import ECDLP.L76_Layer

namespace ECDLP.L76
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib ECDLP.L61 Computability

theorem addN_run (s : St) :
    let r := Cmd.run addN s
    r.1.sc 710 = s.sc 710 + s.sc 0 ∧ r.1.ar = s.ar ∧
    r.1.sc 0 = s.sc 0 ∧
    (∀ y, y ≠ 710 → y ≠ 787 → r.1.sc y = s.sc y) ∧
    r.2 ≤ 2 * s.sc 0 + 2 := by
  intro r
  let P : ℕ → St → Prop := fun j t =>
    t.sc 710 = s.sc 710 + j ∧ t.ar = s.ar ∧ t.sc 0 = s.sc 0 ∧
      (∀ y, y ≠ 710 → y ≠ 787 → t.sc y = s.sc y)
  have h0 : P 0 s := ⟨by simp, rfl, rfl, fun _ _ _ => rfl⟩
  have hstep : ∀ j t, j < s.sc 0 → P j t →
      P (j + 1) (Cmd.run (.incr 710) (t.setSc 787 j)).1 := by
    intro j t _ ⟨p1, p2, p3, p4⟩
    refine ⟨?_, ?_, ?_, ?_⟩
    · simp [Cmd.run_incr, St.setSc, Function.update_apply, p1]
      omega
    · simp [Cmd.run_incr, St.setSc, p2]
    · simp [Cmd.run_incr, St.setSc, Function.update_apply, p3]
    · intro y h1 h2
      simp [Cmd.run_incr, St.setSc, Function.update_apply, h1, h2,
        p4 y h1 h2]
  have hI := Cmd.loop_inv (b := 0) (c := 787) (body := .incr 710) P h0 hstep
  have hC := Cmd.loop_cost_le (b := 0) (c := 787) (body := .incr 710)
    P 1 h0 hstep (fun _ _ _ _ => by simp [Cmd.run_incr])
  obtain ⟨i1, i2, i3, i4⟩ := hI
  simpa only [r, addN] using And.intro i1
    (And.intro i2 (And.intro i3 (And.intro i4 (by omega))))

def runtimeSetW : Cmd := .seq (setW 0) (.loop 330 790 addN)

theorem runtimeSetW_sizeOf :
    sizeOf runtimeSetW = sizeOf (setW 0) + sizeOf addN +
      sizeOf (330 : ℕ) + sizeOf (790 : ℕ) + 2 := by
  simp only [runtimeSetW, Cmd.seq.sizeOf_spec, Cmd.loop.sizeOf_spec]
  ring

theorem runtimeSetW_run (m : ℕ) (s : St) (h330 : s.sc 330 = m) :
    let r := Cmd.run runtimeSetW s
    r.1.sc 710 = 8 + (m + 2) * s.sc 0 ∧ r.1.ar = s.ar ∧
    r.1.sc 0 = s.sc 0 ∧
    (∀ y, y ≠ 710 → y ≠ 787 → y ≠ 790 → r.1.sc y = s.sc y) ∧
    r.2 ≤ (m + 2) * (2 * s.sc 0 + 4) + 6 := by
  intro r
  obtain ⟨w1, w2, w3, w4, w5⟩ := setW_run 0 s
  generalize hw : Cmd.run (setW 0) s = q at w1 w2 w3 w4 w5
  have q330 : q.1.sc 330 = m := by
    rw [w4 330 (by norm_num) (by norm_num)]
    exact h330
  let P : ℕ → St → Prop := fun j t =>
    t.sc 710 = q.1.sc 710 + j * q.1.sc 0 ∧ t.ar = q.1.ar ∧
      t.sc 0 = q.1.sc 0 ∧
      (∀ y, y ≠ 710 → y ≠ 787 → y ≠ 790 → t.sc y = q.1.sc y)
  have h0 : P 0 q.1 := ⟨by simp, rfl, rfl, fun _ _ _ _ => rfl⟩
  have hstep : ∀ j t, j < q.1.sc 330 → P j t →
      P (j + 1) (Cmd.run addN (t.setSc 790 j)).1 := by
    intro j t _ ⟨p1, p2, p3, p4⟩
    obtain ⟨a1, a2, a3, a4, a5⟩ := addN_run (t.setSc 790 j)
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [a1]
      simp only [St.setSc_sc, Function.update_of_ne (by norm_num : (710 : ℕ) ≠ 790),
        Function.update_of_ne (by norm_num : (0 : ℕ) ≠ 790), p1, p3]
      ring
    · rw [a2]; exact p2
    · rw [a3]
      simp only [St.setSc_sc, Function.update_of_ne (by norm_num : (0 : ℕ) ≠ 790)]
      exact p3
    · intro y h1 h2 h3
      rw [a4 y h1 h2]
      simp only [St.setSc_sc, Function.update_of_ne h3]
      exact p4 y h1 h2 h3
  have hcost : ∀ j t, j < q.1.sc 330 → P j t →
      (Cmd.run addN (t.setSc 790 j)).2 ≤ 2 * s.sc 0 + 2 := by
    intro j t _ ⟨_, _, p3, _⟩
    have a5 := (addN_run (t.setSc 790 j)).2.2.2.2
    simp only [St.setSc_sc, Function.update_of_ne (by norm_num : (0 : ℕ) ≠ 790), p3,
      w3] at a5
    exact a5
  have hI := Cmd.loop_inv (b := 330) (c := 790) (body := addN) (st := q.1)
    P h0 hstep
  have hC := Cmd.loop_cost_le (b := 330) (c := 790) (body := addN) (st := q.1)
    P (2 * s.sc 0 + 2) h0 hstep hcost
  rw [q330] at hI hC
  obtain ⟨i1, i2, i3, i4⟩ := hI
  have hr : r = ((Cmd.run (.loop 330 790 addN) q.1).1,
      q.2 + (Cmd.run (.loop 330 790 addN) q.1).2 + 1) := by
    simp only [r, runtimeSetW, Cmd.run_seq, hw]
  rw [hr]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [i1, w1, w3]
    ring
  · rw [i2, w2]
  · rw [i3, w3]
  · intro y h1 h2 h3
    rw [i4 y h1 h2 h3, w4 y h1 h2]
  · have qw : q.2 ≤ 4 * s.sc 0 + 12 := by
      nlinarith [w5]
    have lc : (Cmd.run (.loop 330 790 addN) q.1).2 ≤
        m * (2 * s.sc 0 + 3) + 1 := by
      simpa using hC
    calc
      q.2 + (Cmd.run (.loop 330 790 addN) q.1).2 + 1 ≤
          (4 * s.sc 0 + 12) + (m * (2 * s.sc 0 + 3) + 1) + 1 := by omega
      _ ≤ (m + 2) * (2 * s.sc 0 + 4) + 6 := by
        nlinarith [Nat.zero_le (m * s.sc 0)]

def runtimeRepAdd (l : ℕ) : Cmd := .loop 330 790 (addL l)

theorem runtimeRepAdd_sizeOf (l : ℕ) :
    sizeOf (runtimeRepAdd l) = sizeOf (addL l) +
      sizeOf (330 : ℕ) + sizeOf (790 : ℕ) + 1 := by
  simp only [runtimeRepAdd, Cmd.loop.sizeOf_spec]
  ring

theorem runtimeRepAdd_run (m l : ℕ)
    (hl : l ≠ 785 ∧ l ≠ 786 ∧ l ≠ 790) (s : St) (h330 : s.sc 330 = m) :
    let r := Cmd.run (runtimeRepAdd l) s
    r.1.sc 785 = s.sc 785 + m * (s.sc l + 1) ∧ r.1.ar = s.ar ∧
    r.1.sc l = s.sc l ∧
    (∀ y, y ≠ 785 → y ≠ 786 → y ≠ 790 → r.1.sc y = s.sc y) ∧
    r.2 ≤ m * (2 * s.sc l + 5) + 1 := by
  intro r
  let P : ℕ → St → Prop := fun j t =>
    t.sc 785 = s.sc 785 + j * (s.sc l + 1) ∧ t.ar = s.ar ∧
      t.sc l = s.sc l ∧
      (∀ y, y ≠ 785 → y ≠ 786 → y ≠ 790 → t.sc y = s.sc y)
  have h0 : P 0 s := ⟨by simp, rfl, rfl, fun _ _ _ _ => rfl⟩
  have hstep : ∀ j t, j < s.sc 330 → P j t →
      P (j + 1) (Cmd.run (addL l) (t.setSc 790 j)).1 := by
    intro j t _ ⟨p1, p2, p3, p4⟩
    obtain ⟨a1, a2, a3, a4, a5⟩ := addL_run l ⟨hl.1, hl.2.1⟩
      (t.setSc 790 j)
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [a1]
      simp only [St.setSc_sc, Function.update_of_ne (by norm_num : (785 : ℕ) ≠ 790),
        Function.update_of_ne hl.2.2, p1, p3]
      ring
    · rw [a2]; exact p2
    · rw [a3]
      simp only [St.setSc_sc, Function.update_of_ne hl.2.2]
      exact p3
    · intro y h1 h2 h3
      rw [a4 y h1 h2]
      simp only [St.setSc_sc, Function.update_of_ne h3]
      exact p4 y h1 h2 h3
  have hcost : ∀ j t, j < s.sc 330 → P j t →
      (Cmd.run (addL l) (t.setSc 790 j)).2 ≤ 2 * s.sc l + 4 := by
    intro j t _ ⟨_, _, p3, _⟩
    have a5 := (addL_run l ⟨hl.1, hl.2.1⟩ (t.setSc 790 j)).2.2.2.2
    simp only [St.setSc_sc, Function.update_of_ne hl.2.2, p3] at a5
    exact a5
  have hI := Cmd.loop_inv (b := 330) (c := 790) (body := addL l)
    (st := s) P h0 hstep
  have hC := Cmd.loop_cost_le (b := 330) (c := 790) (body := addL l)
    (st := s) P (2 * s.sc l + 4) h0 hstep hcost
  rw [h330] at hI hC
  obtain ⟨i1, i2, i3, i4⟩ := hI
  refine ⟨i1, i2, i3, i4, ?_⟩
  simp only [r, runtimeRepAdd]
  nlinarith [hC]

def runtimeNlenFlag (l f : ℕ) : Cmd :=
  .seq (.setK 785 0) (.seq (runtimeRepAdd l)
    (.ifLt 785 2 (.setK f 0) (.setK f 1)))

theorem runtimeNlenFlag_sizeOf (l f : ℕ) :
    sizeOf (runtimeNlenFlag l f) = sizeOf (runtimeRepAdd l) +
      sizeOf (.ifLt 785 2 (.setK f 0) (.setK f 1) : Cmd) +
      sizeOf (785 : ℕ) + sizeOf (0 : ℕ) + 3 := by
  simp only [runtimeNlenFlag, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec]
  ring

theorem runtimeNlenFlag_run (m l f : ℕ)
    (hl : l ≠ 785 ∧ l ≠ 786 ∧ l ≠ 790)
    (hf : f ≠ 785 ∧ f ≠ 786 ∧ f ≠ 790)
    (hf2 : f ≠ 2) (hl2 : l ≠ 2) (s : St) (h330 : s.sc 330 = m) :
    let r := Cmd.run (runtimeNlenFlag l f) s
    r.1.sc f = (if s.sc 2 ≤ m * (s.sc l + 1) then 1 else 0) ∧
    r.1.ar = s.ar ∧ r.1.sc 2 = s.sc 2 ∧
    (∀ y, y ≠ 785 → y ≠ 786 → y ≠ 790 → y ≠ f → r.1.sc y = s.sc y) ∧
    r.2 ≤ m * (2 * s.sc l + 6) + 6 := by
  intro r
  have e1 : (s.setSc 785 0).sc l = s.sc l := by
    simp [St.setSc, Function.update_apply, hl.1]
  have e330 : (s.setSc 785 0).sc 330 = m := by
    simp only [St.setSc_sc, Function.update_of_ne (by norm_num : (330 : ℕ) ≠ 785)]
    exact h330
  obtain ⟨i1, i2, i3, i4, i5⟩ :=
    runtimeRepAdd_run m l hl (s.setSc 785 0) e330
  generalize hs2 : Cmd.run (runtimeRepAdd l) (s.setSc 785 0) = s2 at i1 i2 i3 i4 i5
  have e2 : s2.1.sc 2 = s.sc 2 := by
    rw [i4 2 (by norm_num) (by norm_num) (by norm_num)]
    simp [St.setSc]
  simp only [r, runtimeNlenFlag, Cmd.run_seq, Cmd.run_setK, Cmd.run_ifLt, hs2]
  have hv : s2.1.sc 785 = m * (s.sc l + 1) := by
    rw [i1, e1]
    simp [St.setSc]
  by_cases h : s2.1.sc 785 < s2.1.sc 2
  · rw [if_pos h]
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · simp [St.setSc]
      rw [hv, e2] at h
      have hn : ¬ s.sc 2 ≤ m * (s.sc l + 1) := by omega
      exact h
    · simp [St.setSc, i2]
    · simp [St.setSc, Function.update_apply, hf2.symm, e2]
    · intro y h1 h2 h3 h4
      simp [St.setSc, Function.update_apply, h4, i4 y h1 h2 h3]
      simp [St.setSc, Function.update_apply, h1]
    · rw [e1] at i5
      nlinarith [i5, Nat.zero_le (m * s.sc l)]
  · rw [if_neg h]
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · simp [St.setSc]
      rw [hv, e2] at h
      have hp : s.sc 2 ≤ m * (s.sc l + 1) := by omega
      simp [hp]
    · simp [St.setSc, i2]
    · simp [St.setSc, Function.update_apply, hf2.symm, e2]
    · intro y h1 h2 h3 h4
      simp [St.setSc, Function.update_apply, h4, i4 y h1 h2 h3]
      simp [St.setSc, Function.update_apply, h1]
    · rw [e1] at i5
      nlinarith [i5, Nat.zero_le (m * s.sc l)]


end ECDLP.L76
