import Published

namespace CounterFloor
open ECDLP ECDLP.L61 ECDLP.L77 Factoring.Aux Factoring.Aux.Copied
  Factoring.Aux.Copied.PLib

/-- Re-index a nonmonotone cost by the outer length. -/
private theorem external {B : ℕ → ℕ} (rate : Subexp B) :
    ∃ S, Subexp S ∧ ∀ i : Inst, B (encB i).length ≤ S (enc i).length := by
  classical
  unfold Subexp at rate
  choose! C cost using rate
  obtain ⟨F,mono,dominates,le⟩ := envelope_mono C
  refine ⟨fun n => F (2*n + 1), ?_, fun i =>
    (dominates _ _ (fun k hk => cost k hk _)).trans (mono (len_encB_le i))⟩
  intro k hk
  refine ⟨C (2*k) * 2, fun n => ?_⟩
  have div : (2*n + 1)/(2*k) ≤ n/k + 1 := by
    calc
      _ ≤ (2*(n+k))/(2*k) := Nat.div_le_div_right (by omega)
      _ = n/k + 1 := by
        rw [Nat.mul_div_mul_left _ _ (by decide : 0 < 2), Nat.add_div_right _ hk]
  refine (le (2*k) (by omega) _).trans ?_
  rw [mul_assoc, mul_comm 2 (2^_), ← pow_succ]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right Nat.zero_lt_two div)

private def ceiling (Q b J : ℕ) (S : ℕ → ℕ) (n : ℕ) :=
  5*n + J * (Q * (2*n+1+b+S n+1)^2 + (2*n+1) + 1)^3

open Subexp in
private theorem closure (Q b J : ℕ) {S : ℕ → ℕ} (hs : Subexp S) :
    Subexp (ceiling Q b J S) := by
    have inner := ((fixed 2).mul ident).add (fixed 1)
    have compiled := (fixed Q).mul ((((inner.add (fixed b)).add hs).add (fixed 1)).pow 2)
    have sim := (fixed J).mul (((compiled.add inner).add (fixed 1)).pow 3)
    exact ((fixed 5).mul ident).add sim

/-- T is a transition budget for this specific command under the published
compiler. Its existence is independent of the input validity checks. -/
def Timed (c : Cmd) (T : ℕ → ℕ) : Prop :=
  ∀ i : Inst, ∃ u, Stops c i u (ECDLP109.encCount (ECDLP109.count 7 i)) ∧
    u ≤ T (enc i).length

theorem compileBound {c : Cmd} (spec : SourceSpec c) : ∃ T, Subexp T ∧ Timed c T := by
  obtain ⟨B,sound,rate⟩ := spec
  obtain ⟨S,hs,cost⟩ := external rate
  obtain ⟨Q,b,time⟩ := timeComp_wrapFn c 2 (fun xs => outOf ((srcOut c xs).ar 2))
    (srcCost c) (fun _ => rfl) (fun _ => le_rfl)
  let P := wrapFn c 2
  let J := 2000 * (Sim.lits P + 1)
  refine ⟨ceiling Q b J S,closure Q b J hs,?_⟩
  rintro ⟨p,a,b',x,y,π⟩
  let i : Inst := (p,a,b',x,y,π)
  let v := CostBridge.input p a b' x y π
  obtain ⟨raw,internal⟩ := CostBridge.encoding p a b' x y π
  obtain ⟨u,run⟩ := CostBridge.reaches P v
  refine ⟨u,?_,?_⟩
  · have output : outOf (P.run (startingMemory v.inner)).1 =
        ECDLP109.encCount (ECDLP109.count 7 i) := by
      rw [show v.inner = encB i from internal]
      exact (time _).1.trans (sound i).1
    rw [output] at run
    unfold Stops
    rw [← raw]
    exact run
  · have length : v.inner.length ≤ 2*(enc i).length + 1 := by
      rw [show v.inner = encB i from internal]
      exact len_encB_le i
    have paid : srcCost c v.inner ≤ S (enc i).length := by
      rw [show v.inner = encB i from internal]
      exact (sound i).2.trans (cost i)
    have machine : steps P v.inner ≤ Q * (2*(enc i).length+1+b+S (enc i).length+1)^2 :=
      (time _).2.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) 2))
    have sim := (Sim.fullP_spec P v.inner).2
    have exactTime := CostBridge.elapsed P v run
    change u ≤ ceiling Q b J S (enc i).length
    rw [show v.raw = enc i from raw] at exactTime
    refine (Nat.le_add_right u 5).trans (exactTime.le.trans (Nat.add_le_add_left ?_ _))
    exact sim.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) 3))

theorem publishedRate : ∃ T, Subexp T ∧ Timed command T := compileBound source

end CounterFloor
#print axioms CounterFloor.compileBound
#print axioms CounterFloor.publishedRate
