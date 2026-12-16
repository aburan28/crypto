import Flow

namespace Flow

/-- Exact immediate charges, even when the matrix rate changes. -/
inductive Exact (a : Setup) (c : Price) : Nat → State → Rat → Prop where
  | empty (s : State) : Exact a c 0 s 0
  | step {j : Nat} {s : State} {rate : Chance} {f : Value} :
      floorOK s rate → (∀ t, permitted a t → Exact a c j t (f t)) →
      Exact a c (j+1) s (c.immediate s + adjust a f s rate)

theorem Exact.prefix {a : Setup} {c : Price} {j : Nat} {s : State} {v : Rat}
    (h : Exact a c j s v) : Prefix a c j s v := by
  induction h with
  | empty => exact .empty _
  | step r _ ih => exact .step (c.priceNN _) Rat.le_refl r ih

theorem fixedExact (a : Setup) (c : Price) (j : Nat) (s : State) :
    Exact a c j s (cut a c j s) := by
  induction j generalizing s with
  | zero => exact .empty s
  | succ j ih =>
    have hr : floorOK s (baseline s) := by
      cases s with
      | rows m k => cases k with
        | zero => exact Rat.le_refl
        | succ _ => trivial
      | _ => trivial
    have e : adjust a (cut a c j) s (baseline s) = next a (cut a c j) s := by
      cases s with
      | rows m k => cases k <;> rfl
      | _ => rfl
    have h := Exact.step (a:=a) (c:=c) (j:=j) (f:=cut a c j)
      hr (fun t _ => ih t)
    rw [e] at h
    exact h

theorem adjustedMono {a : Setup} {s : State} (r : Chance)
    {f g : Value} (hs : permitted a s) (le : ∀ t, permitted a t → f t ≤ g t) :
    adjust a f s r ≤ adjust a g s r := by
  cases s with
  | setup => exact mono le hs
  | verify m => exact mono le hs
  | rows m k =>
    cases k with
    | succ k => exact mono le hs
    | zero =>
      change m ∈ a.models ∧ 0 ≤ m.rows at hs
      exact IntervalEnergy.addBounds
        (Rat.mul_le_mul_of_nonneg_left (le (.rows m 0) hs) r.rest)
        (Rat.mul_le_mul_of_nonneg_left (le (.verify m) hs.1) r.nn)

theorem adjustedZero (a : Setup) (s : State) (r : Chance) :
    adjust a (fun _ => 0) s r = 0 := by
  cases s with
  | rows m k =>
    cases k with
    | zero => simp only [adjust, Rat.mul_zero, Rat.add_zero]
    | succ k => simp only [adjust]; exact zero a _
  | _ => simp only [adjust]; exact zero a _

theorem adjustedScale (a : Setup) (s : State) (r : Chance) (b : Rat) (f : Value) :
    adjust a (fun t => b*f t) s r = b*adjust a f s r := by
  cases s with
  | rows m k =>
    cases k with
    | zero => simp only [adjust]; grind
    | succ k => simp only [adjust]; exact scale a b f _
  | _ => simp only [adjust]; exact scale a b f _

theorem adjustedSub (a : Setup) (s : State) (r : Chance) (f g : Value) :
    adjust a (fun t => f t - g t) s r = adjust a f s r - adjust a g s r := by
  have h (u : State) : next a (fun t => f t - g t) u = next a f u - next a g u := by
    have w := linear a f g (-1) u
    simpa only [Rat.neg_mul, Rat.one_mul, Rat.sub_eq_add_neg] using w
  cases s with
  | rows m k =>
    cases k with
    | zero => simp only [adjust]; grind
    | succ k => simp only [adjust]; exact h _
  | _ => simp only [adjust]; exact h _

theorem Exact.nonneg {a : Setup} {c : Price} {j : Nat} {s : State} {v : Rat}
    (e : Exact a c j s v) (hs : permitted a s) : 0 ≤ v := by
  induction e with
  | empty => exact Rat.le_refl
  | @step j u r f _ _ ih =>
    have le := adjustedMono r (f:=fun _ => 0) (g:=f) hs (fun t ht => ih t ht ht)
    rw [adjustedZero] at le
    exact Rat.add_nonneg (c.priceNN u) le

theorem invariant (a : Setup) (c : Price) (free : ∀ m, c.attempt m = 0)
    (s : State) (r : Chance) :
    c.reserve a s = c.immediate s + adjust a (c.reserve a) s r := by
  cases s with
  | rows m k =>
    cases k with
    | zero =>
      have z : (0:Rat)/m.matrix.val = 0 := Rat.zero_mul _
      simp only [adjust, Price.immediate, Price.reserve, Rat.natCast_ofNat,
        Rat.zero_mul, free, z, Rat.zero_add]
      grind
    | succ k => exact c.balance a _
  | _ => exact c.balance a _

/-- Even finite trees need not agree on the rates at shared histories.
The price error bound holds across all such trees at each horizon. -/
theorem errorBound {a : Setup} {c : Price} (free : ∀ m, c.attempt m = 0)
    {B : Rat} (b : 0 ≤ B) (cap : ∀ s, permitted a s → c.reserve a s ≤ B)
    {j : Nat} {s : State} {v : Rat} (e : Exact a c j s v) (hs : permitted a s) :
    (j:Rat) * (c.reserve a s - v) ≤ B * clock.reserve a s := by
  induction e with
  | empty u =>
    rw [Rat.natCast_ofNat, Rat.zero_mul]
    exact Rat.mul_nonneg b (clock.reserveNN a u)
  | @step j u r f hr sub ih =>
    have z := (Exact.step hr sub).nonneg hs
    have w := cap u hs
    have d := adjustedMono (f:=fun t => (j:Rat)*(c.reserve a t - f t))
      (g:=fun t => B * clock.reserve a t) r hs (fun t ht => ih t ht ht)
    rw [adjustedScale, adjustedSub, adjustedScale] at d
    have p := comparison (a:=a) (c:=clock) (f:=clock.reserve a) hs hr
      (fun _ _ => Rat.le_refl)
    have h := Rat.le_trans d (Rat.mul_le_mul_of_nonneg_left p b)
    have x := invariant a c free u r
    have y := clock.balance a u
    rw [tick] at y
    rw [Rat.natCast_add, Rat.natCast_ofNat]
    rw [Rat.add_mul, Rat.one_mul, y, Rat.mul_add, Rat.mul_one, Rat.add_comm B]
    apply IntervalEnergy.addBounds _ (show c.reserve a u - (c.immediate u + adjust a f u r) ≤ B by grind)
    rw [x, show c.immediate u + adjust a (c.reserve a) u r - (c.immediate u + adjust a f u r) = adjust a (c.reserve a) u r - adjust a f u r by grind]
    exact h

def AdaptiveMean (a : Setup) (c : Price) (v : Rat) : Prop :=
  (∀ j w, Exact a c j .setup w → w ≤ v) ∧
  ∀ ε : Rat, 0 < ε → ∃ N : Nat, ∀ j, N ≤ j → ∀ w,
    Exact a c j .setup w → v - w < ε

theorem adaptive (a : Setup) (c : Price) (free : ∀ m, c.attempt m = 0) :
    AdaptiveMean a c (c.reserve a .setup) := by
  refine ⟨fun _ _ e => priced e.prefix trivial, ?_⟩
  obtain ⟨B,b,cap⟩ := c.finiteCap a
  intro ε pos
  obtain ⟨N,_,big⟩ := Retry.Law.exceed pos (B * clock.reserve a .setup) 1
  refine ⟨N,fun j hj w e => ?_⟩
  have l := errorBound free b cap e trivial
  have d := Rat.mul_le_mul_of_nonneg_right (Rat.natCast_le_natCast.mpr hj) (Rat.le_of_lt pos)
  have h : (j:Rat)*(c.reserve a .setup - w) < (j:Rat)*ε := by grind
  exact Rat.lt_of_mul_lt_mul_left h Rat.natCast_nonneg

theorem adaptiveCalls (a : Setup) (i : Chance) (bits : Nat) :
    AdaptiveMean a (queryPrice i bits) (mix a.models (fun m =>
      ((m.rows:Rat) * ((1-i.val)/m.hit.val + (bits:Rat))) / m.exit.val)) := by
  have h := adaptive a (queryPrice i bits) (fun _ => rfl)
  have z (u : Rat) : (0:Rat)/u = 0 := Rat.zero_mul _
  rw [Price.reserve, queryOnline] at h
  simpa only [queryPrice, z, Rat.zero_add] using h

theorem p61Adaptive (a : Setup)
    (h : ∀ m ∈ a.models, p61Identity.val + m.hit.val ≤ 1) :
    (∀ m ∈ a.models, 0 ≤ 1 - p61Identity.val - m.hit.val) ∧
    AdaptiveMean a (queryPrice p61Identity (7*(IntervalLength.width 421+1)))
      (mix a.models (fun m =>
        ((m.rows:Rat) * ((1-1/2305843010027268529)/m.hit.val + 70)) / m.exit.val)) :=
  ⟨(p61Law a h).1, adaptiveCalls a p61Identity 70⟩

end Flow
#print axioms Flow.Exact.prefix
#print axioms Flow.fixedExact
#print axioms Flow.adjustedMono
#print axioms Flow.adjustedZero
#print axioms Flow.adjustedScale
#print axioms Flow.adjustedSub
#print axioms Flow.Exact.nonneg
#print axioms Flow.invariant
#print axioms Flow.errorBound
#print axioms Flow.adaptive
#print axioms Flow.adaptiveCalls
#print axioms Flow.p61Adaptive
