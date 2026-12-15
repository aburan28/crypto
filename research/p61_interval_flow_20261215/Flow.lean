import Tails

/-! A nonterminal state is observed immediately before one event. The mass
missing from a row of the transition operator has stopped. -/
namespace Flow
open IntervalEnergy (addBounds)

structure Chance where
  val : Rat
  pos : 0 < val
  le : val ≤ 1

theorem Chance.nn (p : Chance) : 0 ≤ p.val := Rat.le_of_lt p.pos
theorem Chance.rest (p : Chance) : 0 ≤ 1 - p.val := by have := p.le; grind

structure Model where
  weight : Rat
  nn : 0 ≤ weight
  rows : Nat
  hit : Chance
  matrix : Chance
  exit : Chance

structure Setup where
  accept : Chance
  models : List Model
  norm : Cold.total models Model.weight = 1

inductive State where
  | setup
  | rows (m : Model) (remaining : Nat)
  | verify (m : Model)

def permitted (a : Setup) : State → Prop
  | .setup => True
  | .rows m k => m ∈ a.models ∧ k ≤ m.rows
  | .verify m => m ∈ a.models

abbrev Value := State → Rat

def mix (ms : List Model) (f : Model → Rat) :=
  Cold.total ms (fun m => m.weight * f m)

/-- Zero remaining rows is the matrix phase. A failed verification goes
back to the very same model. -/
def next (a : Setup) (f : Value) : Value
  | .setup => (1 - a.accept.val)*f .setup +
      a.accept.val * mix a.models (fun m => f (.rows m m.rows))
  | .rows m (k+1) => (1 - m.hit.val)*f (.rows m (k+1)) +
      m.hit.val*f (.rows m k)
  | .rows m 0 => (1 - m.matrix.val)*f (.rows m 0) + m.matrix.val*f (.verify m)
  | .verify m => (1 - m.exit.val)*f (.rows m m.rows)

theorem mixMono {ms : List Model} {f g : Model → Rat}
    (le : ∀ m ∈ ms, f m ≤ g m) : mix ms f ≤ mix ms g := by
  induction ms with
  | nil => exact Rat.le_refl
  | cons m ms ih =>
    exact addBounds (Rat.mul_le_mul_of_nonneg_left (le _ (List.mem_cons_self ..)) m.nn)
      (ih fun i hi => le _ (List.mem_cons_of_mem _ hi))

theorem mono {a : Setup} {f g : Value} (le : ∀ s, permitted a s → f s ≤ g s)
    {s : State} (hs : permitted a s) : next a f s ≤ next a g s := by
  cases s with
  | setup =>
    exact addBounds (Rat.mul_le_mul_of_nonneg_left (le _ hs) a.accept.rest)
      (Rat.mul_le_mul_of_nonneg_left
        (mixMono fun m hm => le (.rows m m.rows) ⟨hm,Nat.le_refl _⟩) a.accept.nn)
  | rows m k =>
    change m ∈ a.models ∧ k ≤ m.rows at hs
    cases k with
    | zero =>
      exact addBounds (Rat.mul_le_mul_of_nonneg_left (le _ hs) m.matrix.rest)
        (Rat.mul_le_mul_of_nonneg_left (le (.verify m) hs.1) m.matrix.nn)
    | succ k =>
      exact addBounds (Rat.mul_le_mul_of_nonneg_left (le _ hs) m.hit.rest)
        (Rat.mul_le_mul_of_nonneg_left
          (le (.rows m k) ⟨hs.1,Nat.le_of_succ_le hs.2⟩) m.hit.nn)
  | verify m =>
    exact Rat.mul_le_mul_of_nonneg_left
      (le (.rows m m.rows) ⟨hs,Nat.le_refl _⟩) m.exit.rest

theorem linear (a : Setup) (f g : Value) (b : Rat) (s : State) :
    next a (fun t => f t + b*g t) s = next a f s + b*next a g s := by
  have lm (ms : List Model) (u v : Model → Rat) :
      mix ms (fun m => u m + b*v m) = mix ms u + b*mix ms v := by
    induction ms with
    | nil => simp [mix, Cold.total, Rat.mul_zero, Rat.add_zero]
    | cons m ms ih =>
      change m.weight * (u m + b*v m) + mix ms (fun j => u j + b*v j) =
        m.weight*u m + mix ms u + b*(m.weight*v m + mix ms v)
      rw [ih]
      grind
  cases s with
  | setup => simp only [next, lm]; grind
  | rows m k => cases k <;> simp only [next] <;> grind
  | verify m => simp only [next]; grind

theorem zero (a : Setup) (s : State) : next a (fun _ => 0) s = 0 := by
  have h := linear a (fun _ => 0) (fun _ => 0) 1 s
  simp only [Rat.one_mul, Rat.add_zero] at h
  grind

theorem scale (a : Setup) (b : Rat) (g : Value) (s : State) :
    next a (fun t => b*g t) s = b*next a g s := by
  simpa only [zero, Rat.zero_add] using linear a (fun _ => 0) g b s

theorem substochastic (a : Setup) (s : State) : next a (fun _ => 1) s ≤ 1 := by
  cases s with
  | setup =>
    have h : mix a.models (fun _ => 1) = 1 := by
      simp only [mix, Rat.mul_one]; exact a.norm
    simp only [next, h]
    grind
  | rows m k => cases k <;> simp only [next] <;> grind
  | verify m => simp only [next]; have := m.exit.pos; grind

/-- The prices are conditional means given entry into a phase. -/
structure Price where
  test : Rat
  draw : Model → Rat
  attempt : Model → Rat
  check : Model → Rat
  nn : 0 ≤ test ∧ ∀ m, 0 ≤ draw m ∧ 0 ≤ attempt m ∧ 0 ≤ check m

namespace Price

def immediate (c : Price) : Value
  | .setup => c.test
  | .rows m (_+1) => c.draw m
  | .rows m 0 => c.attempt m
  | .verify m => c.check m

def block (c : Price) (m : Model) : Rat :=
  (m.rows:Rat) * (c.draw m / m.hit.val) + c.attempt m / m.matrix.val + c.check m

def online (c : Price) (m : Model) : Rat := c.block m / m.exit.val

def finalStep (c : Price) (m : Model) :=
  c.check m + (1-m.exit.val)*c.online m

def reserve (c : Price) (a : Setup) : Value
  | .setup => c.test/a.accept.val + mix a.models c.online
  | .rows m k => (k:Rat)*(c.draw m / m.hit.val) + c.attempt m / m.matrix.val +
      c.finalStep m
  | .verify m => c.finalStep m

theorem cancel (p : Chance) (d : Rat) : d/p.val * p.val = d :=
  Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp p.pos).2.symm

theorem enter (c : Price) (a : Setup) (m : Model) :
    c.reserve a (.rows m m.rows) = c.online m := by
  have e : c.online m * m.exit.val = c.block m := cancel m.exit _
  unfold block at e
  rw [reserve, finalStep]
  grind

theorem balance (c : Price) (a : Setup) (s : State) :
    c.reserve a s = c.immediate s + next a (c.reserve a) s := by
  cases s with
  | setup =>
    rw [next]
    simp only [enter]
    rw [immediate, reserve]
    have := cancel a.accept c.test
    grind
  | rows m k =>
    cases k with
    | zero =>
      simp only [next, immediate, reserve, Rat.natCast_ofNat, Rat.zero_mul, Rat.zero_add]
      have := cancel m.matrix (c.attempt m)
      grind
    | succ k =>
      simp only [next, immediate, reserve, Rat.natCast_add, Rat.natCast_ofNat]
      have := cancel m.hit (c.draw m)
      grind
  | verify m => rw [next, enter, immediate, reserve, finalStep]

end Price

namespace Price

theorem priceNN (c : Price) (s : State) : 0 ≤ c.immediate s := by
  cases s with
  | setup => exact c.nn.1
  | rows m k =>
    cases k with
    | zero => exact (c.nn.2 m).2.1
    | succ _ => exact (c.nn.2 m).1
  | verify m => exact (c.nn.2 m).2.2

theorem per (p : Chance) {x : Rat} (h : 0 ≤ x) : 0 ≤ x/p.val :=
  Rat.mul_nonneg h (Rat.le_of_lt (Rat.inv_pos.mpr p.pos))

theorem onlineNN (c : Price) (m : Model) : 0 ≤ c.online m := by
  obtain ⟨d,t,v⟩ := c.nn.2 m
  exact per m.exit (Rat.add_nonneg (Rat.add_nonneg
    (Rat.mul_nonneg Rat.natCast_nonneg (per m.hit d)) (per m.matrix t)) v)

theorem reserveNN (c : Price) (a : Setup) (s : State) : 0 ≤ c.reserve a s := by
  have nn (m : Model) : 0 ≤ c.finalStep m :=
    Rat.add_nonneg (c.nn.2 m).2.2 (Rat.mul_nonneg m.exit.rest (c.onlineNN m))
  cases s with
  | setup =>
    have h := mixMono (ms:=a.models) (f:=fun _ => 0) (g:=c.online)
      (fun m _ => c.onlineNN m)
    have z (xs : List Model) : mix xs (fun _ => 0) = 0 := by
      induction xs with
      | nil => rfl
      | cons m xs ih =>
        change m.weight*0 + mix xs (fun _ => 0) = 0
        rw [ih, Rat.mul_zero, Rat.add_zero]
    rw [z] at h
    exact Rat.add_nonneg (per a.accept c.nn.1) h
  | rows m k =>
    exact Rat.add_nonneg (Rat.add_nonneg (Rat.mul_nonneg Rat.natCast_nonneg
      (per m.hit (c.nn.2 m).1)) (per m.matrix (c.nn.2 m).2.1)) (nn m)
  | verify m => exact nn m

theorem finiteCap (c : Price) (a : Setup) :
    ∃ B : Rat, 0 ≤ B ∧ ∀ s, permitted a s → c.reserve a s ≤ B := by
  have bound (ms : List Model) :
      ∃ b : Rat, 0 ≤ b ∧ ∀ m ∈ ms, c.online m ≤ b := by
    induction ms with
    | nil => exact ⟨0,Rat.le_refl,by simp⟩
    | cons m ms ih =>
      obtain ⟨b,z,h⟩ := ih
      have w := c.onlineNN m
      refine ⟨c.online m + b, Rat.add_nonneg w z, ?_⟩
      intro i hi
      rcases List.mem_cons.mp hi with e|e
      · rw [e]; grind
      · have := h i e; grind
  obtain ⟨b,z,h⟩ := bound a.models
  have u := c.reserveNN a .setup
  refine ⟨c.reserve a .setup + b,Rat.add_nonneg u z,?_⟩
  intro s hs
  cases s with
  | setup => grind
  | rows m k =>
    change m ∈ a.models ∧ k ≤ m.rows at hs
    have e := h m hs.1
    rw [← c.enter a m, reserve] at e
    have := Rat.mul_le_mul_of_nonneg_right (Rat.natCast_le_natCast.mpr hs.2)
      (per m.hit (c.nn.2 m).1)
    change (k:Rat)*(c.draw m/m.hit.val) + c.attempt m / m.matrix.val + c.finalStep m ≤ c.reserve a .setup + b
    grind
  | verify m =>
    have e := h m hs
    rw [← c.enter a m, reserve] at e
    have := Rat.mul_nonneg (Rat.natCast_nonneg (a:=m.rows)) (per m.hit (c.nn.2 m).1)
    have := per m.matrix (c.nn.2 m).2.1
    change c.finalStep m ≤ c.reserve a .setup + b
    grind

end Price

def clock : Price := ⟨1, fun _ => 1, fun _ => 1, fun _ => 1, by
  exact ⟨by decide, fun _ => ⟨by decide,by decide,by decide⟩⟩⟩

theorem tick (s : State) : clock.immediate s = 1 := by
  cases s with
  | rows _ k => cases k <;> rfl
  | _ => rfl

/-- Probability of still running after the indicated number of events. -/
def live (a : Setup) : Nat → Value
  | 0 => fun _ => 1
  | j+1 => next a (live a j)

/-- All charges incurred during the first j events or until stopping. -/
def cut (a : Setup) (c : Price) : Nat → Value
  | 0 => fun _ => 0
  | j+1 => fun s => c.immediate s + next a (cut a c j) s

theorem probability {a : Setup} (j : Nat) {s : State} (h : permitted a s) :
    0 ≤ live a j s ∧ live a j s ≤ 1 := by
  induction j generalizing s with
  | zero => exact ⟨by change (0:Rat) ≤ 1; decide, Rat.le_refl⟩
  | succ j ih =>
    have l := mono (f:=fun _ => 0) (g:=live a j) (fun _ ht => (ih ht).1) h
    rw [zero] at l
    exact ⟨l,Rat.le_trans (mono (f:=live a j) (g:=fun _ => 1)
      (fun _ ht => (ih ht).2) h) (substochastic a s)⟩

theorem below (c : Price) {a : Setup} (j : Nat) {s : State} (h : permitted a s) :
    cut a c j s ≤ c.reserve a s := by
  induction j generalizing s with
  | zero => exact c.reserveNN a s
  | succ j ih =>
    rw [cut, c.balance a s]
    exact addBounds Rat.le_refl (mono (fun _ ht => ih ht) h)

theorem unfinished {a : Setup} (c : Price) {B : Rat}
    (cap : ∀ t, permitted a t → c.reserve a t ≤ B)
    (j : Nat) {s : State} (h : permitted a s) :
    c.reserve a s ≤ cut a c j s + B * live a j s := by
  induction j generalizing s with
  | zero => simp only [cut, live, Rat.zero_add, Rat.mul_one]; exact cap s h
  | succ j ih =>
    have le := mono (a:=a) (f:=c.reserve a)
      (g:=fun t => cut a c j t + B*live a j t) (fun _ ht => ih ht) h
    rw [linear] at le
    rw [c.balance a s, cut, live, Rat.add_assoc]
    exact addBounds Rat.le_refl le

theorem duration {a : Setup} (j : Nat) {s : State} (h : permitted a s) :
    (j:Rat)*live a j s ≤ clock.reserve a s := by
  suffices (j:Rat)*live a j s ≤ cut a clock j s from Rat.le_trans this (below clock j h)
  induction j generalizing s with
  | zero => simp only [cut, Rat.natCast_ofNat, Rat.zero_mul]; exact Rat.le_refl
  | succ j ih =>
    have le := mono (a:=a) (f:=fun t => (j:Rat)*live a j t)
      (g:=cut a clock j) (fun _ ht => ih ht) h
    rw [scale] at le
    have w := (probability (j+1) h).2
    rw [live] at w
    simp only [cut, tick, live, Rat.natCast_add, Rat.natCast_ofNat, Rat.add_mul, Rat.one_mul]
    rw [Rat.add_comm ((j:Rat) * _)]
    exact addBounds w le

def Mean (a : Setup) (c : Price) (v : Rat) : Prop :=
  (∀ j, cut a c j .setup ≤ v) ∧
  ∀ ε : Rat, 0 < ε → ∃ N, ∀ j, N ≤ j → v - cut a c j .setup < ε

theorem vanish {a : Setup} (B : Rat) (z : 0 ≤ B) {ε : Rat} (pos : 0 < ε) :
    ∃ N : Nat, ∀ j, N ≤ j → B * live a j .setup < ε := by
  obtain ⟨N,_,big⟩ := Retry.Law.exceed pos (B * clock.reserve a .setup) 1
  refine ⟨N, fun j hj => ?_⟩
  have e := Rat.mul_le_mul_of_nonneg_left (duration (a:=a) j (s:=.setup) trivial) z
  rw [← Rat.mul_assoc, Rat.mul_comm B, Rat.mul_assoc] at e
  have d := Rat.mul_le_mul_of_nonneg_right (Rat.natCast_le_natCast.mpr hj) (Rat.le_of_lt pos)
  have e2 : (j:Rat)*(B*live a j .setup) < (j:Rat)*ε := by grind
  exact Rat.lt_of_mul_lt_mul_left e2 Rat.natCast_nonneg

theorem stops (a : Setup) {ε : Rat} (pos : 0 < ε) :
    ∃ N : Nat, ∀ j, N ≤ j → live a j .setup < ε := by
  simpa only [Rat.one_mul] using vanish (a:=a) 1 (by decide) pos

theorem exactMean (a : Setup) (c : Price) :
    Mean a c (c.test / a.accept.val + mix a.models c.online) := by
  change Mean a c (c.reserve a .setup)
  refine ⟨fun j => below c j trivial, ?_⟩
  obtain ⟨B,z,cap⟩ := c.finiteCap a
  intro ε hε
  obtain ⟨N,h⟩ := vanish (a:=a) B z hε
  refine ⟨N,fun j hj => ?_⟩
  have := unfinished c cap j (s:=.setup) trivial
  have := h j hj
  grind

/-- A fresh matrix trial may do better than its stated success floor.
All other transitions retain the specified conditional probabilities. -/
def adjust (a : Setup) (f : Value) (s : State) (rate : Chance) : Rat :=
  match s with
  | .rows m 0 => (1-rate.val)*f (.rows m 0) + rate.val*f (.verify m)
  | _ => next a f s

def floorOK (s : State) (rate : Chance) : Prop :=
  match s with
  | .rows m 0 => m.matrix.val ≤ rate.val
  | _ => True

theorem comparison {a : Setup} {c : Price} {s : State} {rate : Chance}
    {f : Value} (hs : permitted a s) (hr : floorOK s rate)
    (hf : ∀ t, permitted a t → f t ≤ c.reserve a t) :
    adjust a f s rate ≤ next a (c.reserve a) s := by
  cases s with
  | setup => exact mono hf hs
  | verify m => exact mono hf hs
  | rows m k =>
    cases k with
    | succ k => exact mono hf hs
    | zero =>
      change m.matrix.val ≤ rate.val at hr
      change m ∈ a.models ∧ 0 ≤ m.rows at hs
      have e := addBounds (Rat.mul_le_mul_of_nonneg_left (hf (.rows m 0) hs) rate.rest)
        (Rat.mul_le_mul_of_nonneg_left (hf (.verify m) hs.1) rate.nn)
      apply Rat.le_trans e
      have h := Rat.mul_le_mul_of_nonneg_right hr
        (Price.per m.matrix (c.nn.2 m).2.1)
      simp only [next, Price.reserve, Rat.natCast_ofNat, Rat.zero_mul, Rat.zero_add]
      grind

/-- Nodes may select different prices and matrix rates at different
histories. The continuation at each possible successor has one less event.
For unreachable states its value is immaterial. -/
inductive Prefix (a : Setup) (c : Price) : Nat → State → Rat → Prop where
  | empty (s : State) : Prefix a c 0 s 0
  | step {j : Nat} {s : State} {d : Rat} {rate : Chance} {f : Value} :
      0 ≤ d → d ≤ c.immediate s → floorOK s rate →
      (∀ t, permitted a t → Prefix a c j t (f t)) →
      Prefix a c (j+1) s (d + adjust a f s rate)

/-- A finite-horizon bound for variable prices and matrix hazards. -/
theorem priced {a : Setup} {c : Price} {j : Nat} {s : State} {v : Rat}
    (p : Prefix a c j s v) (hs : permitted a s) : v ≤ c.reserve a s := by
  induction p with
  | empty => exact c.reserveNN a _
  | step _ h r _ ih =>
    rw [c.balance]
    exact addBounds h (comparison hs r (fun t ht => ih t ht ht))

def baseline : State → Chance
  | .rows m 0 => m.matrix
  | _ => ⟨1,by decide,by decide⟩

theorem actual (a : Setup) (c : Price) (j : Nat) (s : State) :
    Prefix a c j s (cut a c j s) := by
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
    have h := Prefix.step (a:=a) (c:=c) (j:=j) (f:=cut a c j)
      (c.priceNN s) Rat.le_refl hr (fun t _ => ih t)
    rw [e] at h
    exact h

/-- Expected call charge for each draw. Identity incurs no query. -/
def calls (identity : Rat) (bits : Nat) (m : Model) :=
  (1 - identity - m.hit.val) + m.hit.val * (1 + (bits:Rat))

theorem callsPerRow (identity : Rat) (bits : Nat) (m : Model) :
    calls identity bits m / m.hit.val = (1-identity)/m.hit.val + (bits:Rat) := by
  apply Rat.le_antisymm
  · apply Rat.le_of_mul_le_mul_right _ m.hit.pos
    rw [Price.cancel, Rat.add_mul, Price.cancel, calls]
    grind
  · apply Rat.le_of_mul_le_mul_right _ m.hit.pos
    rw [Price.cancel, Rat.add_mul, Price.cancel, calls]
    grind

theorem p61Calls (m : Model) :
    calls (1/2305843010027268529) (7*(IntervalLength.width 421 + 1)) m / m.hit.val =
    (1-1/2305843010027268529)/m.hit.val + 70 := by
  rw [callsPerRow]; rfl

/-- Separate caps on once-only work, expected setup and each part of one
accepted block. Multiplication by the verification retry factor comes later. -/
structure Budget (a : Setup) (c : Price) (once U : Rat) : Prop where
  initial : 0 ≤ once ∧ once ≤ U
  setup : c.test / a.accept.val ≤ U
  draws : mix a.models (fun m => (m.rows:Rat) * (c.draw m / m.hit.val)) ≤ U
  attempts : mix a.models (fun m => c.attempt m / m.matrix.val) ≤ U
  verify : mix a.models c.check ≤ U
  exit : ∀ m ∈ a.models, 1 ≤ 2*m.exit.val

theorem mixture (ms : List Model) (c : Price)
    (exit : ∀ m ∈ ms, 1 ≤ 2*m.exit.val) :
    mix ms c.online ≤ 2 * (mix ms (fun m => (m.rows:Rat) * (c.draw m / m.hit.val)) +
      mix ms (fun m => c.attempt m / m.matrix.val) + mix ms c.check) := by
  induction ms with
  | nil => simp [mix, Cold.total, Rat.add_zero, Rat.mul_zero]
  | cons m ms ih =>
    have e := Rat.mul_le_mul_of_nonneg_right (exit m (List.mem_cons_self ..)) (c.onlineNN m)
    have d : c.online m * m.exit.val = c.block m := Price.cancel m.exit _
    have r : c.online m ≤ 2*c.block m := by grind
    have b := Rat.mul_le_mul_of_nonneg_left r m.nn
    unfold Price.block at b
    have t := ih fun i hi => exit i (List.mem_cons_of_mem _ hi)
    simp only [mix, Cold.total, List.map_cons, List.sum_cons] at t ⊢
    grind

theorem cold {a : Setup} {c : Price} {once U : Rat} (b : Budget a c once U) :
    once + c.reserve a .setup ≤ 8*U := by
  have z := mixture a.models c b.exit
  obtain ⟨⟨_,i⟩,s,d,m,v,_⟩ := b
  rw [Price.reserve]
  grind

/-- The same multiplier works for every horizon and every permitted
matrix rate, conditional on the five phase bounds. -/
theorem uniform (k C : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
    ∀ a c once, Budget a c once ((C * (h+1)^2 * (L+1)^k : Nat) : Rat) →
    ∃ upper : Nat, upper^3 ≤ K*p ∧
      once + c.reserve a .setup ≤ (upper:Rat) ∧
      ∀ j v, Prefix a c j .setup v → once + v ≤ (upper:Rat) := by
  obtain ⟨K,hK⟩ := IntervalGrowth.growth k (8*C)
  refine ⟨K, ?_⟩
  intro h p L hh hp hL a c once b
  refine ⟨_,hK h p L hh hp hL,?_⟩
  rw [Nat.mul_assoc 8, Nat.mul_assoc 8, Rat.natCast_mul, Rat.natCast_ofNat]
  exact ⟨cold b, fun _ _ path => Rat.le_trans
    (addBounds Rat.le_refl (priced path trivial)) (cold b)⟩

/-- The identity and hit events must be disjoint for this to have the
stated interpretation. The affine formula is nonnegative independently. -/
def queryPrice (idMiss : Chance) (bits : Nat) : Price where
  test := 0
  draw := calls idMiss.val bits
  attempt := fun _ => 0
  check := fun _ => 0
  nn := by
    refine ⟨Rat.le_refl,fun m => ⟨?_,Rat.le_refl,Rat.le_refl⟩⟩
    have h := Rat.add_nonneg idMiss.rest (Rat.mul_nonneg m.hit.nn
      (Rat.natCast_nonneg (a:=bits)))
    unfold calls
    grind

theorem queryMean (a : Setup) (idMiss : Chance) (bits : Nat) :
    Mean a (queryPrice idMiss bits)
      (mix a.models (fun m =>
        ((m.rows:Rat) * ((1-idMiss.val)/m.hit.val + (bits:Rat))) / m.exit.val)) := by
  have e : (queryPrice idMiss bits).online = (fun m =>
        ((m.rows:Rat) * ((1-idMiss.val)/m.hit.val + (bits:Rat))) / m.exit.val) := by
    funext m
    simp only [Price.online, Price.block, queryPrice, callsPerRow]
    have z (v : Rat) : (0:Rat)/v = 0 := Rat.zero_mul _
    rw [z, Rat.add_zero, Rat.add_zero]
  have h := exactMean a (queryPrice idMiss bits)
  rw [e] at h
  have z : (queryPrice idMiss bits).test/a.accept.val = 0 := Rat.zero_mul _
  rwa [z, Rat.zero_add] at h

def p61Identity : Chance := ⟨1/2305843010027268529,by decide +kernel,by decide +kernel⟩

theorem p61 (a : Setup) :
    Mean a (queryPrice p61Identity (7*(IntervalLength.width 421+1)))
      (mix a.models (fun m =>
        ((m.rows:Rat) * ((1-1/2305843010027268529)/m.hit.val + 70)) / m.exit.val)) :=
  queryMean a p61Identity 70

/-- This additional condition makes the three draw outcomes probabilities. -/
theorem p61Law (a : Setup)
    (h : ∀ m ∈ a.models, p61Identity.val + m.hit.val ≤ 1) :
    (∀ m ∈ a.models, 0 ≤ 1 - p61Identity.val - m.hit.val) ∧
    Mean a (queryPrice p61Identity (7*(IntervalLength.width 421+1)))
      (mix a.models (fun m =>
        ((m.rows:Rat) * ((1-1/2305843010027268529)/m.hit.val + 70)) / m.exit.val)) := by
  refine ⟨?_,p61 a⟩
  intro m hm
  have := h m hm
  grind

end Flow
#print axioms Flow.Chance.nn
#print axioms Flow.Chance.rest
#print axioms Flow.mixMono
#print axioms Flow.mono
#print axioms Flow.linear
#print axioms Flow.zero
#print axioms Flow.scale
#print axioms Flow.substochastic
#print axioms Flow.Price.cancel
#print axioms Flow.Price.enter
#print axioms Flow.Price.balance
#print axioms Flow.Price.priceNN
#print axioms Flow.Price.per
#print axioms Flow.Price.onlineNN
#print axioms Flow.Price.reserveNN
#print axioms Flow.Price.finiteCap
#print axioms Flow.tick
#print axioms Flow.probability
#print axioms Flow.below
#print axioms Flow.unfinished
#print axioms Flow.duration
#print axioms Flow.vanish
#print axioms Flow.stops
#print axioms Flow.exactMean
#print axioms Flow.comparison
#print axioms Flow.priced
#print axioms Flow.actual
#print axioms Flow.callsPerRow
#print axioms Flow.p61Calls
#print axioms Flow.mixture
#print axioms Flow.cold
#print axioms Flow.uniform
#print axioms Flow.queryMean
#print axioms Flow.p61
#print axioms Flow.p61Law
