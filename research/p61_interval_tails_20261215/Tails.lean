import Interval

/-! One fixed rational distribution of elapsed steps. Stalls must keep
receiving live ticks. A truncated charge need not wait for an exit. -/
namespace Retry

inductive Owner
  | once
  | setup (trial : Nat)
  | block (model trial : Nat)
  | draw (model trial : Nat)
  | matrix (model trial : Nat)
  deriving DecidableEq

abbrev Entry := Owner × Rat
def mass (xs : List Entry) := (xs.map Prod.snd).sum

theorem join (xs ys : List Entry) : mass (xs ++ ys) = mass xs + mass ys := by
  rw [mass, List.map_append, List.sum_append]
  rfl

def trials (tag : Nat → Owner) : Nat → List Cold.Trial → List Entry
  | _, [] => []
  | i, t :: ts => (tag i, t.failed + t.passed) :: trials tag (i+1) ts

def models : Nat → List Cold.Model → List Entry
  | _, [] => []
  | i, m :: ms =>
    ((trials (.block i) 0 m.blocks ++ trials (.draw i) 0 m.draws) ++
       trials (.matrix i) 0 m.attempts) ++ models (i+1) ms

def accounts (b : Cold.Book) : List Entry :=
  ((.once, b.once) :: trials .setup 0 b.setup) ++ models 0 b.models

theorem trialsMass (tag : Nat → Owner) (i : Nat) (ts : List Cold.Trial) :
    mass (trials tag i ts) = Cold.spent ts := by
  induction ts generalizing i with
  | nil => rfl
  | cons t ts ih =>
    change t.failed + t.passed + mass (trials tag (i+1) ts) =
      t.failed + t.passed + Cold.spent ts
    rw [ih]

theorem modelsMass (i : Nat) (ms : List Cold.Model) :
    mass (models i ms) = Cold.total ms Cold.cost := by
  induction ms generalizing i with
  | nil => rfl
  | cons m ms ih =>
    rw [models, join, join, join, trialsMass, trialsMass, trialsMass, ih]
    rfl

theorem ledger (b : Cold.Book) : mass (accounts b) = Cold.work b := by
  rw [accounts, join, modelsMass]
  change b.once + mass (trials .setup 0 b.setup) + _ = _
  rw [trialsMass]
  rfl

def here (k : Owner) (x : Entry) : Bool := decide (x.1 = k)
def other (k : Owner) (x : Entry) : Bool := !(here k x)

/-- Test each charge in its own account. The last case rejects any unpaid state. -/
def Covers : List Entry → List Entry → Prop
  | [], xs => xs = []
  | a :: rest, xs => mass (xs.filter (here a.1)) ≤ a.2 ∧
      Covers rest (xs.filter (other a.1))

theorem split (k : Owner) (xs : List Entry) :
    mass xs = mass (xs.filter (here k)) + mass (xs.filter (other k)) := by
  induction xs with
  | nil => simp [mass, Rat.add_zero]
  | cons x xs ih =>
    change x.2 + mass xs = _
    rw [ih]
    cases hx : here k x <;>
      simp only [List.filter_cons, other, hx, Bool.not_false, Bool.not_true,
        Bool.false_eq_true, ↓reduceIte, mass, List.map_cons, List.sum_cons] <;> grind

theorem covered {as xs : List Entry} (h : Covers as xs) : mass xs ≤ mass as := by
  induction as generalizing xs with
  | nil =>
    change xs = [] at h
    rw [h]
    exact Rat.le_refl
  | cons a rest ih =>
    rw [Covers] at h
    rw [split a.1 xs]
    exact IntervalEnergy.addBounds h.1 (ih h.2)

structure Law where
  layer : Nat → List Entry
  stop : Nat → Rat
  nonneg : ∀ n, 0 ≤ stop n
  positive : ∀ n, ∀ x ∈ layer n, 0 ≤ x.2
  initial : stop 0 + mass (layer 0) = 1
  flow : ∀ n, mass (layer n) = stop (n+1) + mass (layer (n+1))

namespace Law

def live (s : Law) (n : Nat) := mass (s.layer n)
def ticks (s : Law) : Nat → List Entry
  | 0 => []
  | n+1 => s.ticks n ++ s.layer n

def finished (s : Law) : Nat → Rat
  | 0 => s.stop 0
  | n+1 => s.finished n + s.stop (n+1)

def paid (s : Law) : Nat → Rat
  | 0 => 0
  | n+1 => s.paid n + ((n+1 : Nat) : Rat) * s.stop (n+1)

theorem liveNN (s : Law) (n : Nat) : 0 ≤ s.live n := by
  have pos (xs : List Entry) (h : ∀ x ∈ xs, 0 ≤ x.2) : 0 ≤ mass xs := by
    induction xs with
    | nil => exact Rat.le_refl
    | cons a rest ih =>
      exact Rat.add_nonneg (h a (List.mem_cons_self ..))
        (ih fun x hx => h x (List.mem_cons_of_mem _ hx))
  exact pos (s.layer n) (s.positive n)

theorem paidNN (s : Law) (n : Nat) : 0 ≤ s.paid n := by
  induction n with
  | zero => exact Rat.le_refl
  | succ n ih =>
    exact Rat.add_nonneg ih (Rat.mul_nonneg Rat.natCast_nonneg (s.nonneg (n+1)))

theorem conserve (s : Law) (n : Nat) : s.finished n + s.live n = 1 := by
  induction n with
  | zero => exact s.initial
  | succ n ih =>
    rw [finished, Rat.add_assoc, live, ← s.flow]
    exact ih

/-- The second term charges paths still live after n steps. -/
theorem truncated (s : Law) (n : Nat) :
    mass (s.ticks n) = s.paid n + (n:Rat) * s.live n := by
  induction n with
  | zero => simp [mass, ticks, paid, Rat.zero_mul, Rat.add_zero]
  | succ n ih =>
    rw [ticks, join, ih, paid, live, s.flow, live, Rat.natCast_add]
    simp only [Rat.natCast_ofNat]
    grind


/-- An upper bound for every finite tail sum, with no chosen cutoff. -/
def MeanLE (s : Law) (u : Rat) : Prop := ∀ n, mass (s.ticks n) ≤ u

theorem bounds {s : Law} {u : Rat} (h : s.MeanLE u) (n : Nat) :
    s.paid n ≤ u ∧ (n:Rat) * s.live n ≤ u := by
  have b := h n
  rw [truncated] at b
  have := s.paidNN n
  have := Rat.mul_nonneg (Rat.natCast_nonneg (a:=n)) (s.liveNN n)
  grind

theorem tail {s : Law} {U : Nat} (h : s.MeanLE U) (q n : Nat) (hn : q*U ≤ n) :
    (q:Rat) * s.live n ≤ 1 := by
  have e := h (n+1)
  rw [ticks, join, truncated] at e
  change s.paid n + (n:Rat)*s.live n + s.live n ≤ _ at e
  have b : ((n+1:Nat):Rat)*s.live n ≤ (U:Rat) := by
    have := s.paidNN n
    rw [Rat.natCast_add, Rat.natCast_ofNat]
    grind
  have a := Rat.mul_le_mul_of_nonneg_left b (Rat.natCast_nonneg (a:=q))
  have d := Rat.natCast_le_natCast.mpr (Nat.le_succ_of_le hn)
  rw [Rat.natCast_mul] at d
  apply Rat.le_of_mul_le_mul_left _ (Rat.natCast_pos.mpr (Nat.succ_pos n))
  rw [Rat.mul_one, ← Rat.mul_assoc, Rat.mul_comm _ (q:Rat), Rat.mul_assoc]
  exact Rat.le_trans a d

/-- For positive rational d, some m above any requested floor satisfies b < m*d. -/
theorem exceed {d : Rat} (hd : 0 < d) (b : Rat) (n : Nat) :
    ∃ m : Nat, n ≤ m ∧ b < (m:Rat)*d := by
  let x := b/d
  let m := n + (x.floor + 1).toNat
  have le : x.floor + 1 ≤ (m:Int) := by unfold m; omega
  have a : x < ((m:Int):Rat) := by
    have := Rat.lt_floor_add_one x
    have := Rat.intCast_le_intCast.mpr le
    grind
  rw [Rat.intCast_natCast] at a
  have e := Rat.mul_lt_mul_of_pos_right a hd
  unfold x at e
  rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp hd).2.symm] at e
  exact ⟨m, Nat.le_add_right .., e⟩

theorem terminates {s : Law} {u : Rat} (h : s.MeanLE u) {ε : Rat} (pos : 0 < ε) :
    ∃ N, ∀ n, N ≤ n → 1 - s.finished n < ε := by
  obtain ⟨N,_,gt⟩ := exceed pos u 0
  refine ⟨N, fun n hn => ?_⟩
  have a := Rat.mul_le_mul_of_nonneg_right (Rat.natCast_le_natCast.mpr hn) (Rat.le_of_lt pos)
  have b : (n:Rat)*s.live n < (n:Rat)*ε := by have := (bounds h n).2; grind
  have c := Rat.lt_of_mul_lt_mul_left b Rat.natCast_nonneg
  have := s.conserve n
  grind

/-- When more time is allowed, each newly completed run paid at least n steps. -/
theorem later (s : Law) {n m : Nat} (le : n ≤ m) :
    mass (s.ticks n) ≤ s.paid m + (n:Rat)*s.live m := by
  induction le with
  | refl => rw [truncated]; exact Rat.le_refl
  | @step m prev ih =>
    have e := Rat.mul_le_mul_of_nonneg_right
      (Rat.natCast_le_natCast.mpr (show n ≤ m+1 from Nat.le_succ_of_le prev)) (s.nonneg (m+1))
    rw [live, s.flow, Rat.mul_add] at ih
    rw [paid, live]
    grind

/-- The two nonnegative series have exactly the same rational upper bounds. -/
theorem sameBounds {s : Law} {u : Rat} (h : s.MeanLE u) (b : Rat) :
    s.MeanLE b ↔ ∀ n, s.paid n ≤ b := by
  refine ⟨fun g n => (bounds g n).1, fun g n => ?_⟩
  apply Rat.not_lt.mp
  intro gt
  have pos : 0 < mass (s.ticks n) - b := by grind
  obtain ⟨m,le,a⟩ := exceed pos ((n:Rat)*u) n
  have e := s.later le
  have t : mass (s.ticks n) - b ≤ (n:Rat)*s.live m := by have := g m; grind
  have w := Rat.mul_le_mul_of_nonneg_left t (Rat.natCast_nonneg (a:=m))
  have z := Rat.mul_le_mul_of_nonneg_left (bounds h m).2 (Rat.natCast_nonneg (a:=n))
  rw [← Rat.mul_assoc, Rat.mul_comm (m:Rat) (n:Rat), Rat.mul_assoc] at w
  exact Rat.not_le.mpr a (Rat.le_trans w z)

end Law

/-- Check one layer of work. Account names and order stay fixed.
Only a charge in the current layer or a reserve for later work may spend
the opening balance. The terminal test rejects an unassigned state. -/
inductive Advance : List Entry → List Entry → List Entry → Prop
  | nil : Advance [] [] []
  | cons {k : Owner} {a b : Rat} {rest later xs : List Entry} :
      mass (xs.filter (here k)) + b ≤ a →
      Advance rest (xs.filter (other k)) later →
      Advance ((k,a) :: rest) xs ((k,b) :: later)

theorem prepend {as xs bs : List Entry} (step : Advance as xs bs)
    (ys : List Entry) (h : Covers bs ys) : Covers as (xs ++ ys) := by
  induction step generalizing ys with
  | nil => exact h
  | @cons k a b rest later xs cost _ ih =>
    rw [Covers] at h
    rw [Covers, List.filter_append, List.filter_append, join]
    exact ⟨Rat.le_trans (Rat.add_le_add_left.mpr h.1) cost, ih _ h.2⟩

/-- No assumption of an expected total. One-step inequalities suffice. -/
theorem reserves (s : Law) (funds : Nat → List Entry) (n : Nat)
    (step : ∀ i, i < n → Advance (funds i) (s.layer i) (funds (i+1)))
    (final : Covers (funds n) []) : Covers (funds 0) (s.ticks n) := by
  have chain (m : Nat) (hm : m ≤ n) (ys : List Entry) (hy : Covers (funds m) ys) :
      Covers (funds 0) (s.ticks m ++ ys) := by
    induction m generalizing ys with
    | zero => exact hy
    | succ m ih =>
      rw [Law.ticks, List.append_assoc]
      exact ih (Nat.le_of_lt hm) _ (prepend (step m hm) ys hy)
  have ok := chain n (Nat.le_refl _) [] final
  rw [List.append_nil] at ok
  exact ok



/-- Per-horizon local certificates. The trace, order and constants cannot vary. -/
def Evidence (s : Law) (h L k c j : Nat) (r : Rat) : Prop :=
  ∀ n, ∃ b : Cold.Book,
    Nonempty (Cold.Inputs b h r c j (((L+1:Nat):Rat)^k)) ∧ Covers (accounts b) (s.ticks n)

def cap (h L k c j : Nat) := 12*(c*(j+1))*(h+1)^2*(L+1)^k

theorem charge {k c j h L : Nat} {b : Cold.Book} {r : Rat}
    (a : Cold.Inputs b h r c j (((L+1:Nat):Rat)^k)) :
    Cold.work b ≤ (cap h L k c j : Rat) := by
  have e := Cold.phases (Cold.fromInputs a)
  unfold cap
  simp only [Rat.natCast_mul, Rat.natCast_add, Rat.natCast_ofNat, Rat.natCast_pow] at *
  rw [Rat.mul_assoc 12, Rat.mul_assoc 12]
  exact e

theorem mean {s : Law} {h L k c j : Nat} {r : Rat} (a : Evidence s h L k c j r) :
    s.MeanLE (cap h L k c j) := by
  intro n
  obtain ⟨b, ⟨prices⟩, ok⟩ := a n
  have bnd := covered ok
  rw [ledger] at bnd
  exact Rat.le_trans bnd (charge prices)

structure Limit (s : Law) (U : Nat) : Prop where
  expected : s.MeanLE U
  finishedCost : ∀ n, s.paid n ≤ U
  termination : ∀ ε : Rat, 0 < ε → ∃ N, ∀ n, N ≤ n → 1 - s.finished n < ε
  tail : ∀ q n : Nat, q*U ≤ n → (q:Rat) * s.live n ≤ 1
  same : ∀ b : Rat, s.MeanLE b ↔ ∀ n, s.paid n ≤ b

theorem limit {s : Law} {U : Nat} (h : s.MeanLE U) : Limit s U :=
  ⟨h, fun n => (Law.bounds h n).1, fun _ => Law.terminates h,
    Law.tail h, Law.sameBounds h⟩

/-- Uniform in time, input size and the distribution of elapsed steps. -/
theorem uniform (k c j : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ (s : Law) (r : Rat), Evidence s h L k c j r →
      Limit s (cap h L k c j) ∧ (cap h L k c j)^3 ≤ K*p := by
  obtain ⟨K,bound⟩ := IntervalGrowth.growth k (12*(c*(j+1)))
  exact ⟨K, fun h p L hl hp len _ _ a =>
    ⟨limit (mean a), bound h p L hl hp len⟩⟩

/-- Alternative sufficient input using only one-step payments and terminal reserves. -/
def Local (s : Law) (h L k c j : Nat) (r : Rat) : Prop :=
  ∀ n : Nat, ∃ (b : Cold.Book) (funds : Nat → List Entry),
    Nonempty (Cold.Inputs b h r c j (((L+1:Nat):Rat)^k)) ∧
    funds 0 = accounts b ∧
    (∀ i, i < n → Advance (funds i) (s.layer i) (funds (i+1))) ∧
    Covers (funds n) []

theorem evidence {s : Law} {h L k c j : Nat} {r : Rat} (a : Local s h L k c j r) :
    Evidence s h L k c j r := by
  intro n
  obtain ⟨b, f, prices, start, step, final⟩ := a n
  exact ⟨b, prices, start ▸ reserves s f n step final⟩

theorem localUniform (k c j : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ (s : Law) (r : Rat), Local s h L k c j r →
      Limit s (cap h L k c j) ∧ (cap h L k c j)^3 ≤ K*p := by
  obtain ⟨K, f⟩ := uniform k c j
  exact ⟨K, fun h p L hh hp len s r a => f h p L hh hp len s r (evidence a)⟩

/-- Only the input size and order are instantiated. No execution is inferred. -/
theorem p61 (k c j : Nat) :
    ∃ K : Nat, ∀ s : Law, Evidence s 420 61 k c j 2305843010027268529 →
      Limit s (cap 420 61 k c j) ∧ (cap 420 61 k c j)^3 ≤ K*(2^61-1) := by
  obtain ⟨K,bound⟩ := uniform k c j
  exact ⟨K, fun s => bound 420 (2^61-1) 61 (by decide) IntervalLength.p61.1
    (by decide) s 2305843010027268529⟩


namespace Control

/-- These numbers test only the interfaces of the abstract contract. -/
def row : Cold.Model := ⟨1, 1, 2, [], [], [], by decide +kernel⟩

def book (c : Nat) : Cold.Book where
  once := c
  setup := []
  models := [row]
  prices := Cold.examplePrices
  factor := 0
  test := 0
  onceOK := Rat.natCast_nonneg
  testOK := by decide +kernel
  setupOK := by simp [Cold.Valid]
  singleSetup := by change (0:Rat) ≤ 1; decide +kernel
  factorOK := by decide +kernel
  massOK := by change (1:Rat)+0 ≤ 1; decide +kernel
  runs := by
    intro m hm
    rw [List.mem_singleton] at hm
    subst m
    unfold Cold.ValidModel
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    all_goals simp [Cold.Valid, row, Cold.entered, Cold.completed, Cold.total] <;> decide +kernel

def shadow : IntervalEnergy.Model 1 :=
  ⟨1,1,1,1,1,0,1,1, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel,
    by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel⟩

def prices (c : Nat) : Cold.Inputs (book c) 1 2 ((c+2:Nat):Rat) 5040 1 where
  es := [shadow]
  w₀ := 1
  R₀ := 0
  hpos := by decide +kernel
  rpos := by decide +kernel
  cpos := Rat.natCast_nonneg
  jpos := by decide +kernel
  tpos := by decide +kernel
  hne := by simp
  hw₀ := by decide +kernel
  hR₀ := by decide +kernel
  mass := by decide +kernel
  residual := by decide +kernel
  pairs := Cold.Match.cons (by decide +kernel) (by decide +kernel) (by decide +kernel) Cold.Match.nil
  energyScale := by decide +kernel
  rowScale := by change (1:Rat)*1+0 ≤ 5040*(1+1); decide +kernel
  once := by
    change (c:Rat) ≤ _
    have := Rat.natCast_nonneg (a:=c)
    rw [Rat.natCast_add]
    grind
  setup := by
    change (0:Rat)*0 ≤ _
    have := Rat.natCast_nonneg (a:=c+2)
    grind
  draw := by
    change (4:Rat) ≤ _
    rw [Rat.natCast_add, Rat.natCast_ofNat]
    have := Rat.natCast_nonneg (a:=c)
    grind
  extra := by
    change (0:Rat) ≤ _
    have := Rat.natCast_nonneg (a:=c+2)
    grind
  matrix := by
    change (4:Rat) ≤ _
    rw [Rat.natCast_add, Rat.natCast_ofNat]
    have := Rat.natCast_nonneg (a:=c)
    grind
  verify := by
    change (4:Rat) ≤ _
    rw [Rat.natCast_add, Rat.natCast_ofNat]
    have := Rat.natCast_nonneg (a:=c)
    grind

/-- Use a single account for a one-time computation with a random duration. -/
theorem one (s : Law) (a : Nat → Rat)
    (all : ∀ i, s.layer i = [(.once, a i)]) (n c : Nat)
    (b : mass (s.ticks n) ≤ (c:Rat)) : Covers (accounts (book c)) (s.ticks n) := by
  have h (t : Nat) : (s.ticks t).filter (here .once) = s.ticks t ∧
      (s.ticks t).filter (other .once) = [] := by
    induction t with
    | zero => exact ⟨rfl, rfl⟩
    | succ t ih =>
      rw [Law.ticks, all, List.filter_append, List.filter_append, ih.1, ih.2]
      exact ⟨rfl, rfl⟩
  change mass ((s.ticks n).filter (here .once)) ≤ (c:Rat) ∧
    (s.ticks n).filter (other .once) = []
  rw [(h n).1, (h n).2]
  exact ⟨b,rfl⟩

def coin : Law where
  layer n := [(.once, ((1:Rat)/2)^n)]
  stop
    | 0 => 0
    | n+1 => ((1:Rat)/2)^(n+1)
  nonneg := by
    intro n
    cases n with
    | zero => exact Rat.le_refl
    | succ _ => exact Rat.pow_nonneg (by decide +kernel)
  positive := by
    intro n x hx
    rw [List.mem_singleton] at hx
    subst x
    exact Rat.pow_nonneg (by decide +kernel)
  initial := by decide +kernel
  flow := by
    intro n
    change ((1:Rat)/2)^n + 0 = ((1:Rat)/2)^(n+1) + (((1:Rat)/2)^(n+1)+0)
    rw [Rat.pow_succ]
    grind

theorem coinTicks (n : Nat) :
    mass (coin.ticks n) = 2 - 2*((1:Rat)/2)^n := by
  induction n with
  | zero => decide +kernel
  | succ n ih =>
    rw [Law.ticks, join, ih, Rat.pow_succ]
    change _ + (((1:Rat)/2)^n + 0) = _
    grind

def funds (i : Nat) : List Entry := [(.once, 2*((1:Rat)/2)^i)]

theorem coinStep (i : Nat) : Advance (funds i) (coin.layer i) (funds (i+1)) := by
  apply Advance.cons
  · change (((1:Rat)/2)^i + 0) + 2*((1:Rat)/2)^(i+1) ≤ 2*((1:Rat)/2)^i
    rw [Rat.pow_succ]
    grind
  · exact Advance.nil

theorem coinFinal (n : Nat) : Covers (funds n) [] := by
  change (0:Rat) ≤ 2*((1:Rat)/2)^n ∧ ([] : List Entry) = []
  exact ⟨Rat.mul_nonneg (by decide) (Rat.pow_nonneg (by decide +kernel)), rfl⟩

theorem coinLocal : Local coin 1 1 0 4 5040 2 := by
  intro n
  refine ⟨book 2, funds, ⟨?_⟩, by decide +kernel, fun i _ => coinStep i, coinFinal n⟩
  rw [Rat.pow_zero]
  exact prices 2

theorem coinCover (n : Nat) : Covers (accounts (book 2)) (coin.ticks n) := by
  have h := reserves coin funds n (fun i _ => coinStep i) (coinFinal n)
  have e : funds 0 = accounts (book 2) := by decide +kernel
  rw [e] at h
  exact h

theorem coinMean : coin.MeanLE 2 := by
  intro n
  have h := covered (coinCover n)
  rw [show mass (accounts (book 2)) = 2 by decide +kernel] at h
  exact h


theorem coinLive (n : Nat) : 0 < coin.live n := by
  change 0 < ((1:Rat)/2)^n + 0
  rw [Rat.add_zero]
  induction n with
  | zero => decide +kernel
  | succ n ih =>
    rw [Rat.pow_succ]
    exact Rat.mul_pos ih (by decide +kernel)

/-- Half the probability stops at zero. The remaining half never finishes. -/
def stall : Law where
  layer _ := [(.once, (1:Rat)/2)]
  stop
    | 0 => 1/2
    | _+1 => 0
  nonneg := by
    intro n
    cases n with
    | zero => decide +kernel
    | succ _ => exact Rat.le_refl
  positive := by
    intro n x hx
    rw [List.mem_singleton] at hx
    subst x
    decide +kernel
  initial := by decide +kernel
  flow := by intro n; change (1:Rat)/2+0 = 0 + (1/2+0); decide +kernel

theorem missed (n : Nat) : stall.paid n = 0 ∧ stall.finished n = 1/2 := by
  induction n with
  | zero => exact ⟨rfl,rfl⟩
  | succ n ih =>
    rw [Law.paid, Law.finished, ih.1, ih.2]
    change 0 + _ * (0:Rat) = 0 ∧ 1/2 + (0:Rat) = 1/2
    rw [Rat.mul_zero, Rat.add_zero, Rat.add_zero]
    exact ⟨rfl,rfl⟩

theorem unbounded (u : Rat) : ¬stall.MeanLE u := by
  intro h
  obtain ⟨n,w⟩ := Law.terminates h (show (0:Rat) < 1/2 by decide +kernel)
  have lt := w n (Nat.le_refl n)
  rw [(missed n).2] at lt
  exact (by decide +kernel : ¬ (1:Rat)-1/2 < 1/2) lt

/-- Every finite prefix has a priced book if the multiplier may change with n. -/
theorem movingPrices (n : Nat) :
    ∃ (c : Nat) (b : Cold.Book), Nonempty (Cold.Inputs b 1 2 c 5040 1) ∧
      Covers (accounts b) (stall.ticks n) := by
  refine ⟨n+2, book n, ⟨prices n⟩, one stall (fun _ => 1/2) (fun _ => rfl) n n ?_⟩
  rw [Law.truncated, (missed n).1]
  have e : stall.live n = 1/2 := by change (1:Rat)/2 + 0 = 1/2; rw [Rat.add_zero]
  rw [e]
  have := Rat.natCast_nonneg (a:=n)
  grind

theorem noUniformPrice (c : Nat) : ¬Evidence stall 1 1 0 c 5040 2 :=
  fun h => unbounded _ (mean h)

/-- An affordable total is insufficient if an individual account cannot pay. -/
theorem wrongAccount :
    mass (coin.ticks 2) ≤ Cold.work Cold.sampleBook ∧
    ¬Covers (accounts Cold.sampleBook) (coin.ticks 2) := by
  constructor
  · rw [coinTicks, Cold.sampleWork.1]
    decide +kernel
  · intro h
    have e : (3:Rat)/2 ≤ 1 := by
      change mass ((coin.ticks 2).filter (here .once)) ≤ Cold.sampleBook.once ∧ _ at h
      exact Rat.le_trans (by decide +kernel) h.1
    exact (by decide +kernel : ¬(3:Rat)/2 ≤ 1) e

theorem orphan : ¬Covers (accounts (book 2)) [(.setup 1, 1)] := by
  change ¬(_ ∧ [((Owner.setup 1), (1:Rat))] = [])
  exact fun h => List.cons_ne_nil _ _ h.2

end Control
end Retry

#print axioms Retry.join
#print axioms Retry.trialsMass
#print axioms Retry.modelsMass
#print axioms Retry.ledger
#print axioms Retry.split
#print axioms Retry.covered
#print axioms Retry.Law.liveNN
#print axioms Retry.Law.paidNN
#print axioms Retry.Law.conserve
#print axioms Retry.Law.truncated
#print axioms Retry.Law.bounds
#print axioms Retry.Law.tail
#print axioms Retry.Law.exceed
#print axioms Retry.Law.terminates
#print axioms Retry.Law.later
#print axioms Retry.Law.sameBounds
#print axioms Retry.prepend
#print axioms Retry.reserves
#print axioms Retry.charge
#print axioms Retry.mean
#print axioms Retry.limit
#print axioms Retry.uniform
#print axioms Retry.evidence
#print axioms Retry.localUniform
#print axioms Retry.p61
#print axioms Retry.Control.one
#print axioms Retry.Control.coinTicks
#print axioms Retry.Control.coinStep
#print axioms Retry.Control.coinFinal
#print axioms Retry.Control.coinLocal
#print axioms Retry.Control.coinCover
#print axioms Retry.Control.coinMean
#print axioms Retry.Control.coinLive
#print axioms Retry.Control.missed
#print axioms Retry.Control.unbounded
#print axioms Retry.Control.movingPrices
#print axioms Retry.Control.noUniformPrice
#print axioms Retry.Control.wrongAccount
#print axioms Retry.Control.orphan
