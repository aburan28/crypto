import Std

namespace Unary

/-- The loop on one stack with a push to a distinct stack in both branches.
Count a read even when the input is empty. -/
def move : List Bool → Nat
  | [] => 1
  | _ :: xs => 1 + 1 + move xs

theorem moveCost (xs : List Bool) : move xs = 2*xs.length + 1 := by
  induction xs with
  | nil => rfl
  | cons b xs ih => rw [move, List.length_cons, ih]; omega

def marked (j : Nat) := true :: List.replicate j true

theorem one (j : Nat) : (marked j).length = j+1 ∧ 1 + move (marked j) = 2*j+4 := by
  have h : (marked j).length = j+1 := by simp [marked]
  exact ⟨h, by rw [moveCost, h]; omega⟩

/-- Increments j through j+n-1. The other work can vary at each occurrence. -/
inductive Increments : Nat → Nat → Nat → Prop where
  | done (j : Nat) : Increments j 0 0
  | next {j n tail : Nat} (get put : Nat) (more : Increments (j+1) n tail) :
      Increments j (n+1) (get + 1 + move (marked j) + put + tail)

theorem increments {j n cost : Nat} (h : Increments j n cost) :
    n*(2*j+n+3) ≤ cost := by
  induction h with
  | done => simp
  | @next j n tail get put _ ih =>
    have e : (n+1)*(2*j+(n+1)+3) = (2*j+4) + n*(2*(j+1)+n+3) := by grind
    rw [e]
    have := (one j).2
    omega

/-- The reset precedes the increments. The comparison and other
nonnegative costs can also be assigned to this block. -/
def Block (k cost : Nat) : Prop :=
  ∃ extra core, cost = extra + core ∧ Increments 0 k core

theorem block {k cost : Nat} (h : Block k cost) : k*(k+3) ≤ cost := by
  obtain ⟨extra, core, rfl, hi⟩ := h
  exact Nat.le_trans (by simpa using increments hi : k*(k+3) ≤ core) (Nat.le_add_left _ _)

/-- At equality the current assignment is still executed. In the recursive
case a smaller index is visited only when the length is strictly smaller. -/
inductive Path (len : Nat) : Nat → Nat → Prop where
  | equal {t : Nat} (b : Block len t) : Path len len t
  | descend {k t rest : Nat} (lt : len < k+1) (b : Block (k+1) t)
      (p : Path len k rest) : Path len (k+1) (t+rest)

/-- Three times the sum for indices strictly below n. -/
def pot : Nat → Nat
  | 0 => 0
  | n+1 => n*(n+1)*(n+5)

theorem tick (n : Nat) : pot (n+1) = pot n + 3*(n*(n+3)) := by
  cases n with
  | zero => rfl
  | succ m => simp only [pot]; grind

theorem increasing {a b : Nat} (h : a ≤ b) : pot a ≤ pot b := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih => rw [tick]; exact Nat.le_trans ih (Nat.le_add_right _ _)

theorem path {len k cost : Nat} (h : Path len k cost) :
    pot (k+1) ≤ pot len + 3*cost := by
  induction h with
  | equal b => rw [tick]; have := block b; omega
  | descend _ b _ ih => rw [tick]; have := block b; omega

/-- A run whose time includes the outer guard followed by a successful
length selection. No upper bound on additional work is assumed. -/
def Call (T len steps : Nat) : Prop :=
  ∃ k guard sel rest, T = k+1 ∧ Block T guard ∧ Path len k sel ∧
    steps = rest + guard + sel

theorem call {T len steps : Nat} (h : Call T len steps) :
    pot (T+1) ≤ pot len + 3*steps := by
  obtain ⟨k,g,s,r,rfl,hg,hs,rfl⟩ := h
  have := block hg
  have := path hs
  rw [tick]
  omega

/-- A halted state has no successor. An absent state stays absent. -/
theorem firstHalt {α : Type} (step : α → Option α) (run : Nat → Option α)
    (recurrence : ∀ n, run (n+1) = (run n).bind step)
    {t u : Nat} {x y : α} (halt : run t = some x) (stop : step x = none)
    (present : run u = some y) : u ≤ t := by
  have gone : ∀ i, run (t+1+i) = none := by
    intro i
    induction i with
    | zero => rw [Nat.add_zero, recurrence, halt]; exact stop
    | succ i ih => rw [← Nat.add_assoc, recurrence, ih]; rfl
  by_cases h : u ≤ t
  · exact h
  · have hh := gone (u-(t+1))
    rw [Nat.add_sub_of_le (by omega),present] at hh
    contradiction

/-- Number of positions used by a literal probe subtree. A leaf contains
the 1407 address pushes of the reset, even for a zero answer. -/
inductive Tree : Nat → Nat → Prop where
  | leaf (extra : Nat) : Tree 0 (1407+extra)
  | branch {d x y : Nat} (extra : Nat) (a : Tree d x) (b : Tree d y) :
      Tree (d+1) (extra+1+x+y)

theorem tree {d n : Nat} (h : Tree d n) : 1407*2^d ≤ n := by
  induction h with
  | leaf => simp
  | @branch d x y extra _ _ ih jh =>
    rw [Nat.pow_succ, ← Nat.mul_assoc]
    omega

theorem bits {d n w : Nat} (h : Tree d n) (code : n ≤ 2^w) : d+11 ≤ w := by
  have gap : 2^(d+10) < 1407*2^d := by
    rw [Nat.pow_add, Nat.mul_comm]
    exact Nat.mul_lt_mul_of_pos_right (by decide) (Nat.pow_pos (by decide))
  by_cases h' : w ≤ d+10
  · have := Nat.pow_le_pow_right (by decide : 0 < 2) h'
    have := tree h
    omega
  · omega

/-- With every omitted charge set to zero the selected costs are exact.
These witnesses also check non-vacuity at arbitrary sizes. -/
theorem exactIncrements (j n : Nat) : Increments j n (n*(2*j+n+3)) := by
  induction n generalizing j with
  | zero => simpa using Increments.done j
  | succ n ih =>
    have h := Increments.next 0 0 (ih (j+1))
    have e : (n+1)*(2*j+(n+1)+3) = (2*j+4) + n*(2*(j+1)+n+3) := by grind
    rw [e, ← (one j).2]
    simpa only [Nat.add_zero, Nat.zero_add] using h

theorem exactBlock (k : Nat) : Block k (k*(k+3)) :=
  ⟨0, _, Nat.zero_add _ |>.symm, by simpa using exactIncrements 0 k⟩

theorem ordered {len k t : Nat} (h : Path len k t) : len ≤ k := by
  cases h with
  | equal _ => exact Nat.le_refl _
  | descend lt _ _ => exact Nat.le_of_lt lt

theorem exactPath {len k : Nat} (le : len ≤ k) :
    ∃ t, Path len k t ∧ pot (k+1) = pot len + 3*t := by
  induction le with
  | refl => exact ⟨_, .equal (exactBlock _), tick _⟩
  | @step k _ ih =>
    obtain ⟨t,h,e⟩ := ih
    exact ⟨_, .descend (Nat.lt_succ_of_le (ordered h)) (exactBlock (k+1)) h, by rw [tick]; omega⟩

theorem exactCall {len T : Nat} (lt : len < T) :
    ∃ t, Call T len t ∧ pot (T+1) = pot len + 3*t := by
  cases T with
  | zero => omega
  | succ k =>
    obtain ⟨t,h,e⟩ := exactPath (show len ≤ k by omega)
    refine ⟨0 + (k+1)*((k+1)+3) + t, ⟨k,_,_,0,rfl,exactBlock _,h,rfl⟩, ?_⟩
    rw [tick]
    omega

def threshold : Nat := 54698721961685319700451426304
def minimum : Nat :=
  54551950417017657492652473411136197066278322188710886167748612297582611913737652632160

theorem constants :
    threshold = max (18*7^2 + 3*7 + 1) (4*(1544832*7)^4) ∧
    5*61 + 7*(9+1) + 1 = 376 ∧ 376 < threshold ∧
    threshold*(threshold+3) = 2991950184241755909020246410432678722851718522409297379328 ∧
    8*2^64 < threshold ∧ pot (threshold+1) = pot 376 + 3*minimum := by decide

theorem p61 {len t : Nat} (small : len ≤ 376) (h : Call threshold len t) :
    minimum ≤ t := by
  have e := constants.2.2.2.2.2
  have := increasing small
  have := call h
  omega

theorem projectedMinimum : Call threshold 376 minimum := by
  obtain ⟨t,h,e⟩ := exactCall constants.2.2.1
  have := constants.2.2.2.2.2
  have eq : minimum = t := by omega
  rwa [eq]

theorem labelWidth {n w : Nat} (h : Tree (7*(threshold-1)) n) (code : n ≤ 2^w) :
    382891053731797237903159984132 ≤ w := bits h code

/-- Empty prefixes supply a shorter input for bounding the constant. -/
theorem rate {len t L C : Nat} (small : len ≤ 376) (h : Call threshold len t)
    (short : L ≤ 310) (upper : t ≤ C*2^(L/42)) :
    426187112632950449161347448524501539580299392099303798185536033574864155576075411189 ≤ C := by
  have e : minimum ≤ C*128 := Nat.le_trans (p61 small h) (Nat.le_trans upper
    (Nat.mul_le_mul_left C (Nat.pow_le_pow_right (by decide : 0 < 2)
      (show L/42 ≤ 7 by omega))))
  unfold minimum at e
  omega

-- Earlier expected call floor and retained row ceiling, before rounding.
def qNum : Nat := 142285076910379571633722449842073876229457495693085408911489030678720387237575293063303831540622745125901291
def qDen : Nat := 146525858272950522961066438427485775066773527794522059585609735204952809738116271234238256098028344256
def rNum : Nat := 31305001381211795770367171626431446331971347409823186151926086237233387
def rDen : Nat := 145125401818875431513786688691268221667823472576012133205045109481904

theorem prices :
    0 < qDen ∧ 0 < rDen ∧
    971057*qDen ≤ qNum ∧ qNum < 971058*qDen ∧
    955742*qDen*rDen + 71*rNum*qDen ≤ qNum*rDen ∧
    qNum*rDen < 955743*qDen*rDen + 71*rNum*qDen ∧
    971057*minimum = 52973053316097915431842632873197682114589028709603026989395464211853678377118343752027393120 ∧
    955742*minimum = 52137590195461290007342660242906131256518976205282919767736394214516200675659451601965862720 := by decide

theorem controls : Call 1 0 4 ∧ Call 4 2 56 ∧ ¬Call 4 2 47 ∧ ¬Call 4 2 28 ∧
    ¬Call 4 2 46 := by
  obtain ⟨x,hx,ex⟩ := exactCall (by decide : 0 < 1)
  obtain ⟨y,hy,ey⟩ := exactCall (by decide : 2 < 4)
  change pot 2 = pot 0 + 3*x at ex
  change pot 5 = pot 2 + 3*y at ey
  have p0 : pot 0 = 0 := rfl
  have p2 : pot 2 = 12 := rfl
  have p5 : pot 5 = 180 := rfl
  rw [p2,p0] at ex
  rw [p5,p2] at ey
  have b : ∀ z, Call 4 2 z → 56 ≤ z := by
    intro z hz
    have a : pot 5 ≤ pot 2 + 3*z := call hz
    rw [p5,p2] at a
    omega
  exact ⟨by simpa only [show x = 4 by omega] using hx, by simpa only [show y = 56 by omega] using hy,
    fun h => by have := b 47 h; omega, fun h => by have := b 28 h; omega,
    fun h => by have := b 46 h; omega⟩

end Unary
#print axioms Unary.moveCost
#print axioms Unary.one
#print axioms Unary.increments
#print axioms Unary.block
#print axioms Unary.tick
#print axioms Unary.increasing
#print axioms Unary.path
#print axioms Unary.call
#print axioms Unary.firstHalt
#print axioms Unary.tree
#print axioms Unary.bits
#print axioms Unary.exactIncrements
#print axioms Unary.exactBlock
#print axioms Unary.ordered
#print axioms Unary.exactPath
#print axioms Unary.exactCall
#print axioms Unary.constants
#print axioms Unary.p61
#print axioms Unary.projectedMinimum
#print axioms Unary.labelWidth
#print axioms Unary.rate
#print axioms Unary.prices
#print axioms Unary.controls
