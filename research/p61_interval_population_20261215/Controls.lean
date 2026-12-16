import Charges

namespace ExamplePopulation
open Population

/- Two abstract populations. The arithmetic sizes are powers of two.
There is no claim that these are parameters of an elliptic curve. -/

def reject : IntervalEnergy.Model 32 :=
  ⟨0,2,0,0,0,0,0,0,by decide,by decide,by decide,by decide,by decide,
    by decide,by decide,by decide,by decide +kernel,by decide +kernel,
    by decide +kernel,by decide +kernel⟩

def high : IntervalEnergy.Model 32 := by
  refine ⟨64,34,IntervalClip.J 64,2^34,5040*64^7,0,IntervalClip.W 64 1,
    IntervalClip.W 32 1,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> decide +kernel

def mid : IntervalEnergy.Model 32 := by
  refine ⟨32,18,IntervalClip.J 32,2^34,5040*32^7,0,IntervalClip.W 32 1,
    IntervalClip.W 32 1,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> decide +kernel

def half : Flow.Chance := ⟨1/2,by decide +kernel,by decide +kernel⟩
def one : Flow.Chance := ⟨1,by decide,by decide⟩
def single : Flow.Model := ⟨1,by decide,34,half,half,half⟩
def a : Flow.Setup := ⟨half,[single],by decide +kernel⟩
def es := [reject, high]

def fees : Fees :=
  ⟨1,3,⟨2,4,5,7,by decide,by decide,by decide,by decide⟩,by decide,by decide⟩

theorem first : Population a 32 (2^35) 1 0 es := by
  constructor
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · simp [es]
  · simp only [es, List.forall_mem_cons, List.not_mem_nil, false_implies, implies_true,
      and_true, FirstMoment.Fits]
    decide +kernel
  · simp only [es, List.forall_mem_cons, List.not_mem_nil, false_implies, implies_true,
      and_true]
    decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · exact .drop rfl (.keep (by decide +kernel) (by decide +kernel) (by decide +kernel)
      (by decide +kernel) (by decide +kernel) (by decide +kernel) .nil)

theorem amounts :
    (active fees single).blocks.map Cold.Trial.starts = [2] ∧
    (active fees single).attempts.map Cold.Trial.starts = [4] ∧
    (active fees single).draws.map Cold.Trial.starts = [136] ∧
    (active fees single).draws.map Cold.Trial.exits = [68] ∧
    fees.test / a.accept.val = 6 ∧ Flow.mix a.models fees.event.online = 578 ∧
    fees.once + fees.event.reserve a .setup = 585 := by decide +kernel

def wrong : Flow.Setup := ⟨one,[single],by decide +kernel⟩

theorem rejectionMatters :
    fees.once + fees.event.reserve wrong .setup = 582 ∧
    ¬Population wrong 32 (2^35) 1 0 es := by
  refine ⟨by decide +kernel,fun h => ?_⟩
  exact (by decide +kernel :
    wrong.accept.val * ((es.length:Rat) * IntervalClip.W 32 1) ≠ weight es) h.accept

def highThird : Flow.Model := ⟨1/3,by decide +kernel,34,half,half,half⟩
def midThird : Flow.Model := ⟨1/3,by decide +kernel,18,half,one,one⟩
def b : Flow.Setup :=
  ⟨⟨3/4,by decide +kernel,by decide +kernel⟩,[highThird,midThird,midThird],by decide +kernel⟩
def more := [reject,high,mid,mid]

theorem repeated : Population b 32 (2^35) 1 0 more := by
  constructor
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · simp [more]
  · simp only [more,List.forall_mem_cons,List.not_mem_nil,false_implies,implies_true,
      and_true,FirstMoment.Fits]
    decide +kernel
  · simp only [more,List.forall_mem_cons,List.not_mem_nil,false_implies,implies_true,
      and_true]
    decide +kernel
  · decide +kernel
  · decide +kernel
  · decide +kernel
  · change Correspond _ _ _ [reject,high,mid,mid] [highThird,midThird,midThird]
    apply Correspond.drop rfl
    apply Correspond.keep <;> try decide +kernel
    apply Correspond.keep <;> try decide +kernel
    apply Correspond.keep <;> try decide +kernel
    exact .nil

theorem pricesRepeated :
    fees.test / b.accept.val = 4 ∧ Flow.mix b.models fees.event.online = 890/3 ∧
    fees.once + fees.event.reserve b .setup = 905/3 ∧
    (1:Rat) + 3/(2/3) + (fees.event.online highThird + fees.event.online midThird)/2 =
      745/2 := by decide +kernel

/-- Composite record constructed to violate the acceptance cap below
the range where Fits asserts equality with the prescribed weight. -/
def oversized : IntervalEnergy.Model 32 := by
  refine ⟨28,16,2*IntervalClip.J 32,2^34,5040*28^7,0,(2*IntervalClip.J 32)^2/16,
    2*IntervalClip.W 32 1,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> decide +kernel

def invalid := [reject,oversized,high,high]

theorem invalidCoin :
    FirstMoment.Fits 1 oversized ∧
    weight invalid / ((invalid.length:Rat)*IntervalClip.W 32 1) = 1 ∧
    oversized.w / IntervalClip.W 32 1 = 2 ∧
    ∀ s, ¬Population s 32 (2^35) 1 0 invalid := by
  refine ⟨?_,by decide +kernel,by decide +kernel,fun s h => ?_⟩
  · unfold FirstMoment.Fits
    decide +kernel
  · have mem : oversized ∈ invalid := List.mem_cons_of_mem _ (List.mem_cons_self ..)
    exact (by decide +kernel : ¬oversized.w ≤ IntervalClip.W 32 1) (h.cap _ mem)

def frame : Frame (2^35) 32 :=
  ⟨1,2,3,4,49,by decide +kernel,by decide +kernel⟩

def unitTime (_ : Nat) := 1

theorem costs : Costs fees unitTime (2^35) 32 0 1 := by
  exact ⟨by decide +kernel,by decide +kernel,
    ⟨[frame],by decide +kernel,by decide +kernel⟩,
    ⟨[frame,frame],by decide +kernel,by decide +kernel⟩,
    by decide +kernel,by decide +kernel⟩

theorem small : ∃ K, Ceiling a fees (2^35) K ∧ Ceiling b fees (2^35) K := by
  have rate : ∃ C, ∀ n, unitTime n ≤ C * 2^(n/42) :=
    ⟨1,fun n => by rw [Nat.one_mul]; exact Nat.pow_pos (by decide)⟩
  obtain ⟨K,t⟩ := family 0 1 unitTime rate
  have e := t 32 (2^35) (by decide) (by decide) (by decide) fees
  exact ⟨K,e a _ _ _ es first costs, e b _ _ _ more repeated costs⟩

theorem unitCount (l : List (Frame (2^35) 32)) :
    ticks unitTime l = l.length := by
  induction l with
  | nil => rfl
  | cons f rest ih =>
    change 1 + ticks unitTime rest = rest.length + 1
    rw [ih, Nat.add_comm]

theorem tightBundle :
    length frame = 98 ∧ Bundle unitTime (2^35) 32 0 1 83 ∧
    ¬Bundle unitTime (2^35) 32 0 1 84 := by
  refine ⟨by decide +kernel,⟨List.replicate 50 frame,?_,?_⟩,?_⟩
  · rw [List.length_replicate]; decide +kernel
  · rw [unitCount,List.length_replicate]; decide +kernel
  · rintro ⟨l,sz,price⟩
    rw [unitCount, Nat.pow_zero, Nat.mul_one, Nat.one_mul, Nat.one_mul] at price
    have size : l.length ≤ 50 := Nat.le_trans sz (by decide +kernel)
    have bound : 32+1 + l.length ≤ 83 := by omega
    have top := Rat.natCast_le_natCast.mpr bound
    have bot : (84:Rat) ≤ ((83:Nat):Rat) := Rat.le_trans price top
    exact (by decide +kernel : ¬(84:Rat) ≤ ((83:Nat):Rat)) bot

end ExamplePopulation
#print axioms ExamplePopulation.first
#print axioms ExamplePopulation.amounts
#print axioms ExamplePopulation.rejectionMatters
#print axioms ExamplePopulation.repeated
#print axioms ExamplePopulation.pricesRepeated
#print axioms ExamplePopulation.invalidCoin
#print axioms ExamplePopulation.costs
#print axioms ExamplePopulation.small
#print axioms ExamplePopulation.unitCount
#print axioms ExamplePopulation.tightBundle
