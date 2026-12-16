import Certified
import EmptyExample

namespace CounterFloor
open ECDLP ECDLP.L77 SignedExtension.P61

def seed (π : List Bool) : Inst := (p,A.val,B.val,0,1304386117764703670,π)

theorem seedLength (π : List Bool) : (enc (seed π)).length = 247 + π.length := by
  rw [seed, len_enc]
  exact congrArg (· + π.length) (by decide)

theorem seedCost (T : ℕ → ℕ) (met : Timed command T) (π : List Bool) (len : π.length ≤ 70) :
    CostAt T (seed π) :=
  certified T met _ rfl (valid A B inputs.seed π) len

/-- Every valid input with this initial block returns the empty word.
The length restriction ensures both gates pass even though the count is zero. -/
theorem miss (T : ℕ → ℕ) (met : Timed command T) (a b x y : ℕ) (π : List Bool)
    (g : Gx (p,a,b,x,y,π)) (len : π.length ≤ 70) (start : [true,true,true] <+: π) :
    ∃ u, Stops command (p,a,b,x,y,π) u [] ∧
      CostBridge.minimum + (5*(enc (p,a,b,x,y,π)).length - 5) ≤ u ∧
      u ≤ T (enc (p,a,b,x,y,π)).length := by
  have bound := certified T met _ rfl g len
  unfold CostAt at bound
  rw [emptyBlock a b x y π start] at bound
  exact bound

/-- A valid zero-count input incurs the same selector floor. -/
theorem zeroAnswer (T : ℕ → ℕ) (met : Timed command T) :
    ∃ u, Stops command (seed (List.replicate 70 true)) u [] ∧
      CostBridge.minimum + 1580 ≤ u ∧ u ≤ T 317 := by
  let π := List.replicate 70 true
  have eq : ECDLP109.encCount (ECDLP109.count 7 (seed π)) = [] :=
    (congrArg ECDLP109.encCount zeroCount).trans rfl
  have bound := seedCost T met π (by decide)
  unfold CostAt at bound
  rw [eq,seedLength] at bound
  exact bound

private theorem price (c : ℕ)
    (h : CostBridge.minimum + (5*247 - 5) ≤ c * 2^(247/42)) :
    1704748450531801796645389794098006158321197568397215192742144134299456622304301644794 ≤ c := by
  unfold CostBridge.minimum at h
  norm_num at h
  omega

/-- This concerns any clock for the literal program with this rate.
There may be other machines for the same counting function. -/
theorem calibration (T : ℕ → ℕ) (met : Timed command T) (C : ℕ)
    (rate : ∀ n, T n ≤ C * 2^(n/42)) :
    1704748450531801796645389794098006158321197568397215192742144134299456622304301644794 ≤ C := by
  obtain ⟨u,_,floor,ceiling⟩ := seedCost T met [] (by decide)
  have h := floor.trans ceiling
  rw [seedLength] at h
  exact price C (h.trans (rate 247))

end CounterFloor
#print axioms CounterFloor.seedLength
#print axioms CounterFloor.seedCost
#print axioms CounterFloor.miss
#print axioms CounterFloor.zeroAnswer
#print axioms CounterFloor.calibration
