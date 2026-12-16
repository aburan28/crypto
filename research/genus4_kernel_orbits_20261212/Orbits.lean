-- Lean 4.35.0. Each natural number below 256 encodes a point in
-- (Z/4)^3 x (Z/2)^2. This checks the stated action formulas only.
import Init
namespace Orbits

def a (x : Nat) := x % 4
def b (x : Nat) := x / 4 % 4
def c (x : Nat) := x / 16 % 4
def d (x : Nat) := x / 64 % 2
def e (x : Nat) := x / 128 % 2
def pack (i j k l m : Nat) :=
  i%4 + 4*(j%4) + 16*(k%4) + 64*(l%2) + 128*(m%2)
def t (x : Nat) :=
  pack (a x + 2*d x) (b x + a x) (c x + b x) (d x) (e x + c x)
def u (x : Nat) :=
  let z := (8 - c x - 2*e x)%4
  let y := (8 - b x - z)%4
  let w := (8 - a x - y)%4
  pack w y z (d x + w) (e x)
def t4 (x : Nat) := pack (a x) (b x) (c x + 2*a x) (d x) (e x)
def u4 (x : Nat) := pack (a x + 2*c x) (b x) (c x) (d x) (e x)

def powers (f g : Nat → Nat) :=
  (List.range 256).all fun x =>
    decide (f x < 256) && f (f (f (f x))) == g x && g (g x) == x

set_option maxRecDepth 4096
set_option maxHeartbeats 4000000

theorem powers_checked : powers t t4 = true ∧ powers u u4 = true := by
  decide +kernel

def ord (x : Nat) :=
  if x = 0 then 1 else if a x % 2 + b x % 2 + c x % 2 = 0 then 2 else 4
def fixed (f : Nat → Nat) :=
  [1,2,4].map fun n =>
    ((List.range 256).filter fun x => ord x == n && f x == x).length
def counts (f g : Nat → Nat) :=
  [fixed f, fixed (fun x => f (f x)), fixed g, fixed id]
def expected := [[1,3,0],[1,7,8],[1,31,96],[1,31,224]]

theorem counts_checked : counts t t4 = expected ∧ counts u u4 = expected := by
  decide +kernel

-- Subtract the contributions from proper subextensions and divide
-- by orbit length in the tower of degrees 1,2,4,8.
def cycles (i j k l : Nat) := [i,(j-i)/2,(k-j)/4,(l-k)/8]
theorem cycle_counts :
    cycles 1 1 1 1 = [1,0,0,0] ∧ cycles 3 7 31 31 = [3,2,6,0] ∧
    cycles 0 8 96 224 = [0,4,22,16] := by decide

#print axioms powers_checked
#print axioms counts_checked
#print axioms cycle_counts
end Orbits
