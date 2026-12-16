-- Finite certificate checks for the mixed group. No external imports.
import Init
namespace Isometry
set_option maxHeartbeats 1800000
set_option maxRecDepth 5000
set_option synthInstance.maxSize 1024

structure Five (α : Type) where
  a : α
  b : α
  c : α
  d : α
  e : α
  deriving BEq, DecidableEq

abbrev Row := Five Nat
abbrev Mat := Five Row
def map {α β : Type} (f : α → β) (r : Five α) : Five β :=
  ⟨f r.a, f r.b, f r.c, f r.d, f r.e⟩

-- Rows are printed in five decimal places, with leading zeros implicit.
def digits (n : Nat) : Row := ⟨n/10000,n/1000%10,n/100%10,n/10%10,n%10⟩
def rows (a b c d e : Nat) : Mat := map digits ⟨a,b,c,d,e⟩
def one := rows 10000 1000 100 10 1
def shear := rows 10000 1000 20100 10 1

def transpose (m : Mat) : Mat :=
  ⟨map Five.a m, map Five.b m, map Five.c m, map Five.d m, map Five.e m⟩
def dot (x y : Row) : Nat :=
  (x.a*y.a + x.b*y.b + x.c*y.c + x.d*y.d + x.e*y.e)%4
def mul (m n : Mat) : Mat := map (fun r => map (dot r) (transpose n)) m
def comp (m n : Mat) : Mat :=
  let v := mul m n
  ⟨v.a, v.b, v.c, map (·%2) v.d, map (·%2) v.e⟩
def pull (p t : Mat) := mul (transpose t) (mul p t)

def upper (x : Row) : Bool :=
  x.a < 4 && x.b < 4 && x.c < 4 && x.d < 4 && x.e < 4 && x.d%2 == 0 && x.e%2 == 0
def lower (x : Row) : Bool := x.a < 2 && x.b < 2 && x.c < 2 && x.d < 2 && x.e < 2
def allowed (m : Mat) := upper m.a && upper m.b && upper m.c && lower m.d && lower m.e

-- t carries the form p to the form q in the sense p = tᵀ q t.
def certificate (p q t u : Mat) : Bool :=
  allowed t && allowed u && comp u t == one && comp t u == one &&
  pull q t == p && pull p u == q && comp shear t != comp t shear

def swapForm := rows 100 1000 10000 20 2
def diagonal := rows 10000 1000 100 20 2

theorem domains : pull swapForm shear = swapForm ∧
    pull diagonal shear ≠ diagonal ∧ comp shear shear = one := by
  decide +kernel

theorem swapToDiagonal : certificate swapForm diagonal
    (rows 31120 1100 13000 11110 1) (rows 11020 11320 30120 10010 1) = true := by
  decide +kernel

def qA00 := rows 20100 3000 10200 2 20
def qA01 := rows 100 1000 10200 2 20
def qA10 := rows 100 1000 10000 2 20
def qA11 := rows 20100 3000 10000 2 20
def qA20 := rows 100 3000 10200 2 20
def qA21 := rows 20100 1000 10200 2 20
def hA0 := rows 10000 1000 100 2 20
def hA1 := rows 30000 1000 100 2 20
def hA2 := rows 30000 3000 100 2 20
def hA3 := rows 30000 3000 300 2 20

theorem qA00_to_hA0 : certificate qA00 hA0
    (rows 13300 1100 11200 10 1) (rows 11000 13300 32100 10 1) = true := by
  decide +kernel

theorem qA01_to_hA1 : certificate qA01 hA1
    (rows 13200 1100 13300 10 1) (rows 1100 11300 30100 10 1) = true := by
  decide +kernel

theorem qA01_to_qA10 : certificate qA01 qA10
    (rows 100 1200 12100 10 1) (rows 32100 21000 10000 10 1) = true := by
  decide +kernel

theorem qA10_to_hA1 : certificate qA10 hA1
    (rows 31100 31000 1100 10 1) (rows 30100 31100 13000 10 1) = true := by
  decide +kernel

theorem qA11_to_hA2 : certificate qA11 hA2
    (rows 13300 11000 1100 10 1) (rows 10100 31300 13200 10 1) = true := by
  decide +kernel

theorem qA11_to_qA20 : certificate qA11 qA20
    (rows 2300 23200 32200 10 1) (rows 22300 23200 32000 10 1) = true := by
  decide +kernel

theorem qA20_to_hA2 : certificate qA20 hA2
    (rows 11100 1100 11200 10 1) (rows 13000 11300 30100 10 1) = true := by
  decide +kernel

theorem qA21_to_hA3 : certificate qA21 hA3
    (rows 13200 1100 11100 10 1) (rows 3100 13300 32100 10 1) = true := by
  decide +kernel

-- For an invertible binary 3 by 3 block, commuting with E31
-- is equivalent to being lower unitriangular. The determinant
-- signs all become plus in characteristic two.
theorem binaryCentralizer : ∀ a b c d e f g h i : Fin 2,
    a*e*i+b*f*g+c*d*h+c*e*g+b*d*i+a*f*h = 1 →
    ((c=0 ∧ f=0 ∧ i=a ∧ b=0) ↔
      (a=1 ∧ b=0 ∧ c=0 ∧ e=1 ∧ f=0 ∧ i=1)) := by
  decide +kernel

theorem orbitSizes :
    let quartic := 8*6*2^21
    let split := 168*6*2^21
    49152+4*2048+2*4096 = 65536 ∧
    344064+2*14336+2*43008 = 458752 ∧
    49152*2048 = quartic ∧ 2048*49152 = quartic ∧ 4096*24576 = quartic ∧
    344064*6144 = split ∧ 14336*147456 = split ∧ 43008*49152 = split := by
  decide +kernel

end Isometry

#print axioms Isometry.domains
#print axioms Isometry.swapToDiagonal
#print axioms Isometry.qA00_to_hA0
#print axioms Isometry.qA01_to_hA1
#print axioms Isometry.qA01_to_qA10
#print axioms Isometry.qA10_to_hA1
#print axioms Isometry.qA11_to_hA2
#print axioms Isometry.qA11_to_qA20
#print axioms Isometry.qA20_to_hA2
#print axioms Isometry.qA21_to_hA3
#print axioms Isometry.binaryCentralizer
#print axioms Isometry.orbitSizes
