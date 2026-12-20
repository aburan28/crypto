import Init
namespace Lifts
set_option maxHeartbeats 4000000

-- Symmetric entries in the image of K + K^t. An entry with
-- a short argument is even. Only the long diagonal is unrestricted.
def scale (long : Bool) := if long then 1 else 2
def choices (long : Bool) := if long then 4 else 2
def diag (long : Bool) (z : Nat) :=
  ((List.range (choices long)).filter fun k =>
    (2*scale long*k)%4 = (scale long*z)%4).length

theorem diagonal : ∀ long : Bool, ∀ z : Fin 4,
    diag long z.val = (if z.val%2=0 then 2 else 0) := by
  decide +kernel

theorem offDiagonal : ∀ z : Fin 2,
    ((List.range 2).filter fun k =>
     ((List.range 2).filter fun j => (2*(j+k))%4=2*z.val).length=1).length=2 := by
  decide +kernel

-- If u and v are the shear corrections, the last term vanishes by
-- isotropy and only the two cross terms remain.
theorem shear {M : Type} (add : M → M → M) (B : M → M → Fin 4)
    (symm : ∀ x y, B x y = B y x)
    (linear : ∀ x y z, B (add x y) z = B x z + B y z)
    (x y u v : M) (zero : B u v = 0) :
    B (add x u) (add y v) = B x y + B v x + B u y := by
  rw [linear, symm x, linear, symm y x, symm u, linear, symm v u, zero,
      Fin.add_zero, symm y u]

-- For a difference pulled back from Q, a short vector's norm
-- sees no contribution from twice a long generator or from cross terms.
theorem shortNorm (a b c : Nat) :
    ((4*a+2*b+4*c)%4)/2=b%2 := by omega

theorem twistOnDifference (a : Nat) :
    (3*a)%2=a%2 ∧ (3*(2*a))%4=(2*a)%4 := by omega

-- Two explicit permutations. Bit order starts at the low end.
def bit (x i : Nat) := x / (2^i) % 2
def m267 (x : Nat) :=
  (1-bit x 0) + 2*(1-bit x 1) + 4*bit x 2
def e001 (x : Nat) :=
  (bit x 0+bit x 2+1)%2 + 2*((bit x 1+bit x 3)%2)
  + 4*bit x 2 + 8*bit x 3

theorem noBaseClass : ∀ x : Fin 8,
    m267 x.val ≠ x.val ∧ m267 (m267 x.val)=x.val := by
  decide +kernel
theorem fourQuadraticClasses :
    ((List.range 16).filter fun x => e001 x=x)=[4,5,6,7] ∧
    ∀ x : Fin 16, e001 (e001 x.val)=x.val := by
  decide +kernel

theorem orbitSizes :
    2^16 = 1024*64 ∧ 2^10 = 64*16 ∧
    1024 = 64*16 ∧ 128 = 16*8 ∧
    2^4 * 2^6 = 1024 ∧ 2^3 * 2^3 = 64 := by
  decide +kernel
theorem weightedCounts :
    48*8 + 256*4 + 144*8 + 32*4 + 16*8 = 2816 ∧
    576*16 + 6144*8 = 58368 ∧
    96*16 + 1536*8 = 13824 ∧
    13824 + 58368 = 72192 ∧
    96*16*64 + 1536*8*16 = 294912 ∧
    672*16 + 32256*8 = 268800 ∧
    672*16*64 + 32256*8*16 = 4816896 := by
  decide +kernel
end Lifts
#print axioms Lifts.diagonal
#print axioms Lifts.offDiagonal
#print axioms Lifts.shear
#print axioms Lifts.shortNorm
#print axioms Lifts.twistOnDifference
#print axioms Lifts.noBaseClass
#print axioms Lifts.fourQuadraticClasses
#print axioms Lifts.orbitSizes
#print axioms Lifts.weightedCounts
