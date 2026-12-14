import Init
namespace Extension
set_option maxHeartbeats 4000000
set_option maxRecDepth 5000

-- A lift has one unknown symmetric entry modulo four for i <= j.
-- A generator of order four has fourth multiple zero. A generator
-- of order two in the quotient has double of order dividing two.
def order (long : Bool) : Nat := if long then 4 else 2
def valid (long : Bool) (a : Nat) : Bool :=
  if long then a == 0 else a%2 == 0
def ways (i j : Bool) (a b : Nat) : Nat :=
  ((List.range 4).filter fun x =>
    order i*x%4 == a && order j*x%4 == b).length

theorem entryCount : ∀ i j : Bool, ∀ a b : Fin 4,
    valid i a.val → valid j b.val →
    ways i j a.val b.val =
      (if i && j then 4 else if i || j || a == b then 2 else 0) := by
  decide +kernel

-- The obstruction only sees a lift of the double modulo 2L.
theorem changeRepresentative (a b : Nat) (hb : (2*b)%4=0) :
    (a+2*b)%4=a%4 := by omega

-- If two fixed forms agree on L x M, their difference ignores
-- the choice of representative in both quotient variables.
theorem factors {M : Type} (add : M → M → M) (B : M → M → Fin 4)
    (symm : ∀ x y, B x y = B y x)
    (linear : ∀ x y z, B (add x y) z = B x z + B y z)
    (u v : M) (hu : ∀ t, B u t=0) (hv : ∀ t, B v t=0) (x y : M) :
    B (add x u) (add y v) = B x y := by
  rw [linear, hu, Fin.add_zero, symm, linear, hv, Fin.add_zero, symm]

-- F²X = X+2Y+Z, F²Y = Y+2Z+S, F²Z = Z.
-- After expansion the XY difference is B(Y,Z) plus an even term.
-- Invariance of XZ and XX would then make all of B(2Z,-) zero.
theorem quadraticObstruction (xz yz zz t : Nat)
    (xy : (yz+2*t)%4=0) (z : (2*yz+zz)%4=0)
    (x : (2*xz+zz)%4=0) :
    (2*xz)%4=0 ∧ (2*yz)%4=0 ∧ (2*zz)%4=0 := by omega

-- F⁴ adds 2aZ. Against the other four generators this tests the
-- last row, and with the required row the two changes cancel.
theorem quarticDifference (a b : Fin 2) :
    (a.val*(2*b.val)+b.val*(2*a.val))%4=0 := by
  revert a b
  decide +kernel

-- M267 in the ordered bases (Z,2Y,S) and ([X],[Y],[R]).
-- k = 0 is 0225 and k = 1 is 0265.
abbrev G := Fin 4 × Fin 2 × Fin 2
def actL (l : G) : G :=
  let (a,b,c) := l
  (⟨(a.val+2*b.val)%4, by omega⟩,b,⟨(c.val+a.val)%2,by omega⟩)
def actQ (q : G) : G :=
  let (p,y,r) := q
  (⟨(p.val+2*r.val)%4, by omega⟩,⟨(p.val+y.val)%2,by omega⟩,r)
def cross (k : Fin 2) (l q : G) : Nat :=
  let (a,b,c) := l
  let (p,y,r) := q
  (a.val*p.val+2*(a.val*y.val+b.val*y.val+c.val*r.val+k.val*b.val*r.val))%4

theorem twisted : ∀ k : Fin 2, ∀ l q : G,
    cross k (actL l) (actQ q) = 3 * cross k l q % 4 := by
  intro k l q
  rcases l with ⟨a,b,c⟩
  rcases q with ⟨p,y,r⟩
  revert k a b c p y r
  decide +kernel
theorem twistMatters :
    cross 0 (actL (1,0,0)) (actQ (1,0,0)) ≠ cross 0 (1,0,0) (1,0,0) := by
  decide +kernel
theorem separatingEntry : ∀ k : Fin 2,
    cross k (0,1,0) (0,0,1) = 2*k.val ∧ cross k (0,0,0) (0,1,0) = 0 := by
  decide +kernel

theorem totals :
    2^10=1024 ∧ 4*2^5=128 ∧
    3*32 + 24*64 = 1632 ∧ 3*224+504*64 = 32928 ∧
    3*32*1024 + 24*64*128 = 294912 ∧
    3*224*1024 + 504*64*128 = 4816896 := by
  decide +kernel
end Extension
#print axioms Extension.entryCount
#print axioms Extension.changeRepresentative
#print axioms Extension.factors
#print axioms Extension.quadraticObstruction
#print axioms Extension.quarticDifference
#print axioms Extension.twisted
#print axioms Extension.twistMatters
#print axioms Extension.separatingEntry
#print axioms Extension.totals
