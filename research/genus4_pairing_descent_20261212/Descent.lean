-- Mixed group and action definitions adapted from PR #7956. Lean core only.
import Init
namespace Descent

abbrev M := Fin 4 × Fin 4 × Fin 4 × Fin 2 × Fin 2

def point (a b c d e : Nat) : M :=
  (⟨a%4, by omega⟩, ⟨b%4, by omega⟩, ⟨c%4, by omega⟩,
   ⟨d%2, by omega⟩, ⟨e%2, by omega⟩)
def plus (x y : M) : M :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  point (a.val+p.val) (b.val+q.val) (c.val+r.val) (d.val+s.val) (e.val+t.val)
def src (x : M) : M :=
  let (a,b,c,d,e) := x
  point (a.val+2*d.val) (a.val+b.val) (b.val+c.val) d.val (e.val+c.val)
def tgt (x : M) : M :=
  let (a,b,c,d,e) := x
  let z := (8-c.val-2*e.val)%4
  let y := (8-b.val-z)%4
  let p := (8-a.val-y)%4
  point p y z (d.val+p) e.val
def pair (x y : M) : Nat :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  (a.val*p.val+b.val*q.val+c.val*r.val+2*(d.val*s.val+e.val*t.val))%4

set_option maxRecDepth 6000
set_option synthInstance.maxSize 512
set_option maxHeartbeats 1500000

def J (x : M) : M :=
  let (a,b,c,d,e) := x
  (c,b,a,d,e)
def fourth (f : M → M) (x : M) := f (f (f (f x)))

theorem inverse (x : M) : J (J x) = x := rfl
theorem additive (x y : M) : J (plus x y) = plus (J x) (J y) := rfl
theorem symmetric (x y : M) : pair x (J y) = pair y (J x) := by
  rcases x with ⟨a,b,c,d,e⟩
  rcases y with ⟨p,q,r,s,t⟩
  simp only [pair,J,Nat.mul_comm,Nat.add_assoc,Nat.add_comm]

def G2 (x : M) : M :=
  let (a,b,c,d,e) := x
  point a.val (b.val+2*a.val+2*d.val) (c.val+a.val+2*b.val) d.val (e.val+b.val)
def H2 (x : M) : M :=
  let (p,q,r,s,t) := x
  point (p.val+2*q.val+3*r.val) (q.val+2*r.val+2*t.val) r.val (s.val+q.val) t.val

theorem powers (x : M) : src (src x) = G2 x ∧ tgt (tgt x) = H2 x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp only [src,tgt,G2,H2,point,Prod.mk.injEq,Fin.ext_iff]
  repeat' first | constructor | omega

theorem equivariant (x : M) : J (fourth src x) = fourth tgt (J x) := by
  unfold fourth
  rw [(powers (src (src x))).1, (powers x).1,
      (powers (tgt (tgt (J x)))).2, (powers (J x)).2]
  rcases x with ⟨a,b,c,d,e⟩
  simp only [G2,H2,point,J,Prod.mk.injEq,Fin.ext_iff]
  repeat' first | constructor | omega

theorem failsQuadratic :
    let x := point 1 0 0 0 0
    let y := src (src x)
    J y ≠ tgt (tgt (J x)) ∧ pair x (J x) = 0 ∧ pair y (J y) = 2 := by
  decide +kernel

-- Invariance of the (R,Z), (X,Z), (X,X) entries at degree two,
-- expanded using F² X = X + 2Y + Z and F² R = R + 2Y.
theorem symmetricRadical (b c d e f : Nat)
    (rz : 2*e%4 = 0) (xz : (2*e+f)%4 = 0)
    (xx : (4*b+2*c+4*d+4*e+f)%4 = 0) :
    2*c%4 = 0 ∧ 2*e%4 = 0 ∧ 2*f%4 = 0 := by
  omega

-- In characteristic two, the off-diagonal bits of an alternating
-- three by three matrix give a kernel vector in reverse order.
def nullVec (b c e : Fin 2) : Fin 2 × Fin 2 × Fin 2 :=
  if b=0 ∧ c=0 ∧ e=0 then (1,0,0) else (e,c,b)
theorem skewRadical : ∀ b c e : Fin 2,
    let (x,y,z) := nullVec b c e
    (x,y,z) ≠ ((0,0,0) : Fin 2 × Fin 2 × Fin 2) ∧
    b*y+c*z = 0 ∧ b*x+e*z = 0 ∧ c*x+e*y = 0 := by
  decide +kernel

-- Binary determinant counts, including the quartic restrictions.
def bit (n i : Nat) := n / (2^i) % 2
def large (w : Nat) : Bool :=
  let a := bit w 0
  let b := bit w 1
  let c := bit w 2
  let d := bit w 3
  let e := bit w 4
  let f := bit w 5
  (a*d*f + a*e + d*c + f*b)%2 == 1
def small (w : Nat) : Bool := (bit w 0 * bit w 2 + bit w 1)%2 == 1

theorem blockCounts :
    ((List.range 64).filter large).length = 28 ∧
    ((List.range 16).filter large).length = 4 ∧
    ((List.range 8).filter small).length = 4 := by
  decide +kernel

end Descent

#print axioms Descent.inverse
#print axioms Descent.additive
#print axioms Descent.symmetric
#print axioms Descent.powers
#print axioms Descent.equivariant
#print axioms Descent.failsQuadratic
#print axioms Descent.symmetricRadical
#print axioms Descent.skewRadical
#print axioms Descent.blockCounts
