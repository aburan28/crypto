-- Algebra on the mixed groups of #7952. Lean core only.
import Init
namespace Identification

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
def phi (x : M) : M :=
  let (a,b,c,d,e) := x
  point (c.val+2*e.val+3*b.val) b.val (a.val+2*d.val+2*b.val) (b.val+e.val) d.val
def inv (x : M) : M :=
  let (p,q,r,s,t) := x
  let e := (s.val+q.val)%2
  point (r.val+2*q.val+2*t.val) q.val (p.val+q.val+2*e) t.val e
def pair (x y : M) : Nat :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  (a.val*p.val+b.val*q.val+c.val*r.val+2*(d.val*s.val+e.val*t.val))%4

set_option maxRecDepth 6000
set_option synthInstance.maxSize 512
set_option maxHeartbeats 1500000
private theorem verify : ∀ (a b c : Fin 4) (d e : Fin 2),
    let x : M := (a,b,c,d,e)
    inv (phi x) = x ∧ phi (inv x) = x ∧ phi (src x) = tgt (phi x) := by
  decide +kernel

theorem inverse (x : M) : inv (phi x) = x ∧ phi (inv x) = x := by
  rcases x with ⟨a,b,c,d,e⟩
  have h := verify a b c d e
  exact ⟨h.1,h.2.1⟩

theorem equivariant (x : M) : phi (src x) = tgt (phi x) := by
  rcases x with ⟨a,b,c,d,e⟩
  exact (verify a b c d e).2.2

-- Each output coordinate depends on at most two C4 inputs and one C2.
private theorem coord (k : Nat) (hk : k=2 ∨ k=3) :
    ∀ (x y p q : Fin 4) (z r : Fin 2),
    ((x.val+p.val)%4 + 2*((z.val+r.val)%2) + k*((y.val+q.val)%4))%4 =
    ((x.val+2*z.val+k*y.val)%4 + (p.val+2*r.val+k*q.val)%4)%4 := by
  rcases hk with h|h <;> subst k <;> decide +kernel

theorem additive (x y : M) : phi (plus x y) = plus (phi x) (phi y) := by
  rcases x with ⟨a,b,c,d,e⟩
  rcases y with ⟨p,q,r,s,t⟩
  simp only [plus,phi,point,Prod.mk.injEq,Fin.ext_iff]
  refine ⟨coord 3 (.inr rfl) c b r q e t, ?_, ?_, ?_, ?_⟩
  · omega
  · exact coord 2 (.inl rfl) a b p q d s
  · omega
  · omega

def X := point 1 0 0 0 0
def Y := point 0 1 0 0 0
def Z := point 0 0 1 0 0
def O := point 0 0 0 0 0

def diff (x y : M) : M :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  point (a.val+4-p.val) (b.val+4-q.val) (c.val+4-r.val) (d.val+s.val) (e.val+t.val)
def step (v : M) := diff (tgt v) v
theorem cancel (x y : M) : diff (plus x y) x = y := by
  rcases x with ⟨a,b,c,d,e⟩
  rcases y with ⟨p,q,r,s,t⟩
  simp only [diff,plus,point,Prod.mk.injEq,Fin.ext_iff]
  exact ⟨by omega,by omega,by omega,by omega,by omega⟩

private theorem checkObstruction : ∀ (a b c : Fin 4) (d e : Fin 2),
    let v : M := (a,b,c,d,e)
    let w := step v
    let u := step w
    (pair X w = pair Y v ∨ (pair X w + pair Y v)%4 = 0) → plus u u = O := by
  decide +kernel

theorem obstruction (v w u : M)
    (hw : plus v w = tgt v) (hu : plus w u = tgt w)
    (hs : pair X w = pair Y v ∨ (pair X w + pair Y v)%4 = 0) :
    plus u u = O := by
  have h1 : w = step v := by rw [step, ← hw, cancel]
  have h2 : u = step w := by rw [step, ← hu, cancel]
  subst u
  subst w
  rcases v with ⟨a,b,c,d,e⟩
  exact checkObstruction a b c d e hs

theorem noSymmetricOrSkew (f : M → M)
    (ha : ∀ x y, f (plus x y) = plus (f x) (f y))
    (hf : ∀ x, f (src x) = tgt (f x))
    (hi : ∀ x y, f x = f y → x = y) :
    pair X (f Y) ≠ pair Y (f X) ∧ (pair X (f Y) + pair Y (f X))%4 ≠ 0 := by
  have hw : plus (f X) (f Y) = tgt (f X) := by
    rw [← ha, show plus X Y = src X by decide, hf]
  have hu : plus (f Y) (f Z) = tgt (f Y) := by
    rw [← ha, show plus Y Z = src Y by decide, hf]
  have ho : f O = O := by
    have he := ha O O
    rw [show plus O O = O by decide] at he
    generalize f O = p at he ⊢
    rcases p with ⟨a,b,c,d,e⟩
    simp only [O,plus,point,Fin.ext_iff,Prod.mk.injEq] at he ⊢
    exact ⟨by omega,by omega,by omega,by omega,by omega⟩
  have hn : plus (f Z) (f Z) ≠ O := by
    rw [← ha, ← ho]
    exact fun h => (show plus Z Z ≠ O by decide) (hi _ _ h)
  exact ⟨fun h => hn (obstruction _ _ _ hw hu (.inl h)),
         fun h => hn (obstruction _ _ _ hw hu (.inr h))⟩

-- Specialize this to the exponent of any bilinear pairing.
theorem alternatingImpliesSkew (B : M → M → Nat)
    (hl : ∀ x y z, B (plus x y) z = (B x z + B y z)%4)
    (hr : ∀ x y z, B x (plus y z) = (B x y + B x z)%4)
    (hd : ∀ x, B x x = 0) (x y : M) : (B x y + B y x)%4 = 0 := by
  have h := hd (plus x y)
  rw [hl,hr,hr,hd,hd] at h
  omega

-- Last two constraints on the first column and formula for 2Z.
theorem columnRelations : ∀ (p q r : Fin 4) (s t : Fin 2),
    let v : M := (p,q,r,s,t)
    let z := step (step v)
    let last := step z
    z = point r.val (2*t.val) 0 q.val 0 ∧
    last = point (2*r.val + 2*t.val) 0 0 r.val 0 ∧
    plus last last = O ∧ step last = O ∧
    plus z z = point (2*r.val) 0 0 0 0 := by
  decide +kernel

-- The first three elements of order at most two are even residues.
-- The first and fourth components of w are unrestricted.
theorem secondGenerator : ∀ (p q r : Fin 4) (a b c d e : Fin 2),
    let w := point (2*a.val) (2*b.val) (2*c.val) d.val e.val
    step w = point (2*p.val) (2*q.val) (2*r.val) 0 0 ↔
      b.val = (p.val+q.val)%2 ∧ c.val = (q.val+r.val)%2 ∧ e.val = r.val%2 := by
  decide +kernel

#print axioms cancel
#print axioms columnRelations
#print axioms secondGenerator
#print axioms inverse
#print axioms additive
#print axioms equivariant
#print axioms obstruction
#print axioms noSymmetricOrSkew
#print axioms alternatingImpliesSkew
end Identification
