import TwoLevel
import Mathlib.Tactic.Abel

namespace EllipticRank.Affine
open EllipticRank.TwoLevel

variable {F V G L : Type} [AddCommGroup F] [AddCommGroup V]

def sign (b : Bool) (x : F) := if b then -x else x

theorem cancelPair (x y : F) (hx : x+x+(x+x) = 0) (e : y+y = x+x) :
    -x + -y = x+y := by
  have h : x+y+(x+y) = 0 := by rw [add_add_add_comm,e,hx]
  rw [← neg_add, neg_eq_iff_add_eq_zero.mpr h]

theorem signs (a b c : Bool) (x y z : F) (hx : x+x+(x+x) = 0)
    (ey : y+y = x+x) (ez : z+z = x+x) :
    sign a x + sign b y + sign c z = sign (xor (xor a b) c) (x+y+z) := by
  have xy := cancelPair x y hx ey
  have xz := cancelPair x z hx ez
  have yz := cancelPair y z (by rw [ey,hx]) (ez.trans ey.symm)
  have u : -x + y + -z = x+y+z := by rw [add_right_comm,xz,add_right_comm]
  have t : x + -y + -z = x+y+z := by rw [add_assoc,yz,add_assoc]
  cases a <;> cases b <;> cases c <;> simp only [sign, Bool.false_eq_true,
    ↓reduceIte, Bool.xor_false, Bool.xor_true, Bool.not_false, Bool.not_true, neg_add]
  all_goals first | exact u | exact t |
    (simpa only [neg_add,neg_neg] using congrArg Neg.neg u) |
    (simpa only [neg_add,neg_neg] using congrArg Neg.neg t) | rw [xy]

structure Twists (V G F : Type) [AddCommGroup V] [AddCommGroup F] where
  four : ∀ x : F, x+x+(x+x) = 0
  binary : ∀ v : V, v+v = 0
  chi : V → G → Bool
  linear : ∀ v w g, chi (v+w) g = xor (chi v g) (chi w g)
  base : G → F →+ F
  act : V → G → F →+ F
  twist : ∀ v g x, act v g x = sign (chi v g) (base g x)

def equiv (T : Twists V G F) (a b c : V) : Prop :=
  ∀ g x y z, y+y = x+x → z+z = x+x →
    T.act a g x + T.act b g y + T.act c g z = T.act (a+b+c) g (x+y+z)

theorem equivariant (T : Twists V G F) (a b c : V) : equiv T a b c := by
  intro g x y z ey ez
  simp only [T.twist, T.linear, map_add]
  exact signs _ _ _ _ _ _ (T.four _) (by rw [← map_add,ey,map_add])
    (by rw [← map_add,ez,map_add])

theorem quotient (T : Twists V G F) (x y z : F) (ey : y+y = x+x) (ez : z+z = x+x) :
    (x+y+z)+(x+y+z) = x+x := by
  rw [add_add_add_comm,add_add_add_comm x y,ey,ez,T.four,zero_add]

variable [Mul L]

def coc (ρ : L → F →+ F) (f : L → F) := ∀ s t, f (s*t) = f s + ρ s (f t)
def bd (ρ : L → F →+ F) (x : F) (s : L) := ρ s x - x

structure Vanish (ρ : L → F →+ F) : Prop where
  four : ∀ x : F, x+x+(x+x) = 0
  half : ∀ x : F, x+x = 0 → ∃ y, y+y = x
  law : ∀ s t x, ρ (s*t) x = ρ s (ρ t x)
  two : ∀ f, coc ρ f → (∀ s, f s + f s = 0) → ∃ x, x+x = 0 ∧ f = bd ρ x

theorem vanishFour {ρ : L → F →+ F} (H : Vanish ρ) (f : L → F) (hf : coc ρ f) :
    ∃ x, f = bd ρ x := by
  have hc : coc ρ (fun s => f s + f s) := by
    intro s t
    simp only [hf s t,map_add]
    abel
  obtain ⟨x,hx2,hx⟩ := H.two _ hc (fun s => H.four _)
  obtain ⟨y,hy⟩ := H.half x hx2
  have e (s : L) : f s + f s = ρ s x - x := congrFun hx s
  have hc' : coc ρ (fun s => f s - bd ρ y s) := by
    intro s t
    simp only [hf s t,bd,H.law,map_sub]
    abel
  have killed (s : L) : (f s - bd ρ y s) + (f s - bd ρ y s) = 0 := by
    rw [sub_add_sub_comm,e,sub_eq_zero]
    simp only [bd,sub_add_sub_comm,← map_add,hy]
  obtain ⟨z,_,hz⟩ := H.two _ hc' killed
  refine ⟨z+y,?_⟩
  funext s
  have hz' : f s - bd ρ y s = bd ρ z s := congrFun hz s
  rw [sub_eq_iff_eq_add.mp hz']
  simp only [bd,map_add]
  abel


structure Place (T : Twists V G F) where
  D : Type
  [mul : Mul D]
  res : D → G
  ok : V → (D → F) → Prop
  kind :
    (∃ P : (D → F) → Prop, (∀ v f, ok v f ↔ P f) ∧
      ∀ f g, P f → P g → P (f+g)) ∨
    (∀ v, Vanish (fun s => T.act v (res s)) ∧
      ∀ x, ok v (bd (fun s => T.act v (res s)) x))

attribute [instance] Place.mul

variable {T : Twists V G F}

def preserves (p : Place T) (a b c : V) : Prop :=
  ∀ f g k : p.D → F, coc (fun s => T.act a (p.res s)) f →
    coc (fun s => T.act b (p.res s)) g → coc (fun s => T.act c (p.res s)) k →
    (∀ s, g s + g s = f s + f s) → (∀ s, k s + k s = f s + f s) →
    p.ok a f → p.ok b g → p.ok c k → p.ok (a+b+c) (f+g+k)

theorem localSum (p : Place T) (a b c : V) : preserves p a b c := by
  intro f g k hf hg hk eg ek of' og ok
  rcases p.kind with ⟨P,h,add⟩ | van
  · exact (h _ _).mpr (add _ _ (add _ _ ((h _ _).mp of') ((h _ _).mp og)) ((h _ _).mp ok))
  · have hc : coc (fun s => T.act (a+b+c) (p.res s)) (f+g+k) := by
      intro s t
      simp only [Pi.add_apply,hf s t,hg s t,hk s t,
        ← equivariant T a b c (p.res s) _ _ _ (eg t) (ek t)]
      abel
    obtain ⟨x,hx⟩ := vanishFour (van _).1 _ hc
    rw [hx]
    exact (van _).2 x

/-- Naturality of the three projections and the sum on the diagonal
pullback, evaluated on a fixed pair of Selmer classes. -/
structure Natural (T : Twists V G F) (q : V → Bit) where
  I : Type
  places : I → Place T
  Y : Type
  [group : AddCommGroup Y]
  y : Y
  pairing : V → V → V → (Y × Y × Y) →+ Bit
  left : ∀ a b c, pairing a b c (y,0,0) = q a
  mid : ∀ a b c, pairing a b c (0,y,0) = q b
  right : ∀ a b c, pairing a b c (0,0,y) = q c
  sum : ∀ a b c, equiv T a b c →
    (∀ x y z : F, y+y = x+x → z+z = x+x → (x+y+z)+(x+y+z) = x+x) →
    (∀ i, preserves (places i) a b c) → pairing a b c (y,y,y) = q (a+b+c)

attribute [instance] Natural.group

theorem triple {q : V → Bit} (N : Natural T q) (a b c : V) :
    q (a+b+c) = q a + q b + q c := by
  rw [← N.sum a b c (equivariant T a b c) (quotient T) (fun i => localSum _ a b c)]
  have e : (N.y,N.y,N.y) = (N.y,0,0) + (0,N.y,0) + (0,0,N.y) := by
    ext <;> simp
  rw [e,map_add,map_add,N.left,N.mid,N.right]

theorem affine {q : V → Bit} (N : Natural T q) : low 2 q := by
  intro h k x
  have e : x+k+h = x+k+(x+h)+x := by
    calc
      _ = x+k+h+(x+x) := by rw [T.binary,add_zero]
      _ = _ := by abel
  simp only [diff]
  rw [e,triple N]
  have b : ∀ a b c : Bit, a+b+c-a-(b-c) = 0 := by decide
  exact b _ _ _

end EllipticRank.Affine
