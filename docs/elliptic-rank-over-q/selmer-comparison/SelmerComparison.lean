import TwoLevel

namespace EllipticRank.SelmerComparison
open EllipticRank.TwoLevel

variable {A B V : Type} [AddCommGroup A] [AddCommGroup B] [AddCommGroup V]

/-- The two rows use Selmer groups at 2 and 4. The last argument of ct
is in the group at 2. The pairing values are identified with bits. -/
structure Row (W : Type) [AddCommGroup W] where
  F : Type
  [group : AddCommGroup F]
  i : W →+ F
  r : F →+ W
  ct : F →+ (W → Bit)

attribute [instance] Row.group

/-- One summand of the isogeny, with its adjoint on Selmer groups. -/
structure Leg (D : Row A) (U : Row B) (j : A → B) (n : B → A) where
  f : D.F →+ U.F
  back : U.F →+ D.F
  reduction : ∀ a, U.r (f a) = j (D.r a)
  inclusion : ∀ a, f (D.i a) = U.i (j a)
  norm : ∀ b, back (U.i b) = D.i (n b)
  degree : ∀ a, back (f a) = D.i (D.r a)
  natural : ∀ a b, U.ct (f a) b = D.ct a (n b)

/-- Restrict an ambient exact sequence to classes satisfying local conditions.
Only the first arrow needs reflection of the local conditions. -/
structure Cut {C : Type} (i : A → B) (r : B → C) [Zero C] where
  H : Type
  K : Type
  a : A → H
  b : B → K
  inc : H → K
  faithful : Function.Injective b
  comm : ∀ x, b (i x) = inc (a x)
  ambient : ∀ z, r z = 0 → ∃ u, inc u = b z
  reflect : ∀ u z, inc u = b z → ∃ x, a x = u

omit [AddCommGroup A] [AddCommGroup B] in
theorem restrictExact {C : Type} [Zero C] {i : A → B} {r : B → C}
    (P : Cut i r) (z : B) (hz : r z = 0) : ∃ x, i x = z := by
  obtain ⟨u,hu⟩ := P.ambient z hz
  obtain ⟨x,hx⟩ := P.reflect u z hu
  exact ⟨x,P.faithful (by rw [P.comm,hx,hu])⟩

structure Square (j : A → B) (n : B → A) where
  left : Row A
  right : Row A
  up : Row B
  l : Leg left up j n
  r : Leg right up j n
  cross : ∀ a, l.back (r.f a) = 0
  inject : Function.Injective left.i
  upstairs : Cut up.i up.r
  cancel : ∀ a, j a + j a = 0

variable {j : A → B} {n : B → A}

theorem combined (D : Square j n) {x : A}
    (a : D.left.F) (a' : D.right.F) (ha : D.left.r a = x) (ha' : D.right.r a' = x) :
    ∃ b, n b = x ∧ D.up.i b = D.l.f a + D.r.f a' := by
  obtain ⟨b,e⟩ := restrictExact D.upstairs (D.l.f a + D.r.f a') (by
    rw [map_add,D.l.reduction,D.r.reduction,ha,ha',D.cancel])
  refine ⟨b,D.inject ?_,e⟩
  rw [← D.l.norm,e,map_add,D.l.degree,D.cross,add_zero,ha]

def represents (R : Row A) (x y : A) (z : Bit) : Prop :=
  ∃ a, R.r a = x ∧ R.ct a y = z

theorem transport (D : Square j n) {x y : A} {s t : Bit}
    (hs : represents D.left x y s) (ht : represents D.right x y t)
    (hy : ∃ a, D.left.r a = y) (hy' : ∃ a, D.right.r a = y) :
    ∃ b c, n b = x ∧ n c = y ∧ t - s = D.up.ct (D.up.i b) c := by
  obtain ⟨a,ha,sa⟩ := hs
  obtain ⟨a',ha',ta⟩ := ht
  obtain ⟨d,hd⟩ := hy
  obtain ⟨d',hd'⟩ := hy'
  obtain ⟨b,hb,eb⟩ := combined D a a' ha ha'
  obtain ⟨c,hc,_⟩ := combined D d d' hd hd'
  refine ⟨b,c,hb,hc,?_⟩
  rw [eb,map_add,Pi.add_apply,D.l.natural,D.r.natural,hc,sa,ta]
  exact (by decide : ∀ u v : Bit, v - u = u + v) s t

theorem adjoint (D : Square j n) (a : A) (b : B) :
    D.up.ct (D.up.i (j a)) b = D.left.ct (D.left.i a) (n b) := by
  rw [← D.l.inclusion,D.l.natural]

structure Family (q : V → Bit) (h : V) where
  W : Type
  U : Type
  [gw : AddCommGroup W]
  [gu : AddCommGroup U]
  diag : W → U
  norm : U →+ W
  diagonal : Cut diag norm
  x : W
  y : W
  p : W → W → Bit
  rx : ∀ a, p a x = 0
  ry : ∀ a, p a y = 0
  sq : V → Square diag norm
  first : ∀ v a b, (sq v).left.ct ((sq v).left.i a) b = p a b
  symm : ∀ v b c, (sq v).up.ct ((sq v).up.i b) c = (sq v).up.ct ((sq v).up.i c) b
  affine : ∀ b c, low 2 (fun v => (sq v).up.ct ((sq v).up.i b) c)
  atLeft : ∀ v, represents (sq v).left x y (q v)
  atRight : ∀ v, represents (sq v).right x y (q (v+h))
  yLeft : ∀ v, ∃ a, (sq v).left.r a = y
  yRight : ∀ v, ∃ a, (sq v).right.r a = y

attribute [instance] Family.gw Family.gu

def comparison {q : V → Bit} {h : V} (F : Family q h) : Comparison q h where
  A := F.W
  B := F.U
  norm := F.norm
  diag := F.diag
  ker b hb := by
    obtain ⟨a,ha⟩ := restrictExact F.diagonal b hb
    exact ⟨a,ha.symm⟩
  x := F.x
  y := F.y
  base := F.p
  radicalX := F.rx
  radicalY := F.ry
  p v b c := (F.sq v).up.ct ((F.sq v).up.i b) c
  symmetric := F.symm
  sub v b c d := by rw [map_sub,map_sub,Pi.sub_apply]
  adjoint v a b := (adjoint (F.sq v) a b).trans (F.first v a _)
  affine := F.affine
  lifts v := transport (F.sq v) (F.atLeft v) (F.atRight v) (F.yLeft v) (F.yRight v)

theorem count [Fintype V] (qs : List (V → Bit))
    (data : ∀ q ∈ qs, ∀ h, Nonempty (Family q h))
    (S : Finset V) (cover : ∀ v, (∀ q ∈ qs, q v = q 0) → v ∈ S) :
    Fintype.card V ≤ 2^(2*qs.length) * S.card :=
  normReturns qs (fun q hq h => (data q hq h).map comparison) S cover

end EllipticRank.SelmerComparison
