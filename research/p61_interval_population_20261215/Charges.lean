import Population

namespace Population
open IntervalLength

/-- Data integers are reduced. Bits records the number of prefix bits
actually supplied, including zero for a root query. -/
structure Frame (p h : Nat) where
  a : Nat
  b : Nat
  x : Nat
  y : Nat
  bits : Nat
  small : a < p ∧ b < p ∧ x < p ∧ y < p
  pre : bits ≤ 7 * (width (h+1) + 1)

def length {p h : Nat} (f : Frame p h) :=
  full (width p) (width f.a) (width f.b) (width f.x) (width f.y) f.bits

def ticks {p h : Nat} (time : Nat → Nat) (l : List (Frame p h)) :=
  (l.map fun f => time (length f)).sum

/-- The rate holds at each complete encoded length. No monotonicity
is assumed, and the bound does not require a positive answer. -/
theorem totalTicks {p h C : Nat} (hh : 1 ≤ h) (lo : h^7 ≤ p) (hi : p < (h+1)^7)
    {time : Nat → Nat} (rate : ∀ n, time n ≤ C * 2^(n/42))
    (l : List (Frame p h)) : ticks time l ≤ l.length * (C * 2 * (h+1)) := by
  induction l with
  | nil => simp [ticks]
  | cons f rest ih =>
    obtain ⟨ha,hb,hx,hy⟩ := f.small
    have e := reduced_bound hh lo hi ha hb hx hy f.pre (rate (length f))
    change time (length f) + ticks time rest ≤ _
    rw [List.length_cons, Nat.add_mul, Nat.one_mul, Nat.add_comm]
    exact Nat.add_le_add ih e

def scale (A C : Nat) := A + A * 21 * (C * 2)

/-- A local price can be bounded by any dominating bundle of actual
frame lengths. It need not be a path which attains the maximum. -/
def Bundle (time : Nat → Nat) (p h k A : Nat) (v : Rat) : Prop :=
  ∃ l : List (Frame p h), l.length ≤ 1 + 7 * (width (h+1) + 1) ∧
    v ≤ (((A*(h+1) + A*ticks time l) * (width p + 1)^k : Nat):Rat)

theorem bundleBound {p h k A C : Nat} (hh : 1 ≤ h) (lo : h^7 ≤ p)
    (hi : p < (h+1)^7) {time : Nat → Nat} (rate : ∀ n, time n ≤ C * 2^(n/42))
    {v : Rat} (b : Bundle time p h k A v) :
    v ≤ (scale A C : Rat)*((h:Rat)+1)*(((width p+1:Nat):Rat)^(k+1)) := by
  obtain ⟨l,sz,price⟩ := b
  have e := totalTicks hh lo hi rate l
  have preBound := prefix_bound hh lo ((width_le_iff p (width p)).mp (Nat.le_refl _))
  have count : l.length ≤ 21*(width p+1) := by omega
  have add := Nat.le_trans e (Nat.mul_le_mul_right _ count)
  have w : A*(h+1) ≤ A*(h+1)*(width p+1) := Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  have bound : (A*(h+1) + A*ticks time l) * (width p+1)^k ≤
      scale A C*(h+1)*(width p+1)^(k+1) := by
    apply Nat.le_trans (Nat.mul_le_mul_right _ (Nat.add_le_add w (Nat.mul_le_mul_left A add)))
    unfold scale
    rw [Nat.pow_succ]
    grind
  have lift := Rat.natCast_le_natCast.mpr bound
  have lifted := Rat.le_trans price lift
  simpa only [Rat.natCast_mul, Rat.natCast_pow, Rat.natCast_add, Rat.natCast_ofNat] using lifted

/-- Nonquery charges are bounded separately. No claim about an actual
program follows without pricing these phases and the frame simulation. -/
structure Costs (u : Fees) (time : Nat → Nat) (p h k A : Nat) : Prop where
  test : u.test ≤ ((A*(h+1)*(width p+1)^k:Nat):Rat)
  once : u.once ≤ ((A*(h+1)^2*(width p+1)^k:Nat):Rat)
  root : Bundle time p h k A u.price.draw
  extra : Bundle time p h k A u.price.witness
  matrix : u.price.matrix ≤ ((A*(h+1)^2*(width p+1)^k:Nat):Rat)
  verify : u.price.verify ≤ ((A*(h+1)^2*(width p+1)^k:Nat):Rat)

theorem prices {p h k A C : Nat} (hh : 1 ≤ h) (lo : h^7 ≤ p)
    (hi : p < (h+1)^7) {time : Nat → Nat} (rate : ∀ n, time n ≤ C * 2^(n/42))
    {u : Fees} (q : Costs u time p h k A) :
    Local u h (scale A C) (((width p+1:Nat):Rat)^(k+1)) := by
  have grow (x : Nat) :
      ((A*x*(width p+1)^k:Nat):Rat) ≤
        (scale A C:Rat)*(x:Rat)*(((width p+1:Nat):Rat)^(k+1)) := by
    have up : A ≤ scale A C := Nat.le_add_right ..
    have e := Nat.mul_le_mul (Nat.mul_le_mul_right x up)
      (Nat.pow_le_pow_right (Nat.succ_pos (width p)) (Nat.le_succ k))
    have b := Rat.natCast_le_natCast.mpr e
    simpa only [Rat.natCast_mul, Rat.natCast_pow] using b
  have a := grow (h+1)
  have b := grow ((h+1)^2)
  simp only [Rat.natCast_mul, Rat.natCast_pow, Rat.natCast_add, Rat.natCast_ofNat] at a b
  have x := q.test
  have y := q.once
  have z := q.matrix
  have w := q.verify
  simp only [Rat.natCast_mul, Rat.natCast_pow, Rat.natCast_add, Rat.natCast_ofNat] at x y z w
  refine ⟨Rat.natCast_nonneg,Rat.pow_nonneg Rat.natCast_nonneg,?_,?_,
    bundleBound hh lo hi rate q.root,bundleBound hh lo hi rate q.extra,?_,?_⟩ <;>
    simp only [Rat.natCast_add, Rat.natCast_ofNat] <;> first
      | exact Rat.le_trans x a
      | exact Rat.le_trans y b
      | exact Rat.le_trans z b
      | exact Rat.le_trans w b

theorem family (k A : Nat) (time : Nat → Nat)
    (rate : ∃ C, ∀ n, time n ≤ C * 2^(n/42)) :
    ∃ K : Nat, ∀ h p : Nat, 1 ≤ h → h^7 ≤ p → p < (h+1)^7 →
      ∀ u a r z R es, Population a h r z R es → Costs u time p h k A →
        Ceiling a u p K := by
  obtain ⟨C,b⟩ := rate
  obtain ⟨K,t⟩ := uniform (k+1) (scale A C)
  refine ⟨K,?_⟩
  intro h p hh lo hi u a r z R es data q
  have top := width_top (Nat.lt_of_lt_of_le (Nat.pow_pos hh) lo)
  exact t h p (width p) hh lo top u a r z R es data (prices hh lo hi b q)

theorem p61Costs (k A : Nat) (time : Nat → Nat)
    (rate : ∃ C, ∀ n, time n ≤ C * 2^(n/42)) :
    ∃ K : Nat, ∀ u a R es, Population a 420 2305843010027268529 1 R es →
      Costs u time (2^61-1) 420 k A → Ceiling a u (2^61-1) K := by
  obtain ⟨K,t⟩ := family k A time rate
  exact ⟨K,fun u a R es => t 420 (2^61-1) (by decide) p61.1 p61.2.1 u a _ _ R es⟩

end Population
#print axioms Population.totalTicks
#print axioms Population.bundleBound
#print axioms Population.prices
#print axioms Population.family
#print axioms Population.p61Costs
