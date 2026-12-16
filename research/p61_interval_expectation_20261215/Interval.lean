import Std


/-!
Arithmetic for the fixed seven-letter statement. All quantities are natural
numbers, including the exponent after division by 42. Application to a machine
requires the specified encoding lengths and a time bound on those lengths.
-/

namespace IntervalLength

/-- Binary width with the empty word for zero. -/
def width (q : Nat) : Nat := if q = 0 then 0 else q.log2 + 1

theorem width_le_iff (q n : Nat) : width q ≤ n ↔ q < 2 ^ n := by
  unfold width
  split
  · subst q
    exact iff_of_true (Nat.zero_le n) (Nat.pow_pos (by decide))
  · next h => exact Nat.log2_lt h

theorem width_top {q : Nat} (hq : 0 < q) : 2 ^ width q ≤ 2 * q := by
  have hne := Nat.ne_of_gt hq
  rw [width, ite_eq_right hne, Nat.pow_add_one']
  exact Nat.mul_le_mul_left 2 (Nat.log2_self_le hne)

/-- The supplied widths count just the data bits of the five integers.
The full frame has five separators, including the one before the prefix. -/
def full (wp wa wb wx wy bits : Nat) : Nat :=
  wp + wa + wb + wx + wy + 5 + bits

theorem prefix_bound {p h L : Nat} (hh : 0 < h) (lo : h ^ 7 ≤ p)
    (size : p < 2 ^ L) : 7 * (width (h + 1) + 1) ≤ L + 20 := by
  have hpow : 2 ^ (h + 1).log2 ≤ h + 1 := Nat.log2_self_le (by omega)
  have ht : 2 ^ ((h + 1).log2 * 7) < 2 ^ (7 + L) := by
    rw [Nat.pow_mul, Nat.pow_add]
    calc
      (2 ^ (h + 1).log2) ^ 7 ≤ (2 * h) ^ 7 :=
        Nat.pow_le_pow_left (by omega) _
      _ = 2 ^ 7 * h ^ 7 := Nat.mul_pow _ _ _
      _ < 2 ^ 7 * 2 ^ L :=
        Nat.mul_lt_mul_of_pos_left (Nat.lt_of_le_of_lt lo size) (by decide)
  have := (Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mp ht
  rw [width, ite_eq_right (by omega : h + 1 ≠ 0)]
  omega

theorem length_bound {p h L wp wa wb wx wy bits : Nat}
    (hh : 0 < h) (lo : h ^ 7 ≤ p) (size : p < 2 ^ L)
    (hp : wp ≤ L) (ha : wa ≤ L) (hb : wb ≤ L) (hx : wx ≤ L) (hy : wy ≤ L)
    (pre : bits ≤ 7 * (width (h + 1) + 1)) :
    full wp wa wb wx wy bits ≤ 6 * L + 25 := by
  have := prefix_bound hh lo size
  unfold full
  omega

/-- Convert the fixed-rate expression, with no substitution for its constant. -/
theorem time_bound {p h L len : Nat} (C : Nat) (hi : p < (h + 1) ^ 7)
    (top : 2 ^ L ≤ 2 * p) (hlen : len ≤ 6 * L + 25) :
    C * 2 ^ (len / 42) ≤ C * 2 * (h + 1) := by
  have he : (len / 42) * 7 ≤ L + 4 := by omega
  have ht : (2 ^ (len / 42)) ^ 7 ≤ (2 * (h + 1)) ^ 7 := by
    rw [← Nat.pow_mul, Nat.mul_pow]
    calc
      2 ^ (len / 42 * 7) ≤ 2 ^ (L + 4) := Nat.pow_le_pow_right (by decide) he
      _ = 2 ^ L * 2 ^ 4 := Nat.pow_add _ _ _
      _ ≤ 2 ^ 7 * (h + 1) ^ 7 := by omega
  rw [Nat.mul_assoc]
  exact Nat.mul_le_mul_left C ((Nat.pow_le_pow_iff_left (by decide : 7 ≠ 0)).mp ht)

/-- Specialization to canonical data widths and reduced field elements.
The rate premise is external. It must apply even on an unsuccessful count. -/
theorem reduced_bound {p h a b x y bits C steps : Nat}
    (hh : 0 < h) (lo : h ^ 7 ≤ p) (hi : p < (h + 1) ^ 7)
    (ha : a < p) (hb : b < p) (hx : x < p) (hy : y < p)
    (pre : bits ≤ 7 * (width (h + 1) + 1))
    (rate : steps ≤ C * 2 ^
      (full (width p) (width a) (width b) (width x) (width y) bits / 42)) :
    steps ≤ C * 2 * (h + 1) := by
  have size := (width_le_iff p (width p)).mp (Nat.le_refl _)
  have reduced : ∀ q, q < p → width q ≤ width p :=
    fun q hq => (width_le_iff q (width p)).mpr (Nat.lt_trans hq size)
  have bound := length_bound hh lo size (Nat.le_refl _) (reduced a ha)
    (reduced b hb) (reduced x hx) (reduced y hy) pre
  exact Nat.le_trans rate (time_bound C hi (width_top (by omega)) bound)

/-- Upper envelopes for P-61. Five separators in the full input, one
additive unit in the separate internal length. Individual widths may shrink. -/
theorem p61 :
    420 ^ 7 ≤ (2 : Nat) ^ 61 - 1 ∧ 2 ^ 61 - 1 < (421 : Nat) ^ 7 ∧
    width (2 ^ 61 - 1) = 61 ∧ width 421 = 9 ∧
    7 * (width 421 + 1) = 70 ∧
    full 61 61 61 61 61 70 = 380 ∧ 5 * 61 + 70 + 1 = 376 ∧
    2 ^ (full 61 61 61 61 61 70 / 42) = (512 : Nat) := by
  have hp : width (2 ^ 61 - 1) = 61 := by
    apply Nat.le_antisymm
    · exact (width_le_iff _ _).mpr (by decide)
    · have : ¬width (2 ^ 61 - 1) ≤ 60 :=
        mt (width_le_iff _ _).mp (by decide)
      omega
  have hw : width 421 = 9 := by
    apply Nat.le_antisymm
    · exact (width_le_iff _ _).mpr (by decide)
    · have : ¬width 421 ≤ 8 := mt (width_le_iff _ _).mp (by decide)
      omega
  rw [hp, hw]
  decide

#print axioms width_le_iff
#print axioms width_top
#print axioms prefix_bound
#print axioms length_bound
#print axioms time_bound
#print axioms reduced_bound
#print axioms p61

end IntervalLength


namespace IntervalGrowth

/-- Divide into blocks of length m+1. This also covers the constant polynomial. -/
theorem polynomial_bound (m L : Nat) :
    (L + 1)^m ≤ (m + 1)^m * 2^L := by
  let q := L / (m + 1)
  have len : L + 1 ≤ (m + 1) * (q + 1) :=
    Nat.succ_le_of_lt (Nat.lt_mul_div_succ L (Nat.succ_pos m))
  have expo : m * q ≤ L :=
    Nat.le_trans (Nat.mul_le_mul_right q (Nat.le_succ m)) (Nat.mul_div_le L (m + 1))
  calc
    (L + 1)^m ≤ ((m + 1) * 2^q)^m :=
      Nat.pow_le_pow_left (Nat.le_trans len
        (Nat.mul_le_mul_left (m + 1) (Nat.succ_le_of_lt Nat.lt_two_pow_self))) m
    _ = (m + 1)^m * 2^(m * q) := by rw [Nat.mul_pow, Nat.pow_mul' 2 m q]
    _ ≤ (m + 1)^m * 2^L :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) expo)

/-- The seventh power clears the denominator in the exponent comparison.
The remaining power of p absorbs any fixed polynomial in the bit length. -/
theorem growth (k C : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      (C * (h+1)^2 * (L+1)^k)^3 ≤ K * p := by
  let K := C^21 * 2^42 * ((21*k+1)^(21*k) * 2)
  refine ⟨K, ?_⟩
  intro h p L hh hp hL
  have size : (h+1)^42 ≤ 2^42 * p^6 := by
    have twice : h + 1 ≤ 2*h := by
      rw [Nat.two_mul]
      exact Nat.add_le_add_left hh h
    calc
      (h+1)^42 ≤ (2*h)^42 := Nat.pow_le_pow_left twice _
      _ = 2^42 * (h^7)^6 := by rw [Nat.mul_pow, ← Nat.pow_mul]
      _ ≤ 2^42 * p^6 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hp 6)
  have bits : (L+1)^(21*k) ≤ (21*k+1)^(21*k) * (2*p) :=
    Nat.le_trans (polynomial_bound (21*k) L) (Nat.mul_le_mul_left _ hL)
  apply (Nat.pow_le_pow_iff_left (n := 7) (by decide)).mp
  calc
    ((C * (h+1)^2 * (L+1)^k)^3)^7 =
        C^21 * (h+1)^42 * (L+1)^(21*k) := by
      rw [← Nat.pow_mul, Nat.mul_pow, Nat.mul_pow, ← Nat.pow_mul,
          Nat.pow_mul' (L+1) 21 k]
    _ ≤ C^21 * (2^42 * p^6) * ((21*k+1)^(21*k) * (2*p)) :=
      Nat.mul_le_mul (Nat.mul_le_mul_left _ size) bits
    _ = K * p^7 := by
      unfold K
      rw [Nat.pow_succ p 6, ← Nat.mul_assoc (C^21) (2^42),
          ← Nat.mul_assoc ((21*k+1)^(21*k)) 2, Nat.mul_mul_mul_comm]
    _ ≤ K^7 * p^7 := Nat.mul_le_mul_right _ (Nat.le_self_pow (by decide) K)
    _ = (K * p)^7 := (Nat.mul_pow K p 7).symm

end IntervalGrowth

#print axioms IntervalGrowth.polynomial_bound
#print axioms IntervalGrowth.growth


/-! Clipping above the threshold. Only arguments at least nine are needed
for the comparison, so J below denotes the polynomial on that branch. -/
namespace IntervalClip

def J (x : Rat) := x * (x-2) * (x-4) * (x-5) * (x-6) * (x-7) * (x-8)
def n (x z : Rat) := x / 2 + z + 1
def W (x z : Rat) := J x ^ 2 / n x z

private theorem product {a b c d : Rat} (ha : 0 ≤ a) (hd : 0 ≤ d)
    (hab : a ≤ b) (hcd : c ≤ d) : a * c ≤ b * d :=
  Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hcd ha)
    (Rat.mul_le_mul_of_nonneg_right hab hd)

private theorem exchange (a b c d : Rat) :
    (a * b) * (c * d) = (a * c) * (b * d) := by grind

private theorem cross {a b c d e f g i : Rat} (hab : 0 ≤ a*b) (hgi : 0 ≤ g*i)
    (h₁ : a*b ≤ c*d) (h₂ : e*f ≤ g*i) :
    (a*e)*(b*f) ≤ (c*g)*(d*i) := by
  rw [exchange a e, exchange c g]
  exact product hab hgi h₁ h₂

private theorem denomPos {x z : Rat} (hx : 0 ≤ x) (hz : 0 ≤ z) : 0 < n x z := by
  have h : 0 ≤ x / 2 + z := Rat.add_nonneg
    (Rat.mul_nonneg hx (Rat.le_of_lt (Rat.inv_pos.mpr (by decide)))) hz
  have h' : 0 + 1 ≤ x / 2 + z + 1 := Rat.add_le_add_right.mpr h
  rw [Rat.zero_add] at h'
  exact Rat.not_le.mp (fun h₀ => Rat.not_le.mpr (by decide : (0:Rat) < 1) (Rat.le_trans h' h₀))

-- For the product of the first k factors, keep both comparisons needed
-- by the two copies of J in the numerator of W.
private structure Partial (x y z a b : Rat) (k : Nat) : Prop where
  left : 0 ≤ a
  right : 0 ≤ b
  mono : a ≤ b
  power : a * y^k ≤ b * x^k
  denom : a * n y z ≤ b * n x z

variable {x y z : Rat}

private theorem first (hx : 0 ≤ x) (hxy : x ≤ y) (hz : 0 ≤ z) :
    Partial x y z x y 1 := by
  refine ⟨hx, Rat.le_trans hx hxy, hxy, ?_, ?_⟩
  · rw [Rat.pow_one, Rat.pow_one, Rat.mul_comm x]
    exact Rat.le_refl
  · unfold n
    rw [Rat.add_assoc, Rat.add_assoc, Rat.mul_add x, Rat.mul_add y]
    have same : x * (y / 2) = y * (x / 2) := by
      rw [Rat.div_def, Rat.div_def, ← Rat.mul_assoc, Rat.mul_comm x, Rat.mul_assoc]
    rw [same]
    exact Rat.add_le_add_left.mpr
      (Rat.mul_le_mul_of_nonneg_right hxy (Rat.add_nonneg hz (by decide : (0:Rat) ≤ 1)))

private theorem extend {a b : Rat} {k : Nat} (p : Partial x y z a b k)
    (hx : 9 ≤ x) (hxy : x ≤ y) (hz : 0 ≤ z)
    (c : Rat) (hc : 0 ≤ c) (hc9 : c ≤ 9) :
    Partial x y z (a * (x-c)) (b * (y-c)) (k+1) := by
  have hcx := Rat.le_trans hc9 hx
  have x0 := Rat.le_trans hc hcx
  have y0 := Rat.le_trans x0 hxy
  have lo := (Rat.le_iff_sub_nonneg c x).mp hcx
  have hi := (Rat.le_iff_sub_nonneg c y).mp (Rat.le_trans hcx hxy)
  have step : x-c ≤ y-c := by
    rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg]
    exact Rat.add_le_add_right.mpr hxy
  refine ⟨Rat.mul_nonneg p.left lo, Rat.mul_nonneg p.right hi,
    product p.left hi p.mono step, ?_, ?_⟩
  · have scaled : (x-c)*y ≤ (y-c)*x := by
      rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, Rat.add_mul, Rat.add_mul,
        Rat.mul_comm x y, Rat.neg_mul, Rat.neg_mul]
      exact Rat.add_le_add_left.mpr
        (Rat.neg_le_neg (Rat.mul_le_mul_of_nonneg_left hxy hc))
    rw [Rat.pow_succ, Rat.pow_succ]
    exact cross (Rat.mul_nonneg p.left (Rat.pow_nonneg y0)) (Rat.mul_nonneg hi x0)
      p.power scaled
  · rw [Rat.mul_assoc, Rat.mul_assoc, Rat.mul_comm (x-c), Rat.mul_comm (y-c),
      ← Rat.mul_assoc, ← Rat.mul_assoc]
    exact product (Rat.mul_nonneg p.left (Rat.le_of_lt (denomPos y0 hz))) hi p.denom step

private theorem seven (hx : 9 ≤ x) (hxy : x ≤ y) (hz : 0 ≤ z) :
    Partial x y z (J x) (J y) 7 := by
  have p := first (Rat.le_trans (by decide : (0:Rat) ≤ 9) hx) hxy hz
  have q := extend p hx hxy hz 2 (by decide) (by decide)
  have s := extend q hx hxy hz 4 (by decide) (by decide)
  have t := extend s hx hxy hz 5 (by decide) (by decide)
  have u := extend t hx hxy hz 6 (by decide) (by decide)
  have v := extend u hx hxy hz 7 (by decide) (by decide)
  exact extend v hx hxy hz 8 (by decide) (by decide)

theorem words (hx : 9 ≤ x) (hxy : x ≤ y) : J x * y^7 ≤ J y * x^7 :=
  (seven hx hxy (Rat.le_refl (a := 0))).power

private theorem compareWeights {a b c d u v : Rat} (hu : 0 < u) (hv : 0 < v)
    (h : (a*a)*(c*v) ≤ (b*b)*(d*u)) : (a^2/u)*c ≤ (b^2/v)*d := by
  apply Rat.le_of_mul_le_mul_right _ (Rat.mul_pos hu hv)
  rw [exchange (_/u), Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp hu).2.symm,
    Rat.mul_comm u v, exchange (_/v), Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp hv).2.symm,
    Rat.pow_succ a 1, Rat.pow_succ b 1, Rat.pow_one, Rat.pow_one]
  exact h

/-- Both clipping hypotheses for h = x and f = y on the active branch. -/
theorem clipping (hx : 9 ≤ x) (hxy : x ≤ y) (hz : 0 ≤ z) :
    W x z ≤ W y z ∧ W x z * y^7 ≤ W y z * x^7 := by
  have p := seven hx hxy hz
  have x0 := Rat.le_trans (by decide : (0:Rat) ≤ 9) hx
  have y0 := Rat.le_trans x0 hxy
  have u := denomPos x0 hz
  have v := denomPos y0 hz
  have right := Rat.mul_nonneg p.right (Rat.le_of_lt u)
  constructor
  · have h := compareWeights (a := J x) (b := J y) (c := 1) (d := 1) u v
    have mono := Rat.mul_le_mul_of_nonneg_right p.mono (by decide : (0:Rat) ≤ 1)
    have bound := h (cross (Rat.mul_nonneg p.left (by decide)) right mono p.denom)
    rw [Rat.mul_one, Rat.mul_one] at bound
    exact bound
  · exact compareWeights u v
      (cross (Rat.mul_nonneg p.left (Rat.pow_nonneg y0)) right p.power p.denom)

#print axioms IntervalClip.words
#print axioms IntervalClip.clipping

end IntervalClip


/-!
Finite weighted energy accounting. The model data and the two inequalities
from clipping are hypotheses. No geometry or sampling theorem is imported.
-/

namespace IntervalEnergy

/-- W is the full weight and w the weight after clipping at h. R is
the individual model's residual allowance, not a bound on its mean. -/
structure Model (h : Rat) where
  f : Rat
  n : Rat
  J : Rat
  S : Rat
  D : Rat
  R : Rat
  W : Rat
  w : Rat
  hf : 0 ≤ f
  hn : 0 < n
  hJ : 0 ≤ J
  hS : 0 ≤ S
  hD : 0 ≤ D
  hR : 0 ≤ R
  hw : 0 ≤ w
  clip : w ≤ W
  clipSeventh : w * f^7 ≤ W * h^7
  weight : W * n = J^2
  coverage : J^2 ≤ S * D
  energy : D ≤ 5040 * f^7 + R

private theorem swap (a b c : Rat) : a * (b * c) = b * (a * c) := by
  rw [← Rat.mul_assoc, Rat.mul_comm a b, Rat.mul_assoc]

theorem addBounds {a b c d : Rat} (hab : a ≤ b) (hcd : c ≤ d) :
    a + c ≤ b + d :=
  Rat.le_trans (Rat.add_le_add_right.mpr hab) (Rat.add_le_add_left.mpr hcd)

private theorem positive {a b : Rat} (ha : 0 < a) (hab : a ≤ b) : 0 < b :=
  Rat.not_le.mp (fun h => Rat.not_le.mpr ha (Rat.le_trans hab h))

private theorem nonzero {a : Rat} (ha : 0 < a) : a ≠ 0 :=
  (Rat.lt_iff_le_and_ne.mp ha).2.symm

private theorem divide {a b c : Rat} (hb : 0 < b) (h : a ≤ c * b) : a / b ≤ c := by
  apply Rat.le_of_mul_le_mul_right _ hb
  rw [Rat.div_mul_cancel (nonzero hb)]
  exact h

private theorem allowance {h r R : Rat} (hh : 0 ≤ h) (hr : 0 ≤ r) (hR : 0 ≤ R) :
    0 ≤ r * (5040 * h^7 + R) :=
  Rat.mul_nonneg hr (Rat.add_nonneg (Rat.mul_nonneg (by decide) (Rat.pow_nonneg hh)) hR)

variable {h r : Rat}

/-- Every model with positive acceptance mass has a positive hit count. -/
theorem hitsPositive (m : Model h) (hw : 0 < m.w) : 0 < m.S := by
  have hprod := Rat.mul_pos (positive hw m.clip) m.hn
  rw [m.weight] at hprod
  have hSD := positive hprod m.coverage
  apply Rat.lt_iff_le_and_ne.mpr
  refine ⟨m.hS, fun hz => ?_⟩
  rw [← hz, Rat.zero_mul] at hSD
  exact nonzero hSD rfl

/-- The left side is zero on discarded models, even when S is zero. -/
theorem pointwise (m : Model h) (hh : 0 ≤ h) (hr : 0 ≤ r) :
    m.w * m.n * r / m.S ≤ r * (5040 * h^7 + m.R) := by
  rcases Rat.le_iff_lt_or_eq.mp m.hw with hw | hw
  · have hD : m.w * m.D ≤ m.W * (5040 * h^7 + m.R) := by
      apply Rat.le_trans (Rat.mul_le_mul_of_nonneg_left m.energy m.hw)
      rw [Rat.mul_add, Rat.mul_add, swap m.w 5040, swap m.W 5040]
      exact addBounds (Rat.mul_le_mul_of_nonneg_left m.clipSeventh (by decide))
        (Rat.mul_le_mul_of_nonneg_right m.clip m.hR)
    have base : m.w * m.n ≤ (5040 * h^7 + m.R) * m.S := by
      apply Rat.le_of_mul_le_mul_left _ (positive hw m.clip)
      calc
        _ = m.w * m.J^2 := by rw [swap m.W m.w, m.weight]
        _ ≤ m.w * (m.S * m.D) := Rat.mul_le_mul_of_nonneg_left m.coverage m.hw
        _ = (m.w * m.D) * m.S := by rw [Rat.mul_comm m.S, Rat.mul_assoc]
        _ ≤ _ := by
          rw [← Rat.mul_assoc m.W]
          exact Rat.mul_le_mul_of_nonneg_right hD m.hS
    apply divide (hitsPositive m hw)
    rw [Rat.mul_comm (m.w * m.n) r, Rat.mul_assoc r]
    exact Rat.mul_le_mul_of_nonneg_left base hr
  · rw [← hw, Rat.zero_mul, Rat.zero_mul, Rat.div_def, Rat.zero_mul]
    exact allowance hh hr m.hR

def draws (r : Rat) (m : Model h) : Rat := m.w * m.n * r / m.S

/-- The residual sum is unweighted. This does not assume independence
between residual energy and the acceptance weight. -/
theorem sumBound (ms : List (Model h)) (hh : 0 ≤ h) (hr : 0 ≤ r) :
    (ms.map (draws r)).sum ≤
      r * ((ms.length : Rat) * (5040 * h^7) + (ms.map Model.R).sum) := by
  induction ms with
  | nil =>
    change 0 ≤ r * (0 * (5040 * h^7) + 0)
    rw [Rat.zero_mul, Rat.zero_add, Rat.mul_zero]
    exact Rat.le_refl
  | cons m ms ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, Rat.natCast_add,
      Rat.natCast_ofNat]
    apply Rat.le_trans (addBounds (pointwise m hh hr) ih)
    rw [← Rat.mul_add, Rat.add_mul, Rat.one_mul]
    rw [Rat.add_assoc, Rat.add_left_comm m.R, ← Rat.add_assoc,
      Rat.add_comm (5040 * h^7)]
    exact Rat.le_refl

/-- The accepted-model mean is the ratio of the weighted sum to total
weight. The two mean hypotheses are in denominator-cleared form. -/
theorem acceptedMean (ms : List (Model h)) (hh : 0 ≤ h) (hr : 0 ≤ r)
    (w₀ R₀ : Rat) (hne : ms ≠ []) (hw₀ : 0 < w₀) (hR₀ : 0 ≤ R₀)
    (mass : (ms.length : Rat) * w₀ ≤ (ms.map Model.w).sum)
    (residual : (ms.map Model.R).sum ≤ (ms.length : Rat) * R₀) :
    (ms.map (draws r)).sum / (ms.map Model.w).sum ≤ r * (5040 * h^7 + R₀) / w₀ := by
  have len : 0 < (ms.length : Rat) := Rat.natCast_pos.mpr (List.length_pos_iff.mpr hne)
  apply divide (positive (Rat.mul_pos len hw₀) mass)
  calc
    _ ≤ _ := sumBound ms hh hr
    _ ≤ r * ((ms.length : Rat) * (5040 * h^7) + (ms.length : Rat) * R₀) :=
      Rat.mul_le_mul_of_nonneg_left (Rat.add_le_add_left.mpr residual) hr
    _ = (r * (5040 * h^7 + R₀) / w₀) * ((ms.length : Rat) * w₀) := by
      rw [← Rat.mul_add, swap r (ms.length : Rat), swap (_ / w₀) (ms.length : Rat),
        Rat.div_mul_cancel (nonzero hw₀)]
    _ ≤ _ := Rat.mul_le_mul_of_nonneg_left mass
      (Rat.mul_nonneg (allowance hh hr hR₀) (Rat.le_of_lt (Rat.inv_pos.mpr hw₀)))

#print axioms IntervalEnergy.addBounds
#print axioms IntervalEnergy.hitsPositive
#print axioms IntervalEnergy.pointwise
#print axioms IntervalEnergy.sumBound
#print axioms IntervalEnergy.acceptedMean

end IntervalEnergy


/-! Finite expected costs. A list entry represents an event with rational
probability mass. Its two charges already include their event probabilities.
No independence between costs and outcomes is used. -/
namespace Cold

def total {α : Type} (l : List α) (f : α → Rat) := (l.map f).sum

structure Trial where
  starts : Rat
  exits : Rat
  failed : Rat
  passed : Rat
  good : 0 ≤ exits ∧ exits ≤ starts ∧ 0 ≤ failed ∧ 0 ≤ passed

abbrev entered (l : List Trial) := total l Trial.starts
abbrev completed (l : List Trial) := total l Trial.exits
abbrev spent (l : List Trial) := total l fun t => t.failed + t.passed

/-- Entry includes every outcome. An extra price may be charged on exit. -/
def Valid (l : List Trial) (mult base extra : Rat) : Prop :=
  ∀ t ∈ l, t.starts ≤ mult * t.exits ∧
    t.failed + t.passed ≤ base * t.starts + extra * t.exits

theorem totals {l : List Trial} {mult base extra : Rat} (ok : Valid l mult base extra) :
    entered l ≤ mult * completed l ∧
    spent l ≤ base * entered l + extra * completed l := by
  induction l with
  | nil => simp [entered, completed, spent, total, Rat.mul_zero, Rat.add_zero]
  | cons t l ih =>
    have h := ok t (List.mem_cons_self ..)
    have u := ih fun x hx => ok x (List.mem_cons_of_mem _ hx)
    change t.starts + entered l ≤ mult * (t.exits + completed l) ∧
      t.failed + t.passed + spent l ≤
        base * (t.starts + entered l) + extra * (t.exits + completed l)
    rw [Rat.mul_add, Rat.mul_add, Rat.mul_add]
    exact ⟨IntervalEnergy.addBounds h.1 u.1, by have := IntervalEnergy.addBounds h.2 u.2; grind⟩

structure Prices where
  draw : Rat
  witness : Rat
  matrix : Rat
  verify : Rat
  hd : 0 ≤ draw
  hw : 0 ≤ witness
  hm : 0 ≤ matrix
  hv : 0 ≤ verify

structure Model where
  mass : Rat
  rows : Rat
  wait : Rat
  blocks : List Trial
  draws : List Trial
  attempts : List Trial
  nn : 0 ≤ mass ∧ 0 ≤ rows ∧ 0 ≤ wait

def ValidModel (p : Prices) (m : Model) : Prop :=
  Valid m.blocks 2 p.verify 0 ∧ completed m.blocks ≤ m.mass ∧
  Valid m.draws m.wait p.draw p.witness ∧ completed m.draws ≤ m.rows * entered m.blocks ∧
  Valid m.attempts 2 p.matrix 0 ∧ completed m.attempts ≤ entered m.blocks

def cost (m : Model) := spent m.blocks + spent m.draws + spent m.attempts

theorem single {p : Prices} {m : Model} (ok : ValidModel p m) :
    cost m ≤ 2 * (p.draw * (m.wait * (m.rows * m.mass)) +
      p.witness * (m.rows * m.mass) + (2*p.matrix + p.verify)*m.mass) := by
  obtain ⟨blocks, hb, draws, hd, attempts, ha⟩ := ok
  have bl := totals blocks
  have dr := totals draws
  have atts := totals attempts
  have two : (0 : Rat) ≤ 2 := by decide
  have b := Rat.le_trans bl.1 (Rat.mul_le_mul_of_nonneg_left hb two)
  have hits := Rat.le_trans hd (Rat.mul_le_mul_of_nonneg_left b m.nn.2.1)
  have calls := Rat.le_trans dr.1 (Rat.mul_le_mul_of_nonneg_left hits m.nn.2.2)
  have tries := Rat.le_trans atts.1
    (Rat.mul_le_mul_of_nonneg_left (Rat.le_trans ha b) two)
  have x := Rat.le_trans dr.2 (IntervalEnergy.addBounds (Rat.mul_le_mul_of_nonneg_left calls p.hd)
    (Rat.mul_le_mul_of_nonneg_left hits p.hw))
  have y := Rat.mul_le_mul_of_nonneg_left b p.hv
  have z := Rat.mul_le_mul_of_nonneg_left tries p.hm
  have u := bl.2
  have v := atts.2
  unfold cost
  grind

theorem aggregate {p : Prices} {models : List Model}
    (ok : ∀ m ∈ models, ValidModel p m) :
    total models cost ≤ 2 * (p.draw * total models (fun m => m.wait * (m.rows * m.mass)) +
      p.witness * total models (fun m => m.rows * m.mass) +
      (2*p.matrix + p.verify) * total models Model.mass) := by
  induction models with
  | nil => simp [total, Rat.mul_zero, Rat.add_zero]
  | cons m ms ih =>
    have step := IntervalEnergy.addBounds (single (ok m (List.mem_cons_self ..)))
      (ih fun x hx => ok x (List.mem_cons_of_mem _ hx))
    simp only [total, List.map_cons, List.sum_cons] at step ⊢
    grind

end Cold
#print axioms Cold.totals
#print axioms Cold.single
#print axioms Cold.aggregate


namespace Cold
/-- All constraints are on finite prefixes. 'once' is paid exactly once,
including any fixed program construction charged to this input. -/
structure Book where
  once : Rat
  setup : List Trial
  models : List Model
  prices : Prices
  factor : Rat
  test : Rat
  onceOK : 0 ≤ once
  testOK : 0 ≤ test
  setupOK : Valid setup factor test 0
  singleSetup : completed setup ≤ 1
  factorOK : 0 ≤ factor
  massOK : total models Model.mass ≤ 1
  runs : ∀ m ∈ models, ValidModel prices m

def work (b : Book) := b.once + spent b.setup + total b.models cost
def need (b : Book) := total b.models (fun m => m.wait * (m.rows * m.mass))
def count (b : Book) := total b.models (fun m => m.rows * m.mass)

theorem coldCost (b : Book) :
    work b ≤ b.once + b.test * b.factor +
      2 * (b.prices.draw * need b + b.prices.witness * count b +
        (2 * b.prices.matrix + b.prices.verify)) := by
  have setup := totals b.setupOK
  have hi := Rat.le_trans setup.1 (Rat.mul_le_mul_of_nonneg_left b.singleSetup b.factorOK)
  have init := Rat.mul_le_mul_of_nonneg_left hi b.testOK
  have paid := setup.2
  have a := aggregate b.runs
  have block := Rat.mul_le_mul_of_nonneg_left b.massOK (Rat.add_nonneg
    (Rat.mul_nonneg (by decide : (0 : Rat) ≤ 2) b.prices.hm) b.prices.hv)
  unfold work need count
  grind

/-- Bound the draw term from average residual and average acceptance data.
The link says the accepted mass assigned to each model is proportional to its
clipped weight, in the form of one equality after grouping identical terms. -/
theorem useEnergy {h r : Rat} (b : Book) (ms : List (IntervalEnergy.Model h))
    (hh : 0 ≤ h) (hr : 0 ≤ r) (w₀ R₀ : Rat) (hne : ms ≠ [])
    (hw₀ : 0 < w₀) (hR₀ : 0 ≤ R₀)
    (mass : (ms.length : Rat) * w₀ ≤ (ms.map IntervalEnergy.Model.w).sum)
    (residual : (ms.map IntervalEnergy.Model.R).sum ≤ (ms.length : Rat) * R₀)
    (link : need b = (ms.map (IntervalEnergy.draws r)).sum /
      (ms.map IntervalEnergy.Model.w).sum) :
    need b ≤ r * (5040 * h^7 + R₀) / w₀ := by
  rw [link]
  exact IntervalEnergy.acceptedMean ms hh hr w₀ R₀ hne hw₀ hR₀ mass residual

/-- Charge bounds at scale U for each individual term, before retry factors. -/
def Within (b : Book) (U : Rat) : Prop :=
  b.once ≤ U ∧ b.test * b.factor ≤ U ∧
  b.prices.draw * need b ≤ U ∧ b.prices.witness * count b ≤ U ∧
  b.prices.matrix ≤ U ∧ b.prices.verify ≤ U

theorem phases {U : Rat} {b : Book} (ok : Within b U) :
    work b ≤ 12 * U := by
  obtain ⟨f,s,d,w,m,v⟩ := ok
  have h := coldCost b
  grind

/-- One constant for all choices of inputs and all finite charged prefixes. -/
theorem coldGrowth (k C : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ b : Book, Within b ((C * (h+1)^2 * (L+1)^k : Nat) : Rat) →
      ∃ upper : Nat, work b ≤ (upper : Rat) ∧ upper^3 ≤ K*p := by
  obtain ⟨K,hK⟩ := IntervalGrowth.growth k (12*C)
  refine ⟨K, ?_⟩
  intro h p L hh hp hL b ok
  refine ⟨_, ?_, hK h p L hh hp hL⟩
  rw [Nat.mul_assoc 12, Nat.mul_assoc 12, Rat.natCast_mul, Rat.natCast_ofNat]
  exact phases ok

/-- A failure can be arbitrarily expensive even with a half chance of exit
and zero success charge. This rules out accounting by successful work only. -/
theorem failureCost (v : Rat) (hv : 0 ≤ v) :
    ∃ t : Trial, t.starts = 1 ∧ t.starts = 2*t.exits ∧ t.passed = 0 ∧
      v < spent [t] := by
  let t : Trial := ⟨1, 1/2, v+1, 0, by grind⟩
  refine ⟨t, rfl, ?_, rfl, ?_⟩
  · simp only [t]; grind
  · change v < (v+1)+0+0
    grind

#print axioms coldCost
#print axioms useEnergy
#print axioms phases
#print axioms coldGrowth
#print axioms failureCost
end Cold


namespace Cold

/-- Align the same list of models, including zero-weight ones. -/
inductive Match (h r den : Rat) :
    List Model → List (IntervalEnergy.Model h) → Prop where
  | nil : Match h r den [] []
  | cons {a : Model} {e : IntervalEnergy.Model h} {xs es} :
      a.mass = e.w / den → a.rows = e.n → a.wait = r / e.S →
      Match h r den xs es → Match h r den (a :: xs) (e :: es)

theorem weighted {h r den : Rat} {xs es}
    (pairs : Match h r den xs es) :
    total xs (fun m => m.wait * (m.rows * m.mass)) =
      (es.map (IntervalEnergy.draws r)).sum / den := by
  induction pairs with
  | nil => simp [total, Rat.div_def, Rat.zero_mul]
  | @cons a e xs es hm hn hw _ ih =>
    change a.wait * (a.rows * a.mass) + total xs _ = _
    rw [hm, hn, hw, ih, List.map_cons, List.sum_cons]
    unfold IntervalEnergy.draws
    simp only [Rat.div_def]
    grind

/-- The multipliers c and j are independent of the input and the horizon.
Here H=h+1 and t=(L+1)^k. The linear price includes the allowance for
encoding, all machine calls and witness checking, including at misses. -/
structure Inputs (b : Book) (h r c j t : Rat) where
  es : List (IntervalEnergy.Model h)
  w₀ : Rat
  R₀ : Rat
  hpos : 0 ≤ h
  rpos : 0 ≤ r
  cpos : 0 ≤ c
  jpos : 0 ≤ j
  tpos : 0 ≤ t
  hne : es ≠ []
  hw₀ : 0 < w₀
  hR₀ : 0 ≤ R₀
  mass : (es.length : Rat)*w₀ ≤ (es.map IntervalEnergy.Model.w).sum
  residual : (es.map IntervalEnergy.Model.R).sum ≤ (es.length : Rat)*R₀
  pairs : Match h r (es.map IntervalEnergy.Model.w).sum b.models es
  energyScale : r*(5040*h^7 + R₀) ≤ (j*(h+1))*w₀
  rowScale : count b ≤ j*(h+1)
  once : b.once ≤ c*(h+1)^2*t
  setup : b.test*b.factor ≤ c*(h+1)^2*t
  draw : b.prices.draw ≤ c*(h+1)*t
  extra : b.prices.witness ≤ c*(h+1)*t
  matrix : b.prices.matrix ≤ c*(h+1)^2*t
  verify : b.prices.verify ≤ c*(h+1)^2*t

theorem fromInputs {b : Book} {h r c j t : Rat} (a : Inputs b h r c j t) :
    Within b (c*(j+1)*(h+1)^2*t) := by
  have w := useEnergy b a.es a.hpos a.rpos a.w₀ a.R₀ a.hne a.hw₀ a.hR₀
    a.mass a.residual (weighted a.pairs)
  have d : need b ≤ j*(h+1) := by
    apply Rat.le_trans w
    apply Rat.le_of_mul_le_mul_right _ a.hw₀
    rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp a.hw₀).2.symm]
    exact a.energyScale
  have hp := Rat.add_nonneg a.hpos (by decide : (0:Rat) ≤ 1)
  have nn := Rat.mul_nonneg a.jpos hp
  have pad := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg a.cpos a.jpos)
    (Rat.pow_nonneg (n:=2) hp)) a.tpos
  have slack := Rat.mul_nonneg (Rat.mul_nonneg a.cpos (Rat.pow_nonneg (n:=2) hp)) a.tpos
  have lo : c*(h+1)^2*t ≤ c*(j+1)*(h+1)^2*t := by grind
  have price {p n : Rat} (hp' : 0 ≤ p) (pn : p ≤ c*(h+1)*t) (hn : n ≤ j*(h+1)) :
      p*n ≤ c*(j+1)*(h+1)^2*t := by
    apply Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hn hp')
    apply Rat.le_trans (Rat.mul_le_mul_of_nonneg_right pn nn)
    grind
  exact ⟨Rat.le_trans a.once lo, Rat.le_trans a.setup lo, price b.prices.hd a.draw d,
    price b.prices.hw a.extra a.rowScale, Rat.le_trans a.matrix lo, Rat.le_trans a.verify lo⟩

theorem uniform (k c j : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ b : Book, ∀ r : Rat, Inputs b h r c j (((L+1 : Nat) : Rat)^k) →
      ∃ upper : Nat, work b ≤ (upper : Rat) ∧ upper^3 ≤ K*p := by
  obtain ⟨K, bound⟩ := coldGrowth k (c*(j+1))
  refine ⟨K, ?_⟩
  intro h p L hh hp hL b r a
  apply bound h p L hh hp hL b
  simp only [Rat.natCast_mul, Rat.natCast_pow, Rat.natCast_add, Rat.natCast_ofNat]
  have e := fromInputs a
  simp only [Rat.natCast_add, Rat.natCast_ofNat] at e
  exact e

#print axioms weighted
#print axioms fromInputs
#print axioms uniform
end Cold


namespace Cold

/-- A deliberately coarse sufficient multiplier for the energy condition. -/
def generous : Nat := 256 * (5040 + 28*4^7) * 4^14

theorem energyScale {h r R w : Rat} (hh : 0 ≤ h) (hr : 0 ≤ r)
    (order : r ≤ 256*h^7) (energy : R ≤ (28*4^7)*h^7)
    (weight : h^13 ≤ 4^14*w) :
    r*(5040*h^7 + R) ≤ ((generous : Rat)*(h+1))*w := by
  have h7 := Rat.pow_nonneg (n:=7) hh
  have h13 := Rat.pow_nonneg (n:=13) hh
  have a : 0 ≤ 5040*h^7 + (28*4^7)*h^7 :=
    Rat.add_nonneg (Rat.mul_nonneg (by decide) h7)
      (Rat.mul_nonneg (Rat.mul_nonneg (by decide) (Rat.pow_nonneg (by decide))) h7)
  have b := Rat.mul_le_mul_of_nonneg_left ((Rat.add_le_add_left (c:=5040*h^7)).mpr energy) hr
  apply Rat.le_trans b
  apply Rat.le_trans (Rat.mul_le_mul_of_nonneg_right order a)
  have c : 0 ≤ (256:Rat)*(5040+28*4^7) :=
    Rat.mul_nonneg (by decide) (Rat.add_nonneg (by decide)
      (Rat.mul_nonneg (by decide) (Rat.pow_nonneg (by decide))))
  have d := Rat.mul_le_mul_of_nonneg_right
    (show h ≤ h+1 by grind) h13
  have e := Rat.mul_le_mul_of_nonneg_left weight
    (Rat.add_nonneg hh (by decide : (0:Rat) ≤ 1))
  have u := Rat.mul_le_mul_of_nonneg_left (Rat.le_trans d e) c
  unfold generous
  simp only [Rat.natCast_mul, Rat.natCast_add, Rat.natCast_pow, Rat.natCast_ofNat]
  grind

/-- An abstract accounting check: one unit of model mass, all four stages
reached. At every stage both failed and passed work are charged. -/
def exampleTrial : Trial := ⟨1, 1/2, 3, 1, by grind⟩

def exampleModel : Model :=
  ⟨1, 1, 2, [exampleTrial], [exampleTrial], [exampleTrial], by grind⟩

def examplePrices : Prices := ⟨4, 0, 4, 4, by decide, by decide, by decide, by decide⟩

theorem sampleTrial : Valid [exampleTrial] 2 4 0 := by
  intro t ht
  simp only [List.mem_singleton] at ht
  subst t
  simp only [exampleTrial]
  grind

theorem sampleModel : ValidModel examplePrices exampleModel := by
  have e : completed [exampleTrial] = 1/2 := by
    change 1/2+0 = (1/2:Rat)
    rw [Rat.add_zero]
  have a : entered [exampleTrial] = 1 := by
    change 1+0 = (1:Rat)
    rw [Rat.add_zero]
  refine ⟨sampleTrial, ?_, sampleTrial, ?_, sampleTrial, ?_⟩
  all_goals simp only [exampleModel, e, a]; grind

def sampleBook : Book where
  once := 1
  setup := [exampleTrial]
  models := [exampleModel]
  prices := examplePrices
  factor := 2
  test := 4
  onceOK := by decide
  testOK := by decide
  setupOK := sampleTrial
  singleSetup := by change (1:Rat)/2 + 0 ≤ 1; grind
  factorOK := by decide
  massOK := by change (1:Rat) + 0 ≤ 1; grind
  runs := by
    intro m hm
    simp only [List.mem_singleton] at hm
    subst m
    exact sampleModel

theorem sampleWork : work sampleBook = 17 ∧ work sampleBook ≤ 49 := by
  have s : spent [exampleTrial] = 4 := by
    change (3:Rat)+1+0 = 4
    grind
  change 1 + spent [exampleTrial] + (cost exampleModel + 0) = 17 ∧
    work sampleBook ≤ 49
  constructor
  · simp only [cost, exampleModel, s]; grind
  · apply Rat.le_trans (coldCost sampleBook)
    simp only [sampleBook, count, need, total, List.map_cons, List.map_nil,
      List.sum_cons, List.sum_nil, exampleModel, examplePrices]
    grind

#print axioms energyScale
#print axioms sampleTrial
#print axioms sampleModel
#print axioms sampleWork
end Cold
