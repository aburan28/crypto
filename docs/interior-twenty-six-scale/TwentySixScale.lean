import Std

/-! Singular anchor estimates for the positive punctured cube.
Quantities X, Y and V in the first section use millionths. -/
namespace TwentySixScale
open Std Lean.Grind OrderedRing
variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

theorem nonnegative_square (x : R) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact mul_nonneg h h
  · have hn : x ≤ 0 := by grind
    exact mul_nonneg_of_nonpos_of_nonpos hn hn

/-- Convert the two smaller masses from the chart ratios.
A and B are the original anchors. The normalization may lose mass. -/
theorem satellite_sum {A B T W : R} (hb : 0 ≤ B)
    (ht : 0 ≤ T) (hw : W ≤ 1) (sum : A+B ≤ 1) :
    A*T+B*T*W ≤ T := by
  have := mul_le_mul_of_nonneg_left hw (mul_nonneg hb ht)
  have := mul_le_mul_of_nonneg_right sum ht
  grind

/-- X is either anchor, x its smaller partner and y the other
smaller partner. Use the complement bounds of #8494 for the
opposite pair, both anchors, and the opposite anchor respectively. -/
theorem concentration {X x y Y V : R}
    (order : x ≤ X) (sat : x+y ≤ Y)
    (pair : 28900 < X+x+V) (anchors : 28900 < x+y+V)
    (single : 28900 < X+x+y+V) :
    28900-V < 2*X ∧ 28900-V < Y ∧ 28900-V < X+Y := by
  grind

theorem sharp_floor {X Y : R} (joint : 2900000000 < 1000000*X+X*Y)
    (hy : 2900 < Y) : 8383900 < X*Y := by
  by_cases bad : X*Y ≤ 8383900
  · have := mul_pos (show 0 < X-2891 by grind) (show 0 < Y-2900 by grind)
    grind
  · grind

theorem threshold {X Y V x : R} (small : V ≤ 26000)
    (hx : 28900-V < 2*X) (hy : 28900-V < Y) (_sum : 28900-V < X+Y)
    (pair : 28900 < X+x+V) (ratio : 1000000*x ≤ X*Y) :
    1450 < X ∧ 2900 < Y ∧ 8383900 < X*Y := by
  have := sharp_floor (X := X) (Y := Y) (by grind) (by grind)
  grind

/-- All inputs are in ordinary probability units. -/
theorem anchor_bounds {m x y T U : R}
    (small : 1000000*U ≤ 26000) (order : x ≤ m) (sat : x+y ≤ T)
    (ratio : x ≤ m*T)
    (pair : 28900 < 1000000*(m+x+U)) (anchors : 28900 < 1000000*(x+y+U))
    (single : 28900 < 1000000*(m+x+y+U)) :
    1450 < 1000000*m ∧ 2900 < 1000000*T ∧ 8383900 < 1000000000000*(m*T) := by
  have h := concentration (X := 1000000*m) (Y := 1000000*T)
    (V := 1000000*U) (x := 1000000*x) (y := 1000000*y)
    (by grind) (by grind) (by grind) (by grind) (by grind)
  have := threshold (x := 1000000*x) small h.1 h.2.1 h.2.2 (by grind) (by grind)
  grind

theorem checker_floors {m T : R}
    (h : 1450 < 1000000*m ∧ 2900 < 1000000*T ∧ 8383900 < 1000000000000*(m*T)) :
    1450 ≤ 1000000*m ∧ 1450 ≤ 1000000*T ∧ 8383900 ≤ 1000000000000*(m*T) := by
  grind

theorem product_mono {x y X Y : R} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (a : x ≤ X) (b : y ≤ Y) : x*y ≤ X*Y := by
  have := mul_le_mul_of_nonneg_right a hy
  have := mul_le_mul_of_nonneg_left b (show 0 ≤ X by grind)
  grind

theorem face_base {p P m S U : R} (lo : 0 ≤ P) (hp : P ≤ p)
    (hm : 0 ≤ m) (eq : m*S = (1-U)*p) (hs : S ≤ 2)
    (small : 1000000*U ≤ 26000) : 974*P ≤ 2000*m := by
  have := mul_le_mul_of_nonneg_left hs hm
  have := mul_le_mul_of_nonneg_right (show 974 ≤ 1000*(1-U) by grind) lo
  have := mul_le_mul_of_nonneg_left hp (show 0 ≤ 1-U by grind)
  grind

theorem signed_loss {d m U e : R}
    (u : 0 ≤ U) (v : 0 < 1-U) (loss : e ≤ m)
    (eq : (1-U)*m*d = e-U*m) : m*d ≤ e := by
  have := mul_le_mul_of_nonneg_left loss u
  by_cases bad : e < m*d
  · have := mul_lt_mul_of_pos_left bad v
    grind
  · grind

/-- From e² ≤ 6mU² obtain m d² ≤ 4057690000·10⁻¹² when d is positive. -/
theorem deficit_energy {m e U d : R} (pos : 0 < m) (hd : 0 ≤ d)
    (u : 0 ≤ U) (small : 1000000*U ≤ 26000)
    (budget : e*e ≤ 6*m*(U*U)) (bound : m*d ≤ e) :
    1000000000000*(m*(d*d)) ≤ 4057690000 := by
  have nn : 0 ≤ m := by grind
  have h := product_mono (mul_nonneg nn hd) (mul_nonneg nn hd) bound bound
  have uu := product_mono (show 0 ≤ 1000000*U by grind)
    (show 0 ≤ 1000000*U by grind) small small
  have := mul_le_mul_of_nonneg_left uu nn
  by_cases bad : 4057690000 < 1000000000000*(m*(d*d))
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- A positive base need only bound m/w², even as w tends to zero. -/
theorem weighted_loss {B m d w L : R} (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 4057690000)
    (energy : 0 ≤ d → 1000000000000*(m*(d*d)) ≤ 4057690000) :
    w*d ≤ L := by
  by_cases hd : 0 ≤ d
  · have := energy hd
    have := mul_le_mul_of_nonneg_right base (nonnegative_square d)
    by_cases bad : L < w*d
    · have diff := mul_pos (show 0 < w*d-L by grind) (show 0 < w*d+L by grind)
      have := mul_lt_mul_of_pos_left (show L*L < w*d*(w*d) by grind) hb
      grind
    · grind
  · have := mul_le_mul_of_nonneg_left (show d ≤ 0 by grind) hw
    grind

theorem small_factor {B L : R} (base : 8383900 ≤ 1000000000000*B)
    (loss : 1000000000000*(B*(L*L)) = 4057690000) : 10*L < 230 := by
  have := mul_le_mul_of_nonneg_right base (nonnegative_square L)
  by_cases bad : 230 ≤ 10*L
  · have := product_mono (show (0:R) ≤ 230 by grind) (show (0:R) ≤ 230 by grind) bad bad
    grind
  · grind

/-- Undivided row, in which a zero lower endpoint is permitted. -/
theorem additive_row {L w d S : R} (hl : 0 ≤ L) (hs : 0 ≤ S)
    (top : S ≤ 2) (deficit : w*d ≤ L) :
    w*S-2*L ≤ w*S*(1-d) := by
  have := mul_le_mul_of_nonneg_left deficit hs
  have := mul_le_mul_of_nonneg_left top hl
  grind

theorem output_cap {d m U e : R} (pos : 0 < m) (u : 0 < 1-U)
    (cap : e ≤ m) (eq : (1-U)*m*d=e-U*m) : d ≤ 1 := by
  by_cases bad : 1 < d
  · have := mul_lt_mul_of_pos_left bad (mul_pos u pos)
    grind
  · grind

theorem divided_row [Max R] [LawfulOrderMax R] {L w W d D : R} (wp : 0 < W) (hw : W ≤ w)
    (hl : 0 ≤ L) (cap : d ≤ 1) (deficit : w*d ≤ L)
    (ratio : W*D = L) :
    0 ≤ max 0 (1-D) ∧ max 0 (1-D) ≤ 1-d := by
  have hD : 0 ≤ D := by
    by_cases neg : D < 0
    · have := mul_lt_mul_of_pos_left neg wp
      grind
    · grind
  have := mul_le_mul_of_nonneg_right hw hD
  have : d ≤ D := by
    by_cases bad : D < d
    · have := mul_lt_mul_of_pos_left bad (show 0 < w by grind)
      grind
    · grind
  have sides := (max_le_iff (a := (0:R)) (b := 1-D) (c := max 0 (1-D))).mp (by grind)
  exact ⟨sides.1, max_le_iff.mpr ⟨by grind, by grind⟩⟩

theorem light_factor {U a : R} (small : 1000000*U ≤ 26000)
    (odds : a*(1-U) = U) : 973305 ≤ 1000000*(1-a) := by
  by_cases bad : 26695 < 1000000*a
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := congrArg (fun x => 1000000*x) odds
    grind
  · grind

theorem odds_interval {U a : R} (lower : 18 ≤ 1000*U)
    (upper : 1000*U ≤ 26) (odds : a*(1-U) = U) :
    18329938900 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 26694045175 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 18329938900
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 26694045175 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

/-- Pass from the actual e-bound to the correction for the singular row. -/
theorem row_correction {B m U e d w L : R} (mass : 0 < m)
    (pos : 0 ≤ U) (small : 1000000*U ≤ 26000)
    (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 4057690000)
    (budget : e*e ≤ 6*m*(U*U)) (cap : e ≤ m)
    (eq : (1-U)*m*d = e-U*m) : w*d ≤ L := by
  apply weighted_loss hb hw hl base loss
  intro hd
  exact deficit_energy mass hd pos small budget
    (signed_loss pos (show 0 < 1-U by grind) cap eq)

theorem one_sided {S w d Rhs : R} (row : w*S*(1-d) ≤ Rhs)
    {L : R} (hl : 0 ≤ L) (hs : 0 ≤ S) (top : S ≤ 2)
    (deficit : w*d ≤ L) : w*S-2*L ≤ Rhs := by
  have := additive_row hl hs top deficit
  grind

theorem divided_interpolation {lhs adj rhs F d S : R}
    (nonneg : 0 ≤ F) (bound : F ≤ 1-d)
    (norm : 0 ≤ S) (left : lhs ≤ S) (actual : S*(1-d) ≤ rhs)
    (right : rhs ≤ adj) : lhs*F ≤ adj := by
  have := mul_le_mul_of_nonneg_right left nonneg
  have := mul_le_mul_of_nonneg_left bound norm
  grind

/- The first cover sometimes samples the ordinary ratios, not their
squares. The resulting left-hand side uses moments up to degree three. -/

/- Variance of a two-point measure with weights l,r and mean m. -/
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem variance {a b l r m : R} (unit : l+r=1) (mean : l*a+r*b=m) :
    l*(a*a)+r*(b*b)-m*m = (m-a)*(b-m) := by
  rw [← mean]
  have := congrArg (fun v => v*(a*b)) unit
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem third_moment {a b l r m : R} (unit : l+r=1) (mean : l*a+r*b=m) :
    l*(a*a*a)+r*(b*b*b)-m*m*m = (m-a)*(b-m)*(a+b+m) := by
  rw [← mean]
  have := congrArg (fun v => v*(a*b*(a+b))) unit
  grind

theorem variance_bound {a b m D : R} (lo : a ≤ m) (hi : m ≤ b)
    (width : 4*D=(b-a)*(b-a)) : 0 ≤ (m-a)*(b-m) ∧ (m-a)*(b-m) ≤ D := by
  have := nonnegative_square (2*m-a-b)
  exact ⟨mul_nonneg (by grind) (by grind), by grind⟩

theorem second_bounds {a b l r m D : R} (unit : l+r=1) (mean : l*a+r*b=m)
    (lo : a ≤ m) (hi : m ≤ b) (width : 4*D=(b-a)*(b-a)) :
    m*m ≤ l*(a*a)+r*(b*b) ∧ l*(a*a)+r*(b*b) ≤ m*m+D := by
  have := variance unit mean
  have := variance_bound lo hi width
  grind

theorem third_bounds {a b l r m D : R} (unit : l+r=1) (mean : l*a+r*b=m)
    (a0 : 0 ≤ a) (lo : a ≤ m) (hi : m ≤ b) (width : 4*D=(b-a)*(b-a)) :
    m*m*m ≤ l*(a*a*a)+r*(b*b*b) ∧ l*(a*a*a)+r*(b*b*b) ≤ m*m*m+3*b*D := by
  have := third_moment unit mean
  obtain ⟨nn, up⟩ := variance_bound lo hi width
  have := mul_nonneg nn (show 0 ≤ a+b+m by grind)
  have := product_mono nn (show 0 ≤ a+b+m by grind) up (show a+b+m ≤ 3*b by grind)
  grind

/-- The bound U dominates the moment Y and D is a bound on its excess
over y. Separate the t-square error before the w-moment error. -/
theorem moment_product {T t Y y U E D : R}
    (t0 : 0 ≤ t) (ty : t ≤ T) (ty' : T ≤ t+E)
    (yn : 0 ≤ Y) (yu : Y ≤ U) (my : Y ≤ y+D) :
    T*Y ≤ t*y + E*U + t*D := by
  have := product_mono (show 0 ≤ T-t by grind) yn (show T-t ≤ E by grind) yu
  have := mul_le_mul_of_nonneg_left my t0
  grind

/-- Apply the bound to the two products making up the heavy sum. -/
theorem interpolate_sum {p T t Y y U E D : R}
    (pl : 0 ≤ p) (ph : p ≤ 1) (tn : 0 ≤ t) (tl : t ≤ T) (th : T ≤ t+E)
    (yn : 0 ≤ Y) (yu : Y ≤ U) (my : Y ≤ y+D) :
    1 + p*T + (1-p)*T*Y - (E*(p+(1-p)*U)+D*(1-p)*t)
       ≤ 1+p*t+(1-p)*t*y := by
  have := mul_le_mul_of_nonneg_left th pl
  have := mul_le_mul_of_nonneg_left (moment_product tn tl th yn yu my)
    (show 0 ≤ 1-p by grind)
  grind

/-- Undivided last row. W is the upper endpoint of w, T the mean
square of the first ratio, t its squared mean, Y the mean cube of w. -/
theorem interpolate_small {p T t Y w W E D : R}
    (pl : 0 ≤ p) (ph : p ≤ 1) (tn : 0 ≤ t) (tl : t ≤ T) (th : T ≤ t+E)
    (wn : 0 ≤ w) (wh : w ≤ W) (yn : 0 ≤ Y) (yu : Y ≤ W*W*W)
    (my : Y ≤ w*w*w+3*W*D) :
    w+p*T*w+(1-p)*T*Y-W*(E*(p+(1-p)*W*W)+D*(1-p)*t+2*D*(1-p)*t)
      ≤ w*(1+p*t+(1-p)*t*w*w) := by
  have first := product_mono (show 0 ≤ T-t by grind) wn (show T-t ≤ E by grind) wh
  have := mul_le_mul_of_nonneg_left first pl
  have := mul_le_mul_of_nonneg_left (moment_product tn tl th yn yu my)
    (show 0 ≤ 1-p by grind)
  grind

/-- Mean cube lies between zero and the cube of the right endpoint. -/
theorem cube_cap {a b l r : R} (unit : l+r=1) (ln : 0 ≤ l) (rn : 0 ≤ r)
    (a0 : 0 ≤ a) (order : a ≤ b) :
    0 ≤ l*(a*a*a)+r*(b*b*b) ∧ l*(a*a*a)+r*(b*b*b) ≤ b*b*b := by
  have nn : 0 ≤ b := by grind
  have nnA := mul_nonneg (nonnegative_square a) a0
  have nnB := mul_nonneg (nonnegative_square b) nn
  have := mul_nonneg ln nnA
  have := mul_nonneg rn nnB
  have up := product_mono (nonnegative_square a) a0 (product_mono a0 a0 order order) order
  have := mul_le_mul_of_nonneg_left up ln
  have := congrArg (fun v => v*(b*b*b)) unit
  grind

theorem expected_normalizer {p T t Z w : R} (pl : 0 ≤ p) (ph : p ≤ 1)
    (tn : 0 ≤ t) (tl : t ≤ T) (zw : w*w ≤ Z) :
    1+p*t+(1-p)*t*w*w ≤ 1+p*T+(1-p)*T*Z := by
  have := mul_le_mul_of_nonneg_left tl pl
  have := mul_le_mul_of_nonneg_left (product_mono tn (nonnegative_square w) tl zw)
    (show 0 ≤ 1-p by grind)
  grind

theorem improved_row {w d S Z L A : R} (hl : 0 ≤ L) (hs : 0 ≤ S)
    (lower : S ≤ Z) (loss : w*d ≤ L) (bound : A ≤ w*S) :
    A-L*Z ≤ w*S*(1-d) := by
  have := mul_le_mul_of_nonneg_left lower hl
  have := mul_le_mul_of_nonneg_left loss hs
  grind

/-- Actual corrected expectation for the singular left side. No
division by w or lower endpoint bound on w is required here. -/
theorem small_row {p a b l r w W D t T E L d : R}
    (pl : 0 ≤ p) (ph : p ≤ 1) (tn : 0 ≤ t) (tl : t ≤ T) (th : T ≤ t+E)
    (unit : l+r=1) (ln : 0 ≤ l) (rn : 0 ≤ r) (mean : l*a+r*b=w)
    (a0 : 0 ≤ a) (lo : a ≤ w) (hi : w ≤ b) (right : W=b)
    (width : 4*D=(b-a)*(b-a)) (hl : 0 ≤ L)
    (deficit : w*d ≤ L) (sn : 0 ≤ 1+p*t+(1-p)*t*w*w) :
    w+p*T*w+(1-p)*T*(l*(a*a*a)+r*(b*b*b)) -
      W*(E*(p+(1-p)*W*W)+D*(1-p)*t+2*D*(1-p)*t)-L*(1+p*T+(1-p)*T*(l*(a*a)+r*(b*b)))
      ≤ w*(1+p*t+(1-p)*t*w*w)*(1-d) := by
  subst W
  have bounds := cube_cap unit ln rn a0 (show a ≤ b by grind)
  have cubic := third_bounds unit mean a0 lo hi width
  have h := interpolate_small pl ph tn tl th (show 0 ≤ w by grind) hi
    bounds.1 bounds.2 cubic.2
  exact improved_row hl sn (expected_normalizer pl ph tn tl
    (second_bounds unit mean lo hi width).1) deficit h

/-- Upper corner tests, with T and Z bounding t² and w². The first
and second anchors are A and B. P and Q are upper bounds on p and 1-p. -/
theorem corner_mass {A B P Q t w T Z : R}
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hu : B ≤ 1)
    (ap : A ≤ P) (bq : B ≤ Q) (tn : 0 ≤ t) (wn : 0 ≤ w)
    (ht : t ≤ T) (hw : w ≤ Z) :
    A*t+B*t*w ≤ P*T+T*Z ∧ A+(A*t+B*t*w) ≤ P+(P*T+T*Z) ∧
    B+(A*t+B*t*w) ≤ Q+(P*T+T*Z) := by
  have := product_mono ha tn ap ht
  have bt : B*t ≤ T := by
    have := mul_le_mul_of_nonneg_right hu tn
    grind
  have := product_mono (mul_nonneg hb tn) wn bt hw
  grind

theorem corner_filter {A B P Q x y t w T Z U : R}
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hu : B ≤ 1)
    (ap : A ≤ P) (bq : B ≤ Q) (tn : 0 ≤ t) (wn : 0 ≤ w)
    (ht : t ≤ T) (hw : w ≤ Z) (ex : x=A*t) (ey : y=B*t*w)
    (budget : 1000000*U ≤ 26000) (pair : 28900 < 1000000*(x+y+U))
    (_one : 28900 < 1000000*(A+x+y+U)) (_two : 28900 < 1000000*(B+x+y+U)) :
    2900 < 1000000*(P*T+T*Z) ∧ 2900 < 1000000*(P+(P*T+T*Z)) ∧
    2900 < 1000000*(Q+(P*T+T*Z)) := by
  obtain ⟨_,_,_⟩ := corner_mass ha hb hu ap bq tn wn ht hw
  grind

/-- The clip can be taken after dividing by the lower endpoint even
when the raw loss is larger than that endpoint. -/
theorem clipped_certificate [Max R] [LawfulOrderMax R]
    {B m U e d w W L D S lhs rhs adj : R}
    (mass : 0 < m) (pos : 0 ≤ U) (small : 1000000*U ≤ 26000)
    (hb : 0 < B) (wp : 0 < W) (hw : W ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 4057690000)
    (budget : e*e ≤ 6*m*(U*U)) (cap : e ≤ m)
    (eq : (1-U)*m*d = e-U*m) (ratio : W*D=L)
    (norm : 0 ≤ S) (left : lhs ≤ S) (actual : S*(1-d) ≤ rhs)
    (right : rhs ≤ adj) : lhs*max 0 (1-D) ≤ adj := by
  have wd := row_correction mass pos small hb (by grind) hl base loss budget cap eq
  have dc := output_cap mass (by grind) cap eq
  obtain ⟨hn,hu⟩ := divided_row wp hw hl dc wd ratio
  exact divided_interpolation hn hu norm left actual right

/-- Savings from the sampled subtraction compared with charging 2L. -/
theorem rebate {L Z A : R} (hl : 0 ≤ L) (cap : Z ≤ 2) :
    A-2*L ≤ A-L*Z ∧ (A-L*Z)-(A-2*L)=L*(2-Z) := by
  have := mul_le_mul_of_nonneg_left cap hl
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem signed_identity {U a F G r c : R}
    (odds : a*(1-U)=U) (balance : (1-U)*F+U*G=r) :
    r-c*F=a*(c*G-r)-(1+a)*(c-1)*r := by
  have := congrArg (fun x => x*(c*F-c*G)) odds
  have := congrArg (fun x => (1+a)*c*x) balance
  grind

theorem signed_penalty {a F G r c δ B L : R}
    (identity : r-c*F=a*(c*G-r)-(1+a)*(c-1)*r)
    (ha : 0 ≤ a) (hd : 0 ≤ δ) (margin : δ ≤ c-1)
    (nr : 0 ≤ r) (lo : L ≤ r) (hi : c*G ≤ B) :
    r-c*F ≤ a*B-(a+δ)*L := by
  have := mul_le_mul_of_nonneg_left hi ha
  have := mul_le_mul_of_nonneg_left lo (show 0 ≤ a+δ by grind)
  have := mul_le_mul_of_nonneg_right margin nr
  have := mul_nonneg ha (mul_nonneg (show 0 ≤ c-1 by grind) nr)
  grind

/-- Endpoint verification for the full odds interval with the
same equation prices at both endpoints. -/
theorem endpoints {f a B L δ u v : R}
    (lower : u ≤ a) (upper : a ≤ v)
    (left : f+u*B-(u+δ)*L < 0) (right : f+v*B-(v+δ)*L < 0) :
    f+a*B-(a+δ)*L < 0 := by
  by_cases h : L ≤ B
  · have := mul_le_mul_of_nonneg_right upper (show 0 ≤ B-L by grind)
    grind
  · have := mul_le_mul_of_nonneg_right lower (show 0 ≤ L-B by grind)
    grind

theorem signed_exclusion {a F G r c δ B L f u v : R}
    (identity : r-c*F=a*(c*G-r)-(1+a)*(c-1)*r)
    (ha : 0 ≤ a) (hd : 0 ≤ δ) (margin : δ ≤ c-1)
    (nr : 0 ≤ r) (lo : L ≤ r) (hi : c*G ≤ B)
    (lower : u ≤ a) (upper : a ≤ v)
    (left : f+u*B-(u+δ)*L < 0) (right : f+v*B-(v+δ)*L < 0)
    (interp : c*F-r ≤ f) : False := by
  have := endpoints lower upper left right
  have := signed_penalty identity ha hd margin nr lo hi
  grind


/- Soundness of the last strict test after outward padding.
A column contains the aggregated coefficient minus the objective
coefficient, paired with the corresponding primal variable. -/
def charge (cols : List (R × R)) [DecidableLT R] : R :=
  (cols.map fun (c,_) => if c < 0 then -(2*c) else 0).sum

def pairing (cols : List (R × R)) : R :=
  (cols.map fun (c,x) => c*x).sum

theorem bounded_column [DecidableLT R] {c x : R} (lo : 0 ≤ x) (hi : x ≤ 2) :
    0 ≤ c*x+(if c < 0 then -(2*c) else 0) := by
  split
  · have := mul_nonneg (show 0 ≤ -c by grind) (show 0 ≤ 2-x by grind)
    grind
  · have := mul_nonneg (show 0 ≤ c by grind) lo
    grind

theorem bounded_columns [DecidableLT R] (cols : List (R × R))
    (box : ∀ u ∈ cols, 0 ≤ u.2 ∧ u.2 ≤ 2) :
    0 ≤ pairing cols+charge cols := by
  induction cols with
  | nil => simp [pairing, charge] <;> grind
  | cons u tail ih =>
    obtain ⟨lo,hi⟩ := box u (by simp)
    have := bounded_column (c := u.1) lo hi
    have := ih (fun v hv => box v (by simp [hv]))
    simp only [pairing, charge, List.map_cons, List.sum_cons] at *
    grind

/-- An entry here is (nonnegative price, row slack). -/
theorem feasible_pairing (rows : List (R × R))
    (ok : ∀ u ∈ rows, 0 ≤ u.1 ∧ 0 ≤ u.2) : 0 ≤ pairing rows := by
  induction rows with
  | nil => simp [pairing]
  | cons u tail ih =>
    obtain ⟨lo,hi⟩ := ok u (by simp)
    have := mul_nonneg lo hi
    have := ih (fun v hv => ok v (by simp [hv]))
    simp only [pairing, List.map_cons, List.sum_cons] at *
    grind

/-- The balance premise expresses the expansion of the priced rows
and subtraction of the padded objective in a common positive unit. -/
theorem strict_check [DecidableLT R] (cols rows : List (R × R))
    {constant bound padded actual scale : R}
    (box : ∀ u ∈ cols, 0 ≤ u.2 ∧ u.2 ≤ 2)
    (ok : ∀ u ∈ rows, 0 ≤ u.1 ∧ 0 ≤ u.2)
    (balance : pairing rows + pairing cols + padded = bound - constant)
    (pad : scale*actual ≤ padded) (pos : 0 < scale)
    (accept : bound + charge cols < constant) : actual < 0 := by
  have := feasible_pairing rows ok
  have := bounded_columns cols box
  by_cases bad : 0 ≤ actual
  · have := mul_nonneg (show 0 ≤ scale by grind) bad
    grind
  · grind

/- The same quadratic inequality applies once per light label
and once more to the whole heavy row. -/
variable {I : Type}

def sum (is : List I) (f : I → R) : R :=
  match is with
  | [] => 0
  | i :: js => f i + sum js f

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem linear (is : List I) (f g : I → R) (a b : R) :
    sum is (fun i => a*f i + b*g i) = a*sum is f + b*sum is g := by
  induction is <;> simp only [sum, *] <;> grind

theorem sum_mono (is : List I) (f g : I → R) (h : ∀ i, f i ≤ g i) :
    sum is f ≤ sum is g := by
  induction is with
  | nil => simp only [sum]; grind
  | cons i is ih =>
    have := h i
    simp only [sum]
    grind

theorem sos (is : List I) (f : I → R) :
    0 ≤ sum is (fun i => f i*f i) := by
  induction is with
  | nil => simp only [sum]; grind
  | cons i is ih =>
    have := nonnegative_square (f i)
    simp only [sum]
    grind

theorem cauchy_two (is : List I) (x y : I → R)
    (cap : sum is (fun i => x i*x i) ≤ 2) :
    sum is (fun i => x i*y i)*sum is (fun i => x i*y i) ≤
      2*sum is (fun i => y i*y i) := by
  let D := sum is (fun i => x i*y i)
  have h := sos is (fun i => D*x i - 2*y i)
  have eq : (fun i => (D*x i-2*y i)*(D*x i-2*y i)) =
      (fun i => (D*D)*(x i*x i)+1*((-4*D)*(x i*y i)+4*(y i*y i))) := by
    funext i
    grind
  rw [eq, linear, linear] at h
  have := mul_le_mul_of_nonneg_left cap (nonnegative_square D)
  unfold D at *
  grind


theorem local_anchor {U m x T B : R}
    (sm : 1000*U ≤ 26) (pair : 28900 < 1000000*(m+x+U))
    (partner : x ≤ m*T) (top : 0 ≤ T) (base : 1000000*B*(1+T)=2900) :
    B ≤ m := by
  by_cases bad : m < B
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1+T by grind)
    grind
  · grind

/-- Each upward label containing the edge to a has remaining
mass at most U-a, since its other heads are distinct from a. -/
theorem cross_collision {a b c U m A B C : R}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (total : a+b+c=U)
    (hA : A ≤ m+U-a) (hB : B ≤ m+U-b) (hC : C ≤ m+U-c) :
    a*A+b*B+c*C ≤ m*U+(U*U-(a*a+b*b+c*c)) := by
  have := mul_le_mul_of_nonneg_left hA ha
  have := mul_le_mul_of_nonneg_left hB hb
  have := mul_le_mul_of_nonneg_left hC hc
  have := congrArg (fun z => z*(m+U)) total
  grind

/-- One nonzero directed difference of the light triangle
can contribute at most one ordered mass product. -/
theorem off_label {a b c U d : R}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (total : a+b+c=U)
    (energy : d ≤ 2*a*b) : d ≤ U*U-(a*a+b*b+c*c) := by
  have := mul_nonneg ha hc
  have := mul_nonneg hb hc
  rw [← total]
  grind

theorem weighted_cap (is : List I) (m d : I → R) {D : R}
    (hn : ∀ i, 0 ≤ m i) (cap : ∀ i, d i ≤ D)
    (total : sum is m ≤ 1) (dn : 0 ≤ D) :
    sum is (fun i => m i*d i) ≤ D := by
  have h := sum_mono is _ _ (fun i => mul_le_mul_of_nonneg_left (cap i) (hn i))
  have eq : (fun i => m i*D) = (fun i => D*m i+0*m i) := by funext i; grind
  rw [eq, linear] at h
  have := mul_le_mul_of_nonneg_left total dn
  grind

theorem share_floor {x r X R' l L : R}
    (pos : 0 < X+R') (nonneg : 0 ≤ L) (unit : L ≤ 1)
    (hx : x ≤ X) (hr : R' ≤ r) (basis : L*(x+r)=x)
    (actual : l*(X+R')=X) : L ≤ l := by
  have := mul_le_mul_of_nonneg_left hx (show 0 ≤ 1-L by grind)
  have := mul_le_mul_of_nonneg_left hr nonneg
  by_cases bad : l < L
  · have := mul_lt_mul_of_pos_right bad pos
    grind
  · grind

theorem collision_spread {a b c A B C U D : R}
    (ha : 0 ≤ U*A) (hb : 0 ≤ U*B) (hc : 0 ≤ U*C)
    (sa : U*A ≤ a) (sb : U*B ≤ b) (sc : U*C ≤ c)
    (charge : 1-(A*A+B*B+C*C) ≤ D) :
    U*U-(a*a+b*b+c*c) ≤ U*U*D := by
  have := product_mono ha ha sa sa
  have := product_mono hb hb sb sb
  have := product_mono hc hc sc sc
  have := mul_le_mul_of_nonneg_left charge (nonnegative_square U)
  grind

/-- Each other head occurs in at most one of the two orientations
at the fixed face site. This is checked below on the binary cube. -/
theorem one_direction {a b p q : R} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : p ≤ b) (hq : q ≤ a) (one : p=0 ∨ q=0) :
    a*p+b*q ≤ a*b := by
  have := mul_le_mul_of_nonneg_left hp ha
  have := mul_le_mul_of_nonneg_left hq hb
  rcases one with h | h
  · subst p
    grind
  · subst q
    grind

theorem same_edge {a b c x y z U e : R} (ha : a ≤ U) (hb : b ≤ U)
    (hc : c ≤ U) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hu : 0 ≤ U) (loss : x+y+z ≤ e) :
    a*x+b*y+c*z ≤ U*e := by
  have := mul_le_mul_of_nonneg_right ha hx
  have := mul_le_mul_of_nonneg_right hb hy
  have := mul_le_mul_of_nonneg_right hc hz
  have := mul_le_mul_of_nonneg_left loss hu
  grind

theorem upward_energy {C I P Q R' a b c U e : R}
    (split : C=I+P+Q+R') (self : I ≤ U*e)
    (ab : P ≤ a*b) (bc : Q ≤ b*c) (ca : R' ≤ c*a) :
    C ≤ U*e+(a*b+b*c+c*a) := by grind

/-- Name the largest of the three pair products a*b by permutation. -/
theorem triangle_cap {a b c U : R}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (total : a+b+c=U) :
    4*(3*a*b+b*c+c*a) ≤ 3*U*U := by
  have := nonnegative_square (a-b)
  have := nonnegative_square c
  have := mul_nonneg ha hc
  have := mul_nonneg hb hc
  rw [← total]
  grind

theorem energy_caps {a b c U D F : R}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (total : a+b+c=U)
    (spread : U*U-(a*a+b*b+c*c) ≤ U*U*D)
    (sum : F=2*(3*a*b+b*c+c*a)) :
    2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D) := by
  have := triangle_cap ha hb hc total
  have := mul_nonneg hb hc
  have := mul_nonneg hc ha
  have := congrArg (fun x => x*x) total
  grind

theorem centered_energy (is : List I) (x y : I → R) {m e U H C F : R}
    (hm : 0 ≤ m) (cap : sum is (fun i => x i*x i) ≤ 2)
    (parts : sum is (fun i => y i*y i) = H+C)
    (charge : 2*(H+C) ≤ 4*m*U*U+2*U*e+F)
    (root : e*e = m*(sum is (fun i => x i*y i)*sum is (fun i => x i*y i))) :
    (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+F) := by
  have h := cauchy_two is x y cap
  have := mul_le_mul_of_nonneg_left
    (show sum is (fun i => x i*y i)*sum is (fun i => x i*y i) ≤
      4*m*U*U+2*U*e+F by grind) hm
  grind

theorem centered_constants {U D F r B L : R}
    (hu : 0 ≤ U) (sm : 1000*U ≤ 26) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 1000000*r=58140)
    (loss : 2000000*B*(L*L)=2028 ∨ 1000000*B*(L*L)=2028*D) :
    5*U*U ≤ r*r ∧ F ≤ B*(L*L) := by
  have uu := product_mono (show 0 ≤ 1000*U by grind)
    (show 0 ≤ 1000*U by grind) sm sm
  have := mul_le_mul_of_nonneg_right uu hd
  have := congrArg (fun z => z*z) offset
  grind

theorem spread_loss {m e d w r B L U S : R}
    (hm : 0 < m) (hw : 0 ≤ w) (top : w ≤ 1) (hb : 0 < B)
    (hr : 0 ≤ r) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (actual : m*d ≤ e) (energy : e*e ≤ m*(m*(5*U*U)+S))
    (offset : 5*U*U ≤ r*r) (spread : S ≤ B*(L*L)) :
    w*d ≤ r+L := by
  have mm : 0 ≤ m := by grind
  by_cases bad : r+L < w*d
  · have hd : 0 ≤ d := by
      by_cases neg : d < 0
      · have := mul_le_mul_of_nonneg_left (show d ≤ 0 by grind) hw
        grind
      · grind
    have := product_mono (mul_nonneg mm hd) (mul_nonneg mm hd) actual actual
    have := mul_le_mul_of_nonneg_left offset mm
    have := mul_le_mul_of_nonneg_left (show m*(5*U*U)+S ≤ m*(r*r)+B*(L*L) by grind) mm
    have bound : m*(d*d-r*r) ≤ B*(L*L) := by
      by_cases larger : B*(L*L) < m*(d*d-r*r)
      · have := mul_lt_mul_of_pos_left larger hm
        grind
      · grind
    have := mul_le_mul_of_nonneg_right top hd
    have diff := mul_pos (show 0 < d-r by grind) (show 0 < d+r by grind)
    have := mul_le_mul_of_nonneg_right base (show 0 ≤ d*d-r*r by grind)
    have := mul_le_mul_of_nonneg_right (product_mono hw hw top top) (nonnegative_square r)
    have := mul_nonneg hr hl
    have := mul_pos (show 0 < w*d-(r+L) by grind) (show 0 < w*d+(r+L) by grind)
    have := mul_lt_mul_of_pos_left (show L*L < w*w*(d*d-r*r) by grind) hb
    grind
  · grind


theorem amplify {U z r L : R} (sm : 1000*U ≤ 26)
    (offset : 1000000*r=58140) (hl : 0 ≤ L)
    (raw : (1-U)*z ≤ r+L) :
    1000000*z ≤ 59700+1026695*L := by
  by_cases bad : 59700+1026695*L < 1000000*z
  · have := mul_lt_mul_of_pos_left bad (show 0 < 1-U by grind)
    have := mul_le_mul_of_nonneg_right sm hl
    grind
  · grind

theorem centered_loss {m e d w r B L U F D : R}
    (hm : 0 < m) (hw : 0 ≤ w) (top : w ≤ 1) (hb : 0 < B)
    (hu : 0 ≤ U) (sm : 1000*U ≤ 26) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 1000000*r=58140) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (loss : 2000000*B*(L*L)=2028 ∨ 1000000*B*(L*L)=2028*D)
    (actual : (1-U)*m*d = e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+F)) :
    1000000*(w*d) ≤ 59700+1026695*L := by
  obtain ⟨a,b⟩ := centered_constants hu sm hd caps offset loss
  have := spread_loss (d := (1-U)*d) hm hw top hb (show 0 ≤ r by grind) hl base
    (show m*((1-U)*d) ≤ e-m*U by grind) energy a b
  exact amplify sm offset hl (by grind)

/- Encode each difference of binary triples by three ternary
digits, with 1 as the code for a zero coordinate. -/
def step (i j : Nat) : Nat :=
  let digit := fun (k : Nat) => 1 + j / k % 2 - i / k % 2
  digit 1 + 3*digit 2 + 9*digit 4

def light : List Nat := [4,5,6]
def heavy : List Nat := [0,1,2,3]
def lightSteps : List Nat := light.flatMap fun i =>
  (light.filter (fun j => i != j)).map (step i)

/-- All six directed off-diagonal labels are distinct. -/
theorem light_injective : lightSteps.Nodup ∧ lightSteps.length = 6 ∧
    13 ∉ lightSteps := by decide +kernel

/-- Horizontal labels of the two layers have middle top digit.
Each upward label has distinct heads. -/
def upward (d : Nat) : List Nat := heavy.flatMap fun i =>
  light.filter (fun j => step i j == d)

theorem head_matching : (List.range 27).all
    (fun d => decide (upward d).Nodup) = true := by decide +kernel

theorem label_layers :
    (heavy ++ light).all (fun i => (heavy ++ light).all (fun j =>
      step i j / 9 == (if i < 4 then (if j < 4 then 1 else 2)
        else (if j < 4 then 0 else 1)))) = true := by decide +kernel

theorem step_range :
    (List.range 7).all (fun i => (List.range 7).all (fun j =>
      decide (step i j < 27) && ((step i j == 13) == (i == j)))) = true :=
  by decide +kernel

theorem ordinary_clip [Max R] [LawfulOrderMax R] {L d : R}
    (hl : 0 ≤ L) (cap : d ≤ 1) (upper : d ≤ L) :
    0 ≤ max 0 (1-L) ∧ max 0 (1-L) ≤ 1-d :=
  divided_row (W := 1) (w := 1) (by grind) (by grind) hl cap (by grind) (by grind)

omit [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem choose_loss [Min R] [LawfulOrderMin R] {w d A B : R}
    (ha : 0 ≤ A) (hb : 0 ≤ B) (first : w*d ≤ A) (second : w*d ≤ B) :
    0 ≤ min A B ∧ w*d ≤ min A B :=
  ⟨le_min_iff.mpr ⟨ha,hb⟩, le_min_iff.mpr ⟨first,second⟩⟩


/-- Supporting plane for the perspective of the square. This is
the nonlinear term in a centered charge along any one chart axis. -/
theorem perspective_support {n s k z : R} (pos : 0 < n) (ratio : n*z=s*s) :
    2*k*s-k*k*n ≤ z := by
  have := nonnegative_square (s-k*n)
  by_cases bad : z < 2*k*s-k*k*n
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem perspective_chord {a b x y s t u v k l r : R}
    (pa : 0 < a) (pb : 0 < b) (lx : a*x=s*s) (ry : b*y=t*t)
    (ln : 0 ≤ l) (rn : 0 ≤ r) (mass : l*a+r*b=u)
    (value : l*s+r*t=v) (slope : k*u=v) :
    k*v ≤ l*x+r*y := by
  have := mul_le_mul_of_nonneg_left (perspective_support (k := k) pa lx) ln
  have := mul_le_mul_of_nonneg_left (perspective_support (k := k) pb ry) rn
  have := congrArg (fun z => k*k*z) mass
  have := congrArg (fun z => 2*k*z) value
  have := congrArg (fun z => k*z) slope
  grind

theorem charge_chord {l r x y z s t v C D M : R}
    (ln : 0 ≤ l) (rn : 0 ≤ r) (unit : l+r=1)
    (aff : l*s+r*t=v) (conv : z ≤ l*x+r*y) (cn : 0 ≤ C)
    (left : C*x+D*s ≤ M) (right : C*y+D*t ≤ M) :
    C*z+D*v ≤ M := by
  have := mul_le_mul_of_nonneg_left left ln
  have := mul_le_mul_of_nonneg_left right rn
  have := mul_le_mul_of_nonneg_left conv cn
  have := congrArg (fun q => D*q) aff
  have := congrArg (fun q => M*q) unit
  grind

def linked (i k l : Nat) : Bool :=
  heavy.any fun j => step j l == step i k

set_option maxHeartbeats 2000000 in
theorem unique_orientation :
    heavy.all (fun i => light.all (fun k => light.all (fun l =>
      k == l || !(linked i k l && linked i l k)))) = true := by decide +kernel


/-- Minimum heavy chart component in the larger signed domain. -/
theorem signed_floor {p t w : R} (hp : 1 ≤ 4*p) (ht : 5 ≤ 8*t)
    (hw : 1 ≤ 2*w) : 25 ≤ 1024*(p*(t*t)*(w*w)) := by
  have st := product_mono (show (0:R) ≤ 5 by grind)
    (show (0:R) ≤ 5 by grind) ht ht
  have sw := product_mono (show (0:R) ≤ 1 by grind)
    (show (0:R) ≤ 1 by grind) hw hw
  have := product_mono (show (0:R) ≤ 1 by grind)
    (show (0:R) ≤ 5*5 by grind) hp st
  have := product_mono (show (0:R) ≤ 1*(5*5) by grind)
    (show (0:R) ≤ 1*1 by grind) this sw
  grind

theorem ratio_root {a A b B r t : R} (num : a ≤ A) (den : B ≤ b)
    (pos : 0 < B) (lo : r*r*b=a) (hi : t*t*B=A)
    (tn : 0 ≤ t) : r ≤ t := by
  have := mul_le_mul_of_nonneg_left den (nonnegative_square r)
  by_cases bad : t < r
  · have := mul_pos (show 0 < r-t by grind) (show 0 < r+t by grind)
    have := mul_lt_mul_of_pos_right (show t*t < r*r by grind) pos
    grind
  · grind

theorem product_root {a A b B r t : R} (an : 0 ≤ a) (bn : 0 ≤ b)
    (ha : a ≤ A) (hb : b ≤ B) (lo : r*r=a*b) (hi : t*t=A*B)
    (tn : 0 ≤ t) : r ≤ t := by
  have := product_mono an bn ha hb
  by_cases bad : t < r
  · have := mul_pos (show 0 < r-t by grind) (show 0 < r+t by grind)
    grind
  · grind

/-- The same upper price applies to the two products on a link. -/
theorem link_bound {s S u U a A b B i j : R}
    (sn : 0 ≤ s) (un : 0 ≤ u) (an : 0 ≤ a) (bn : 0 ≤ b)
    (prices : 0 ≤ i ∧ 0 ≤ j) (hs : s ≤ S) (hu : u ≤ U)
    (ha : a ≤ A) (hb : b ≤ B) :
    s*u*(i*a+j*b) ≤ S*U*(i*A+j*B) := by
  have := mul_nonneg prices.1 an
  have := mul_nonneg prices.2 bn
  have := mul_le_mul_of_nonneg_left ha prices.1
  have := mul_le_mul_of_nonneg_left hb prices.2
  exact product_mono (mul_nonneg sn un) (by grind)
    (product_mono sn un hs hu) (by grind)


/- The balance equation survives arbitrary point-dependent row prices. -/
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem aggregate_balance (rows : List I) (p F G r : I → R) {U : R}
    (eq : ∀ i, (1-U)*F i+U*G i=r i) :
    (1-U)*sum rows (fun i => p i*F i)+U*sum rows (fun i => p i*G i)
      = sum rows (fun i => p i*r i) := by
  induction rows with
  | nil => simp only [sum]; grind
  | cons i js ih =>
    have := congrArg (fun z => p i*z) (eq i)
    simp only [sum]
    grind

theorem positive_sum (is : List I) (f : I → R) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sum is f := by
  induction is with
  | nil => simp only [sum]; grind
  | cons i js ih =>
    have := h i
    simp only [sum]
    grind

/-- Permit zero corner weights, as on every boundary of a chart. -/
theorem strict_average (is : List I) (w f : I → R) {B : R}
    (hw : ∀ i, 0 ≤ w i) (hf : ∀ i, f i < B) :
    sum is (fun i => w i*f i) ≤ B*sum is w ∧
    (0 < sum is w → sum is (fun i => w i*f i) < B*sum is w) := by
  induction is with
  | nil => simp only [sum]; grind
  | cons i js ih =>
    have hi := mul_le_mul_of_nonneg_left (show f i ≤ B by grind) (hw i)
    have hs : 0 < w i → w i*f i < w i*B := fun hp =>
      mul_lt_mul_of_pos_left (hf i) hp
    simp only [sum]
    grind

theorem average_endpoint (is : List I) (w f : I → R) {δ L B u : R}
    (hw : ∀ i, 0 ≤ w i) (unit : sum is w=1)
    (corner : ∀ i, f i+u*B-(u+δ)*L < 0) :
    sum is (fun i => w i*f i)+u*B-(u+δ)*L < 0 := by
  have := (strict_average is w f (B := (u+δ)*L-u*B) hw
    (fun i => by have := corner i; grind)).2 (by grind)
  rw [unit] at this
  grind

theorem budget_margin {c δ : R} (scale : 1998055962*c=1998056000)
    (pad : 1000000000*δ=19) : 0 ≤ δ ∧ δ < c-1 := by grind

/-- Compose both finite sums with interpolation and the two tests.
The weights p may vary with the actual law. The corner bounds B and L
are common to the entire box. -/
theorem chart_exclusion {J : Type} (rows : List I) (corners : List J)
    (p F G r : I → R) (w f : J → R) {U a c δ L B u v : R}
    (lo : 18 ≤ 1000*U) (hi : 1000*U ≤ 26) (odds : a*(1-U)=U)
    (scale : 1998055962*c=1998056000) (pad : 1000000000*δ=19)
    (left : 1000000000000*u=18329938900) (right : 1000000000000*v=26694045175)
    (eq : ∀ i, (1-U)*F i+U*G i=r i)
    (np : ∀ i, 0 ≤ p i) (nr : ∀ i, 0 ≤ r i)
    (bottom : L ≤ sum rows (fun i => p i*r i))
    (top : c*sum rows (fun i => p i*G i) ≤ B)
    (hw : ∀ i, 0 ≤ w i) (unit : sum corners w=1)
    (l : ∀ i, f i+u*B-(u+δ)*L < 0)
    (h : ∀ i, f i+v*B-(v+δ)*L < 0)
    (interp : c*sum rows (fun i => p i*F i)-sum rows (fun i => p i*r i)
      ≤ sum corners (fun j => w j*f j)) : False := by
  have ident := signed_identity (c := c) odds (aggregate_balance rows p F G r eq)
  have interval := odds_interval lo hi odds
  have margin := budget_margin scale pad
  exact signed_exclusion ident (by grind) margin.1 (by grind)
    (positive_sum rows _ (fun i => mul_nonneg (np i) (nr i))) bottom top
    (u := u) (v := v) (by grind) (by grind)
    (average_endpoint corners w f hw unit l) (average_endpoint corners w f hw unit h) interp

/-- The compiled link rule for the lower to higher light index.
Check both horizontal and upward characterizations, including the
identity of the opposite endpoint in all reflected lists. -/
def linkTest (s i j k l : Nat) : Bool :=
  let d := k ^^^ l
  let bit := (((i ^^^ s ^^^ k) &&& d) == 0) && (j == (i ^^^ d))
  let horizontal := step (i ^^^ s) (j ^^^ s) == step k l
  let contact := step (i ^^^ s) k == step (j ^^^ s) l
  (bit == horizontal) && (bit == contact) &&
    (!bit || ((i ^^^ j ^^^ i) == j && (i ^^^ j ^^^ j) == i))

set_option maxHeartbeats 8000000 in
theorem all_links :
    heavy.all (fun s => heavy.all (fun i => heavy.all (fun j =>
      light.all (fun k => light.all (fun l => k >= l || linkTest s i j k l)))))
      = true := by decide +kernel

theorem partner_filter {P T S m x U : R}
    (pos : 0 < S) (sm : 1000*U ≤ 26)
    (pair : 28900 < 1000000*(m+x+U))
    (chart : (m+x)*S ≤ P*(1+T)) : 2900*S < 1000000*(P*(1+T)) := by
  have := mul_lt_mul_of_pos_right (show 2900 < 1000000*(m+x) by grind) pos
  grind

theorem opposite_cap {m n S N D M : R}
    (nm : 0 ≤ m) (eq : m*S ≤ n) (num : n ≤ N)
    (den : D ≤ S) (pos : 0 < D) (bound : M*D=N) : m ≤ M := by
  have := mul_le_mul_of_nonneg_left den nm
  by_cases bad : M < m
  · have := mul_lt_mul_of_pos_right bad pos
    grind
  · grind

theorem link_charge {m M a A b B U : R} (nm : 0 ≤ m)
    (na : 0 ≤ a) (nb : 0 ≤ b) (opp : m ≤ M)
    (left : a ≤ U*A) (right : b ≤ U*B) :
    2*(1+2*m)*(a*b) ≤ U*U*(2*(1+2*M)*A*B) := by
  have := product_mono (show 0 ≤ 2*(1+2*m) by grind) (mul_nonneg na nb)
    (show 2*(1+2*m) ≤ 2*(1+2*M) by grind) (product_mono na nb left right)
  grind

/-- The same list of compatible links is used in both channels. -/
theorem directional_charge (links : List I) (mass pair bound : I → R)
    {H C U m e : R}
    (horizontal : H ≤ 2*m*U*U + 2*sum links (fun i => mass i*pair i))
    (up : C ≤ U*e + sum links pair)
    (each : ∀ i, 2*(1+2*mass i)*pair i ≤ U*U*bound i) :
    2*(H+C) ≤ 4*m*U*U+2*U*e+U*U*sum links bound := by
  have h : 4*sum links (fun i => mass i*pair i)+2*sum links pair
      ≤ U*U*sum links bound := by
    clear horizontal up
    induction links with
    | nil => simp only [sum]; grind
    | cons i js ih =>
      have := each i
      simp only [sum]
      grind
  grind

theorem directional_loss {m e d w r B L U E : R}
    (hm : 0 < m) (hw : 0 ≤ w) (top : w ≤ 1) (hb : 0 < B)
    (hu : 0 ≤ U) (sm : 1000*U ≤ 26) (he : 0 ≤ E)
    (offset : 1000000*r=58140) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (loss : 1000000*B*(L*L)=676*E)
    (actual : (1-U)*m*d = e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+U*U*E)) :
    1000000*(w*d) ≤ 59700+1026695*L := by
  have uu := product_mono (show 0 ≤ 1000*U by grind)
    (show 0 ≤ 1000*U by grind) sm sm
  have := mul_le_mul_of_nonneg_right uu he
  have := congrArg (fun z => z*z) offset
  have := spread_loss (d := (1-U)*d) hm hw top hb (show 0 ≤ r by grind) hl base
    (show m*((1-U)*d) ≤ e-m*U by grind) energy (by grind) (by grind)
  exact amplify sm offset hl (by grind)


/- Matrix form of the integer acceptance test. All integers may be
interpreted in the same ordered ring as the actual costs. -/
variable {J : Type}

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem swap_sums (rows : List I) (cols : List J) (t : I → J → R) :
    sum rows (fun i => sum cols (t i)) =
    sum cols (fun j => sum rows (fun i => t i j)) := by
  induction rows with
  | nil =>
    simp only [sum]
    induction cols <;> simp only [sum] <;> grind
  | cons i is ih =>
    simp only [sum]
    rw [ih]
    have h := linear cols (t i) (fun j => sum is (fun k => t k j)) 1 1
    simp only [Semiring.one_mul] at h
    exact h.symm

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem scale_sum (is : List I) (f : I → R) (c : R) :
    sum is (fun i => c*f i) = c*sum is f := by
  induction is <;> simp only [sum, *] <;> grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem transpose_prices (rows : List I) (cols : List J) (A : I → J → R)
    (p : I → R) (x : J → R) :
    sum cols (fun j => sum rows (fun i => p i*A i j)*x j) =
    sum rows (fun i => p i*sum cols (fun j => A i j*x j)) := by
  have left : (fun j => sum rows (fun i => p i*A i j)*x j) =
      (fun j => sum rows (fun i => p i*(A i j*x j))) := by
    funext j
    induction rows <;> simp only [sum, *] <;> grind
  rw [left, ← swap_sums rows cols (fun i j => p i*(A i j*x j))]
  simp only [scale_sum]

theorem rounded_row (cols : List J) (A D x : J → R) {b g u : R}
    (nx : ∀ j, 0 ≤ x j) (unit : 0 ≤ u)
    (row : sum cols (fun j => D j*x j) ≤ g)
    (down : ∀ j, A j ≤ u*D j) (up : u*g ≤ b) :
    sum cols (fun j => A j*x j) ≤ b := by
  have h := sum_mono cols (fun j => A j*x j) (fun j => u*(D j*x j))
    (fun j => by have := mul_le_mul_of_nonneg_right (down j) (nx j); grind)
  rw [scale_sum] at h
  have := mul_le_mul_of_nonneg_left row unit
  grind

def deficit [DecidableLT R] (d : R) : R := if d < 0 then -(2*d) else 0

theorem pay_columns [DecidableLT R] (cols : List J) (v b x : J → R)
    (nx : ∀ j, 0 ≤ x j) (cap : ∀ j, x j ≤ 2) :
    sum cols (fun j => b j*x j) ≤ sum cols (fun j => v j*x j) +
      sum cols (fun j => deficit (v j-b j)) := by
  induction cols with
  | nil => simp only [sum]; grind
  | cons j js ih =>
    have h := bounded_column (c := v j-b j) (nx j) (cap j)
    change 0 ≤ (v j-b j)*x j + deficit (v j-b j) at h
    simp only [sum]
    grind

theorem matrix_certificate [DecidableLT R] (rows : List I) (cols : List J)
    (A D : I → J → R) (p b g : I → R) (v f x : J → R) {u k t : R}
    (unit : 0 < u) (np : ∀ i, 0 ≤ p i)
    (nx : ∀ j, 0 ≤ x j) (cap : ∀ j, x j ≤ 2)
    (feasible : ∀ i, sum cols (fun j => D i j*x j) ≤ g i)
    (down : ∀ i j, A i j ≤ u*D i j) (up : ∀ i, u*g i ≤ b i)
    (obj : ∀ j, u*u*f j ≤ v j) (constant : u*u*k ≤ t)
    (accept : t+sum rows (fun i => p i*b i)+
      sum cols (fun j => deficit (sum rows (fun i => p i*A i j)-v j)) < 0) :
    k+sum cols (fun j => f j*x j) < 0 := by
  have h := sum_mono rows (fun i => p i*sum cols (fun j => A i j*x j))
    (fun i => p i*b i) (fun i => mul_le_mul_of_nonneg_left
      (rounded_row cols (A i) (D i) x nx (show 0 ≤ u by grind)
      (feasible i) (down i) (up i)) (np i))
  rw [← transpose_prices rows cols A p x] at h
  have paid := pay_columns cols (fun j => sum rows (fun i => p i*A i j)) v x nx cap
  have pad := sum_mono cols (fun j => u*u*(f j*x j)) (fun j => v j*x j)
    (fun j => by have := mul_le_mul_of_nonneg_right (obj j) (nx j); grind)
  rw [scale_sum] at pad
  by_cases bad : 0 ≤ k+sum cols (fun j => f j*x j)
  · have := mul_nonneg (nonnegative_square u) bad
    grind
  · grind

/-- Supporting bounds used by the dynamic cuts. The direction and
the point of tangency may be chosen by any numerical method. -/
theorem geometric_plane {x y z a b : R}
    (nx : 0 ≤ x) (ny : 0 ≤ y) (na : 0 ≤ a) (nb : 0 ≤ b)
    (prod : z*z=x*y) (inv : a*b=1) : 2*z ≤ a*x+b*y := by
  have := mul_nonneg na nx
  have := mul_nonneg nb ny
  have := nonnegative_square (a*x-b*y)
  have := congrArg (fun u => u*(x*y)) inv
  by_cases bad : a*x+b*y < 2*z
  · have := mul_pos (show 0 < 2*z-(a*x+b*y) by grind)
      (show 0 < 2*z+(a*x+b*y) by grind)
    grind
  · grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem rank_one (is : List I) (x r : I → R) :
    sum is (fun i => sum is (fun j => x i*x j*(r i*r j))) =
    sum is (fun i => x i*r i)*sum is (fun i => x i*r i) := by
  have eq : (fun i => sum is (fun j => x i*x j*(r i*r j))) =
      (fun i => sum is (fun j => x i*r i*(x j*r j))) := by
    funext i
    congr 1
    funext j
    grind
  rw [eq]
  simp only [scale_sum]
  let Z := sum is (fun j => x j*r j)
  have h := scale_sum is (fun j => x j*r j) Z
  have t : (fun i => x i*r i*Z) = (fun i => Z*(x i*r i)) := by
    funext i
    grind
  rw [t]
  exact h

theorem loop_plane (is : List I) (x r : I → R) :
    0 ≤ sum is (fun i => sum is (fun j => x i*x j*(r i*r j))) := by
  rw [rank_one]
  exact nonnegative_square _

theorem circle_scalar {d r h x Z M : R} (den : 0 < d) (cost : d*h=r*r) :
    2*M*Z*(x*r) ≤ Z*Z*h+M*M*(x*x*d) := by
  have := nonnegative_square (Z*r-M*x*d)
  have := congrArg (fun a => Z*Z*a) cost
  by_cases bad : Z*Z*h+M*M*(x*x*d) < 2*M*Z*(x*r)
  · have := mul_lt_mul_of_pos_right bad den
    grind
  · grind

theorem circle_direction (is : List I) (x r d h : I → R) {M : R}
    (pos : 0 < M) (den : ∀ i, 0 < d i) (cost : ∀ i, d i*h i=r i*r i)
    (budget : sum is h ≤ M) :
    sum is (fun i => sum is (fun j => x i*x j*(r i*r j))) ≤
    M*sum is (fun i => x i*x i*d i) := by
  rw [rank_one]
  let Z := sum is (fun i => x i*r i)
  have cmp := sum_mono is (fun i => 2*M*Z*(x i*r i))
    (fun i => Z*Z*h i+M*M*(x i*x i*d i))
    (fun i => circle_scalar (den i) (cost i))
  rw [scale_sum, linear is h (fun i => x i*x i*d i) (Z*Z) (M*M)] at cmp
  have := mul_le_mul_of_nonneg_left budget (nonnegative_square Z)
  by_cases bad : M*sum is (fun i => x i*x i*d i) < Z*Z
  · have := mul_lt_mul_of_pos_left bad pos
    change Z*Z ≤ _
    grind
  · grind

theorem square_plane (is : List I) (z t : I → R) :
    sum is (fun i => 2*t i*z i-t i*t i) ≤ sum is (fun i => z i*z i) := by
  apply sum_mono
  intro i
  have := nonnegative_square (z i-t i)
  grind

theorem dynamic_circle (is : List I) (js : List J) (x r d h : I → R)
    (z t : I → J → R) {M : R}
    (pos : 0 < M) (den : ∀ i, 0 < d i) (cost : ∀ i, d i*h i=r i*r i)
    (budget : sum is h ≤ M)
    (formula : ∀ i, 2*M*M*(1-d i)=sum js (fun j => z i j*z i j)) :
    2*M*sum is (fun i => sum is (fun j => x i*x j*(r i*r j))) ≤
    sum is (fun i => x i*x i*(2*M*M -
      sum js (fun j => 2*t i j*z i j-t i j*t i j))) := by
  have c := circle_direction is x r d h pos den cost budget
  have bound := sum_mono is (fun i => 2*M*M*(x i*x i*d i))
    (fun i => x i*x i*(2*M*M-sum js (fun j => 2*t i j*z i j-t i j*t i j)))
    (fun i => by
      have := square_plane js (z i) (t i)
      have := formula i
      have := mul_le_mul_of_nonneg_left
        (show 2*M*M*d i ≤ 2*M*M-sum js (fun j => 2*t i j*z i j-t i j*t i j)
          by grind) (nonnegative_square (x i))
      grind)
  rw [scale_sum] at bound
  have := mul_le_mul_of_nonneg_left c (show 0 ≤ 2*M by grind)
  grind

/-- A midpoint subdivision of any interval used in the chart. -/
theorem interval_split {a b x m : R} (left : a ≤ x) (right : x ≤ b)
    (mid : 2*m=a+b) : a ≤ m ∧ m ≤ b ∧ ((a ≤ x ∧ x ≤ m) ∨ (m ≤ x ∧ x ≤ b)) := by grind

def triangle (a b c x : I → R) : Prop :=
  ∃ u v w : R, 0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧ u+v+w=1 ∧
    ∀ i, x i=u*a i+v*b i+w*c i

/-- Move twice the smaller endpoint weight to the midpoint.
One choice of child works for all coordinates at once. -/
theorem triangle_split {a b c x m : I → R} (mid : ∀ i, 2*m i=a i+b i)
    (point : triangle a b c x) : triangle a m c x ∨ triangle m b c x := by
  obtain ⟨u,v,w,hu,hv,hw,one,hx⟩ := point
  by_cases h : v ≤ u
  · left
    refine ⟨u-v,2*v,w,by grind,by grind,hw,by grind,?_⟩
    intro i
    have := congrArg (fun t => v*t) (mid i)
    have := hx i
    grind
  · right
    refine ⟨2*u,v-u,w,by grind,by grind,hw,by grind,?_⟩
    intro i
    have := congrArg (fun t => u*t) (mid i)
    have := hx i
    grind

theorem triangle_bound {a b c x : I → R} (point : triangle a b c x)
    (i : I) {L : R} (ha : L ≤ a i) (hb : L ≤ b i) (hc : L ≤ c i) :
    L ≤ x i := by
  obtain ⟨u,v,w,hu,hv,hw,one,hx⟩ := point
  have := mul_le_mul_of_nonneg_left ha hu
  have := mul_le_mul_of_nonneg_left hb hv
  have := mul_le_mul_of_nonneg_left hc hw
  have := congrArg (fun t => t*L) one
  have := hx i
  grind

/-- Paths are unsigned. Reduction modulo 2^32 followed by shifting
30 places maps each depth-42 node to one of the four jobs. -/
def worker (p : Nat) := (p*2654435761 % 4294967296)/1073741824

theorem four_jobs (p : Nat) : worker p < 4 := by
  unfold worker
  omega

theorem assigned_path {P : Prop} (p : Nat)
    (run : ∀ j : Nat, j < 4 → worker p = j → P) : P :=
  run (worker p) (four_jobs p) rfl


/-- The cost of a single upward entry uses at most the whole label
budget. Its label has at most U total mass. -/
theorem upward_entry {q z s m b U : R}
    (nz : 0 ≤ z) (nm : 0 ≤ m) (nb : 0 ≤ b) (ns : 0 ≤ s)
    (budget : z ≤ 2) (mass : s ≤ U) (entry : q*q=z*m*b*s) :
    q*q ≤ 2*m*b*U := by
  have := mul_le_mul_of_nonneg_right (product_mono nz ns budget mass) (mul_nonneg nm nb)
  grind

/-- Scale out U before clipping the contact by the head marginal. -/
theorem contact_cap [Min R] [LawfulOrderMin R] {q m M b B U t : R}
    (nm : 0 ≤ m) (nb : 0 ≤ b) (nu : 0 ≤ U) (nt : 0 ≤ t)
    (opp : m ≤ M) (head : b ≤ U*B) (cost : q*q ≤ 2*m*b*U)
    (marginal : q ≤ b) (root : t*t=2*M*B) :
    q ≤ U*min B t := by
  have bound : q ≤ U*t := by
    have := mul_le_mul_of_nonneg_right (product_mono nm nb opp head) nu
    have := congrArg (fun x => U*U*x) root
    by_cases bad : U*t < q
    · have := mul_nonneg nu nt
      have := mul_pos (show 0 < q-U*t by grind) (show 0 < q+U*t by grind)
      grind
    · grind
  have h : min B t = B ∨ min B t = t := min_eq_or
  grind

theorem clipped_link {m M a A b B q y U : R} (nm : 0 ≤ m)
    (na : 0 ≤ a) (nb : 0 ≤ b) (nq : 0 ≤ q) (opp : m ≤ M)
    (left : a ≤ U*A) (right : b ≤ U*B) (contact : q ≤ U*y) :
    2*(a*q+2*m*(a*b)) ≤ U*U*(2*A*(y+2*M*B)) := by
  have := product_mono na nq left contact
  have := product_mono nm (mul_nonneg na nb) opp (product_mono na nb left right)
  grind

theorem clipped_charge (links : List I) (horizontal cross bound : I → R)
    {H C U m e : R}
    (hh : H ≤ 2*m*U*U + 2*sum links horizontal)
    (hc : C ≤ U*e + sum links cross)
    (each : ∀ i, 2*(cross i+2*horizontal i) ≤ U*U*bound i) :
    2*(H+C) ≤ 4*m*U*U+2*U*e+U*U*sum links bound := by
  have h : 4*sum links horizontal + 2*sum links cross ≤ U*U*sum links bound := by
    clear hh hc
    induction links with
    | nil => simp only [sum]; grind
    | cons i js ih =>
      have := each i
      simp only [sum]
      grind
  grind

theorem clipped_energy {e m U H C E : R} (nm : 0 ≤ m)
    (cs : e*e ≤ 2*m*(H+C))
    (charge : 2*(H+C) ≤ 4*m*U*U+2*U*e+U*U*E) :
    (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+U*U*E) := by
  have := mul_le_mul_of_nonneg_left charge nm
  grind

/-- Compose the cost, clipping and horizontal charges for one
oriented link, with the shared label mass s. -/
theorem charge_entry [Min R] [LawfulOrderMin R] {m M a A b B q U z s t : R}
    (nm : 0 ≤ m) (na : 0 ≤ a) (nb : 0 ≤ b) (nq : 0 ≤ q)
    (nz : 0 ≤ z) (ns : 0 ≤ s) (nt : 0 ≤ t) (opp : m ≤ M)
    (left : a ≤ U*A) (right : b ≤ U*B) (root : t*t=2*M*B)
    (budget : z ≤ 2) (mass : s ≤ U) (entry : q*q=z*m*b*s) (marginal : q ≤ b) :
    2*(a*q+2*m*(a*b)) ≤ U*U*(2*A*(min B t+2*M*B)) := by
  have h := upward_entry nz nm nb ns budget mass entry
  exact clipped_link nm na nb nq opp left right
    (contact_cap nm nb (by grind) nt opp right h marginal root)

theorem strict_improvement {A B M t : R}
    (pos : 0 < A) (bn : 0 < B) (rare : 2*M < B) (root : t*t=2*M*B) :
    2*A*(t+2*M*B) < 2*(1+2*M)*A*B := by
  have := mul_lt_mul_of_pos_right rare bn
  have lt : t < B := by
    by_cases bad : B ≤ t
    · have := product_mono (show 0 ≤ B by grind) (show 0 ≤ B by grind) bad bad
      grind
    · grind
  have := mul_lt_mul_of_pos_left lt pos
  grind

theorem band_gap {M m : R} (budget : 1000000000*M=1998055962)
    (reference : 10000000000000000000000000*m < 19980559619682794498962229) :
    317 < 10000000000000*(M-m) := by grind

theorem join_bands {U : R} (pos : 0 < U)
    (previous : 0 < U → 18 < 1000*U)
    (band : 18 ≤ 1000*U → 1000*U ≤ 26 → False) : 26 < 1000*U := by
  have := previous pos
  by_cases small : 1000*U ≤ 26
  · exact False.elim (band (by grind) small)
  · grind

/- Distinct outgoing links ending at one light site use distinct
tails.  This statement is in physical coordinates. -/
set_option maxHeartbeats 4000000 in
theorem head_tail_unique :
    heavy.all (fun i => heavy.all (fun j => light.all (fun l =>
      light.all (fun k => light.all (fun h =>
        step i k != step j l || step i h != step j l || k == h))))) = true :=
  by decide +kernel

theorem head_budget (links : List I) (a q : I → R) {U A B : R}
    (nu : 0 ≤ U) (na : 0 ≤ A) (nq : ∀ i, 0 ≤ q i)
    (tails : ∀ i, a i ≤ U*A) (total : sum links q ≤ U*B) :
    sum links (fun i => a i*q i) ≤ U*U*(A*B) := by
  have bound := sum_mono links (fun i => a i*q i) (fun i => U*A*q i)
    (fun i => mul_le_mul_of_nonneg_right (tails i) (nq i))
  rw [scale_sum] at bound
  have := mul_le_mul_of_nonneg_left total (mul_nonneg nu na)
  grind

theorem head_min [Min R] [LawfulOrderMin R] (links : List I) (a q b : I → R)
    {U A B : R} (nu : 0 ≤ U) (na : 0 ≤ A) (nq : ∀ i, 0 ≤ q i)
    (tails : ∀ i, a i ≤ U*A) (total : sum links q ≤ U*B)
    (each : ∀ i, a i*q i ≤ U*U*b i) :
    sum links (fun i => a i*q i) ≤ U*U*min (sum links b) (A*B) := by
  have := head_budget links a q nu na nq tails total
  have bound := sum_mono links (fun i => a i*q i) (fun i => U*U*b i) each
  rw [scale_sum] at bound
  have choice : min (sum links b) (A*B) = sum links b ∨
      min (sum links b) (A*B) = A*B := min_eq_or
  grind

theorem shared_charge (heads : List I) (c h b : I → R) {m U e H C E : R}
    (up : C ≤ U*e+sum heads c) (horizontal : H ≤ 2*m*U*U+2*sum heads h)
    (each : ∀ i, 2*c i+4*h i ≤ U*U*b i) (pad : sum heads b ≤ E) :
    2*(H+C) ≤ 4*m*U*U+2*U*e+U*U*E := by
  have bound := sum_mono heads (fun i => 2*c i+4*h i) (fun i => U*U*b i) each
  rw [linear,scale_sum] at bound
  have := mul_le_mul_of_nonneg_left pad (nonnegative_square U)
  grind

/-- Cancel the actual heavy mass before inserting the box floor. -/
theorem center_cancel {m e d U J K : R} (mass : 0 < m)
    (actual : m*d=e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(K*U*U)+U*U*J)) :
    m*(d*d) ≤ m*(K*U*U)+U*U*J := by
  rw [←actual] at energy
  by_cases bad : m*(K*U*U)+U*U*J < m*(d*d)
  · have := mul_lt_mul_of_pos_left bad mass
    grind
  · grind

/-- Retain both contributions under one square root. -/
theorem joint_root {m d U J B w t K : R} (kn : 0 ≤ K) (mass : 0 < m)
    (base : B*(w*w) ≤ m) (top : w*w ≤ 1) (bn : 0 ≤ B) (jn : 0 ≤ J)
    (energy : m*(d*d) ≤ m*(K*U*U)+U*U*J) (root : B*(t*t)=K*B+J) :
    B*((w*d)*(w*d)) ≤ B*((U*t)*(U*t)) := by
  have := mul_le_mul_of_nonneg_left energy (mul_nonneg bn (nonnegative_square w))
  have := mul_le_mul_of_nonneg_right base (mul_nonneg (nonnegative_square U) jn)
  have := mul_le_mul_of_nonneg_right top (mul_nonneg (mul_nonneg (mul_nonneg (nonnegative_square U) bn) (show 0 ≤ m by grind)) kn)
  have := congrArg (fun z => m*(U*U)*z) root
  by_cases bad : B*((U*t)*(U*t)) < B*((w*d)*(w*d))
  · have := mul_lt_mul_of_pos_left bad mass
    grind
  · grind

theorem joint_loss {m e d U J B w t K : R} (kn : 0 ≤ K) (mass : 0 < m)
    (base : B*(w*w) ≤ m) (top : w*w ≤ 1) (bp : 0 < B) (jn : 0 ≤ J)
    (nu : 0 ≤ U) (limit : 1000*U ≤ 26) (tn : 0 ≤ t)
    (actual : (1-U)*m*d=e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(K*U*U)+U*U*J))
    (root : B*(t*t)=K*B+J) : 100000000*w*d ≤ 2669405*t := by
  have h := center_cancel (d := (1-U)*d) mass (by grind) energy
  have bound := joint_root kn mass base top (by grind) jn h root
  have raw : w*((1-U)*d) ≤ U*t := by
    by_cases bad : U*t < w*((1-U)*d)
    · have := mul_nonneg nu tn
      have prod := mul_pos (show 0 < w*((1-U)*d)-U*t by grind)
        (show 0 < w*((1-U)*d)+U*t by grind)
      have := mul_pos bp prod
      grind
    · grind
  by_cases bad : 2669405*t < 100000000*w*d
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := mul_le_mul_of_nonneg_right limit tn
    grind
  · grind

/-- Scaled barycentric coordinates for every signed starting
triangle. The weights below sum to D, so no field is needed. -/
theorem chart_triangle {a c x y z D b : R} (unit : x+y+z=128)
    (lo : a ≤ x) (order : z ≤ y) (last : c ≤ z)
    (den : D=128-a-2*c) (mid : 2*b=128-a) :
    let u := 2*(z-c)
    let v := y-z
    let w := x-a
    0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧ u+v+w=D ∧
    D*x=u*a+v*a+w*(128-2*c) ∧
    D*y=u*b+v*(128-a-c)+w*c ∧
    D*z=u*b+v*c+w*c := by
  have := congrArg (fun t => t*a) unit
  have := congrArg (fun t => t*c) unit
  have := congrArg (fun t => t*(z-c)) mid
  rw [den]
  dsimp
  grind

def corners (a c : Nat) : List (Nat × Nat × Nat) :=
  [(a,(128-a)/2,(128-a)/2),(a,128-a-c,c),(128-2*c,c,c)]

theorem exact_starts :
    corners 0 0 = [(0,64,64),(0,128,0),(128,0,0)] ∧
    corners 26 0 = [(26,51,51),(26,102,0),(128,0,0)] ∧
    corners 40 16 = [(40,44,44),(40,72,16),(96,16,16)] ∧
    corners 46 22 = [(46,41,41),(46,60,22),(84,22,22)] ∧
    corners 48 24 = [(48,40,40),(48,56,24),(80,24,24)] := by decide +kernel

theorem nested_stages {P A B C D : Prop}
    (anchor : P → A) (center : P → A → B) (sharp : P → B → C)
    (window : P → C → D) (last : P → D → False) : ¬P := by
  intro p
  exact last p (window p (sharp p (center p (anchor p))))

/-- Split the energy of one label into a single entry and the
Cauchy bound on the rest. A and B are endpoint products. -/
theorem label_split {q A B s z : R} (an : 0 ≤ A) (_bn : 0 ≤ B)
    (cell : q*q=z*A*s) (rest : (s-q)*(s-q) ≤ (2-z)*B*s) :
    B*(q*q)+A*((s-q)*(s-q)) ≤ 2*A*B*s := by
  have := mul_le_mul_of_nonneg_left rest an
  have := congrArg (fun x => B*x) cell
  grind

theorem projection_square {q A B s : R} (an : 0 ≤ A) (bp : 0 < B)
    (split : B*(q*q)+A*((s-q)*(s-q)) ≤ 2*A*B*s) :
    (q-A)*(q-A) ≤ A*(A+B) := by
  have := mul_nonneg an (nonnegative_square (s-q-B))
  by_cases bad : A*(A+B) < (q-A)*(q-A)
  · have := mul_lt_mul_of_pos_left bad bp
    grind
  · grind

theorem lone_contact {q A s z : R} (an : 0 ≤ A) (qn : 0 ≤ q)
    (cell : q*q=z*A*s) (only : q=s) (cap : z ≤ 2) :
    (q-A)*(q-A) ≤ A*(A+0) := by
  have := mul_le_mul_of_nonneg_right cap (mul_nonneg an qn)
  rw [←only] at cell
  grind

theorem label_projection {q A B s z : R} (an : 0 ≤ A) (bn : 0 ≤ B) (qn : 0 ≤ q)
    (cell : q*q=z*A*s) (rest : (s-q)*(s-q) ≤ (2-z)*B*s) (cap : z ≤ 2) :
    (q-A)*(q-A) ≤ A*(A+B) := by
  by_cases pos : 0 < B
  · exact projection_square an pos (label_split an bn cell rest)
  have zero : B=0 := by grind
  rw [zero] at rest ⊢
  have eq : q=s := by
    by_cases small : q < s
    · have := mul_pos (show 0 < s-q by grind) (show 0 < s-q by grind)
      grind
    by_cases big : s < q
    · have := mul_pos (show 0 < q-s by grind) (show 0 < q-s by grind)
      grind
    grind
  exact lone_contact an qn cell eq cap

theorem projection_box {q A B U X P t : R} (an : 0 ≤ A) (bn : 0 ≤ B)
    (nu : 0 ≤ U) (nt : 0 ≤ t) (cell : A ≤ U*X) (all : A+B ≤ U*P)
    (root : t*t=X*P) (energy : (q-A)*(q-A) ≤ A*(A+B)) :
    q ≤ U*(X+t) := by
  have := product_mono an (show 0 ≤ A+B by grind) cell all
  have := congrArg (fun x => U*U*x) root
  by_cases bad : U*(X+t) < q
  · have := mul_nonneg nu nt
    have := mul_pos (show 0 < q-A-U*t by grind) (show 0 < q-A+U*t by grind)
    grind
  · grind

theorem projection_improves {X P t v : R} (xn : 0 ≤ X) (_tn : 0 ≤ t)
    (prod : X ≤ P) (thin : 2*P < 1) (root : t*t=X*P)
    (old : v*v=2*X) (vn : 0 ≤ v) (xp : 0 < X) : X+t < v := by
  have := mul_le_mul_of_nonneg_left prod xn
  have := mul_lt_mul_of_pos_left thin xp
  have := nonnegative_square (X-t)
  by_cases bad : v ≤ X+t
  · have := product_mono vn vn bad bad
    grind
  · grind

theorem loop_share (heads : List I) (a : I → R) {U α : R}
    (unit : sum heads a=U) (an : ∀ i, 0 ≤ a i)
    (cap : ∀ i, a i ≤ α*U) :
    sum heads (fun i => a i*a i) ≤ α*U*U := by
  have h := sum_mono heads (fun i => a i*a i) (fun i => α*U*a i)
    (fun i => mul_le_mul_of_nonneg_right (cap i) (an i))
  rw [scale_sum,unit] at h
  exact h

/-- Both the loop and the same-edge upward contribution use
the same upper share α. A positive deficit gives e ≥ mU. -/
theorem reduced_center {e m U α J : R} (mn : 0 ≤ m) (un : 0 ≤ U)
    (cap : α ≤ 1) (positive : m*U ≤ e)
    (energy : e*e ≤ m*(4*α*m*U*U+2*α*U*e+U*U*J)) :
    (e-m*U)*(e-m*U) ≤ m*(m*((6*α-1)*U*U)+U*U*J) := by
  have := mul_le_mul_of_nonneg_left positive
    (mul_nonneg (mul_nonneg mn un) (show 0 ≤ 1-α by grind))
  grind

theorem norm_ceiling {p P T t w W : R} (pn : 0 ≤ p) (ph : p ≤ P)
    (top : P ≤ 1) (tn : 0 ≤ t) (th : t ≤ T)
    (wn : 0 ≤ w) (wh : w ≤ W) (unit : W ≤ 1) :
    1+t*(p+(1-p)*w) ≤ 1+T*(P+(1-P)*W) := by
  have := mul_le_mul_of_nonneg_left wh (show 0 ≤ 1-p by grind)
  have := mul_le_mul_of_nonneg_right ph (show 0 ≤ 1-W by grind)
  have := mul_nonneg (show 0 ≤ 1-p by grind) wn
  have := product_mono tn (show 0 ≤ p+(1-p)*w by grind) th
    (show p+(1-p)*w ≤ P+(1-P)*W by grind)
  grind

theorem norm_base {m p P U S N B : R} (mn : 0 ≤ m) (lo : 0 ≤ P) (pl : P ≤ p)
    (scale : 1000*U ≤ 26) (mass : m*S=(1-U)*p)
    (den : S ≤ N) (pos : 0 < N) (base : 1000*B*N=974*P) : B ≤ m := by
  have := mul_le_mul_of_nonneg_left den mn
  have := mul_le_mul_of_nonneg_left pl (show 0 ≤ 1-U by grind)
  have := mul_le_mul_of_nonneg_right scale lo
  by_cases bad : m < B
  · have := mul_lt_mul_of_pos_right bad pos
    grind
  · grind


theorem max_share {a b c α : R} (total : a+b+c=1)
    (x : a ≤ α) (y : b ≤ α) (z : c ≤ α) : 1 ≤ 6*α-1 := by grind

theorem share_loss {e m U α d w J B t : R}
    (hm : 0 < m) (nu : 0 ≤ U) (limit : 1000*U ≤ 26)
    (base : B*(w*w) ≤ m) (wn : 0 ≤ w) (top : w*w ≤ 1)
    (bp : 0 < B) (jn : 0 ≤ J) (tn : 0 ≤ t)
    (lower : 1 ≤ 6*α-1) (cap : α ≤ 1)
    (actual : (1-U)*m*d=e-m*U)
    (energy : e*e ≤ m*(4*α*m*U*U+2*α*U*e+U*U*J))
    (root : B*(t*t)=(6*α-1)*B+J) : 100000000*w*d ≤ 2669405*t := by
  by_cases pos : 0 ≤ d
  · have := mul_nonneg (mul_nonneg (show 0 ≤ 1-U by grind) (show 0 ≤ m by grind)) pos
    have bound := reduced_center (show 0 ≤ m by grind) nu cap (by grind) energy
    exact joint_loss (by grind) hm base top bp jn nu limit tn actual bound root
  · have := mul_le_mul_of_nonneg_left (show d ≤ 0 by grind) wn
    grind

theorem axial_product {X T V x : R}
    (small : V ≤ 26000) (other : 28900 < T+V)
    (pair : 28900 < X+x+V) (order : x ≤ X) (ratio : 1000000*x ≤ X*T) :
    1450 < X ∧ 2900 < T ∧ 8383900 < X*T := by
  have := sharp_floor (X := X) (Y := T) (by grind) (by grind)
  grind

theorem same_entry (heads : List I) (a q : I → R) {U α e : R}
    (nonneg : 0 ≤ α*U) (qn : ∀ i, 0 ≤ q i)
    (cap : ∀ i, a i ≤ α*U) (row : sum heads q ≤ e) :
    sum heads (fun i => a i*q i) ≤ α*U*e := by
  have h := sum_mono heads (fun i => a i*q i) (fun i => α*U*q i)
    (fun i => mul_le_mul_of_nonneg_right (cap i) (qn i))
  rw [scale_sum] at h
  have := mul_le_mul_of_nonneg_left row nonneg
  grind

theorem shared_energy (heads : List I) (c h b : I → R) {m U α e H C E : R}
    (mn : 0 ≤ m) (cs : e*e ≤ 2*m*(H+C))
    (up : C ≤ α*U*e+sum heads c)
    (horizontal : H ≤ 2*α*m*U*U+2*sum heads h)
    (each : ∀ i, 2*c i+4*h i ≤ U*U*b i) (pad : sum heads b ≤ E) :
    e*e ≤ m*(4*α*m*U*U+2*α*U*e+U*U*E) := by
  have bound := sum_mono heads (fun i => 2*c i+4*h i) (fun i => U*U*b i) each
  rw [linear,scale_sum] at bound
  have := mul_le_mul_of_nonneg_left pad (nonnegative_square U)
  have := mul_le_mul_of_nonneg_left
    (show 2*(H+C) ≤ 4*α*m*U*U+2*α*U*e+U*U*E by grind) mn
  grind

/-- In every signed chart one summand uses x₄ or its upper endpoint.
The other two may be zero, including on a whole edge. -/
theorem signed_denominator {a b c : R} (floor : 13 ≤ 64*a) :
    169 ≤ 4096*(a*a+b*b+c*c) ∧ 0 < a*a+b*b+c*c := by
  have := product_mono (show (0:R) ≤ 13 by grind)
    (show (0:R) ≤ 13 by grind) floor floor
  have := nonnegative_square b
  have := nonnegative_square c
  grind

theorem normalized_range {x y l : R} (xn : 0 ≤ x) (yn : 0 ≤ y)
    (pos : 0 < x+y) (eq : l*(x+y)=x) : 0 ≤ l ∧ l ≤ 1 := by
  constructor
  · by_cases h : l < 0
    · have := mul_lt_mul_of_pos_right h pos
      grind
    · grind
  · by_cases h : 1 < l
    · have := mul_lt_mul_of_pos_right h pos
      grind
    · grind

theorem signed_share {x y z X Y Z l L : R}
    (xn : 0 ≤ x) (yn : 0 ≤ Y) (zn : 0 ≤ Z)
    (up : x ≤ X) (low : Y ≤ y) (other : Z ≤ z)
    (pos : 0 < x*x+(y*y+z*z)) (den : 0 < X*X+(Y*Y+Z*Z))
    (atPoint : l*(x*x+(y*y+z*z))=x*x)
    (atBox : L*(X*X+(Y*Y+Z*Z))=X*X) :
    0 ≤ l ∧ l ≤ L ∧ L ≤ 1 := by
  have h := normalized_range (nonnegative_square x)
    (show 0 ≤ y*y+z*z by have := nonnegative_square y; have := nonnegative_square z; grind)
    pos atPoint
  have H := normalized_range (nonnegative_square X)
    (show 0 ≤ Y*Y+Z*Z by have := nonnegative_square Y; have := nonnegative_square Z; grind)
    den atBox
  have := product_mono yn yn low low
  have := product_mono zn zn other other
  exact ⟨h.1,share_floor den h.1 h.2 (product_mono xn xn up up) (by grind) atPoint atBox,H.2⟩

theorem zero_share {d L : R} (pos : 0 < d) (eq : L*d=0) : L=0 := by
  by_cases h : L < 0
  · have := mul_lt_mul_of_pos_right h pos
    grind
  · by_cases g : 0 < L
    · have := mul_pos g pos
      grind
    · grind

/- A sharper comparison for the singular row. Keep the linear
term in the centered deficit and check the two endpoints in w.
J/B is represented by j, so no division or field is needed. -/
theorem retain_linear {m e α U J d : R} (hm : 0 < m)
    (balance : m*d=e-m*U)
    (energy : e*e ≤ m*(4*α*m*U*U+2*α*U*e+U*U*J)) :
    m*(d*d+2*(1-α)*U*d) ≤ m*((6*α-1)*U*U)+U*U*J := by
  have eq : e=m*d+m*U := by grind
  rw [eq] at energy
  by_cases bad : m*((6*α-1)*U*U)+U*U*J < m*(d*d+2*(1-α)*U*d)
  · have := mul_lt_mul_of_pos_left bad hm
    grind
  · grind

theorem transport_linear {m U w B K J j A d : R}
    (hm : 0 < m) (base : B*(w*w) ≤ m) (bp : 0 < B)
    (jn : 0 ≤ j) (defj : B*j=J)
    (energy : m*(d*d+2*A*U*d) ≤ m*(K*U*U)+U*U*J) :
    (w*d)*(w*d)+2*A*w*U*(w*d) ≤ (K*w*w+j)*U*U := by
  have := mul_le_mul_of_nonneg_left energy (mul_nonneg (show 0 ≤ B by grind) (nonnegative_square w))
  have := mul_le_mul_of_nonneg_right base (mul_nonneg (mul_nonneg (show 0 ≤ B by grind) jn) (nonnegative_square U))
  have := congrArg (fun x => B*w*w*U*U*x) defj
  by_cases bad : (K*w*w+j)*U*U < (w*d)*(w*d)+2*A*w*U*(w*d)
  · have := mul_lt_mul_of_pos_left bad (mul_pos bp hm)
    grind
  · grind

theorem endpoint_envelope {K A w j t : R}
    (kn : 0 ≤ K) (wn : 0 ≤ w) (top : w ≤ 1)
    (left : j ≤ t*t) (right : K+j ≤ t*t+2*A*t) :
    K*w*w+j ≤ t*t+2*A*w*t := by
  have := mul_le_mul_of_nonneg_left right wn
  have := mul_le_mul_of_nonneg_left left (show 0 ≤ 1-w by grind)
  have := mul_le_mul_of_nonneg_left top (mul_nonneg kn wn)
  grind

theorem compare_linear {d t A U : R}
    (an : 0 ≤ A) (un : 0 ≤ U) (tn : 0 ≤ t)
    (h : d*d+2*A*U*d ≤ (t*t+2*A*t)*U*U) : d ≤ U*t := by
  by_cases bad : U*t < d
  · have := mul_nonneg un tn
    have := mul_nonneg an un
    have := mul_pos (show 0 < d-U*t by grind) (show 0 < d+U*t+2*A*U by grind)
    grind
  · grind

theorem linear_loss {m e α U J j B w d t : R}
    (hm : 0 < m) (un : 0 ≤ U) (small : 1000*U ≤ 26)
    (base : B*(w*w) ≤ m) (bp : 0 < B) (jn : 0 ≤ j) (defj : B*j=J)
    (wn : 0 ≤ w) (top : w ≤ 1) (cap : α ≤ 1) (kn : 0 ≤ 6*α-1)
    (balance : (1-U)*m*d=e-m*U)
    (energy : e*e ≤ m*(4*α*m*U*U+2*α*U*e+U*U*J))
    (tn : 0 ≤ t) (left : j ≤ t*t)
    (right : 6*α-1+j ≤ t*t+2*(1-α)*t) :
    100000000*w*d ≤ 2669405*t := by
  have h := retain_linear (d := (1-U)*d) hm (by grind) energy
  have q := transport_linear hm base bp jn defj h
  have := mul_le_mul_of_nonneg_right (endpoint_envelope kn wn top left right) (nonnegative_square U)
  have z := compare_linear (d := w*((1-U)*d)) (A := (1-α)*w)
    (mul_nonneg (show 0 ≤ 1-α by grind) wn) un tn (by grind)
  by_cases bad : 2669405*t < 100000000*w*d
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := mul_le_mul_of_nonneg_right small tn
    grind
  · grind

theorem strictly_smaller {a K j t r : R} (kn : 0 < K) (an : 0 < a)
    (tn : 0 < t) (rn : 0 ≤ r) (old : r*r=K+j)
    (choice : t*t=j ∨ t*t+2*a*t=K+j) : t < r := by
  have := mul_pos an tn
  by_cases bad : r ≤ t
  · have := product_mono rn rn bad bad
    grind
  · grind

/-- Split a shared head at an arbitrary nonnegative price. -/
theorem head_price (links : List I) (q a b : I → R) {p M : R}
    (pn : 0 ≤ p) (total : sum links q ≤ M)
    (localBound : ∀ i, (a i-p)*q i ≤ b i) :
    sum links (fun i => a i*q i) ≤ p*M+sum links b := by
  have h := sum_mono links (fun i => a i*q i) (fun i => p*q i+1*b i)
    (fun i => by have := localBound i; grind)
  rw [linear] at h
  have := mul_le_mul_of_nonneg_left total pn
  grind

theorem head_two {a b x y X M : R}
    (bn : 0 ≤ b) (order : b ≤ a) (total : x+y ≤ M) (cap : x ≤ X) :
    a*x+b*y ≤ b*M+(a-b)*X := by
  have := mul_le_mul_of_nonneg_left total bn
  have := mul_le_mul_of_nonneg_left cap (show 0 ≤ a-b by grind)
  grind

theorem head_strict {a b X Y M : R} (bn : 0 < b) (order : b < a)
    (limited : X < M) (overlap : M < X+Y) :
    b*M+(a-b)*X < a*M ∧ b*M+(a-b)*X < a*X+b*Y := by
  have := mul_pos (show 0 < a-b by grind) (show 0 < M-X by grind)
  have := mul_lt_mul_of_pos_left overlap bn
  grind


/-- Price eighteen thousandths of the complementary row. -/
theorem blend_fraction {U θ : R} (lo : 18 ≤ 1000*U) (hi : 1000*U ≤ 26)
    (eq : 1000*θ*U = 1000*U-18*(1-U)) : 0 ≤ θ ∧ 1000*θ ≤ 326 := by
  have up : 0 < U := by grind
  constructor
  · by_cases bad : θ < 0
    · have := mul_lt_mul_of_pos_right bad up
      grind
    · grind
  · by_cases bad : 326 < 1000*θ
    · have := mul_lt_mul_of_pos_right bad up
      grind
    · grind

omit [LawfulOrderLT R] in
theorem blend_identity {U θ F G r : R} (up : 0 < U)
    (eq : 1000*θ*U = 1000*U-18*(1-U)) (row : (1-U)*F+U*G=r) :
    1000*F+18*G=1018*r-1000*θ*(r-F) := by
  have := congrArg (fun z => z*(r-F)) eq
  have h : U*(1000*F+18*G-(1018*r-1000*θ*(r-F)))=0 := by grind
  by_cases lt : 1000*F+18*G < 1018*r-1000*θ*(r-F)
  · have := mul_lt_mul_of_pos_left lt up
    grind
  by_cases gt : 1018*r-1000*θ*(r-F) < 1000*F+18*G
  · have := mul_lt_mul_of_pos_left gt up
    grind
  grind

theorem blend_heavy {θ F G r v L : R} (rn : 0 ≤ r) (ln : 0 ≤ L)
    (tn : 0 ≤ θ) (cap : 1000*θ ≤ 326)
    (row : 1000*F+18*G=1018*r-1000*θ*(r-F))
    (loss : v*(r-F) ≤ r*L) :
    r*(1018*v-326*L) ≤ 1000*v*F+18*v*G := by
  have := congrArg (fun z => v*z) row
  have := mul_le_mul_of_nonneg_left loss tn
  have := mul_le_mul_of_nonneg_right cap (mul_nonneg rn ln)
  grind

theorem blend_light {θ F G r a : R} (rn : 0 ≤ r)
    (tn : 0 ≤ θ) (cap : 100000*a ≤ 2670) (share : 1000*θ*a=1000*a-18)
    (row : 1000*F+18*G=1018*r-1000*θ*(r-F))
    (loss : r-F ≤ a*r) :
    100930*r ≤ 100000*F+1800*G := by
  have := congrArg (fun z => z*r) share
  have := mul_le_mul_of_nonneg_left loss tn
  have := mul_le_mul_of_nonneg_right cap rn
  grind

theorem blend_odds {U θ a : R} (hi : 1000*U ≤ 26) (an : 0 ≤ a)
    (eq : 1000*θ*U = 1000*U-18*(1-U)) (odds : (1-U)*a=U) :
    100000*a ≤ 2670 ∧ 1000*θ*a=1000*a-18 := by
  have := mul_le_mul_of_nonneg_right hi an
  have := congrArg (fun z => z*(1+a)) eq
  have := congrArg (fun z => z*θ) odds
  grind

theorem blend_divide [Max R] [LawfulOrderMax R] {r F G w W L D : R} (wp : 0 < W) (bound : W ≤ w)
    (rn : 0 ≤ r) (dn : 0 ≤ D) (defD : D*W=L)
    (loss : w*(r-F) ≤ r*L) (fn : 0 ≤ F) (gn : 0 ≤ G)
    (row : r-F ≤ D*r → r*(1018-326*D) ≤ 1000*F+18*G) :
    r*max 0 (1018-326*D) ≤ 1000*F+18*G := by
  have := mul_le_mul_of_nonneg_left bound (mul_nonneg rn dn)
  have := congrArg (fun z => z*r) defD
  have : r-F ≤ D*r := by
    by_cases bad : D*r < r-F
    · have := mul_lt_mul_of_pos_left bad (show 0 < w by grind)
      grind
    · grind
  have main := row this
  by_cases h : 0 ≤ 1018-326*D
  · have := max_le_iff.mpr (show 0 ≤ 1018-326*D ∧ 1018-326*D ≤ 1018-326*D by grind)
    have := mul_le_mul_of_nonneg_left this rn
    grind
  · have := max_le_iff.mpr (show 0 ≤ (0:R) ∧ 1018-326*D ≤ 0 by grind)
    have := mul_le_mul_of_nonneg_left this rn
    grind

theorem blend_additive {w S corrected raw L d : R}
    (ok : corrected ≤ w*S) (upper : S ≤ raw) (ln : 0 ≤ L)
    (sn : 0 ≤ S) (loss : w*d ≤ L) :
    1018*corrected-326*L*raw ≤ w*S*(1018-326*d) := by
  have := mul_le_mul_of_nonneg_left upper ln
  have := mul_le_mul_of_nonneg_right loss sn
  grind

theorem blend_link {S N B v i j J x y X Y c C : R}
    (sn : 0 ≤ S) (top : S ≤ N) (base : B*(v*v)*S ≤ i) (ip : 0 < i)
    (bp : 0 < B) (jn : 0 ≤ j) (xn : 0 ≤ x) (yn : 0 ≤ y)
    (jh : j ≤ J) (xh : x ≤ X) (yh : y ≤ Y)
    (lo : c*c*i=S*S*v*v*j*x*y) (hi : C*C*B=N*J*X*Y)
    (cn : 0 ≤ C) : c ≤ C := by
  have h := product_mono (mul_nonneg sn jn) (mul_nonneg xn yn)
    (product_mono sn jn top jh) (product_mono xn yn xh yh)
  have := mul_le_mul_of_nonneg_left base (mul_nonneg (mul_nonneg sn jn) (mul_nonneg xn yn))
  have := mul_le_mul_of_nonneg_right h (show 0 ≤ i by grind)
  have := congrArg (fun z => z*B) lo
  have := congrArg (fun z => z*i) hi
  by_cases bad : C < c
  · have := mul_pos (show 0 < c-C by grind) (show 0 < c+C by grind)
    have := mul_lt_mul_of_pos_right (show C*C < c*c by grind) (mul_pos bp ip)
    grind
  · grind

theorem linear_endpoints [Max R] [LawfulOrderMax R] {j K A x y t : R}
    (xn : 0 ≤ x) (root : x*x=j) (other : y*y=K+j+A*A)
    (yn : 0 ≤ y) (choice : t=max x (y-A)) :
    0 ≤ t ∧ j ≤ t*t ∧ K+j ≤ t*t+2*A*t := by
  have sides := (max_le_iff (a := x) (b := y-A) (c := t)).mp (by grind)
  have := product_mono xn xn (show x ≤ t by grind) (show x ≤ t by grind)
  have := product_mono yn yn (show y ≤ t+A by grind) (show y ≤ t+A by grind)
  grind

theorem price_local [Max R] [LawfulOrderMax R] {p x q Q : R} (qn : 0 ≤ q) (cap : q ≤ Q) :
    (x-p)*q ≤ max 0 (x-p)*Q := by
  have sides := (max_le_iff (a := (0:R)) (b := x-p) (c := max 0 (x-p))).mp (by grind)
  have := mul_le_mul_of_nonneg_right (show x-p ≤ max 0 (x-p) by grind) qn
  have := mul_le_mul_of_nonneg_left cap (show 0 ≤ max 0 (x-p) by grind)
  grind


theorem cube_lower {a b l r m : R} (unit : l+r=1) (mean : l*a+r*b=m)
    (nn : 0 ≤ a) (lower : a ≤ m) (upper : m ≤ b) :
    m*m*m ≤ l*(a*a*a)+r*(b*b*b) := by
  have := third_moment unit mean
  have := mul_nonneg (mul_nonneg (show 0 ≤ m-a by grind) (show 0 ≤ b-m by grind))
    (show 0 ≤ a+b+m by grind)
  grind

theorem blend_normalizer {p w T t Y : R} (pl : 0 ≤ p) (ph : p ≤ 1)
    (wn : 0 ≤ w) (tn : 0 ≤ t) (tl : t ≤ T) (cube : w*w*w ≤ Y) :
    w*(1+p*t+(1-p)*t*w*w) ≤ w+p*T*w+(1-p)*T*Y := by
  have := mul_le_mul_of_nonneg_left tl (mul_nonneg pl wn)
  have := mul_le_mul_of_nonneg_left
    (product_mono tn (mul_nonneg (nonnegative_square w) wn) tl cube)
    (show 0 ≤ 1-p by grind)
  grind

theorem blend_cost {S v sampled x X z : R}
    (sn : 0 ≤ S) (vn : 0 ≤ v) (xn : 0 ≤ x) (zn : 0 ≤ z)
    (moment : S*v ≤ sampled) (share : x ≤ X) :
    S*v*x*z ≤ sampled*X*z :=
  mul_le_mul_of_nonneg_right (product_mono (mul_nonneg sn vn) xn moment share) zn

theorem blend_base {B v m S i U : R} (sn : 0 ≤ S) (un : 0 ≤ U)
    (inn : 0 ≤ i) (mass : m*S=(1-U)*i) (floor : B*(v*v) ≤ m) :
    B*(v*v)*S ≤ i := by
  have := mul_le_mul_of_nonneg_right floor sn
  have := mul_nonneg un inn
  grind

theorem blend_threshold {B N J X Y C : R}
    (low : 99 ≤ 1000000*B) (nn : 0 ≤ N) (jn : 0 ≤ J)
    (xn : 0 ≤ X) (yn : 0 ≤ Y) (top : N ≤ 2) (jh : J ≤ 1)
    (xh : X ≤ 1) (yh : Y ≤ 1) (root : C*C*B=N*J*X*Y) : C < 143 := by
  have := product_mono (mul_nonneg nn jn) (mul_nonneg xn yn)
    (product_mono nn jn top jh) (product_mono xn yn xh yh)
  by_cases bad : 143 ≤ C
  · have := product_mono (show (0:R) ≤ 143 by grind) (show (0:R) ≤ 143 by grind) bad bad
    have := mul_le_mul_of_nonneg_right this (show 0 ≤ B by grind)
    grind
  · grind


/-- A pointwise row bound with its own price, followed by
interpolation of the normalized residual. -/
theorem blend_residual {J : Type} (corners : List J) (w f : J → R)
    {F G b scale target : R}
    (sn : 0 ≤ scale) (bound : target ≤ F+b*G)
    (expect : scale*(F+b*G-target) ≤ sum corners (fun j => f j*w j)) :
    0 ≤ sum corners (fun j => f j*w j) := by
  have := mul_le_mul_of_nonneg_left bound sn
  grind

/-- Row prices are common across corners, while the coefficient
of G is chosen separately in each row and may be zero. -/
theorem blend_exclusion {I J : Type} (rows : List I) (corners : List J)
    (w : J → R) (f : I → J → R) (p F G b scale target : I → R)
    (sn : ∀ i, 0 ≤ scale i) (pn : ∀ i, 0 ≤ p i)
    (wn : ∀ j, 0 ≤ w j) (unit : sum corners w=1)
    (bound : ∀ i, target i ≤ F i+b i*G i)
    (expect : ∀ i, scale i*(F i+b i*G i-target i) ≤
      sum corners (fun j => f i j*w j))
    (strict : ∀ j, sum rows (fun i => p i*f i j) < 0) : False := by
  have lower := positive_sum rows
    (fun i => p i*sum corners (fun j => f i j*w j))
    (fun i => mul_nonneg (pn i)
      (blend_residual corners w (f i) (sn i) (bound i) (expect i)))
  rw [← transpose_prices rows corners f p w] at lower
  have upper := (strict_average corners w
    (fun j => sum rows (fun i => p i*f i j)) wn strict).2 (by grind)
  have eq : (fun j => sum rows (fun i => p i*f i j)*w j) =
      (fun j => w j*sum rows (fun i => p i*f i j)) := by
    funext j
    grind
  rw [eq] at lower
  grind

theorem blend_light_loss {U a e r F : R} (up : 0 < U) (small : U < 1)
    (odds : (1-U)*a=U) (balance : U*(1-U)*F=U*r-e)
    (loss : e ≤ 2*U*U*r) : r-F ≤ a*r := by
  have := congrArg (fun z => z*(U*r)) odds
  by_cases bad : a*r < r-F
  · have := mul_lt_mul_of_pos_left bad (mul_pos up (show 0 < 1-U by grind))
    grind
  · grind

theorem blend_band_heavy {U θ F G r v L : R}
    (lo : 18 ≤ 1000*U) (hi : 1000*U ≤ 26)
    (eq : 1000*θ*U = 1000*U-18*(1-U)) (row : (1-U)*F+U*G=r)
    (rn : 0 ≤ r) (ln : 0 ≤ L) (loss : v*(r-F) ≤ r*L) :
    r*(1018*v-326*L) ≤ 1000*v*F+18*v*G := by
  have limits := blend_fraction lo hi eq
  exact blend_heavy rn ln limits.1 limits.2
    (blend_identity (by grind) eq row) loss

theorem blend_band_light {U θ F G r a e : R}
    (lo : 18 ≤ 1000*U) (hi : 1000*U ≤ 26)
    (eq : 1000*θ*U = 1000*U-18*(1-U)) (row : (1-U)*F+U*G=r)
    (rn : 0 ≤ r) (an : 0 ≤ a) (odds : (1-U)*a=U)
    (balance : U*(1-U)*F=U*r-e) (loss : e ≤ 2*U*U*r) :
    100930*r ≤ 100000*F+1800*G := by
  have limits := blend_fraction lo hi eq
  have z := blend_odds hi an eq odds
  exact blend_light rn limits.1 z.1 z.2 (blend_identity (by grind) eq row)
    (blend_light_loss (by grind) (by grind) odds balance loss)


/- Optimal constant price for the full low-odds guarantee.
l ≤ a ≤ A are the lower, actual and upper odds. D is the
maximum relative deficit. F and G are unscaled row outputs. -/
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem odds_balance {U a F G r : R} (odds : a*(1-U)=U)
    (row : (1-U)*F+U*G=r) : F+a*G=(1+a)*r := by
  have := congrArg (fun z => z*(F-G)) odds
  have := congrArg (fun z => (1+a)*z) row
  grind

theorem price_interval {l A D b : R} (_lo : 0 ≤ l) (ord : l ≤ A)
    (ap : 0 < A) (dn : 0 ≤ D) (price : b*(A+D)=A*(l+D)) :
    l ≤ b ∧ b ≤ A := by
  have := mul_le_mul_of_nonneg_right ord dn
  have := mul_le_mul_of_nonneg_left ord (show 0 ≤ A by grind)
  have pos : 0 < A+D := by grind
  constructor
  · by_cases bad : b < l
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : A < b
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

theorem price_transfer {l a A D b : R} (low : 0 ≤ a) (dn : 0 ≤ D)
    (bp : 0 ≤ b) (ap : 0 < A) (hi : a ≤ A)
    (price : A*(l+D) ≤ b*(A+D)) :
    (a-b)*D ≤ a*(b-l) := by
  have := mul_le_mul_of_nonneg_left price (show 0 ≤ A by grind)
  have := mul_nonneg (show 0 ≤ A-a by grind) (mul_nonneg bp dn)
  by_cases le : l+D ≤ b
  · have := mul_nonneg (show 0 ≤ b-l-D by grind) (show 0 ≤ a by grind)
    have := mul_nonneg bp dn
    grind
  · have := mul_nonneg (show 0 ≤ A-a by grind) (show 0 ≤ l+D-b by grind)
    grind

theorem price_low {l a b F G r : R} (rn : 0 ≤ r) (gn : 0 ≤ G)
    (lo : l ≤ a) (order : a ≤ b) (row : F+a*G=(1+a)*r) :
    (1+l)*r ≤ F+b*G := by
  have := mul_le_mul_of_nonneg_right lo rn
  have := mul_le_mul_of_nonneg_right order gn
  grind

theorem price_high {l a b F G r D : R} (rn : 0 ≤ r) (ap : 0 < a)
    (order : b ≤ a) (row : F+a*G=(1+a)*r)
    (loss : r-F ≤ r*D) (slack : (a-b)*D ≤ a*(b-l)) :
    (1+l)*r ≤ F+b*G := by
  have := mul_le_mul_of_nonneg_left loss (show 0 ≤ a-b by grind)
  have := mul_le_mul_of_nonneg_right slack rn
  have := congrArg (fun z => b*z) row
  by_cases bad : F+b*G < (1+l)*r
  · have := mul_lt_mul_of_pos_left bad ap
    grind
  · grind

theorem full_price {l a A b F G r D : R} (lp : 0 < l)
    (lo : l ≤ a) (hi : a ≤ A) (rn : 0 ≤ r) (gn : 0 ≤ G)
    (dn : 0 ≤ D) (row : F+a*G=(1+a)*r) (loss : r-F ≤ r*D)
    (price : b*(A+D)=A*(l+D)) : (1+l)*r ≤ F+b*G := by
  have h := price_interval (show 0 ≤ l by grind) (show l ≤ A by grind) (by grind) dn price
  by_cases order : a ≤ b
  · exact price_low rn gn lo order row
  · exact price_high rn (by grind) (by grind) row loss
      (price_transfer (show 0 ≤ a by grind) dn (by grind) (show 0 < A by grind) hi (by grind))

theorem endpoint_necessary {A l D b G : R} (ap : 0 < A)
    (endpoint : A*G=A+D) (test : 1+l ≤ 1-D+b*G) :
    A*(l+D) ≤ b*(A+D) := by
  have := mul_le_mul_of_nonneg_left test (show 0 ≤ A by grind)
  have := congrArg (fun z => b*z) endpoint
  grind

theorem price_minimal {A l D b p G : R} (ap : 0 < A) (dn : 0 ≤ D)
    (price : b*(A+D)=A*(l+D)) (endpoint : A*G=A+D)
    (test : 1+l ≤ 1-D+p*G) : b ≤ p := by
  have := endpoint_necessary ap endpoint test
  by_cases bad : p < b
  · have := mul_lt_mul_of_pos_right bad (show 0 < A+D by grind)
    grind
  · grind

theorem price_order {l A D E b c : R} (dn : 0 ≤ D) (ord : D ≤ E)
    (ap : 0 < A) (hi : b ≤ A)
    (first : b*(A+D)=A*(l+D)) (second : c*(A+E)=A*(l+E)) : b ≤ c := by
  have := mul_nonneg (show 0 ≤ E-D by grind) (show 0 ≤ A-b by grind)
  by_cases bad : c < b
  · have := mul_lt_mul_of_pos_right bad (show 0 < A+E by grind)
    grind
  · grind

theorem light_midpoint {l a A b F G r : R} (lp : 0 < l)
    (lo : l ≤ a) (hi : a ≤ A) (rn : 0 ≤ r) (gn : 0 ≤ G)
    (row : F+a*G=(1+a)*r) (loss : r-F ≤ a*r)
    (mid : 2*b=l+A) : (1+l)*r ≤ F+b*G := by
  have := mul_le_mul_of_nonneg_right hi rn
  have := congrArg (fun z => z*A) mid
  exact full_price (D := A) lp lo hi rn gn (by grind) row (by grind) (by grind)

theorem light_sharp {l A p : R} (test : 1+l ≤ 1-A+2*p) :
    l+A ≤ 2*p := by grind

theorem band_midpoint {U a F G r : R} (lower : 18 ≤ 1000*U)
    (upper : 1000*U ≤ 26) (odds : a*(1-U)=U)
    (row : (1-U)*F+U*G=r) (loss : r-F ≤ a*r) (rn : 0 ≤ r) (gn : 0 ≤ G) :
    1018329*r ≤ 1000000*F+22512*G := by
  have lim := odds_interval lower upper odds
  have eq := odds_balance odds row
  by_cases order : 1000000*a ≤ 22512
  · have := mul_le_mul_of_nonneg_right order gn
    have := mul_le_mul_of_nonneg_right (show 18329 ≤ 1000000*a by grind) rn
    grind
  · have two : G ≤ 2*r := by
      by_cases bad : 2*r < G
      · have := mul_lt_mul_of_pos_left bad (show 0 < a by grind)
        grind
      · grind
    have := mul_le_mul_of_nonneg_left two (show 0 ≤ 1000000*a-22512 by grind)
    have := mul_le_mul_of_nonneg_right (show 1000000*a ≤ 26695 by grind) rn
    grind


/-- The high-odds extremizer has G/r = g. -/
theorem price_intersection {l A D b g : R} (ap : 0 < A)
    (price : b*(A+D)=A*(l+D)) (level : A*g=A+D) : b*g=l+D := by
  have := congrArg (fun z => b*z) level
  by_cases low : b*g < l+D
  · have := mul_lt_mul_of_pos_left low ap
    grind
  by_cases high : l+D < b*g
  · have := mul_lt_mul_of_pos_left high ap
    grind
  grind

theorem below_intersection {l D b p g F G r : R}
    (pn : 0 ≤ p) (order : p ≤ b) (cross : b*g=l+D)
    (clipped : (1-D)*r ≤ F) (full : (1+l)*r ≤ F+b*G) :
    (1-D+p*g)*r ≤ F+p*G := by
  have := congrArg (fun z => z*r) cross
  by_cases small : G ≤ g*r
  · have := mul_le_mul_of_nonneg_left small (show 0 ≤ b-p by grind)
    grind
  · have := mul_le_mul_of_nonneg_left (show g*r ≤ G by grind) pn
    grind

theorem above_intersection {l b p F G r : R} (gn : 0 ≤ G)
    (order : b ≤ p) (full : (1+l)*r ≤ F+b*G) :
    (1+l)*r ≤ F+p*G := by
  have := mul_le_mul_of_nonneg_right order gn
  grind

/-- Every price is controlled by two endpoints of the local
relaxation. No division is needed at a zero row. -/
theorem row_support [Min R] [LawfulOrderMin R] {l a A b F G r D g p : R}
    (lp : 0 < l) (lo : l ≤ a) (hi : a ≤ A) (rn : 0 ≤ r) (gn : 0 ≤ G)
    (dn : 0 ≤ D) (row : F+a*G=(1+a)*r) (loss : r-F ≤ r*D)
    (price : b*(A+D)=A*(l+D)) (level : A*g=A+D) (pn : 0 ≤ p) :
    min ((1+l)*r) ((1-D+p*g)*r) ≤ F+p*G := by
  have full := full_price lp lo hi rn gn dn row loss price
  have cross := price_intersection (by grind) price level
  have sides := (le_min_iff (a := min ((1+l)*r) ((1-D+p*g)*r))
    (b := (1+l)*r) (c := (1-D+p*g)*r)).mp (by grind)
  by_cases order : p ≤ b
  · have := below_intersection pn order cross (show (1-D)*r ≤ F by grind) full
    grind
  · have := above_intersection gn (show b ≤ p by grind) full
    grind

theorem row_support_witnesses {l A D g : R} (lp : 0 ≤ l) (dn : 0 ≤ D)
    (cap : D ≤ 1) (gn : 0 ≤ g) (level : A*g=A+D) :
    (0 ≤ 1+l ∧ 0 ≤ (0:R) ∧ (1+l)+l*0=1+l ∧ 1-(1+l) ≤ D) ∧
    (0 ≤ 1-D ∧ 0 ≤ g ∧ (1-D)+A*g=1+A ∧ 1-(1-D) ≤ D) := by grind

theorem closed_band_gap {U M m P : R} (lo : 12 ≤ 1000*U)
    (hi : 1000*U ≤ 26) (budget : 1000000000*M=1998055962)
    (reference : 10000000000000000000000000*m < 19980559619682794498962229)
    (previous : 12 ≤ 1000*U → 1000*U ≤ 18 → M < P)
    (current : 18 ≤ 1000*U → 1000*U ≤ 26 → M < P) :
    317 < 10000000000000*(P-m) := by
  have := band_gap budget reference
  have := previous lo
  have := fun h => current h hi
  grind

end TwentySixScale
