import Std

/-! Singular anchor estimates for the positive punctured cube.
Quantities X, Y and V in the first section use millionths. -/
namespace FiftyScale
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
smaller partner. Use the complement bounds of #8469 for the
opposite pair, both anchors, and the opposite anchor respectively. -/
theorem concentration {X x y Y V : R}
    (order : x ≤ X) (sat : x+y ≤ Y)
    (pair : 144 < X+x+V) (anchors : 144 < x+y+V)
    (single : 1300 < X+x+y+V) :
    144-V < 2*X ∧ 144-V < Y ∧ 1300-V < X+Y := by
  grind

/-- A single expression works throughout 0 ≤ V < 144. -/
theorem product_floor {X Y V b : R} (small : V < 144)
    (radius : 2*b = 144-V) (hx : 144-V < 2*X)
    (hy : 144-V < Y) (sum : 1300-V < X+Y) :
    b*(1156+b) < X*Y := by
  have hb : 0 < b := by grind
  have prod := mul_pos (show 0 < X-b by grind) (show 0 < Y-b by grind)
  have shift := mul_lt_mul_of_pos_left (show 1156+2*b < X+Y by grind) hb
  grind

theorem threshold {X Y V : R} (small : V ≤ 50)
    (hx : 144-V < 2*X) (hy : 144-V < Y) (sum : 1300-V < X+Y) :
    47 < X ∧ 94 < Y ∧ 56541 < X*Y := by
  have := mul_pos (show 0 < X-47 by grind) (show 0 < Y-47 by grind)
  grind

/-- All inputs are in ordinary probability units. -/
theorem anchor_bounds {m x y T U : R}
    (small : 1000000*U ≤ 50) (order : x ≤ m) (sat : x+y ≤ T)
    (pair : 144 < 1000000*(m+x+U)) (anchors : 144 < 1000000*(x+y+U))
    (single : 1300 < 1000000*(m+x+y+U)) :
    47 < 1000000*m ∧ 94 < 1000000*T ∧ 56541 < 1000000000000*(m*T) := by
  have h := concentration (X := 1000000*m) (Y := 1000000*T)
    (V := 1000000*U) (x := 1000000*x) (y := 1000000*y)
    (by grind) (by grind) (by grind) (by grind) (by grind)
  have := threshold small h.1 h.2.1 h.2.2
  grind

theorem checker_floors {m T : R}
    (h : 47 < 1000000*m ∧ 94 < 1000000*T ∧ 56541 < 1000000000000*(m*T)) :
    47 ≤ 1000000*m ∧ 47 ≤ 1000000*T ∧ 56000 ≤ 1000000000000*(m*T) := by
  grind

theorem product_mono {x y X Y : R} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (a : x ≤ X) (b : y ≤ Y) : x*y ≤ X*Y := by
  have := mul_le_mul_of_nonneg_right a hy
  have := mul_le_mul_of_nonneg_left b (show 0 ≤ X by grind)
  grind

theorem face_base {p P m S U : R} (lo : 0 ≤ P) (hp : P ≤ p)
    (hm : 0 ≤ m) (eq : m*S = (1-U)*p) (hs : S ≤ 2)
    (small : 1000000*U ≤ 50) : 499*P ≤ 1000*m := by
  have := mul_le_mul_of_nonneg_left hs hm
  have := mul_le_mul_of_nonneg_right (show 998 ≤ 1000*(1-U) by grind) lo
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

/-- From e² ≤ 6mU² obtain m d² ≤ 15129·10⁻¹² when d is positive. -/
theorem deficit_energy {m e U d : R} (pos : 0 < m) (hd : 0 ≤ d)
    (u : 0 ≤ U) (small : 1000000*U ≤ 50)
    (budget : e*e ≤ 6*m*(U*U)) (bound : m*d ≤ e) :
    1000000000000*(m*(d*d)) ≤ 15129 := by
  have nn : 0 ≤ m := by grind
  have h := product_mono (mul_nonneg nn hd) (mul_nonneg nn hd) bound bound
  have uu := product_mono (show 0 ≤ 1000000*U by grind)
    (show 0 ≤ 1000000*U by grind) small small
  have := mul_le_mul_of_nonneg_left uu nn
  by_cases bad : 15129 < 1000000000000*(m*(d*d))
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- A positive base need only bound m/w², even as w tends to zero. -/
theorem weighted_loss {B m d w L : R} (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 15129)
    (energy : 0 ≤ d → 1000000000000*(m*(d*d)) ≤ 15129) :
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

theorem small_factor {B L : R} (base : 56000 ≤ 1000000000000*B)
    (loss : 1000000000000*(B*(L*L)) = 15129) : 25*L < 13 := by
  have := mul_le_mul_of_nonneg_right base (nonnegative_square L)
  by_cases bad : 13 ≤ 25*L
  · have := product_mono (show (0:R) ≤ 13 by grind) (show (0:R) ≤ 13 by grind) bad bad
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

theorem light_factor {U a : R} (small : 1000000*U ≤ 50)
    (odds : a*(1-U) = U) : 999949 ≤ 1000000*(1-a) := by
  by_cases bad : 51 < 1000000*a
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := congrArg (fun x => 1000000*x) odds
    grind
  · grind

theorem odds_interval {U a : R} (lower : 1 ≤ 100000*U)
    (upper : 20000*U ≤ 1) (odds : a*(1-U) = U) :
    10000000 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 50002501 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 10000000
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 50002501 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

/-- Pass from the actual e-bound to the correction for the singular row. -/
theorem row_correction {B m U e d w L : R} (mass : 0 < m)
    (pos : 0 ≤ U) (small : 1000000*U ≤ 50)
    (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 15129)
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

/- Reference transfer with larger allowances, adapted from #8464. -/
/-- C is the total one-way cross mass. D is the mass of the face block. -/
theorem scale_bound {U C D s : R}
    (off : 0 < U) (small : 20000*U ≤ 1) (cap : C ≤ U)
    (block : D = 1-U-C) (scale : s*D = U) :
    0 < D ∧ 0 < s ∧ 19900*s < 1 := by
  have pos : 0 < D := by grind
  have hs : 0 < s := by
    by_cases bad : s ≤ 0
    · have := mul_le_mul_of_nonneg_right bad (show 0 ≤ D by grind)
      grind
    · grind
  have bound : 19900*s < 1 := by
    by_cases bad : 1 ≤ 19900*s
    · have := mul_le_mul_of_nonneg_right bad (show 0 ≤ D by grind)
      grind
    · grind
  exact ⟨pos, hs, bound⟩

/-- Remove row cross mass e and normalize by the face block total. -/
theorem heavy_shift {U C D s e h k : R}
    (mass : 0 ≤ h) (unit : h ≤ 1) (cross : 0 ≤ C) (cap : C ≤ U)
    (loss : 0 ≤ e) (row : e ≤ C)
    (pos : 0 < D) (block : D = 1-U-C) (scale : s*D = U)
    (norm : k*D = (1-U)*h-e) :
    h-s ≤ k ∧ k ≤ h+s := by
  have a := mul_nonneg cross mass
  have b := mul_le_mul_of_nonneg_left unit cross
  have eq : (k-h)*D = C*h-e := by
    have t : h*D = h*(1-U-C) := by rw [block]
    grind
  constructor
  · by_cases bad : k < h-s
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : h+s < k
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

theorem transfer {s h k lo hi : R} (scale : 19900*s < 1)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (shift : h-s ≤ k ∧ k ≤ h+s) :
    1000000*(lo-k) < 51 ∧ 1000000*(k-hi) < 51 := by
  grind

/-- Reference cell floors in units of 10⁻²⁵, in #8280 order. -/
def floors : List Nat := [
  933639631098235465723829,
  835126178775361590858879,
  771901601971499459637950,
  951656204780665043668038,
  839010323506927632464020,
  18923865510096717778053,
  824403757773658813020922,
  334559591593408808971768,
  431552722822013178998526,
  780742414698925385120986,
  826231272410884807052843,
  862878249237645914775774,
  893434277812908739993863,
  482330787452631609592912,
  1092864844706623031759338,
  910154249199596622349517,
  1416792083295626442685279,
  174089478427439341734934,
  70038899655634573228073,
  876097656677857793972964]

-- Incidences listed by row in the original reference table.
-- Heavy rows omit outgoing cross entries. Loops appear once.
def rows : List (List Nat) :=
  [[0,1,2], [1,4,5,6], [2,5,9,10], [6,10,12],
   [3,7,14,15,16], [8,15,17,18], [11,13,16,18,19]]

def proxy : List Nat := [25440693,25174641,23977992,25406674,47060270,37081377,15858354]

def relabel (i : Nat) : Nat :=
  let j := if i < 4 then i ^^^ 3 else i
  j / 4 * 4 + j % 2 * 2 + j / 2 % 2

theorem permutation : (List.range 7).map relabel = [3,1,2,0,4,6,5] := by decide

-- Common denominator 10²⁷. Each interval is widened by 51·10⁻⁶.
def fits (i : Nat) : Bool :=
  let ids := rows[relabel i]?.getD []
  let r := proxy[i]?.getD 0
  let lo := (ids.map fun j => floors[j]?.getD 0).sum
  let hi := lo + ids.length
  ids.all (fun j => j < floors.length) &&
    decide (98*hi + 51*10^21 < 98034*r*10^14) &&
    decide (101966*r*10^14 + 51*10^21 < 102*lo)

theorem all_intervals : (List.range 7).all fits = true := by decide +kernel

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
    (budget : 1000000*U ≤ 50) (pair : 144 < 1000000*(x+y+U))
    (one : 1300 < 1000000*(A+x+y+U)) (two : 1300 < 1000000*(B+x+y+U)) :
    94 < 1000000*(P*T+T*Z) ∧ 1250 < 1000000*(P+(P*T+T*Z)) ∧
    1250 < 1000000*(Q+(P*T+T*Z)) := by
  obtain ⟨_,_,_⟩ := corner_mass ha hb hu ap bq tn wn ht hw
  grind

/-- The clip can be taken after dividing by the lower endpoint even
when the raw loss is larger than that endpoint. -/
theorem clipped_certificate [Max R] [LawfulOrderMax R]
    {B m U e d w W L D S lhs rhs adj : R}
    (mass : 0 < m) (pos : 0 ≤ U) (small : 1000000*U ≤ 50)
    (hb : 0 < B) (wp : 0 < W) (hw : W ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 15129)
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

end FiftyScale
