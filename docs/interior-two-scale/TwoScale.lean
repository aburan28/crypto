import Std

/-! Singular anchor estimates for the positive punctured cube.
Quantities X, Y and V in the first section use millionths. -/
namespace TwoScale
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
smaller partner. Use the complement bounds of #8480 for the
opposite pair, both anchors, and the opposite anchor respectively. -/
theorem concentration {X x y Y V : R}
    (order : x ≤ X) (sat : x+y ≤ Y)
    (pair : 2500 < X+x+V) (anchors : 2500 < x+y+V)
    (single : 2601 < X+x+y+V) :
    2500-V < 2*X ∧ 2500-V < Y ∧ 2601-V < X+Y := by
  grind

/-- A single expression works throughout 0 ≤ V < 2500. -/
theorem product_floor {X Y V b : R} (small : V < 2500)
    (radius : 2*b = 2500-V) (hx : 2500-V < 2*X)
    (hy : 2500-V < Y) (sum : 2601-V < X+Y) :
    b*(101+b) < X*Y := by
  have hb : 0 < b := by grind
  have prod := mul_pos (show 0 < X-b by grind) (show 0 < Y-b by grind)
  have shift := mul_lt_mul_of_pos_left (show 101+2*b < X+Y by grind) hb
  grind

theorem sharp_floor {X Y : R} (joint : 500000000 < 1000000*X+X*Y)
    (hy : 500 < Y) : 249000 < X*Y := by
  by_cases bad : X*Y ≤ 249000
  · have := mul_pos (show 0 < X-499 by grind) (show 0 < Y-500 by grind)
    grind
  · grind

theorem threshold {X Y V x : R} (small : V ≤ 2000)
    (hx : 2500-V < 2*X) (hy : 2500-V < Y) (_sum : 2601-V < X+Y)
    (pair : 2500 < X+x+V) (ratio : 1000000*x ≤ X*Y) :
    250 < X ∧ 500 < Y ∧ 249000 < X*Y := by
  have := sharp_floor (X := X) (Y := Y) (by grind) (by grind)
  grind

/-- All inputs are in ordinary probability units. -/
theorem anchor_bounds {m x y T U : R}
    (small : 1000000*U ≤ 2000) (order : x ≤ m) (sat : x+y ≤ T)
    (ratio : x ≤ m*T)
    (pair : 2500 < 1000000*(m+x+U)) (anchors : 2500 < 1000000*(x+y+U))
    (single : 2601 < 1000000*(m+x+y+U)) :
    250 < 1000000*m ∧ 500 < 1000000*T ∧ 249000 < 1000000000000*(m*T) := by
  have h := concentration (X := 1000000*m) (Y := 1000000*T)
    (V := 1000000*U) (x := 1000000*x) (y := 1000000*y)
    (by grind) (by grind) (by grind) (by grind) (by grind)
  have := threshold (x := 1000000*x) small h.1 h.2.1 h.2.2 (by grind) (by grind)
  grind

theorem checker_floors {m T : R}
    (h : 250 < 1000000*m ∧ 500 < 1000000*T ∧ 249000 < 1000000000000*(m*T)) :
    250 ≤ 1000000*m ∧ 250 ≤ 1000000*T ∧ 249000 ≤ 1000000000000*(m*T) := by
  grind

theorem product_mono {x y X Y : R} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (a : x ≤ X) (b : y ≤ Y) : x*y ≤ X*Y := by
  have := mul_le_mul_of_nonneg_right a hy
  have := mul_le_mul_of_nonneg_left b (show 0 ≤ X by grind)
  grind

theorem face_base {p P m S U : R} (lo : 0 ≤ P) (hp : P ≤ p)
    (hm : 0 ≤ m) (eq : m*S = (1-U)*p) (hs : S ≤ 2)
    (small : 1000000*U ≤ 2000) : 499*P ≤ 1000*m := by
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

/-- From e² ≤ 6mU² obtain m d² ≤ 24010000·10⁻¹² when d is positive. -/
theorem deficit_energy {m e U d : R} (pos : 0 < m) (hd : 0 ≤ d)
    (u : 0 ≤ U) (small : 1000000*U ≤ 2000)
    (budget : e*e ≤ 6*m*(U*U)) (bound : m*d ≤ e) :
    1000000000000*(m*(d*d)) ≤ 24010000 := by
  have nn : 0 ≤ m := by grind
  have h := product_mono (mul_nonneg nn hd) (mul_nonneg nn hd) bound bound
  have uu := product_mono (show 0 ≤ 1000000*U by grind)
    (show 0 ≤ 1000000*U by grind) small small
  have := mul_le_mul_of_nonneg_left uu nn
  by_cases bad : 24010000 < 1000000000000*(m*(d*d))
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- A positive base need only bound m/w², even as w tends to zero. -/
theorem weighted_loss {B m d w L : R} (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 24010000)
    (energy : 0 ≤ d → 1000000000000*(m*(d*d)) ≤ 24010000) :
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

theorem small_factor {B L : R} (base : 249000 ≤ 1000000000000*B)
    (loss : 1000000000000*(B*(L*L)) = 24010000) : 10*L < 100 := by
  have := mul_le_mul_of_nonneg_right base (nonnegative_square L)
  by_cases bad : 100 ≤ 10*L
  · have := product_mono (show (0:R) ≤ 100 by grind) (show (0:R) ≤ 100 by grind) bad bad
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

theorem light_factor {U a : R} (small : 1000000*U ≤ 2000)
    (odds : a*(1-U) = U) : 997995 ≤ 1000000*(1-a) := by
  by_cases bad : 2005 < 1000000*a
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := congrArg (fun x => 1000000*x) odds
    grind
  · grind

theorem odds_interval {U a : R} (lower : 1 ≤ 1000*U)
    (upper : 500*U ≤ 1) (odds : a*(1-U) = U) :
    1000000000 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 2004008017 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 1000000000
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 2004008017 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

/-- Pass from the actual e-bound to the correction for the singular row. -/
theorem row_correction {B m U e d w L : R} (mass : 0 < m)
    (pos : 0 ≤ U) (small : 1000000*U ≤ 2000)
    (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 24010000)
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
    (off : 0 < U) (small : 500*U ≤ 1) (cap : C ≤ U)
    (block : D = 1-U-C) (scale : s*D = U) :
    0 < D ∧ 0 < s ∧ 497*s < 1 := by
  have pos : 0 < D := by grind
  have hs : 0 < s := by
    by_cases bad : s ≤ 0
    · have := mul_le_mul_of_nonneg_right bad (show 0 ≤ D by grind)
      grind
    · grind
  have bound : 497*s < 1 := by
    by_cases bad : 1 ≤ 497*s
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

theorem transfer {s h k lo hi : R} (scale : 497*s < 1)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (shift : h-s ≤ k ∧ k ≤ h+s) :
    1000000*(lo-k) < 2013 ∧ 1000000*(k-hi) < 2013 := by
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

-- Common denominator 10²⁷. Each interval is widened by 251·10⁻⁶ on A and 10⁻⁶ on J.
def fits (i : Nat) : Bool :=
  let ids := rows[relabel i]?.getD []
  let r := proxy[i]?.getD 0
  let lo := (ids.map fun j => floors[j]?.getD 0).sum
  let hi := lo + ids.length
  ids.all (fun j => j < floors.length) &&
    decide (98*hi + (if i < 4 then 1548 else 1)*10^21 < (if i < 4 then 98660 else 98001)*r*10^14) &&
    decide ((if i < 4 then 101760 else 101999)*r*10^14 + (if i < 4 then 524 else 1)*10^21 < 102*lo)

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
    (budget : 1000000*U ≤ 2000) (pair : 2500 < 1000000*(x+y+U))
    (one : 2601 < 1000000*(A+x+y+U)) (two : 2601 < 1000000*(B+x+y+U)) :
    500 < 1000000*(P*T+T*Z) ∧ 601 < 1000000*(P+(P*T+T*Z)) ∧
    601 < 1000000*(Q+(P*T+T*Z)) := by
  obtain ⟨_,_,_⟩ := corner_mass ha hb hu ap bq tn wn ht hw
  grind

/-- The clip can be taken after dividing by the lower endpoint even
when the raw loss is larger than that endpoint. -/
theorem clipped_certificate [Max R] [LawfulOrderMax R]
    {B m U e d w W L D S lhs rhs adj : R}
    (mass : 0 < m) (pos : 0 ≤ U) (small : 1000000*U ≤ 2000)
    (hb : 0 < B) (wp : 0 < W) (hw : W ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 24010000)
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
    (sm : 500*U ≤ 1) (pair : 2500 < 1000000*(m+x+U))
    (partner : x ≤ m*T) (top : 0 ≤ T) (base : 1000000*B*(1+T)=500) :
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
    (hu : 0 ≤ U) (sm : 500*U ≤ 1) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 1000000*r=4473)
    (loss : 500000*B*(L*L)=3 ∨ 250000*B*(L*L)=3*D) :
    5*U*U ≤ r*r ∧ F ≤ B*(L*L) := by
  have uu := product_mono (show 0 ≤ 500*U by grind)
    (show 0 ≤ 500*U by grind) sm sm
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


theorem amplify {U z r L : R} (sm : 500*U ≤ 1)
    (offset : 1000000*r=4473) (hl : 0 ≤ L)
    (raw : (1-U)*z ≤ r+L) :
    1000000*z ≤ 4482+1002005*L := by
  by_cases bad : 4482+1002005*L < 1000000*z
  · have := mul_lt_mul_of_pos_left bad (show 0 < 1-U by grind)
    have := mul_le_mul_of_nonneg_right sm hl
    grind
  · grind

theorem centered_loss {m e d w r B L U F D : R}
    (hm : 0 < m) (hw : 0 ≤ w) (top : w ≤ 1) (hb : 0 < B)
    (hu : 0 ≤ U) (sm : 500*U ≤ 1) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 1000000*r=4473) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (loss : 500000*B*(L*L)=3 ∨ 250000*B*(L*L)=3*D)
    (actual : (1-U)*m*d = e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+F)) :
    1000000*(w*d) ≤ 4482+1002005*L := by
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


/-- On the other three sites the denominator before and after
conversion is exactly the same. -/
theorem light_transfer {h k lo hi U : R} (pos : 0 < U)
    (same : k*U=h*U) (left : 1000000000000*(lo-h) ≤ 1)
    (right : 1000000000000*(h-hi) ≤ 1) :
    1000000*(lo-k) < 1 ∧ 1000000*(k-hi) < 1 := by
  have hk : h = k := by
    by_cases bad : h < k
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · by_cases rev : k < h
      · have := mul_lt_mul_of_pos_right rev pos
        grind
      · grind
  grind

/-- Margins in the common units of the two chart tests. -/
theorem reference_margin {k lo hi ref margin : R}
    (left : 1000000*(lo-k) < margin)
    (right : 1000000*(k-hi) < margin)
    (lower : 980000*ref+margin ≤ 1000000*lo)
    (upper : 1000000*hi+margin ≤ 1020000*ref) :
    98*ref < 100*k ∧ 100*k < 102*ref := by grind

theorem asymmetric {U C D e h k : R}
    (small : 500*U ≤ 1) (cap : C ≤ U) (block : D = 1-U-C)
    (mass : 23 ≤ 100*h) (unit : 100*h ≤ 26) (cross : 0 ≤ C)
    (loss : 0 ≤ e) (row : e ≤ C) (norm : k*D = (1-U)*h-e) :
    1000000*(h-k) ≤ 1547 ∧ 1000000*(k-h) ≤ 523 := by
  have eq : (k-h)*D = C*h-e := by
    have := congrArg (fun t => t*h) block
    grind
  have := mul_le_mul_of_nonneg_left mass cross
  have := mul_le_mul_of_nonneg_left unit cross
  have dp : 0 < D := by grind
  constructor
  · by_cases bad : 1547 < 1000000*(h-k)
    · have := mul_lt_mul_of_pos_right bad dp
      grind
    · grind
  · by_cases bad : 523 < 1000000*(k-h)
    · have := mul_lt_mul_of_pos_right bad dp
      grind
    · grind

theorem face_reference {U C D e h k lo hi ref : R}
    (small : 500*U ≤ 1) (cap : C ≤ U) (block : D = 1-U-C)
    (mass : 23 ≤ 100*h) (unit : 100*h ≤ 26) (cross : 0 ≤ C)
    (loss : 0 ≤ e) (row : e ≤ C) (norm : k*D = (1-U)*h-e)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (lower : 980000*ref+1548 ≤ 1000000*lo)
    (upper : 1000000*hi+524 ≤ 1020000*ref) :
    98*ref < 100*k ∧ 100*k < 102*ref := by
  have := asymmetric small cap block mass unit cross loss row norm
  grind

theorem light_reference {h k lo hi ref U : R} (pos : 0 < U)
    (same : k*U=h*U) (left : 1000000000000*(lo-h) ≤ 1)
    (right : 1000000000000*(h-hi) ≤ 1)
    (lower : 980000*ref+1 ≤ 1000000*lo)
    (upper : 1000000*hi+1 ≤ 1020000*ref) :
    98*ref < 100*k ∧ 100*k < 102*ref := by
  obtain ⟨l,r⟩ := light_transfer pos same left right
  exact reference_margin l r lower upper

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
    (lo : 1 ≤ 1000*U) (hi : 500*U ≤ 1) (odds : a*(1-U)=U)
    (scale : 1998055962*c=1998056000) (pad : 1000000000*δ=19)
    (left : 1000000000000*u=1000000000) (right : 1000000000000*v=2004008017)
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
    (pos : 0 < S) (sm : 500*U ≤ 1)
    (pair : 2500 < 1000000*(m+x+U))
    (chart : (m+x)*S ≤ P*(1+T)) : 500*S < 1000000*(P*(1+T)) := by
  have := mul_lt_mul_of_pos_right (show 500 < 1000000*(m+x) by grind) pos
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
    (hu : 0 ≤ U) (sm : 500*U ≤ 1) (he : 0 ≤ E)
    (offset : 1000000*r=4473) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (loss : 250000*B*(L*L)=E)
    (actual : (1-U)*m*d = e-m*U)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+U*U*E)) :
    1000000*(w*d) ≤ 4482+1002005*L := by
  have uu := product_mono (show 0 ≤ 500*U by grind)
    (show 0 ≤ 500*U by grind) sm sm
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


/- Sparse third class in the binary quotient of #8480. -/
theorem sparse_factor {b r t K : R} (bn : 0 ≤ b) (tn : 0 ≤ t)
    (rn : 0 ≤ r) (order : t ≤ 1) (unit : b*(1+t) ≤ 1)
    (cut : 48*r ≤ 1) (eq : K=r*b*((1+t)*(1+t))) : 24*K ≤ 1 := by
  have := product_mono (mul_nonneg bn (show 0 ≤ 1+t by grind)) (show 0 ≤ 1+t by grind)
    unit (show 1+t ≤ 2 by grind)
  have := mul_le_mul_of_nonneg_left
    (show b*((1+t)*(1+t)) ≤ 2 by grind) rn
  grind

theorem sparse_squares {x y z : R} (a : 0 ≤ x) (b : 0 ≤ y) (c : 0 ≤ z)
    (top : x ≤ 1) (left : 48*y ≤ 1) (right : 48*z ≤ 1) :
    576*(x*x+2*y*y+2*z*z) ≤ 577 := by
  have := product_mono a a top top
  have := product_mono (show 0 ≤ 48*y by grind) (show 0 ≤ 48*y by grind) left left
  have := product_mono (show 0 ≤ 48*z by grind) (show 0 ≤ 48*z by grind) right right
  grind

theorem sparse_constant {K T U H V : R} (coeff : 24*K ≤ 1)
    (terms : 576*T ≤ 577) (tn : 0 ≤ T) (small : 15625*U ≤ 64)
    (hn : H ≤ 2) (cost : 16*V ≤ 10*K*(5-2*H)+25*U*T+8*U) :
    500*V ≤ 27*(2-H)+20 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 5-2*H by grind)
  have := mul_le_mul_of_nonneg_right small tn
  grind

theorem sparse_update {V H h R₀ E rem next : R}
    (coef : 500*V ≤ 27*(2-H)+20) (lower : h ≤ H)
    (vn : 0 ≤ V) (rn : 0 ≤ R₀) (cap : R₀ ≤ rem)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (27*(2-h)+20)*rem ≤ 500*(next*next)) : E ≤ next := by
  have := product_mono (show 0 ≤ 500*V by grind) rn
    (show 500*V ≤ 27*(2-h)+20 by grind) cap
  by_cases bad : next < E
  · have := mul_pos (show 0 < E-next by grind) (show 0 < E+next by grind)
    grind
  · grind

theorem sparse_root {t U : R} (mass : 15625*U ≤ 64) (root : t*t=U) :
    125*t ≤ 8 := by
  by_cases bad : 8 < 125*t
  · have := mul_pos (show 0 < 125*t-8 by grind) (show 0 < 125*t+8 by grind)
    grind
  · grind

theorem sparse_reject {V H h R₀ E rem next D F t U hi : R}
    (coef : 500*V ≤ 27*(2-H)+20) (lower : h ≤ H)
    (vn : 0 ≤ V) (rn : 0 ≤ R₀) (cap : R₀ ≤ rem)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (27*(2-h)+20)*rem ≤ 500*(next*next))
    (split : 2 ≤ H+F+t*E) (budget : D+F ≤ 2) (upper : H ≤ hi)
    (tn : 0 ≤ t) (mass : 15625*U ≤ 64) (scale : t*t=U) (en : 0 ≤ E)
    (reject : 125*hi+8*next < 125*D) : False := by
  have := product_mono (show 0 ≤ 125*t by grind) en (sparse_root mass scale)
    (sparse_update coef lower vn rn cap charge nn root)
  grind

theorem light_denominator {a b c : R} (norm : a+b+c=1) :
    1 ≤ 3*(a*a+b*b+c*c) := by
  have := nonnegative_square (a-b)
  have := nonnegative_square (b-c)
  have := nonnegative_square (c-a)
  have := congrArg (fun t => t*t) norm
  grind

theorem light_singleton {a b c d : R} (norm : a+b+c=1) (cn : 0 ≤ c)
    (cap : 25*c ≤ 1) (nn : 0 ≤ d) (share : d*(a*a+b*b+c*c)=c*c) :
    625*d ≤ 3 := by
  have := mul_le_mul_of_nonneg_left (light_denominator norm) nn
  have := product_mono (show 0 ≤ 25*c by grind) (show 0 ≤ 25*c by grind) cap cap
  grind

theorem sparse_order {U d M : R} (off : 0 ≤ U) (sm : 500*U ≤ 1)
    (share : 625*d ≤ 3) (pair : 2500 < 1000000*(M+U)) :
    48*(U*d) ≤ M ∧ 48*(U*d) ≤ U-U*d := by
  have := mul_le_mul_of_nonneg_left share off
  grind

theorem sparse_quarter {P t U m S : R} (scale : 500*U ≤ 1)
    (big : 98 ≤ 100*P) (ratio : 3 ≤ 4*t) (nn : 0 ≤ m)
    (cap : S ≤ 2) (eq : m*S=(1-U)*P*(t*t)) : 1 ≤ 4*m := by
  have h := product_mono (show (0:R) ≤ 3 by grind) (show (0:R) ≤ 3 by grind) ratio ratio
  have j := product_mono (show (0:R) ≤ 499 by grind) (show (0:R) ≤ 98 by grind)
    (show 499 ≤ 500*(1-U) by grind) big
  have := product_mono (show (0:R) ≤ 499*98 by grind) (show (0:R) ≤ 3*3 by grind) j h
  have := mul_le_mul_of_nonneg_left cap nn
  grind

theorem sparse_outside {S M T U : R} (pos : 0 < S)
    (cap : 500*U ≤ 1) (chart : M*S ≤ T) (test : 1000000*T ≤ 2096*S) :
    15625*(M+U) ≤ 64 := by
  by_cases bad : 64 < 15625*(M+U)
  · have := mul_lt_mul_of_pos_right (show 2096 < 1000000*M by grind) pos
    grind
  · grind

theorem proxy_window {r h : R} (lo : 23977992 ≤ 100000000*r)
    (hi : 100000000*r ≤ 25440693)
    (left : 986600000000*r ≤ 1000000000000*h+1)
    (right : 1000000000000*h ≤ 1017600000000*r+1) :
    23 ≤ 100*h ∧ 100*h ≤ 26 := by grind


/-- Both possible nearly full pairs generate the same two-element
subgroup, regardless of the reflection of the heavy list. -/
def xorClass (s i : Nat) := min (s ^^^ i) (s ^^^ i ^^^ 1)
theorem sparse_partition : heavy.all (fun s =>
    (xorClass s (s ^^^ 1) == 0) &&
    (xorClass s (s ^^^ 2) == xorClass s (s ^^^ 3)) &&
    (xorClass s (s ^^^ 2) != 0) &&
    (xorClass s 4 == xorClass s 5) &&
    ([0,xorClass s (s ^^^ 2),xorClass s 4,xorClass s 6].eraseDups.length == 4))
    = true := by decide +kernel

/-- Compose the singular-box pruning conditions with a sparse pair
exclusion. The latter is supplied by the rational rectangle check. -/
theorem sparse_exit {U P t m S M T a b c d : R}
    (off : 0 ≤ U) (sm : 500*U ≤ 1)
    (big : 98 ≤ 100*P) (ratio : 3 ≤ 4*t) (nn : 0 ≤ m)
    (pos : 0 < S) (cap : S ≤ 2) (eq : m*S=(1-U)*P*(t*t))
    (norm : a+b+c=1) (cn : 0 ≤ c) (small : 25*c ≤ 1)
    (dn : 0 ≤ d) (share : d*(a*a+b*b+c*c)=c*c)
    (pair : 2500 < 1000000*(M+U))
    (chart : M*S ≤ T) (test : 1000000*T ≤ 2096*S)
    (exclude : 1 ≤ 4*m → 48*(U*d) ≤ M → 48*(U*d) ≤ U-U*d →
      64 < 15625*(M+U)) : False := by
  have mass := sparse_quarter sm big ratio nn cap eq
  have tiny := light_singleton norm cn small dn share
  obtain ⟨one,two⟩ := sparse_order off sm tiny pair
  have := sparse_outside pos sm chart test
  have := exclude mass one two
  grind

theorem transfer_composed {U C D e h k lo hi ref r : R}
    (small : 500*U ≤ 1) (cap : C ≤ U) (block : D = 1-U-C)
    (cross : 0 ≤ C) (loss : 0 ≤ e) (row : e ≤ C) (norm : k*D = (1-U)*h-e)
    (rlo : 23977992 ≤ 100000000*r) (rhi : 100000000*r ≤ 25440693)
    (minval : 100000*lo=98660*r)
    (maxval : 100000*hi=101760*r)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (lower : 980000*ref+1548 ≤ 1000000*lo)
    (upper : 1000000*hi+524 ≤ 1020000*ref) :
    98*ref < 100*k ∧ 100*k < 102*ref := by
  obtain ⟨a,b⟩ := proxy_window (h := h) rlo rhi (by grind) (by grind)
  exact face_reference small cap block a b cross loss row norm left right lower upper


/-- x₆ is an exact multiple of 2⁻⁵³. The nearest double to .04
is 5764607523034235 / 2⁵⁷ and cannot admit a larger grid point. -/
theorem small_dyadic (n : Nat) (test : 16*n ≤ 5764607523034235) :
    25*n ≤ 9007199254740992 := by omega

theorem sparse_start {V H R₀ E : R}
    (coef : 500*V ≤ 27*(2-H)+20) (lower : 0 ≤ H)
    (vn : 0 ≤ V) (rn : 0 ≤ R₀) (cap : R₀ ≤ 8)
    (charge : E*E ≤ V*R₀) : E ≤ 2 := by
  exact sparse_update (rem := 8) coef lower vn rn cap charge (by grind) (by grind)

end TwoScale
