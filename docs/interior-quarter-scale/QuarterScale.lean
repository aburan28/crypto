import Std

/-! Singular anchor estimates for the positive punctured cube.
Quantities X, Y and V in the first section use millionths. -/
namespace QuarterScale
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
smaller partner. Use the complement bounds of #8474 and #8469 for the
opposite pair, both anchors, and the opposite anchor respectively. -/
theorem concentration {X x y Y V : R}
    (order : x ≤ X) (sat : x+y ≤ Y)
    (pair : 360 < X+x+V) (anchors : 360 < x+y+V)
    (single : 1300 < X+x+y+V) :
    360-V < 2*X ∧ 360-V < Y ∧ 1300-V < X+Y := by
  grind

/-- A single expression works throughout 0 ≤ V < 360. -/
theorem product_floor {X Y V b : R} (small : V < 360)
    (radius : 2*b = 360-V) (hx : 360-V < 2*X)
    (hy : 360-V < Y) (sum : 1300-V < X+Y) :
    b*(940+b) < X*Y := by
  have hb : 0 < b := by grind
  have prod := mul_pos (show 0 < X-b by grind) (show 0 < Y-b by grind)
  have shift := mul_lt_mul_of_pos_left (show 940+2*b < X+Y by grind) hb
  grind

/-- Truncate the unknown product by a proposed target C. The
partner inequality then forces the anchor above the trial radius b.
K is the unit conversion, here one million. -/
theorem bootstrap {X Y b C K H P : R} (k : 0 < K) (bn : 0 < b)
    (partner : K*P < K*X+X*Y) (radius : K*b+C ≤ K*P)
    (hy : b < Y) (sum : H ≤ X+Y) (target : C ≤ b*(H-b)) :
    C < X*Y := by
  by_cases bad : X*Y ≤ C
  · have hx : b < X := by
      by_cases low : X ≤ b
      · have := mul_le_mul_of_nonneg_left low (show 0 ≤ K by grind)
        grind
      · grind
    have := mul_pos (show 0 < X-b by grind) (show 0 < Y-b by grind)
    have := mul_le_mul_of_nonneg_left sum (show 0 ≤ b by grind)
    grind
  · grind

/-- In a general ordered ring avoid division by taking both
coordinates in thousandths of a millionth. -/
theorem sharp_floor {X Y : R} (joint : 110000000 < 1000000*X+X*Y)
    (hy : 110 < Y) (sum : 1050 < X+Y) : 103000 < X*Y := by
  have := bootstrap (X := 1000*X) (Y := 1000*Y)
    (K := 1000000000) (P := 110000) (H := 1050000)
    (b := 109897) (C := 103000000000)
    (by grind) (by grind) (by grind) (by grind) (by grind) (by grind) (by grind)
  grind

theorem threshold {X Y V x : R} (small : V ≤ 250)
    (hx : 360-V < 2*X) (hy : 360-V < Y) (sum : 1300-V < X+Y)
    (pair : 360 < X+x+V) (ratio : 1000000*x ≤ X*Y) :
    55 < X ∧ 110 < Y ∧ 103000 < X*Y := by
  have := sharp_floor (X := X) (Y := Y) (by grind) (by grind) (by grind)
  grind

/-- All inputs are in ordinary probability units. -/
theorem anchor_bounds {m x y T U : R}
    (small : 1000000*U ≤ 250) (order : x ≤ m) (sat : x+y ≤ T)
    (ratio : x ≤ m*T)
    (pair : 360 < 1000000*(m+x+U)) (anchors : 360 < 1000000*(x+y+U))
    (single : 1300 < 1000000*(m+x+y+U)) :
    55 < 1000000*m ∧ 110 < 1000000*T ∧ 103000 < 1000000000000*(m*T) := by
  have h := concentration (X := 1000000*m) (Y := 1000000*T)
    (V := 1000000*U) (x := 1000000*x) (y := 1000000*y)
    (by grind) (by grind) (by grind) (by grind) (by grind)
  have := threshold (x := 1000000*x) small h.1 h.2.1 h.2.2 (by grind) (by grind)
  grind

theorem checker_floors {m T : R}
    (h : 55 < 1000000*m ∧ 110 < 1000000*T ∧ 103000 < 1000000000000*(m*T)) :
    55 ≤ 1000000*m ∧ 55 ≤ 1000000*T ∧ 103000 ≤ 1000000000000*(m*T) := by
  grind

theorem product_mono {x y X Y : R} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (a : x ≤ X) (b : y ≤ Y) : x*y ≤ X*Y := by
  have := mul_le_mul_of_nonneg_right a hy
  have := mul_le_mul_of_nonneg_left b (show 0 ≤ X by grind)
  grind

theorem face_base {p P m S U : R} (lo : 0 ≤ P) (hp : P ≤ p)
    (hm : 0 ≤ m) (eq : m*S = (1-U)*p) (hs : S ≤ 2)
    (small : 1000000*U ≤ 250) : 499*P ≤ 1000*m := by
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

/-- From e² ≤ 6mU² obtain m d² ≤ 375769·10⁻¹² when d is positive. -/
theorem deficit_energy {m e U d : R} (pos : 0 < m) (hd : 0 ≤ d)
    (u : 0 ≤ U) (small : 1000000*U ≤ 250)
    (budget : e*e ≤ 6*m*(U*U)) (bound : m*d ≤ e) :
    1000000000000*(m*(d*d)) ≤ 375769 := by
  have nn : 0 ≤ m := by grind
  have h := product_mono (mul_nonneg nn hd) (mul_nonneg nn hd) bound bound
  have uu := product_mono (show 0 ≤ 1000000*U by grind)
    (show 0 ≤ 1000000*U by grind) small small
  have := mul_le_mul_of_nonneg_left uu nn
  by_cases bad : 375769 < 1000000000000*(m*(d*d))
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- A positive base need only bound m/w², even as w tends to zero. -/
theorem weighted_loss {B m d w L : R} (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 375769)
    (energy : 0 ≤ d → 1000000000000*(m*(d*d)) ≤ 375769) :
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

theorem small_factor {B L : R} (base : 103000 ≤ 1000000000000*B)
    (loss : 1000000000000*(B*(L*L)) = 375769) : 10*L < 20 := by
  have := mul_le_mul_of_nonneg_right base (nonnegative_square L)
  by_cases bad : 20 ≤ 10*L
  · have := product_mono (show (0:R) ≤ 20 by grind) (show (0:R) ≤ 20 by grind) bad bad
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

theorem light_factor {U a : R} (small : 1000000*U ≤ 250)
    (odds : a*(1-U) = U) : 999749 ≤ 1000000*(1-a) := by
  by_cases bad : 251 < 1000000*a
  · have := mul_lt_mul_of_pos_right bad (show 0 < 1-U by grind)
    have := congrArg (fun x => 1000000*x) odds
    grind
  · grind

theorem odds_interval {U a : R} (lower : 1 ≤ 10000*U)
    (upper : 4000*U ≤ 1) (odds : a*(1-U) = U) :
    100000000 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 250062516 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 100000000
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 250062516 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

/-- Pass from the actual e-bound to the correction for the singular row. -/
theorem row_correction {B m U e d w L : R} (mass : 0 < m)
    (pos : 0 ≤ U) (small : 1000000*U ≤ 250)
    (hb : 0 < B) (hw : 0 ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 375769)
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
    (off : 0 < U) (small : 4000*U ≤ 1) (cap : C ≤ U)
    (block : D = 1-U-C) (scale : s*D = U) :
    0 < D ∧ 0 < s ∧ 3990*s < 1 := by
  have pos : 0 < D := by grind
  have hs : 0 < s := by
    by_cases bad : s ≤ 0
    · have := mul_le_mul_of_nonneg_right bad (show 0 ≤ D by grind)
      grind
    · grind
  have bound : 3990*s < 1 := by
    by_cases bad : 1 ≤ 3990*s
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

theorem transfer {s h k lo hi : R} (scale : 3990*s < 1)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (shift : h-s ≤ k ∧ k ≤ h+s) :
    1000000*(lo-k) < 251 ∧ 1000000*(k-hi) < 251 := by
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
    decide (98*hi + (if i < 4 then 251 else 1)*10^21 < (if i < 4 then 98110 else 98001)*r*10^14) &&
    decide ((if i < 4 then 101890 else 101999)*r*10^14 + (if i < 4 then 251 else 1)*10^21 < 102*lo)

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
    (budget : 1000000*U ≤ 250) (pair : 360 < 1000000*(x+y+U))
    (one : 1300 < 1000000*(A+x+y+U)) (two : 1300 < 1000000*(B+x+y+U)) :
    110 < 1000000*(P*T+T*Z) ∧ 1050 < 1000000*(P+(P*T+T*Z)) ∧
    1050 < 1000000*(Q+(P*T+T*Z)) := by
  obtain ⟨_,_,_⟩ := corner_mass ha hb hu ap bq tn wn ht hw
  grind

/-- The clip can be taken after dividing by the lower endpoint even
when the raw loss is larger than that endpoint. -/
theorem clipped_certificate [Max R] [LawfulOrderMax R]
    {B m U e d w W L D S lhs rhs adj : R}
    (mass : 0 < m) (pos : 0 ≤ U) (small : 1000000*U ≤ 250)
    (hb : 0 < B) (wp : 0 < W) (hw : W ≤ w) (hl : 0 ≤ L)
    (base : B*(w*w) ≤ m) (loss : 1000000000000*(B*(L*L)) = 375769)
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
    (sm : 4000*U ≤ 1) (pair : 360 < 1000000*(m+x+U))
    (partner : x ≤ m*T) (top : 0 ≤ T) (base : 1000000*B*(1+T)=110) :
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
    (hu : 0 ≤ U) (sm : 4000*U ≤ 1) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 100000*r=56)
    (loss : 32000000*B*(L*L)=3 ∨ 16000000*B*(L*L)=3*D) :
    5*U*U ≤ r*r ∧ F ≤ B*(L*L) := by
  have uu := product_mono (show 0 ≤ 4000*U by grind)
    (show 0 ≤ 4000*U by grind) sm sm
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


theorem centered_loss {m e d w r B L U F D : R}
    (hm : 0 < m) (hw : 0 ≤ w) (top : w ≤ 1) (hb : 0 < B)
    (hu : 0 ≤ U) (sm : 4000*U ≤ 1) (hd : 0 ≤ D)
    (caps : 2*F ≤ 3*U*U ∧ F ≤ U*U*(3*D))
    (offset : 100000*r=56) (hl : 0 ≤ L) (base : B*(w*w) ≤ m)
    (loss : 32000000*B*(L*L)=3 ∨ 16000000*B*(L*L)=3*D)
    (actual : m*d ≤ e)
    (energy : (e-m*U)*(e-m*U) ≤ m*(m*(5*U*U)+F)) :
    100000*(w*d-L) ≤ 81 := by
  obtain ⟨a,b⟩ := centered_constants hu sm hd caps offset loss
  have := spread_loss (d := d-U) hm hw top hb (show 0 ≤ r by grind) hl base
    (show m*(d-U) ≤ e-m*U by grind) energy a b
  have := mul_le_mul_of_nonneg_right top hu
  grind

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

theorem face_reference {U C D s e h k lo hi ref : R}
    (off : 0 < U) (small : 4000*U ≤ 1) (cap : C ≤ U)
    (block : D = 1-U-C) (scale : s*D = U)
    (mass : 0 ≤ h) (unit : h ≤ 1) (cross : 0 ≤ C)
    (loss : 0 ≤ e) (row : e ≤ C) (norm : k*D = (1-U)*h-e)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (lower : 980000*ref+251 ≤ 1000000*lo)
    (upper : 1000000*hi+251 ≤ 1020000*ref) :
    98*ref < 100*k ∧ 100*k < 102*ref := by
  obtain ⟨dp,_,sp⟩ := scale_bound off small cap block scale
  have shift := heavy_shift mass unit cross cap loss row dp block scale norm
  obtain ⟨l,r⟩ := transfer sp left right shift
  exact reference_margin l r lower upper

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
theorem signed_floor {p t w : R} (hp : 15 ≤ 32*p) (ht : 15 ≤ 16*t)
    (hw : 7 ≤ 8*w) : 3 < 10*(p*(t*t)*(w*w)) := by
  have st := product_mono (show (0:R) ≤ 15 by grind)
    (show (0:R) ≤ 15 by grind) ht ht
  have sw := product_mono (show (0:R) ≤ 7 by grind)
    (show (0:R) ≤ 7 by grind) hw hw
  have := product_mono (show (0:R) ≤ 15 by grind)
    (show (0:R) ≤ 15*15 by grind) hp st
  have := product_mono (show (0:R) ≤ 15*(15*15) by grind)
    (show (0:R) ≤ 7*7 by grind) this sw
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

end QuarterScale
