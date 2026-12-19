import Std

/-! Finite positive-scale certificate implications after #8464.
Analytic interpolation, the native grid checks, and the local
strict-minimum theorem supply the inputs to these implications. -/
namespace WideScale
open Std Lean.Grind OrderedRing
variable {R I J : Type} [CommRing R]

/-- Finite linear functional with explicit weights. -/
def avg (p f : I → R) : List I → R
  | [] => 0
  | i :: is => p i*f i + avg p f is

theorem plus (is : List I) (p f g : I → R) :
    avg p (fun i => f i + g i) is = avg p f is + avg p g is := by
  induction is <;> simp only [avg, *] <;> grind

theorem scale (is : List I) (p f : I → R) (a : R) :
    avg p (fun i => a*f i) is = a*avg p f is := by
  induction is <;> simp only [avg, *] <;> grind

theorem const (is : List I) (p : I → R) (a : R)
    (unit : avg p (fun _ => 1) is = 1) : avg p (fun _ => a) is = a := by
  have h := scale is p (fun _ => 1) a
  simpa only [unit, Semiring.mul_one] using h

theorem commute (is : List I) (js : List J) (p : I → R) (q : J → R)
    (f : I → J → R) :
    avg p (fun i => avg q (f i) js) is =
    avg q (fun j => avg p (fun i => f i j) is) js := by
  induction is with
  | nil =>
    simp only [avg]
    induction js with
    | nil => rfl
    | cons j js ih => simp only [avg]; grind
  | cons i is ih =>
    simp only [avg, plus, scale, ih]

/-- Horizontal and upward credits can be combined at arbitrary row prices. -/
theorem weighted_mix (is : List I) (p F G r : I → R) {a U : R}
    (odds : a*(1-U) = U)
    (rows : ∀ i, (1-U)*F i + U*G i = r i) :
    avg p F is + a*avg p G is = (1+a)*avg p r is := by
  have eq : (fun i => F i + a*G i) = (fun i => (1+a)*r i) := by
    funext i
    have := rows i
    grind
  rw [← scale, ← plus, eq, scale]

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem monotone (is : List I) (p f g : I → R)
    (pos : ∀ i, 0 ≤ p i) (bound : ∀ i, f i ≤ g i) :
    avg p f is ≤ avg p g is := by
  induction is with
  | nil => simp only [avg]; grind
  | cons i is ih =>
    have := mul_le_mul_of_nonneg_left (bound i) (pos i)
    simp only [avg]
    grind

theorem positive (is : List I) (p f : I → R)
    (pos : ∀ i, 0 ≤ p i) (hf : ∀ i, 0 ≤ f i) : 0 ≤ avg p f is := by
  induction is with
  | nil => simp only [avg]; grind
  | cons i is ih =>
    have := mul_nonneg (pos i) (hf i)
    simp only [avg]
    grind

theorem strict (is : List I) (p f : I → R)
    (pos : ∀ i, 0 ≤ p i) (unit : avg p (fun _ => 1) is = 1)
    (neg : ∀ i, f i < 0) : avg p f is < 0 := by
  suffices aux : avg p f is ≤ 0 ∧ (avg p f is = 0 → avg p (fun _ => 1) is = 0) by grind
  clear unit
  induction is with
  | nil => simp only [avg]; grind
  | cons i is ih =>
    have h := pos i
    simp only [avg]
    by_cases hi : 0 < p i
    · have := mul_lt_mul_of_pos_left (neg i) hi
      grind
    · have hz : p i = 0 := by grind
      rw [hz]
      grind

/-- Interpolate first for each row, then take the common row prices.
The corner functions carry the output-minus-mass sign. -/
theorem corner_mean (is : List I) (js : List J) (p : I → R) (q : J → R)
    (f : I → J → R) (F r : I → R) (c : R)
    (hp : ∀ i, 0 ≤ p i)
    (interp : ∀ i, c*F i - r i ≤ avg q (f i) js) :
    c*avg p F is - avg p r is ≤ avg q (fun j => avg p (fun i => f i j) is) js := by
  have bound : ∀ i, c*F i + (-1)*r i ≤ avg q (f i) js := by
    intro i
    have := interp i
    grind
  have h := monotone is p _ _ hp bound
  rw [plus, scale, scale, commute] at h
  grind

theorem endpoints {lo a hi f B L δ : R} (lower : lo ≤ a) (upper : a ≤ hi)
    (left : f + lo*B - (lo+δ)*L < 0)
    (right : f + hi*B - (hi+δ)*L < 0) :
    f + a*B - (a+δ)*L < 0 := by
  by_cases sign : 0 ≤ B-L
  · have := mul_le_mul_of_nonneg_right upper sign
    grind
  · have := mul_le_mul_of_nonpos_right lower (show B-L ≤ 0 by grind)
    grind

theorem signed_lower {a c F G r L B δ : R}
    (ha : 0 ≤ a) (hd : 0 ≤ δ) (cost : δ ≤ c-1)
    (mix : F+a*G = (1+a)*r) (hr : 0 ≤ r)
    (mass : L ≤ r) (comp : c*G ≤ B) :
    0 ≤ c*F-r + a*B - (a+δ)*L := by
  have gap := mul_nonneg ha (show 0 ≤ c-1 by grind)
  have corr := mul_le_mul_of_nonneg_right (show δ ≤ (1+a)*(c-1) by grind) hr
  have low := mul_le_mul_of_nonneg_left mass (show 0 ≤ a+δ by grind)
  have high := mul_le_mul_of_nonneg_left comp ha
  have id := congrArg (fun t => c*t) mix
  grind

/-- Combine arbitrary corner weights with per-corner endpoint tests.
Different corners can have different slopes, even of opposite signs. -/
theorem dual_clash (js : List J) (q g : J → R) {lo a hi B L δ d : R}
    (lower : lo ≤ a) (upper : a ≤ hi)
    (hq : ∀ j, 0 ≤ q j) (unit : avg q (fun _ => 1) js = 1)
    (base : d ≤ avg q g js)
    (residual : 0 ≤ d+a*B-(a+δ)*L)
    (left : ∀ j, g j + lo*B - (lo+δ)*L < 0)
    (right : ∀ j, g j + hi*B - (hi+δ)*L < 0) : False := by
  have h : ∀ j, g j + (a*B-(a+δ)*L) < 0 := by
    intro j
    have := endpoints lower upper (left j) (right j)
    grind
  have t := strict js q _ hq unit h
  rw [plus, const js q _ unit] at t
  grind

/-- The scale window is in units of 10⁻¹². -/
theorem odds_interval {U a : R} (lower : 1 ≤ 10000000*U)
    (upper : 2000000*U ≤ 1) (odds : a*(1-U) = U) :
    100000 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 500001 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 100000
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 500001 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

/-- Conditional exclusion of a whole signed box from the law-side
row identities and the inequalities supplied by its two corner tests. -/
theorem signed_box (is : List I) (js : List J) (p : I → R) (q : J → R)
    (f : I → J → R) (F G r : I → R) {U a lo hi c δ L B : R}
    (lower : 1 ≤ 10000000*U) (upper : 2000000*U ≤ 1)
    (odds : a*(1-U) = U)
    (start : 1000000000000*lo = 100000) (stop : 1000000000000*hi = 500001)
    (gain : 1998055962*c = 1998056000) (pad : 1000000000*δ = 19)
    (hp : ∀ i, 0 ≤ p i) (hr : ∀ i, 0 ≤ r i)
    (hq : ∀ j, 0 ≤ q j) (unit : avg q (fun _ => 1) js = 1)
    (rows : ∀ i, (1-U)*F i + U*G i = r i)
    (mass : L ≤ avg p r is) (comp : c*avg p G is ≤ B)
    (interp : ∀ i, c*F i - r i ≤ avg q (f i) js)
    (left : ∀ j, avg p (fun i => f i j) is + lo*B - (lo+δ)*L < 0)
    (right : ∀ j, avg p (fun i => f i j) is + hi*B - (hi+δ)*L < 0) : False := by
  have interval := odds_interval lower upper odds
  have mix := weighted_mix is p F G r odds rows
  have bound := signed_lower (show 0 ≤ a by grind) (show 0 ≤ δ by grind)
    (show δ ≤ c-1 by grind) mix (positive is p r hp hr) mass comp
  exact dual_clash js q _ (show lo ≤ a by grind) (show a ≤ hi by grind)
    hq unit (corner_mean is js p q f F r c hp interp) bound left right

/- Validity of the direction-dependent circle cuts. -/

abbrev total (is : List I) (f : I → R) := avg (fun _ => 1) f is

theorem square_nn (x : R) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact mul_nonneg h h
  · have t : x ≤ 0 := by grind
    exact mul_nonneg_of_nonpos_of_nonpos t t

theorem sos (is : List I) (b x : I → R) (hb : ∀ i, 0 ≤ b i) :
    0 ≤ total is (fun i => b i*(x i*x i)) := by
  apply positive
  · intro i
    grind
  · intro i
    exact mul_nonneg (hb i) (square_nn (x i))

/-- t is d/b, so the circle budget is the sum of t*d.
The direction x can be chosen independently for every cut. -/
theorem circle_bound (is : List I) (b d t x : I → R) {M : R}
    (hm : 0 < M) (hb : ∀ i, 0 ≤ b i) (quot : ∀ i, b i*t i = d i)
    (budget : total is (fun i => t i*d i) ≤ M) :
    total is (fun i => x i*d i)*total is (fun i => x i*d i) ≤
      M*total is (fun i => b i*(x i*x i)) := by
  let Z := total is (fun i => x i*d i)
  have base := sos is b (fun i => Z*t i-M*x i) hb
  have expand : (fun i => b i*((Z*t i-M*x i)*(Z*t i-M*x i))) =
      (fun i => (Z*Z)*(t i*d i) + (-2*Z*M)*(x i*d i) + (M*M)*(b i*(x i*x i))) := by
    funext i
    rw [← quot i]
    grind
  unfold total at base
  rw [expand, plus, plus, scale, scale, scale] at base
  have cap := mul_le_mul_of_nonneg_left budget (square_nn Z)
  change Z*Z ≤ M*total is (fun i => b i*(x i*x i))
  by_cases bad : M*total is (fun i => b i*(x i*x i)) < Z*Z
  · have fail := mul_lt_mul_of_pos_left bad hm
    unfold Z total at *
    grind
  · grind

/-- Linearization of z² about any chosen tangent parameter v. -/
theorem row_tangent (js : List J) (z v : J → R) :
    total js (fun j => 2*v j*z j-v j*v j) ≤ total js (fun j => z j*z j) := by
  apply monotone
  · intro j
    grind
  · intro j
    have := square_nn (z j-v j)
    grind

/-- If b = 1 - E/(2 M²), replace E by a row tangent T ≤ E. -/
theorem circle_row {M E T b : R} (x : R)
    (denom : 2*M*M*b = 2*M*M-E) (tangent : T ≤ E) :
    (2*M*M)*(b*(x*x)) ≤ (2*M*M)*(x*x) - x*x*T := by
  have := mul_le_mul_of_nonneg_left tangent (square_nn x)
  have := congrArg (fun t => t*(x*x)) denom
  grind

theorem circle_cut (is : List I) (js : List J) (b d t x : I → R)
    (z v : I → J → R) {M : R} (hm : 0 < M) (hb : ∀ i, 0 ≤ b i)
    (quot : ∀ i, b i*t i = d i)
    (denom : ∀ i, 2*M*M*b i = 2*M*M-total js (fun j => z i j*z i j))
    (budget : total is (fun i => t i*d i) ≤ M) :
    (2*M)*(total is (fun i => x i*d i)*total is (fun i => x i*d i)) +
      total is (fun i => x i*x i*total js (fun j => 2*v i j*z i j-v i j*v i j)) ≤
      2*M*M*total is (fun i => x i*x i) := by
  have base := mul_le_mul_of_nonneg_left (circle_bound is b d t x hm hb quot budget)
    (show 0 ≤ 2*M by grind)
  have lin : total is (fun i => (2*M*M)*(b i*(x i*x i)) +
      x i*x i*total js (fun j => 2*v i j*z i j-v i j*v i j)) ≤
      total is (fun i => (2*M*M)*(x i*x i)) := by
    apply monotone
    · intro i
      grind
    · intro i
      have := circle_row (x i) (denom i) (row_tangent js (z i) (v i))
      grind
  unfold total at lin
  rw [plus, scale, scale] at lin
  unfold total at *
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem loop_product (is : List I) (x d : I → R) :
    total is (fun i => total is (fun j => (x i*x j)*(d i*d j))) =
    total is (fun i => x i*d i)*total is (fun i => x i*d i) := by
  let Z := total is (fun i => x i*d i)
  have eq : (fun i => total is (fun j => (x i*x j)*(d i*d j))) =
      (fun i => Z*(x i*d i)) := by
    funext i
    have regroup : (fun j => (x i*x j)*(d i*d j)) = (fun j => (x i*d i)*(x j*d j)) := by
      funext j
      grind
    unfold total
    rw [regroup, scale]
    unfold Z total
    grind
  rw [eq]
  unfold total
  rw [scale]

theorem loop_cut (is : List I) (x d : I → R) :
    0 ≤ total is (fun i => total is (fun j => (x i*x j)*(d i*d j))) := by
  rw [loop_product]
  exact square_nn _

/-- Bound the denominator using nonnegative costs and the row budget. -/
theorem row_squares (js : List J) (z : J → R) {M : R}
    (pos : ∀ j, 0 ≤ z j) (slot : ∀ j, z j ≤ M) (hm : 0 ≤ M)
    (row : total js z ≤ M) :
    total js (fun j => z j*z j) ≤ M*M := by
  have h : total js (fun j => z j*z j) ≤ total js (fun j => M*z j) := by
    apply monotone
    · intro j
      grind
    · intro j
      exact mul_le_mul_of_nonneg_right (slot j) (pos j)
  unfold total at *
  rw [scale] at h
  have := mul_le_mul_of_nonneg_left row hm
  grind

theorem denominator_positive {M E b : R} (hm : 0 < M)
    (energy : E ≤ M*M) (eq : 2*M*M*b = 2*M*M-E) : 1 ≤ 2*b := by
  by_cases bad : 2*b < 1
  · have := mul_lt_mul_of_pos_left bad (mul_pos hm hm)
    grind
  · grind

/- Reference transfer with larger allowances, adapted from #8464. -/
/-- C is the total one-way cross mass. D is the mass of the face block. -/
theorem scale_bound {U C D s : R}
    (off : 0 < U) (small : 2000000*U ≤ 1) (cap : C ≤ U)
    (block : D = 1-U-C) (scale : s*D = U) :
    0 < D ∧ 0 < s ∧ 1900000*s < 1 := by
  have pos : 0 < D := by grind
  have hs : 0 < s := by
    by_cases bad : s ≤ 0
    · have := mul_le_mul_of_nonneg_right bad (show 0 ≤ D by grind)
      grind
    · grind
  have bound : 1900000*s < 1 := by
    by_cases bad : 1 ≤ 1900000*s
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

theorem transfer {s h k lo hi : R} (scale : 1900000*s < 1)
    (left : 1000000000000*(lo-h) ≤ 1) (right : 1000000000000*(h-hi) ≤ 1)
    (shift : h-s ≤ k ∧ k ≤ h+s) :
    5000000*(lo-k) < 3 ∧ 5000000*(k-hi) < 3 := by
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

-- Common denominator 10²⁷. Each interval is widened by 6·10⁻⁷.
def fits (i : Nat) : Bool :=
  let ids := rows[relabel i]?.getD []
  let r := proxy[i]?.getD 0
  let lo := (ids.map fun j => floors[j]?.getD 0).sum
  let hi := lo + ids.length
  ids.all (fun j => j < floors.length) &&
    decide (98*hi + 6*10^20 < 98001*r*10^14) &&
    decide (101999*r*10^14 + 6*10^20 < 102*lo)

theorem all_intervals : (List.range 7).all fits = true := by decide +kernel
end WideScale
