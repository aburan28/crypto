import Std

/-! Exact implications behind the punctured-cube chart certificates.
The inequalities supplied by the numerical cover are explicit hypotheses. -/
namespace CubeDual
open Std Lean.Grind OrderedRing
variable {R I J : Type} [CommRing R]

def total (f : I → R) : List I → R
  | [] => 0
  | i :: is => f i + total f is

theorem total_add (is : List I) (f g : I → R) :
    total (fun i => f i + g i) is = total f is + total g is := by
  induction is <;> simp only [total, *] <;> grind

theorem total_mul (is : List I) (f : I → R) (a : R) :
    total (fun i => a * f i) is = a * total f is := by
  induction is <;> simp only [total, *] <;> grind

theorem transpose (is : List I) (js : List J) (A : I → J → R) :
    total (fun i => total (A i) js) is =
      total (fun j => total (fun i => A i j) is) js := by
  induction is with
  | nil =>
    simp only [total]
    induction js with
    | nil => rfl
    | cons j js ih => simp only [total]; grind
  | cons i is ih =>
    simp only [total, total_add, ih]

/-- Eliminate U without division. -/
theorem layer_balance {U a F G r : R}
    (odds : a * (1 - U) = U) (mix : (1 - U)*F + U*G = r) :
    F + a*G = (1+a)*r := by
  grind

theorem signed_residual {a F G r : R} (c : R)
    (balance : F + a*G = (1+a)*r) :
    r - c*F = a*(c*G-r) - (1+a)*(c-1)*r := by
  grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem total_mono (is : List I) {f g : I → R} (h : ∀ i, f i ≤ g i) :
    total f is ≤ total g is := by
  induction is with
  | nil => simp only [total]; grind
  | cons i is ih =>
    have := h i
    simp only [total]
    grind

/-- The chart arguments are the larger and smaller members of
the preferred pair followed by those of the other pair. -/
def chart (a b c d : R) : Prop := b ≤ a ∧ d ≤ c ∧ d*a ≤ b*c

theorem strict_order (a b c d : R)
    (h0 : ¬chart a b c d) (h1 : ¬chart b a d c)
    (h2 : ¬chart c d a b) (h3 : ¬chart d c b a)
    (h4 : ¬chart a b d c) (h5 : ¬chart b a c d)
    (h6 : ¬chart c d b a) :
    c < d ∧ b < a ∧ b*d < c*a := by
  unfold chart at *
  grind

/-- The deficit e may be any upper bound on the positive part.
This permits outward rounding and a different dual at each corner. -/
theorem cost_dual (is : List I) (js : List J) (A : I → J → R)
    (u b : I → R) (x c e : J → R) (k : R)
    (price : ∀ i, 0 ≤ u i)
    (rows : ∀ i, total (fun j => A i j * x j) js ≤ b i)
    (slots : ∀ j, 0 ≤ x j ∧ x j ≤ 2)
    (pad : ∀ j, 0 ≤ e j ∧ c j ≤ total (fun i => u i * A i j) is + e j)
    (test : k + total (fun i => u i * b i) is + 2 * total e js < 0) :
    k + total (fun j => c j * x j) js < 0 := by
  let W := fun i j => u i * (A i j * x j)
  have r : total (fun i => total (W i) js) is ≤ total (fun i => u i * b i) is := by
    apply total_mono
    intro i
    unfold W
    rw [total_mul]
    exact mul_le_mul_of_nonneg_left (rows i) (price i)
  have col : total (fun j => c j * x j) js ≤
      total (fun j => total (fun i => W i j) is + 2 * e j) js := by
    apply total_mono
    intro j
    have eq : total (fun i => W i j) is = x j * total (fun i => u i * A i j) is := by
      rw [← total_mul]
      apply congrArg (fun f => total f is)
      funext i
      unfold W
      grind
    rw [eq]
    have := mul_le_mul_of_nonneg_left (pad j).2 (slots j).1
    have := mul_le_mul_of_nonneg_right (slots j).2 (pad j).1
    grind
  rw [total_add, total_mul, ← transpose is js W] at col
  grind

theorem endpoints {lo a hi k s : R} (hl : lo ≤ a) (hh : a ≤ hi)
    (left : k + lo*s < 0) (right : k + hi*s < 0) :
    k + a*s < 0 := by
  by_cases hs : 0 ≤ s
  · have := mul_le_mul_of_nonneg_right hh hs
    grind
  · have := mul_le_mul_of_nonpos_right hl (show s ≤ 0 by grind)
    grind

/-- F,G,r are common weighted totals. L bounds r from below,
B bounds cG from above, and k bounds cF-r from above. -/
theorem signed_exclusion {a lo hi c F G r L B k δ : R}
    (ha : 0 ≤ a) (hl : lo ≤ a) (hh : a ≤ hi)
    (gain : δ ≤ c-1) (hd : 0 ≤ δ) (hr : 0 ≤ r)
    (balance : F+a*G = (1+a)*r)
    (mass : L ≤ r) (comp : c*G ≤ B) (base : c*F-r ≤ k)
    (left : k + lo*B - (lo+δ)*L < 0)
    (right : k + hi*B - (hi+δ)*L < 0) : False := by
  have neg : k-δ*L + a*(B-L) < 0 := endpoints hl hh (by grind) (by grind)
  have id := signed_residual c balance
  have cg := mul_le_mul_of_nonneg_left comp ha
  have lm := mul_le_mul_of_nonneg_left mass (show 0 ≤ a+δ by grind)
  have gap := mul_nonneg ha (show 0 ≤ c-1 by grind)
  have cr := mul_le_mul_of_nonneg_right (show δ ≤ (1+a)*(c-1) by grind) hr
  grind

/-- Bound the face contribution by placing all excess at the
largest price per unit mass. Here w_i = λ_i / h_i and d_i = h_i-F_i. -/
theorem face_charge (is : List I) (d h w : I → R) (a W : R)
    (loss : ∀ i, 0 ≤ d i + a*h i)
    (budget : total d is ≤ a*a) (norm : total h is = 1)
    (cap : ∀ i, w i ≤ W) (pos : 0 ≤ W) :
    total (fun i => w i*d i) is ≤
      a*((1+a)*W - total (fun i => w i*h i) is) := by
  have bound : total (fun i => w i*d i + a*(w i*h i)) is ≤
      total (fun i => W*(d i+a*h i)) is := by
    apply total_mono
    intro i
    have := mul_le_mul_of_nonneg_right (cap i) (loss i)
    grind
  rw [total_add, total_mul, total_mul, total_add, total_mul, norm] at bound
  have := mul_le_mul_of_nonneg_left budget pos
  grind

theorem light_charge (is : List I) (d h w : I → R) (a : R)
    (loss : ∀ i, d i ≤ a*h i) (prices : ∀ i, 0 ≤ w i) :
    total (fun i => w i*d i) is ≤ a*total (fun i => w i*h i) is := by
  rw [← total_mul]
  apply total_mono
  intro i
  have := mul_le_mul_of_nonneg_left (loss i) (prices i)
  grind

/-- Center before replacing the scale and the cost ratio by upper bounds.
D and E are the two charges before the common factor S. -/
theorem centered {a α c C δ S P Q W D E : R}
    (scale : 0 ≤ a) (top : a ≤ α) (ratio : 0 ≤ c) (upper : c ≤ C)
    (lower : δ ≤ c-1) (norm : 0 ≤ S)
    (hp : 0 ≤ P) (hq : 0 ≤ Q) (hw : P ≤ W)
    (face : D ≤ a*((1+a)*W-P)) (light : E ≤ a*Q) :
    S*(c*(D+E)-(c-1)*(P+Q)) ≤ S*(C*α*((1+α)*W-P+Q)-δ*(P+Q)) := by
  apply mul_le_mul_of_nonneg_left _ norm
  have w0 : 0 ≤ W := by grind
  have aw := mul_nonneg scale w0
  have mono := mul_le_mul_of_nonneg_right top w0
  have z : 0 ≤ (1+α)*W-P+Q := by grind
  have a1 := mul_le_mul_of_nonneg_left mono scale
  have a2 := mul_le_mul_of_nonneg_right top z
  have b : D+E ≤ α*((1+α)*W-P+Q) := by grind
  have c1 := mul_le_mul_of_nonneg_left b ratio
  have c2 := mul_le_mul_of_nonneg_right upper (mul_nonneg (show 0 ≤ α by grind) z)
  have c3 := mul_le_mul_of_nonneg_right lower (show 0 ≤ P+Q by grind)
  grind

/-- Support line for S²/n, avoiding division even in the proof.
Use t = (mean S)/(mean n), q = S²/n at each corner. -/
theorem perspective {S n q : R} (t : R) (hn : 0 < n) (hq : q*n = S*S) :
    2*t*S-t*t*n ≤ q := by
  have sq : 0 ≤ (S-t*n)*(S-t*n) := by
    by_cases h : 0 ≤ S-t*n
    · exact mul_nonneg h h
    · have h' : S-t*n ≤ 0 := by grind
      exact mul_nonneg_of_nonpos_of_nonpos h' h'
  by_cases h : 2*t*S-t*t*n ≤ q
  · exact h
  · have := mul_lt_mul_of_pos_right (show q < 2*t*S-t*t*n by grind) hn
    grind

theorem perspective_corners (is : List I) (p S n q : I → R) (t : R)
    (hp : ∀ i, 0 ≤ p i) (hn : ∀ i, 0 < n i)
    (hq : ∀ i, q i*n i = S i*S i)
    (mean : total (fun i => p i*S i) is = t*total (fun i => p i*n i) is) :
    t*total (fun i => p i*S i) is ≤ total (fun i => p i*q i) is := by
  have bound : total (fun i => (2*t)*(p i*S i) + (-(t*t))*(p i*n i)) is ≤
      total (fun i => p i*q i) is := by
    apply total_mono
    intro i
    have := mul_le_mul_of_nonneg_left (perspective t (hn i) (hq i)) (hp i)
    grind
  rw [total_add, total_mul, total_mul] at bound
  rw [mean] at bound ⊢
  grind

/-- Any finite nonnegative mixture with unit mass preserves strict negativity. -/
theorem negative_mix (is : List I) (p f : I → R) (hp : ∀ i, 0 ≤ p i)
    (neg : ∀ i, f i < 0) (unit : total p is = 1) :
    total (fun i => p i*f i) is < 0 := by
  suffices aux : total (fun i => p i*f i) is ≤ 0 ∧
      (total (fun i => p i*f i) is = 0 → total p is = 0) by grind
  clear unit
  induction is with
  | nil => simp only [total]; grind
  | cons i is ih =>
    simp only [total]
    have h := hp i
    by_cases hx : 0 < p i
    · have := mul_lt_mul_of_pos_left (neg i) hx
      grind
    · have : p i = 0 := by grind
      rw [this]
      grind

theorem corner_exclusion (is : List I) (p f : I → R) (k d : R)
    (hp : ∀ i, 0 ≤ p i) (unit : total p is = 1)
    (test : ∀ i, f i+k < 0)
    (interpolation : -d ≤ total (fun i => p i*f i) is)
    (penalty : d ≤ k) : False := by
  have neg := negative_mix is p (fun i => f i+k) hp test unit
  have expand : (fun i => p i*(f i+k)) = (fun i => p i*f i+k*p i) := by
    funext i
    grind
  rw [expand, total_add, total_mul, unit] at neg
  grind

/-- Exact version of the integer column test. At grid size B, A and b
are the stored row coefficients and bounds, C and K are the rounded
objective, and w are integer prices. No divisibility is required. -/
theorem grid_test (is : List I) (js : List J) (A : I → J → R)
    (w b : I → R) (x c C e : J → R) (k K B : R)
    (grid : 0 < B) (prices : ∀ i, 0 ≤ w i)
    (rows : ∀ i, total (fun j => A i j*x j) js ≤ b i)
    (slots : ∀ j, 0 ≤ x j ∧ x j ≤ 2)
    (up : ∀ j, B*c j ≤ C j) (up0 : B*k ≤ K)
    (cols : ∀ j, 0 ≤ e j ∧ -(total (fun i => w i * A i j) is - B*C j) ≤ e j)
    (accept : -(B*K) > total (fun i => w i*b i) is + 2*total e js) :
    k + total (fun j => c j*x j) js < 0 := by
  have nn : 0 ≤ B := by grind
  have neg := cost_dual is js A w b x (fun j => (B*B)*c j) e ((B*B)*k)
    prices rows slots (by
      intro j
      have := mul_le_mul_of_nonneg_left (up j) nn
      have := cols j
      grind) (by
      have := mul_le_mul_of_nonneg_left up0 nn
      grind)
  have eq : (fun j => B*B*c j*x j) = (fun j => B*B*(c j*x j)) := by
    funext j
    grind
  rw [eq, total_mul] at neg
  by_cases h : 0 ≤ k + total (fun j => c j*x j) js
  · have := mul_nonneg (mul_nonneg nn nn) h
    grind
  · grind

theorem outward_row (js : List J) (a A x : J → R) (b b' B : R)
    (grid : 0 ≤ B) (slots : ∀ j, 0 ≤ x j)
    (lower : ∀ j, A j ≤ B*a j) (upper : B*b ≤ b')
    (row : total (fun j => a j*x j) js ≤ b) :
    total (fun j => A j*x j) js ≤ b' := by
  have h : total (fun j => A j*x j) js ≤ total (fun j => B*(a j*x j)) js := by
    apply total_mono
    intro j
    have := mul_le_mul_of_nonneg_right (lower j) (slots j)
    grind
  rw [total_mul] at h
  have := mul_le_mul_of_nonneg_left row grid
  grind

theorem square (z : R) : 0 ≤ z*z := by
  by_cases h : 0 ≤ z
  · exact mul_nonneg h h
  · have hn : z ≤ 0 := by grind
    exact mul_nonneg_of_nonpos_of_nonpos hn hn

/-- Put A = v a and B = b/v for the geometric mean slot z. -/
theorem geometric {A B z : R} (ha : 0 ≤ A) (hb : 0 ≤ B) (eq : z*z = A*B) :
    2*z ≤ A+B := by
  have sq := square (A-B)
  by_cases h : A+B < 2*z
  · have := mul_pos (show 0 < 2*z-(A+B) by grind) (show 0 < 2*z+(A+B) by grind)
    grind
  · grind

/-- Support line of the reciprocal square root at x², evaluated at y². -/
theorem reciprocal_support {x y v : R} (hx : 0 < x) (hy : 0 < y) (inv : y*v = 1) :
    3*x*x ≤ 2*x*x*x*v + y*y := by
  have h := mul_nonneg (square (y-x)) (show 0 ≤ y+2*x by grind)
  have e : 2*x*x*x*v*y = 2*x*x*x := by
    have : 2*x*x*x*v*y = 2*x*x*x*(y*v) := by grind
    rw [this, inv]
    grind
  by_cases bad : 2*x*x*x*v + y*y < 3*x*x
  · have := mul_lt_mul_of_pos_right bad hy
    grind
  · grind

theorem reciprocal_chord (is : List I) (p y v : I → R) (x u : R)
    (hx : 0 < x) (hy : ∀ i, 0 < y i)
    (inv : ∀ i, y i*v i = 1) (refInv : x*u = 1)
    (hp : ∀ i, 0 ≤ p i) (unit : total p is = 1)
    (mean : total (fun i => p i*(y i*y i)) is = x*x) :
    u ≤ total (fun i => p i*v i) is := by
  have h : total (fun i => (3*x*x)*p i) is ≤
      total (fun i => (2*x*x*x)*(p i*v i)+p i*(y i*y i)) is := by
    apply total_mono
    intro i
    have := mul_le_mul_of_nonneg_left (reciprocal_support hx (hy i) (inv i)) (hp i)
    grind
  rw [total_mul, unit, total_add, total_mul, mean] at h
  have e : 2*x*x*x*u = 2*x*x := by
    have : 2*x*x*x*u = 2*x*x*(x*u) := by grind
    rw [this, refInv]
    grind
  by_cases bad : total (fun i => p i*v i) is < u
  · have pos := mul_pos (mul_pos (show 0 < 2*x by grind) hx) hx
    have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- The two scale endpoints in units of 10⁻¹². -/
theorem odds_window {a U : R} (odds : a*(1-U) = U)
    (low : 32000 ≤ 1000000000000*U) (high : 10000000*U ≤ 1) :
    32000 ≤ 1000000000000*a ∧ 1000000000000*a ≤ 100001 := by
  have pos : 0 < 1-U := by grind
  have eq : 1000000000000*a*(1-U) = 1000000000000*U := by
    rw [Semiring.mul_assoc, odds]
  constructor
  · by_cases bad : 1000000000000*a < 32000
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  · by_cases bad : 100001 < 1000000000000*a
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind

theorem cost_ratio {c : R} (ratio : 1998055962*c = 1998056000) :
    19 < 1000000000*(c-1) ∧ 1000000000*(c-1) < 20 := by
  grind

/-- Close the centered argument for any box after corner interpolation. -/
theorem centered_exclusion (is : List I) (p f : I → R)
    {a α c C δ S P Q W D E K : R}
    (scale : 0 ≤ a) (top : a ≤ α) (ratio : 0 ≤ c) (upper : c ≤ C)
    (lower : δ ≤ c-1) (norm : 0 ≤ S)
    (hp : 0 ≤ P) (hq : 0 ≤ Q) (hw : P ≤ W)
    (face : D ≤ a*((1+a)*W-P)) (light : E ≤ a*Q)
    (weights : ∀ i, 0 ≤ p i) (unit : total p is = 1)
    (test : ∀ i, f i+K < 0)
    (interp : -(S*(c*(D+E)-(c-1)*(P+Q))) ≤ total (fun i => p i*f i) is)
    (cap : S*(C*α*((1+α)*W-P+Q)-δ*(P+Q)) ≤ K) : False := by
  apply corner_exclusion is p f _ _ weights unit test interp
  have := centered scale top ratio upper lower norm hp hq hw face light
  grind

end CubeDual
