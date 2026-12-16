import Std

namespace Pair484
open Std Lean.Grind OrderedRing
variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

theorem sq (x : R) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact mul_nonneg h h
  · have hn : x ≤ 0 := by grind
    exact mul_nonneg_of_nonpos_of_nonpos hn hn

theorem mono {a b c d : R} (a0 : 0 ≤ a) (b0 : 0 ≤ b)
    (ac : a ≤ c) (bd : b ≤ d) : a*b ≤ c*d := by
  have := mul_le_mul_of_nonneg_right ac b0
  have := mul_le_mul_of_nonneg_left bd (show 0 ≤ c by grind)
  grind

theorem bridge {r t d a b : R} (rn : 0 ≤ r) (tn : 0 ≤ t)
    (den : d=1+t+r*t) (two : d*a=r*((1+t)*(1+t)))
    (root : d*b=(1+t)*(1+r+r*t)) : b ≤ 1+a := by
  have := mul_nonneg rn tn
  by_cases bad : 1+a < b
  · have := mul_lt_mul_of_pos_left bad (show 0 < d by grind)
    grind
  · grind

theorem compare_square {x y : R} (nn : 0 ≤ y) (cap : x*x ≤ y*y) : x ≤ y := by
  by_cases bad : y < x
  · have := mul_pos (show 0 < x-y by grind) (show 0 < x+y by grind)
    grind
  · grind

theorem three_square (a b c : R) :
    (a+b+c)*(a+b+c) ≤ 3*(a*a+b*b+c*c) := by
  have := sq (a-b)
  have := sq (b-c)
  have := sq (c-a)
  grind
theorem weighted_square {a b c d : R} :
    (a*c+b*d)*(a*c+b*d) ≤ (a*a+b*b)*(c*c+d*d) := by
  have := sq (a*d-b*c)
  grind

theorem horizontal {h k x y : R} (first : h*h ≤ x) (second : k*k ≤ y) :
    (h+k)*(h+k) ≤ 2*(x+y) := by
  have := sq (h-k)
  grind

theorem heavy_charge {a b U x y z P Q : R}
    (nn : 0 ≤ a) (mm : 0 ≤ b) (small : 0 ≤ U)
    (norm : a+b+U = 1) (row : P+x+z ≤ 2) (other : Q+y+z ≤ 2) :
    a*P+b*Q + (a*x+b*y+(1-U)*z) ≤ 2 := by
  have := mul_le_mul_of_nonneg_left row nn
  have := mul_le_mul_of_nonneg_left other mm
  have := congrArg (fun s => s*z) norm
  grind

/-- Division-free single-label replacement of f by f²/s.
The slack is s times the normalized charge before dividing by s. -/
theorem label_error {f s P e : R} (hf : 0 ≤ f) (hs : 0 < s)
    (hp : 0 ≤ P) (sub : f ≤ s) (loss : s*e = f*(s-f))
    (contact : (s-f)*(s-f) ≤ 2*s*P) : e*e ≤ 2*f*P := by
  have first := mul_le_mul_of_nonneg_left contact (sq f)
  have next := mul_le_mul_of_nonneg_right sub
    (mul_nonneg (mul_nonneg hf (show 0 ≤ s by grind)) hp)
  have eq := congrArg (fun x => x*x) loss
  by_cases bad : 2*f*P < e*e
  · have := mul_lt_mul_of_pos_left bad (mul_pos hs hs)
    grind
  · grind

/-- Sum per-label errors using the pairwise form of Cauchy's inequality. -/
theorem merge_errors {e g f a P Q : R}
    (nf : 0 ≤ f) (na : 0 ≤ a) (np : 0 ≤ P) (nq : 0 ≤ Q)
    (first : e*e ≤ 2*f*P) (next : g*g ≤ 2*a*Q) :
    (e+g)*(e+g) ≤ 2*(f+a)*(P+Q) := by
  have prod := mono (sq e) (sq g) first next
  have nn := mul_nonneg nf nq
  have mm := mul_nonneg na np
  have cross : e*g ≤ f*Q+a*P := by
    by_cases bad : f*Q+a*P < e*g
    · have := mul_pos (show 0 < e*g-(f*Q+a*P) by grind)
        (show 0 < e*g+(f*Q+a*P) by grind)
      have := sq (f*Q-a*P)
      grind
    · grind
  grind

variable {I : Type}
def total (is : List I) (f : I → R) : R :=
  match is with
  | [] => 0
  | i :: js => f i + total js f

theorem positive (is : List I) (f : I → R) (nn : ∀ i, 0 ≤ f i) :
    0 ≤ total is f := by
  induction is with
  | nil => simp only [total]; grind
  | cons i js ih =>
    have := nn i
    simp only [total]
    grind

theorem contact_errors (is : List I) (f P e : I → R)
    (nf : ∀ i, 0 ≤ f i) (np : ∀ i, 0 ≤ P i)
    (loss : ∀ i, e i*e i ≤ 2*f i*P i) :
    total is e*total is e ≤ 2*total is f*total is P := by
  induction is with
  | nil => simp only [total]; grind
  | cons i js ih =>
    simp only [total]
    exact merge_errors (nf i) (positive js f nf) (np i) (positive js P np) (loss i) ih

/-- At most five remaining entries in each heavy row. -/
theorem five_costs (a b c d e : R) :
    (a+b+c+d+e)*(a+b+c+d+e) ≤ 5*(a*a+b*b+c*c+d*d+e*e) := by
  have := sq (a-b)
  have := sq (a-c)
  have := sq (a-d)
  have := sq (a-e)
  have := sq (b-c)
  have := sq (b-d)
  have := sq (b-e)
  have := sq (c-d)
  have := sq (c-e)
  have := sq (d-e)
  grind

theorem circle_den {x z f X Z F V : R}
    (nx : 0 ≤ x) (nz : 0 ≤ z) (nf : 0 ≤ f)
    (lx : x ≤ X) (lz : z ≤ Z) (lf : f ≤ F) (energy : F*F ≤ 5*V) :
    40-5*(X*X+Z*Z+V) ≤ 40-5*(x*x+z*z)-f*f := by
  have := mono nx nx lx lx
  have := mono nz nz lz lz
  have := mono nf nf lf lf
  grind

theorem circle_lower {x X c C d D : R} (cost : x ≤ X)
    (den : D ≤ d) (positive : 0 < D) (nc : 0 ≤ c)
    (low : c*d=40*x) (actual : C*D=40*X) : c ≤ C := by
  have := mul_le_mul_of_nonneg_left den nc
  by_cases bad : C < c
  · have := mul_lt_mul_of_pos_right bad positive
    grind
  · grind

theorem heavy_deficit {a b A B F G P x y z f : R}
    (nb : 0 ≤ b) (la : a ≤ A) (lb : b ≤ B)
    (nf : 0 ≤ F) (ng : 0 ≤ G) (budget : G+y+z ≤ 2)
    (demand : P ≤ a*F+b*G) (pos : 0 < A)
    (test : A*f ≤ P-B*(2-y-z) ∨ f=0) (row : F+x+z ≤ 2) :
    f ≤ F ∧ f+x+z ≤ 2 := by
  have := mul_le_mul_of_nonneg_right la nf
  have := mono nb ng lb (show G ≤ 2-y-z by grind)
  by_cases bad : F < f
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem horizontal_charge {n h H S T C L Z M W : R}
    (hn : 0 ≤ h) (bound : h ≤ H) (casesN : 0 < n) (cost : H*H ≤ n*(S*L+2*T*Z))
    (ln : 0 ≤ L) (zn : 0 ≤ Z) (cap : L ≤ C)
    (major : S-T ≤ M) (mn : 0 ≤ M) (tp : 0 < T)
    (test : n*T*W ≤ h*h-n*M*C ∨ W=0) : W ≤ L+2*Z := by
  have := mono hn hn bound bound
  have := mul_le_mul_of_nonneg_right major ln
  have := mul_le_mul_of_nonneg_left cap mn
  by_cases bad : L+2*Z < W
  · have := mul_lt_mul_of_pos_left bad tp
    have := mul_le_mul_of_nonneg_left (show S*L+2*T*Z ≤ M*C+T*(L+2*Z) by grind) (show 0 ≤ n by grind)
    have := mul_lt_mul_of_pos_left (show T*(L+2*Z) < T*W by grind) (show 0 < n by grind)
    grind
  · grind

theorem horizontal_cap {n H S T C L Z z top : R}
    (casesN : n=2 ∨ n=3) (cost : H*H ≤ n*(S*L+2*T*Z)) (sn : 0 ≤ S) (tn : 0 ≤ T)
    (cap : L ≤ C) (label : Z+z ≤ 2) (nn : 0 ≤ top)
    (test : n*(S*C+2*T*(2-z)) ≤ top*top) : H ≤ top := by
  have := mul_le_mul_of_nonneg_left cap sn
  have := mul_le_mul_of_nonneg_left (show Z ≤ 2-z by grind) tn
  have := mul_le_mul_of_nonneg_left (show S*L+2*T*Z ≤ S*C+2*T*(2-z) by grind) (show 0 ≤ n by grind)
  exact compare_square nn (by grind)

theorem unweighted {a b A F G P V : R}
    (fa : 0 ≤ F) (fg : 0 ≤ G) (la : a ≤ A) (lb : b ≤ A)
    (demand : P ≤ a*F+b*G) (pos : 0 < A) (test : A*V=P) :
    V ≤ F+G := by
  have := mul_le_mul_of_nonneg_right la fa
  have := mul_le_mul_of_nonneg_right lb fg
  by_cases bad : F+G < V
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem remaining {N R₀ L Z W V F G : R}
    (budget : R₀+L+2*Z+F+G ≤ N)
    (h : W ≤ L+2*Z) (p : V ≤ F+G) : R₀ ≤ N-W-V := by grind

theorem necessary {n D H F t E J : R}
    (split : n ≤ H+F+t*(E+J)) (budget : D+F ≤ n) :
    D ≤ H+t*(E+J) := by grind

theorem envelope {n D H F t u E J err hi h P : R}
    (split : n ≤ H+F+t*(E+J)) (budget : D+F ≤ n)
    (fnn : 0 ≤ F) (hnn : 0 ≤ H) (tu : t ≤ u) (tn : 0 ≤ t)
    (nn : 0 ≤ E+J) (old : E+J ≤ err) (upper : H ≤ hi)
    (hdef : h ≤ D-u*err ∨ h=0) (pdef : P ≤ n-hi-u*err ∨ P=0) :
    D ≤ hi+u*err ∧ h ≤ H ∧ P ≤ F := by
  have := mono tn nn tu old
  grind

theorem strict_rejection {n D H F t u E J err hi : R}
    (split : n ≤ H+F+t*(E+J)) (budget : D+F ≤ n)
    (tu : t ≤ u) (tn : 0 ≤ t) (nn : 0 ≤ E+J)
    (old : E+J ≤ err) (upper : H ≤ hi)
    (reject : hi+u*err < D) : False := by
  have := mono tn nn tu old
  grind
/-- Pass to a common pair of square-root coordinates for the loop
and horizontal-edge parts of one class. -/
theorem class_horizontal {h a b c d M : R}
    (nn : 0 ≤ h) (amount : h ≤ a*c+b*d) (unit : a*a+b*b=1)
    (cost : c*c+d*d ≤ M) : h*h ≤ M := by
  have := mono nn nn amount amount
  have t := weighted_square (a := a) (b := b) (c := c) (d := d)
  rw [unit] at t
  grind

theorem selected_rows {R₀ L Z F G r s l k v w p q : R}
    (one : r+l+2*v+p ≤ 4) (two : s+k+2*w+q ≤ 4)
    (rest : R₀=r+s) (loops : L=l+k) (edges : Z=v+w)
    (contacts : F+G=p+q) : R₀+L+2*Z+F+G ≤ 8 := by grind

/-- A loop of cost x consumes at least x+x³/8 in the circle. -/
theorem circle_cubic {x c d : R} (cn : 0 ≤ c)
    (energy : x*x ≤ d) (circle : c*(8-d)=8*x) :
    8*x+x*x*x ≤ 8*c := by
  have := mul_le_mul_of_nonneg_left energy cn
  have := mul_nonneg cn (sq x)
  have := mul_le_mul_of_nonneg_right (show x ≤ c by grind) (sq x)
  grind

/-- Tangent of the cubic at M/5 without division. -/
theorem cubic_tangent {x M : R} (xn : 0 ≤ x) (mn : 0 ≤ M) :
    15*M*M*x-2*M*M*M ≤ 125*x*x*x := by
  have := mul_nonneg (sq (5*x-M)) (show 0 ≤ 5*x+2*M by grind)
  grind

theorem cubic_sum {a b c d e M : R} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (he : 0 ≤ e) (mass : a+b+c+d+e=M) :
    M*M*M ≤ 25*(a*a*a+b*b*b+c*c*c+d*d*d+e*e*e) := by
  have mn : 0 ≤ M := by grind
  have := cubic_tangent ha mn
  have := cubic_tangent hb mn
  have := cubic_tangent hc mn
  have := cubic_tangent hd mn
  have := cubic_tangent he mn
  have := congrArg (fun z => M*M*z) mass
  grind

theorem light_rebate {M C : R} (mn : 0 ≤ M) (limit : C ≤ 2)
    (budget : 200*M+M*M*M ≤ 200*C) :
    250*M ≤ 250*C-C*C*C := by
  have := mul_nonneg mn (sq M)
  have cn : 0 ≤ C := by grind
  by_cases near : 47*C ≤ 50*M
  · have p : 0 ≤ 47*C := by grind
    have := mono (sq (47*C)) p (mono p p near near) near
    have := mul_nonneg cn (sq C)
    grind
  · have := mono cn cn limit limit
    have := mul_le_mul_of_nonneg_right (show C*C ≤ 4 by grind) cn
    grind

theorem third_horizontal {h k l x y z : R}
    (first : h*h ≤ x) (second : k*k ≤ y) (third : l*l ≤ z) :
    (h+k+l)*(h+k+l) ≤ 3*(x+y+z) := by
  have := three_square h k l
  grind

theorem relative_loss {l b U L e d : R}
    (lp : 0 < l) (low : l ≤ b) (nu : 0 ≤ U) (ul : U ≤ L)
    (charge : b*(e*e) ≤ 2*U*U) (test : 2*L*L ≤ l*(d*d)) (dn : 0 ≤ d) :
    e ≤ d := by
  have := mul_le_mul_of_nonneg_right low (sq e)
  have := mono nu nu ul ul
  by_cases bad : d < e
  · have := mul_lt_mul_of_pos_left (show d*d < e*e by
      have := mul_pos (show 0 < e-d by grind) (show 0 < e+d by grind)
      grind) lp
    grind
  · grind

theorem mutual_error {b r e U : R} (bp : 0 < b)
    (loss : (b*e)*(b*e)*2 ≤ b*r*(U*U)) :
    2*b*(e*e) ≤ r*(U*U) := by
  by_cases bad : r*(U*U) < 2*b*(e*e)
  · have := mul_lt_mul_of_pos_left bad bp
    grind
  · grind

theorem mutual_floor {a A z v r e δ q : R}
    (zn : 0 ≤ z) (cap : a ≤ A) (pos : 0 < A)
    (loss : a*z=r-e) (low : v ≤ r) (pad : e ≤ δ)
    (candidate : q=0 ∨ q*A ≤ v-δ) : q ≤ z := by
  have := mul_le_mul_of_nonneg_right cap zn
  by_cases bad : z < q
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- On a contact label the loss is at most the total of the other
edges. This linear bound allows merging both error channels. -/
theorem linear_loss {f s e : R}
    (loss : s*e=f*(s-f)) (pos : 0 < s) : e ≤ s-f := by
  have := sq (s-f)
  by_cases bad : s-f < e
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem label_ceiling {s f P : R} (pos : 0 < s)
    (budget : (s-f)*(s-f) ≤ 2*s*P) : 8*s ≤ 10*f+25*P := by
  have := sq (5*(s-f)-2*s)
  by_cases bad : 10*f+25*P < 8*s
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem no_contacts {s U : R} (budget : 2*s*s ≤ s*(U*U)) :
    2*s ≤ U*U := by
  by_cases bad : U*U < 2*s
  · have := mul_lt_mul_of_pos_left bad (show 0 < s by have := sq U; grind)
    grind
  · grind

/-- Cauchy on unordered light edges. p counts selected endpoint
costs, q is twice the squared coefficient charge. -/
theorem pooled (is : List I) (p q e : I → R)
    (np : ∀ i, 0 ≤ p i) (nq : ∀ i, 0 ≤ q i)
    (edge : ∀ i, 2*(e i*e i) ≤ p i*q i) :
    2*(total is e*total is e) ≤ total is p*total is q := by
  have h := contact_errors is p q (fun i => 2*e i) np nq
    (fun i => by have := edge i; grind)
  have eq : total is (fun i => 2*e i) = 2*total is e := by
    clear h
    induction is <;> simp only [total, *] <;> grind
  rw [eq] at h
  grind


namespace Cube
def sites := List.range 8
def steps := (List.range 7).map (· + 1)
def coset (d i : Nat) := min i (i ^^^ d)
def classes (d : Nat) := (sites.map (coset d)).eraseDups
def edge (i j : Nat) :=
  let digit := fun k => 1 + i / k % 2 - j / k % 2
  digit 1 + 3*digit 2 + 9*digit 4
def mask (w : Nat) :=
  let bit := fun k => if w / k % 3 == 1 then 0 else 1
  bit 1 + 2*bit 3 + 4*bit 9

theorem label_mask : sites.all (fun i => sites.all (fun j =>
    (mask (edge i j) == (i ^^^ j)) && (mask (edge j i) == (i ^^^ j)))) = true :=
  by decide +kernel

theorem four_pairs : steps.all (fun d => (classes d).length == 4 &&
    (classes d).all (fun c => (sites.filter (fun i => coset d i == c)).length == 2))
    = true := by decide +kernel

theorem heavy_pair : steps.all (fun d => sites.all (fun i =>
    (coset d i == 0) == (i == 0 || i == d))) = true := by decide +kernel

set_option maxHeartbeats 5000000 in
theorem quotient_step : steps.all (fun d => sites.all (fun i => sites.all (fun j =>
    coset d (i ^^^ j) == coset d (coset d i ^^^ coset d j)))) = true :=
  by decide +kernel

def valid (d i j : Nat) :=
  let u := coset d i
  let v := coset d j
  let w := coset d (i ^^^ j)
  ((u == v) == (w == 0)) &&
    (u == 0 || v == 0 || u == v || (w != u && w != v && w != 0))

set_option maxHeartbeats 5000000 in
theorem third_only : steps.all (fun d => sites.all (fun i =>
    sites.all (fun j => valid d i j))) = true := by decide +kernel

set_option maxHeartbeats 5000000 in
theorem matching : sites.all (fun i => sites.all (fun j => sites.all (fun k =>
    i == j || (edge i j != edge j k && (edge i j != edge i k || j == k))))) = true :=
  by decide +kernel
end Cube

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem edge_square {q m s z w : R} (cost : q*q=z*m*s) :
    (w*q)*(w*q)=z*(w*w*m*s) := by
  have := congrArg (fun a => w*w*a) cost
  grind

theorem tangent_charge {X Y Z A s U W K T : R}
    (xn : 0 ≤ X) (yn : 0 ≤ Y)
    (ceiling : 8*s ≤ 10*Z*A+25*X*Y)
    (scale : W*W*X*Y*Z=U*K) (product : W*X*Y=U*T) :
    8*(W*W*X*Y*s) ≤ 10*U*K*A+25*U*U*(T*T) := by
  have := mul_le_mul_of_nonneg_left ceiling (mul_nonneg (mul_nonneg (sq W) xn) yn)
  have := congrArg (fun t => t*A) scale
  have := congrArg (fun t => t*t) product
  grind

theorem within_charge {X U s p w : R} (pos : 0 ≤ p)
    (pair : 4*p ≤ X*X) (step : 2*s ≤ U*U) (weight : w*X=2) :
    2*w*w*p*s ≤ U*U := by
  have := mul_le_mul_of_nonneg_left step (mul_nonneg (sq w) pos)
  have := mul_le_mul_of_nonneg_left pair (sq w)
  have := congrArg (fun z => z*z) weight
  have := mul_le_mul_of_nonneg_right (show w*w*p ≤ 1 by grind) (sq U)
  grind

/-- Sum of crossed pair squares in units of U². -/
theorem sparse_squares {x y z : R} (a : 0 ≤ x) (b : 0 ≤ y) (c : 0 ≤ z)
    (top : x ≤ 1) (left : 9*y ≤ 1) (right : 9*z ≤ 1) :
    81*(x*x+2*y*y+2*z*z) ≤ 85 := by
  have := mono a a top top
  have := mono (show 0 ≤ 9*y by grind) (show 0 ≤ 9*y by grind) left left
  have := mono (show 0 ≤ 9*z by grind) (show 0 ≤ 9*z by grind) right right
  grind

theorem dense_squares {x y z : R} (a : 0 ≤ x) (b : 0 ≤ y) (c : 0 ≤ z)
    (top : 2*x ≤ 9) (left : y ≤ 2) (right : z ≤ 2) :
    4*(x*x+y*y+z*z) ≤ 113 := by
  have := mono (show 0 ≤ 2*x by grind) (show 0 ≤ 2*x by grind) top top
  have := mono b b left left
  have := mono c c right right
  grind

theorem sparse_constant {K T U H V : R} (coeff : 9*K ≤ 1)
    (terms : 81*T ≤ 85) (tn : 0 ≤ T) (small : 100*U ≤ 1)
    (hn : H ≤ 2) (cost : 16*V ≤ 10*K*(5-2*H)+25*U*T+8*U) :
    1000*V ≤ 139*(2-H)+91 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 5-2*H by grind)
  have := mul_le_mul_of_nonneg_right small tn
  grind

theorem dense_constant {K T U H V : R} (coeff : 2*K ≤ 9)
    (terms : 4*T ≤ 113) (tn : 0 ≤ T) (small : 100*U ≤ 1)
    (hn : H ≤ 3) (cost : 16*V ≤ 10*K*(3-H)+25*U*T+12*U) :
    1000*V ≤ 2813*(3-H)+450 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 3-H by grind)
  have := mul_le_mul_of_nonneg_right small tn
  grind


theorem cancel_scale {x y U : R} (pos : 0 < U) (eq : U*x=U*y) : x=y := by
  by_cases h : x < y
  · have := mul_lt_mul_of_pos_left h pos
    grind
  · by_cases g : y < x
    · have := mul_lt_mul_of_pos_left g pos
      grind
    · grind

theorem sparse_combine {X Y Z V L K U x y z a b c H : R}
    (kn : 0 ≤ K) (hd : c ≤ 1) (mass : a+b+H ≤ 2)
    (xy : 8*X ≤ 10*K*c+25*U*x*x)
    (xz : 8*Y ≤ 10*K*b+25*U*y*y)
    (yz : 8*Z ≤ 10*K*a+25*U*z*z)
    (within : 2*L ≤ U) (cost : 2*V=X+2*Y+2*Z+2*L) :
    16*V ≤ 10*K*(5-2*H)+25*U*(x*x+2*y*y+2*z*z)+8*U := by
  have := mul_le_mul_of_nonneg_left (show c+2*b+2*a ≤ 5-2*H by grind) kn
  grind

theorem dense_combine {X Y Z V L K U x y z a b c H : R}
    (kn : 0 ≤ K) (mass : a+b+c+H ≤ 3)
    (xy : 8*X ≤ 10*K*c+25*U*x*x)
    (xz : 8*Y ≤ 10*K*b+25*U*y*y)
    (yz : 8*Z ≤ 10*K*a+25*U*z*z)
    (within : 4*L ≤ 3*U) (cost : 2*V=X+Y+Z+2*L) :
    16*V ≤ 10*K*(3-H)+25*U*(x*x+y*y+z*z)+12*U := by
  have := mul_le_mul_of_nonneg_left (show a+b+c ≤ 3-H by grind) kn
  grind

theorem sparse_start {V R₀ E H : R} (hn : 0 ≤ H)
    (bound : 1000*V ≤ 139*(2-H)+91) (rn : 0 ≤ R₀) (cap : R₀ ≤ 8)
    (charge : E*E ≤ V*R₀) : E ≤ 2 := by
  have := mul_le_mul_of_nonneg_right bound rn
  have := mul_nonneg hn rn
  exact compare_square (by grind) (by grind)

theorem dense_start {V R₀ E H : R} (hn : 0 ≤ H)
    (bound : 1000*V ≤ 2813*(3-H)+450) (rn : 0 ≤ R₀) (cap : R₀ ≤ 10)
    (charge : E*E ≤ V*R₀) : E ≤ 12 := by
  have := mul_le_mul_of_nonneg_right bound rn
  have := mul_nonneg hn rn
  exact compare_square (by grind) (by grind)

theorem pooled_update {V R₀ E H n h I₀ J rem next : R}
    (low : h ≤ H) (coef : 0 ≤ I₀) (vn : 0 ≤ V)
    (bound : V ≤ I₀*(n-H)+J) (rn : 0 ≤ R₀) (cap : R₀ ≤ rem)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (I₀*(n-h)+J)*rem ≤ next*next) : E ≤ next := by
  have := mul_le_mul_of_nonneg_left low coef
  have := mono vn rn (show V ≤ I₀*(n-h)+J by grind) cap
  exact compare_square nn (by grind)

theorem pooled_rejection {V R₀ E H n h I₀ J rem next D F t u hi : R}
    (low : h ≤ H) (coef : 0 ≤ I₀) (vn : 0 ≤ V)
    (bound : V ≤ I₀*(n-H)+J) (rn : 0 ≤ R₀) (cap : R₀ ≤ rem)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (I₀*(n-h)+J)*rem ≤ next*next)
    (split : n ≤ H+F+t*E) (budget : D+F ≤ n) (upper : H ≤ hi)
    (tn : 0 ≤ t) (tu : t ≤ u) (en : 0 ≤ E)
    (reject : hi+u*next < D) : False := by
  have := mono tn en tu (pooled_update low coef vn bound rn cap charge nn root)
  grind

theorem matched_pairs {B C D x y z U : R} (unit : B+C+D=U)
    (xy : 4*x ≤ B*B) (yz : 4*y ≤ C*C) (xz : 4*z ≤ D*D)
    (bn : 0 ≤ B) (cn : 0 ≤ C) (dn : 0 ≤ D) :
    4*(x+y+z) ≤ U*U := by
  have := mul_nonneg bn cn
  have := mul_nonneg bn dn
  have := mul_nonneg cn dn
  have := congrArg (fun a => a*a) unit
  grind

theorem minor_root {b l e r w U L δ : R} (bp : 0 < b)
    (lp : 0 < l) (bl : l ≤ b) (rn : 0 ≤ r) (hi : r ≤ w)
    (un : 0 ≤ U) (lim : U ≤ L) (dn : 0 ≤ δ)
    (err : 2*b*(e*e) ≤ r*(U*U)) (root : w*(L*L) ≤ 2*l*(δ*δ)) :
    e ≤ δ := by
  have := mono rn (sq U) hi (mono un un lim lim)
  have := mul_le_mul_of_nonneg_right bl (sq δ)
  have := mul_le_mul_of_nonneg_right bl (sq e)
  by_cases bad : δ < e
  · have := mul_pos (show 0 < e-δ by grind) (show 0 < e+δ by grind)
    have := mul_lt_mul_of_pos_left (show δ*δ < e*e by grind) bp
    have := mul_lt_mul_of_pos_left (show δ*δ < e*e by grind) lp
    grind
  · grind

theorem scaled_charge {U t E V R₀ : R} (pos : 0 < U) (scale : t*t=U)
    (pooledBound : (t*E)*(t*E) ≤ U*V*R₀) : E*E ≤ V*R₀ := by
  have := congrArg (fun a => a*(E*E)) scale
  by_cases bad : V*R₀ < E*E
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind


/-- The size of the second-largest marginal is controlled by
the sum of the remaining five, even close to the old cutoff. -/
theorem second_strip {a b U : R} (old : 4 < 625*U) (top : b ≤ a)
    (total : a+b+U=1) (order : U ≤ 5*b) :
    4 < 3125*b ∧ 1250*b < 621 ∧ 625*(a+b) < 621 := by grind

/-- In normalized coordinates the two-class coefficient equals
r(1+t)²/(1+t+rt). Its upper bound only needs r,t≤1. -/
theorem small_bound {r t d a : R} (rn : 0 ≤ r) (tn : 0 ≤ t)
    (rh : r ≤ 1) (th : t ≤ 1)
    (den : d=1+t+r*t) (two : d*a=r*((1+t)*(1+t))) : a ≤ 2 := by
  have := mul_nonneg rn tn
  have := mul_le_mul_of_nonneg_right rh (sq (1+t))
  have := mono tn tn th th
  by_cases bad : 2 < a
  · have := mul_lt_mul_of_pos_left bad (show 0 < d by grind)
    grind
  · grind

theorem small_ratio {r t d a : R} (rn : 0 ≤ r) (tn : 0 ≤ t)
    (rh : r ≤ 1) (den : d=1+t+r*t) (two : d*a=r*((1+t)*(1+t))) :
    r ≤ a := by
  have := mul_nonneg rn tn
  have := mul_le_mul_of_nonneg_right rh tn
  have := sq t
  have := mul_le_mul_of_nonneg_left (show d ≤ (1+t)*(1+t) by grind) rn
  by_cases bad : a < r
  · have := mul_lt_mul_of_pos_left bad (show 0 < d by grind)
    grind
  · grind

/-- Square identity, without a square root or division. -/
theorem mixed_square {r t d a b c : R} (rp : 0 < r) (dp : 0 < d)
    (two : d*a=r*((1+t)*(1+t))) (three : d*r*c=(1+r+r*t)*(1+r+r*t))
    (root : d*b=(1+t)*(1+r+r*t)) : a*c=b*b := by
  apply cancel_scale (mul_pos (mul_pos dp dp) rp)
  have h : (d*a)*(d*r*c)=r*((d*b)*(d*b)) := by
    rw [two, three, root]
    grind
  grind

theorem largest_term {B C D W U K : R}
    (bn : 0 ≤ B) (cn : 0 ≤ C) (wn : 0 ≤ W)
    (wd : 1 ≤ W*D) (eq : U*K=W*W*B*C*D) : W*B*C ≤ U*K := by
  have := mul_le_mul_of_nonneg_left wd (mul_nonneg (mul_nonneg wn bn) cn)
  grind

theorem smaller_terms {B C D U W : R} (dp : 0 < D)
    (cb : C ≤ B) (dc : D ≤ C) (unit : B+C+D=U)
    (weight : W*B*C*D=B*C+B*D+C*D) :
    1 ≤ W*D ∧ W*B*D ≤ 2*U ∧ W*C*D ≤ 2*U := by
  have cp : 0 < C := by grind
  have bp : 0 < B := by grind
  have := mul_pos cp dp
  have := mul_pos bp dp
  have := mul_pos bp cp
  have := mul_le_mul_of_nonneg_left dc (show 0 ≤ B by grind)
  have := mul_le_mul_of_nonneg_left cb (show 0 ≤ D by grind)
  have := sq C
  have := sq B
  have := congrArg (fun x => x*B) unit
  have := congrArg (fun x => x*C) unit
  refine ⟨?_,?_,?_⟩
  · by_cases bad : W*D < 1
    · have := mul_lt_mul_of_pos_left bad (mul_pos bp cp)
      grind
    · grind
  · by_cases bad : 2*U < W*B*D
    · have := mul_lt_mul_of_pos_left bad cp
      grind
    · grind
  · by_cases bad : 2*U < W*C*D
    · have := mul_lt_mul_of_pos_left bad bp
      grind
    · grind

theorem sparse_identity {B C D W U K b r t : R} (pos : 0 < U)
    (part : U*b=B) (weight : W*C=1+t) (ratio : r*C=D)
    (defn : U*K=W*W*B*C*D) : K=r*b*((1+t)*(1+t)) := by
  apply cancel_scale pos
  rw [defn, ← weight, ← ratio, ← part]
  grind

theorem dense_identity {B C D W U K b r t : R} (pos : 0 < U)
    (part : U*b=B) (weight : W*D=1+r+r*t) (ratio : r*C=D)
    (defn : U*K=W*W*B*C*D) : r*K=b*((1+r+r*t)*(1+r+r*t)) := by
  apply cancel_scale pos
  have := congrArg (fun x => r*x) defn
  have := congrArg (fun x => W*W*B*D*x) ratio
  rw [← weight]
  have := congrArg (fun x => x*(W*D*(W*D))) part
  grind

theorem sparse_weights {B C D W U : R} (bn : 0 ≤ B) (cn : 0 < C)
    (dn : 0 ≤ D) (order : C ≤ B) (unit : B+C+D=U)
    (cut : 9*D ≤ C) (weight : W*B*C=B+C) :
    W*B*C ≤ U ∧ 9*(W*B*D) ≤ U ∧ 9*(W*C*D) ≤ U := by
  have w : 0 ≤ W := by
    by_cases bad : W < 0
    · have := mul_neg_of_neg_of_pos bad (mul_pos (show 0 < B by grind) cn)
      grind
    · grind
  have := mul_le_mul_of_nonneg_left cut (mul_nonneg w bn)
  have := mul_le_mul_of_nonneg_right order (mul_nonneg w dn)
  grind

theorem quotient_normalizer {B C D U b t r : R}
    (pos : 0 < U) (unit : B+C+D=U) (part : U*b=B)
    (tdef : B*t=C) (rdef : C*r=D) : b*(1+t+r*t)=1 := by
  apply cancel_scale pos
  have := congrArg (fun a => a*r) tdef
  have := congrArg (fun a => a*(1+t+r*t)) part
  grind

theorem quotient_weights {B C D W V r t : R} (bp : 0 < B) (cp : 0 < C)
    (two : W*B*C=B+C) (three : V*B*C*D=B*C+B*D+C*D)
    (tdef : B*t=C) (rdef : C*r=D) :
    W*C=1+t ∧ V*D=1+r+r*t := by
  constructor
  · apply cancel_scale bp
    grind
  · apply cancel_scale (mul_pos bp cp)
    have := congrArg (fun x => x*D) tdef
    have := congrArg (fun x => B*t*x) rdef
    have := congrArg (fun x => B*x) rdef
    grind


/-- The directed labels of the smaller heavy row are disjoint
up to reversal. Sum their total masses at most U. -/
theorem contact_ceiling (is : List I) (m s : I → R) {U b : R}
    (bn : 0 ≤ b) (sn : ∀ i, 0 ≤ s i) (order : ∀ i, m i ≤ b)
    (mass : total is s ≤ U) : total is (fun i => m i*s i) ≤ b*U := by
  have h : total is (fun i => m i*s i) ≤ b*total is s := by
    clear mass
    induction is with
    | nil => simp only [total]; grind
    | cons i js ih =>
      have := mul_le_mul_of_nonneg_right (order i) (sn i)
      simp only [total]
      grind
  have := mul_le_mul_of_nonneg_left mass bn
  grind

theorem contact_relative {b U e X : R} (bp : 0 < b)
    (row : (b*e)*(b*e) ≤ 2*b*X) (degree : X ≤ b*U) : e*e ≤ 2*U := by
  have := mul_le_mul_of_nonneg_left degree (show 0 ≤ b by grind)
  by_cases bad : 2*U < e*e
  · have := mul_lt_mul_of_pos_left bad (mul_pos bp bp)
    grind
  · grind

theorem matching_ceiling (is : List I) (x y : I → R) {b U : R}
    (bn : 0 ≤ b) (xn : ∀ i, 0 ≤ x i) (yn : ∀ i, 0 ≤ y i)
    (left : ∀ i, x i ≤ b) (right : ∀ i, y i ≤ b)
    (mass : total is (fun i => x i+y i) ≤ U) :
    2*total is (fun i => x i*y i) ≤ b*U := by
  have h : 2*total is (fun i => x i*y i) ≤ b*total is (fun i => x i+y i) := by
    clear mass
    induction is with
    | nil => simp only [total]; grind
    | cons i js ih =>
      have := mul_le_mul_of_nonneg_right (left i) (yn i)
      have := mul_le_mul_of_nonneg_left (right i) (xn i)
      simp only [total]
      grind
  have := mul_le_mul_of_nonneg_left mass bn
  grind

theorem matched_loss {b U r P e : R} (bp : 0 < b) (rn : 0 ≤ r)
    (charge : (b*e)*(b*e) ≤ 2*(b*r)*P) (cap : 2*P ≤ b*U) :
    e*e ≤ r*U := by
  have := mul_le_mul_of_nonneg_left cap (mul_nonneg (show 0 ≤ b by grind) rn)
  by_cases bad : r*U < e*e
  · have := mul_lt_mul_of_pos_left bad (mul_pos bp bp)
    grind
  · grind

theorem smaller_contact {b l U L e δ : R}
    (lp : 0 < l) (low : l ≤ b) (nu : 0 ≤ U) (ul : U ≤ L)
    (wide : b*(e*e) ≤ 2*U*U) (narrow : e*e ≤ 2*U)
    (dn : 0 ≤ δ) (test : 2*L*L ≤ l*(δ*δ) ∨ 2*L ≤ δ*δ) : e ≤ δ := by
  rcases test with h | h
  · exact relative_loss lp low nu ul wide h dn
  · exact compare_square dn (by grind)

theorem smaller_mutual {b l U L e r w δ : R}
    (lp : 0 < l) (low : l ≤ b) (nu : 0 ≤ U) (ul : U ≤ L)
    (rn : 0 ≤ r) (top : r ≤ w)
    (wide : 2*b*(e*e) ≤ r*(U*U)) (narrow : e*e ≤ r*U)
    (dn : 0 ≤ δ) (test : w*(L*L) ≤ 2*l*(δ*δ) ∨ w*L ≤ δ*δ) : e ≤ δ := by
  rcases test with h | h
  · exact minor_root (by grind) lp low rn top nu ul dn wide h
  · have := mono rn nu top ul
    exact compare_square dn (by grind)

theorem loop_floor {s S x p t X : R}
    (nx : 0 ≤ x) (pos : 0 < S) (cap : s ≤ S)
    (loop : p*p=s*x) (nt : 0 ≤ t) (low : t ≤ p)
    (candidate : S*X=t*t) : X ≤ x := by
  have := mono nt nt low low
  have := mul_le_mul_of_nonneg_right cap nx
  by_cases bad : x < X
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem heavy_component {a α B b r w U L q t : R}
    (bp : 0 ≤ b) (rn : 0 ≤ r) (bh : b ≤ B) (rw : r ≤ w)
    (low : α ≤ a) (pos : 0 < α) (lim : U ≤ L) (ln : 0 ≤ L)
    (entry : a-b*r-U ≤ a*q) (qn : 0 ≤ q)
    (test : α*t ≤ α-B*w-L ∨ t=0) : t ≤ q := by
  have := mono bp rn bh rw
  by_cases bad : q < t
  · have := mul_lt_mul_of_pos_left bad pos
    by_cases h : q ≤ 1
    · have := mul_le_mul_of_nonneg_right low (show 0 ≤ 1-q by grind)
      grind
    · have := mul_lt_mul_of_pos_left (show 1 < t by grind) pos
      have := mul_nonneg bp rn
      -- L is nonnegative in every test.
      grind
  · grind

theorem combined_floor {a b α l x y z X Y Q U L n : R}
    (an : 0 ≤ α) (bn : 0 ≤ l) (ln : L ≤ 1) (al : α ≤ a) (bl : l ≤ b)
    (limit : U ≤ L) (xn : 0 ≤ X) (yn : 0 ≤ Y) (zn : 0 ≤ Q)
    (xl : X ≤ x) (yl : Y ≤ y) (zl : Q ≤ z) :
    α*X+l*Y+(1-L)*Q+n-2 ≤ a*x+b*y+(1-U)*z+n-2 := by
  have := mono an xn al xl
  have := mono bn yn bl yl
  have := mono (show 0 ≤ 1-L by grind) zn (show 1-L ≤ 1-U by grind) zl
  grind

/-- One complete update, from a loop cap and the padded square-root
tests through the remaining row cost and the new error bound. -/
theorem rectangle_step {n m k N H F G a b β D E t u old hi h P S T M C Z
    gap W p R₀ I₀ J V next : R}
    (casesN : 0 < m)
    (split : n ≤ H+(a*F+b*G)+t*E) (budget : D+(a*F+b*G) ≤ n)
    (an : 0 ≤ a) (bn : 0 ≤ b) (fa : 0 ≤ F) (fg : 0 ≤ G)
    (la : a ≤ β) (lb : b ≤ β) (bp : 0 < β)
    (tu : t ≤ u) (tn : 0 ≤ t) (en : 0 ≤ E) (prior : E ≤ old)
    (hn : 0 ≤ H) (cost : H*H ≤ m*(S*M+2*T*Z))
    (mn : 0 ≤ M) (zn : 0 ≤ Z) (cap : M ≤ C)
    (tp : 0 < T) (upper : H ≤ hi)
    (hdef : h ≤ D-u*old ∨ h=0) (pdef : P ≤ n-hi-u*old ∨ P=0)
    (nh : 0 ≤ h) (major : S-T ≤ gap) (gn : 0 ≤ gap)
    (wdef : m*T*W ≤ h*h-m*gap*C ∨ W=0) (pdiv : β*p=P)
    (rows : R₀+M+2*Z+F+G ≤ N) (rn : 0 ≤ R₀)
    (vn : 0 ≤ V) (coef : 0 ≤ I₀) (bound : V ≤ I₀*(k-H)+J)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (I₀*(k-h)+J)*(N-W-p) ≤ next*next) :
    h ≤ H ∧ P ≤ a*F+b*G ∧ R₀ ≤ N-W-p ∧ E ≤ next ∧ D ≤ hi+u*next := by
  have fpos : 0 ≤ a*F+b*G := by
    have := mul_nonneg an fa
    have := mul_nonneg bn fg
    grind
  obtain ⟨_,hl,pl⟩ := envelope (J := 0) (E := E) (t := t) (by grind) budget
    fpos hn tu tn (by grind) (show E+0 ≤ old by grind) upper hdef pdef
  have spent := horizontal_charge nh hl casesN cost mn zn cap major gn tp wdef
  have rem := remaining rows spent (unweighted fa fg la lb pl bp pdiv)
  have upd := pooled_update hl coef vn bound rn rem charge nn root
  have := mono tn en tu upd
  exact ⟨hl,pl,rem,upd,by grind⟩

/-- The contact triangle is forced by symmetry. Residual light
mass r includes both orientations of every light nonloop. -/
theorem contact_triangle {c d U L r w s v : R}
    (residual : 0 ≤ r) (upper : U ≤ L) (light : U=c+d+r)
    (off : 0 ≤ w) (unit : s+2*v+2*c+2*d+w=1) :
    c+d ≤ L ∧ s+2*(c+d) ≤ 1-2*v := by grind

theorem tangent_zero {x s h k : R} (sn : 0 ≤ s) (xn : 0 ≤ x)
    (cost : s*x=h*h) : 2*k*h-k*k*s ≤ x := by
  by_cases pos : 0 < s
  · have := sq (h-k*s)
    by_cases bad : x < 2*k*h-k*k*s
    · have := mul_lt_mul_of_pos_left bad pos
      grind
    · grind
  · have hs : s=0 := by grind
    rw [hs] at cost
    have := compare_square (x := h) (y := (0:R)) (by grind) (by grind)
    have := compare_square (x := -h) (y := (0:R)) (by grind) (by grind)
    have hh : h=0 := by grind
    rw [hs,hh]
    grind

/-- For h=1-(mutual+c)/a take α≤a and V at least the mutual mass.
For h=1-r-c/b the same statement uses h₀=1-w and V=0. -/
theorem contact_minorant {h h₀ a α V v c L k S t : R}
    (ap : 0 < α) (lower : α ≤ a) (_kn : 0 ≤ k) (tn : 0 ≤ t)
    (eq : α*t=k) (loss : a*(h₀-h) ≤ v+c)
    (nn : 0 ≤ v+c) (upper : v ≤ V)
    (choice : k=0 ∨ α*(h₀-k*S)=V+L) :
    k*k*S+t*(L-c) ≤ k*h := by
  have rel : α*(h₀-h) ≤ V+c := by
    by_cases neg : h₀-h < 0
    · have := mul_lt_mul_of_pos_left neg ap
      grind
    · have := mul_le_mul_of_nonneg_right lower (show 0 ≤ h₀-h by grind)
      grind
  rcases choice with z|z
  · have tz : t=0 := by
      by_cases p : 0 < t
      · have := mul_pos ap p
        grind
      · grind
    rw [z,tz]
    grind
  · have := mul_le_mul_of_nonneg_left rel tn
    have := congrArg (fun x => t*x) z
    have := congrArg (fun x => x*(h₀-h)) eq
    have := congrArg (fun x => x*(h₀-k*S)) eq
    grind

theorem loop_recovery {s S h x k t c d L p X : R}
    (sn : 0 ≤ s) (xn : 0 ≤ x) (cost : s*x=h*h)
    (label : s+2*(c+d) ≤ S) (minor : k*k*S+t*(L-c) ≤ k*h)
    (slope : p=t-k*k) (base : X=k*k*(S+2*L)) :
    X+2*(p*(L-c)+k*k*d) ≤ x := by
  have := tangent_zero (k := k) sn xn cost
  have := mul_le_mul_of_nonneg_left label (sq k)
  rw [slope,base]
  grind

/-- The three vertex tests suffice even if one or both slopes vanish. -/
theorem triangle_rebate {L c d p q i j g : R}
    (cn : 0 ≤ c) (dn : 0 ≤ d) (total : c+d ≤ L)
    (zero : g ≤ p+q) (first : g ≤ q+j) (second : g ≤ p+i) :
    L*g ≤ p*(L-c)+i*d+q*(L-d)+j*c := by
  have := mul_le_mul_of_nonneg_right zero (show 0 ≤ L-c-d by grind)
  have := mul_le_mul_of_nonneg_right first cn
  have := mul_le_mul_of_nonneg_right second dn
  grind

theorem joint_loops {L c d p q k j g X Y x y : R}
    (cn : 0 ≤ c) (dn : 0 ≤ d) (total : c+d ≤ L)
    (pn : 0 ≤ p) (qn : 0 ≤ q)
    (zero : g ≤ p+q) (first : g ≤ q+j*j) (second : g ≤ p+k*k)
    (left : X+2*(p*(L-c)+k*k*d) ≤ x)
    (right : Y+2*(q*(L-d)+j*j*c) ≤ y) :
    X ≤ x ∧ Y ≤ y ∧ X+Y+2*L*g ≤ x+y := by
  have := triangle_rebate cn dn total zero first second
  have := mul_nonneg pn (show 0 ≤ L-c by grind)
  have := mul_nonneg qn (show 0 ≤ L-d by grind)
  have := mul_nonneg (sq k) dn
  have := mul_nonneg (sq j) cn
  grind

theorem weighted_rebate {a b α l m x y X Y g : R}
    (mn : 0 ≤ m) (ma : m ≤ α) (mb : m ≤ l)
    (an : α ≤ a) (bn : l ≤ b) (xn : 0 ≤ X) (yn : 0 ≤ Y)
    (xl : X ≤ x) (yl : Y ≤ y) (gain : X+Y+g ≤ x+y) :
    α*X+l*Y+m*g ≤ a*x+b*y := by
  have := mul_le_mul_of_nonneg_left gain mn
  have := mul_nonneg (show 0 ≤ α-m by grind) (show 0 ≤ x-X by grind)
  have := mul_nonneg (show 0 ≤ l-m by grind) (show 0 ≤ y-Y by grind)
  have := mul_le_mul_of_nonneg_right an (show 0 ≤ x by grind)
  have := mul_le_mul_of_nonneg_right bn (show 0 ≤ y by grind)
  grind

theorem circle_surplus {x X c C d D : R} (cost : x ≤ X)
    (den : D ≤ d) (positive : 0 < D) (top : D ≤ 40) (nc : 0 ≤ c)
    (low : c*d=40*x) (actual : C*D=40*X) : c+X-x ≤ C := by
  have := mul_le_mul_of_nonneg_left den nc
  have := mul_le_mul_of_nonneg_left top (show 0 ≤ X-x by grind)
  by_cases bad : C < c+X-x
  · have := mul_lt_mul_of_pos_right bad positive
    grind
  · grind

theorem circle_rebate {x y X Y c d C D M g : R}
    (l : c+x-X ≤ C) (r : d+y-Y ≤ D) (gain : X+Y+g ≤ x+y)
    (budget : C+D+M ≤ 2) : M ≤ 2-c-d-g := by grind

theorem mutual_direct {a b r z s l v β T q : R}
    (an : 0 ≤ a) (sn : 0 ≤ s) (zn : 0 ≤ z)
    (ln : 0 ≤ l) (vn : 0 ≤ v) (lo : l ≤ b) (bot : v ≤ r)
    (hi : a ≤ β) (top : s ≤ T) (bp : 0 < β) (tp : 0 < T)
    (edge : a*s*z=b*(r*r)) (test : β*T*q=l*(v*v)) : q ≤ z := by
  have := mono ln (sq v) lo (mono vn vn bot bot)
  have := mul_le_mul_of_nonneg_right (mono an sn hi top) zn
  by_cases bad : z < q
  · have := mul_lt_mul_of_pos_left bad (mul_pos bp tp)
    grind
  · grind

theorem shared_labels {s t M C Z z T r : R}
    (sn : 0 ≤ s) (tn : 0 ≤ t) (cn : 0 ≤ C)
    (sum : s+2*t ≤ 1) (top : t ≤ T) (cap : M ≤ C) (label : Z+z ≤ 2)
    (rn : 0 ≤ r) (pos : 2-z-C ≤ r) :
    s*M+2*t*Z ≤ C+2*T*r := by
  have := mul_le_mul_of_nonneg_left cap sn
  have := mul_le_mul_of_nonneg_left (show Z ≤ C+r by grind) tn
  have := mul_le_mul_of_nonneg_right sum cn
  have := mul_le_mul_of_nonneg_right top rn
  grind

theorem joint_horizontal {s t M C Z z S T r H n hi : R}
    (sn : 0 ≤ s) (tn : 0 ≤ t) (cn : 0 ≤ C)
    (mn : 0 ≤ M) (zn : 0 ≤ Z) (nn : 0 ≤ n)
    (sum : s+2*t ≤ 1) (top : t ≤ T) (loops : s ≤ S)
    (cap : M ≤ C) (label : Z+z ≤ 2) (rn : 0 ≤ r) (pos : 2-z-C ≤ r)
    (cost : H*H ≤ n*(s*M+2*t*Z)) (hn : 0 ≤ hi)
    (test : n*(C+2*T*r) ≤ hi*hi ∨ n*(S*C+2*T*(2-z)) ≤ hi*hi) :
    H ≤ hi ∧ H*H ≤ n*(S*M+2*T*Z) := by
  have := mul_le_mul_of_nonneg_right loops mn
  have := mul_le_mul_of_nonneg_right top zn
  have wide := mul_le_mul_of_nonneg_left (show s*M+2*t*Z ≤ S*M+2*T*Z by grind) nn
  refine ⟨compare_square hn ?_,by grind⟩
  have := mul_le_mul_of_nonneg_left (shared_labels sn tn cn sum top cap label rn pos) nn
  have := mono sn mn loops cap
  have := mono tn zn top (show Z ≤ 2-z by grind)
  have := mul_le_mul_of_nonneg_left (show s*M+2*t*Z ≤ S*C+2*T*(2-z) by grind) nn
  grind

theorem next_product {X Y V x : R} (small : V ≤ 8000)
    (order : x ≤ X) (pair : 10000 < X+x+V) (rest : 10000 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1000 < X ∧ 2000 < Y ∧ 3992000 < X*Y := by
  by_cases bad : X*Y ≤ 3992000
  · have := mul_pos (show 0 < X-1996 by grind) (show 0 < Y-2000 by grind)
    grind
  · grind

theorem root_limit {t U : R} (root : t*t=U) (cap : 100*U ≤ 1) :
    10*t ≤ 1 := by
  exact compare_square (by grind) (by grind)

theorem all_pairs {a b u v U V : R} (top : u+v ≤ a+b)
    (first : a+b+U=1) (other : u+v+V=1)
    (exclude : 100*U ≤ 1 → False) : 1 < 100*V := by
  by_cases bad : 100*V ≤ 1
  · exact False.elim (exclude (by grind))
  · grind

/-- Interval split used in the rational traversal. -/
theorem split_interval {l h x k : R} (lo : l ≤ x) (hi : x ≤ h) (mid : 2*k=l+h) :
    (l ≤ x ∧ x ≤ k) ∨ (k ≤ x ∧ x ≤ h) := by
  have _hk : l ≤ k ∧ k ≤ h := by grind
  grind

/-- A certificate tree can have different split axes at each node.
The leaf predicate must already include all outward error bounds. -/
inductive Cover (reject : R → R → R → R → Prop) : R → R → R → R → Prop where
  | leaf {l h v w} : reject l h v w → Cover reject l h v w
  | first {l h v w k} : 2*k=l+h → Cover reject l k v w → Cover reject k h v w →
      Cover reject l h v w
  | second {l h v w k} : 2*k=v+w → Cover reject l h v k → Cover reject l h k w →
      Cover reject l h v w

theorem cover_sound {reject : R → R → R → R → Prop} {b r l h v w : R}
    (cert : Cover reject l h v w)
    (leaf : ∀ a d p q, reject a d p q → a ≤ b → b ≤ d → p ≤ r → r ≤ q → False)
    (lo : l ≤ b) (hi : b ≤ h) (bot : v ≤ r) (top : r ≤ w) : False := by
  induction cert with
  | leaf bad => exact leaf _ _ _ _ bad lo hi bot top
  | first eq _ _ left right =>
    rcases split_interval lo hi eq with t|t
    · exact left t.1 t.2 bot top
    · exact right t.1 t.2 bot top
  | second eq _ _ left right =>
    rcases split_interval bot top eq with t|t
    · exact left lo hi t.1 t.2
    · exact right lo hi t.1 t.2

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- K is the two-class coefficient. With c=(B+C)/U one has
K Kλ=(K+λc)^2. These identities allow rational thresholds. -/
theorem weighted_identity {K W d c v t Y : R}
    (square : K=W*W*d) (third : v=W+t) (frac : W*t*d=c)
    (weighted : Y=v*v*d) : K*Y=(K+c)*(K+c) := by
  rw [square,weighted,third,←frac]
  grind

theorem middle_switch {K Y c : R} (lo : 1 ≤ 9*K) (hi : 2*K ≤ 1)
    (cn : 0 ≤ c) (top : c ≤ 1) (prod : 100*K*Y=(10*K+3*c)*(10*K+3*c)) :
    900*Y ≤ 1369 := by
  have := mono (show 0 ≤ 10*K+3*c by grind) (show 0 ≤ 10*K+3*c by grind)
    (show 10*K+3*c ≤ 10*K+3 by grind) (show 10*K+3*c ≤ 10*K+3 by grind)
  have := mul_nonneg (show 0 ≤ 9*K-1 by grind) (show 0 ≤ 81-100*K by grind)
  by_cases bad : 1369 < 900*Y
  · have := mul_lt_mul_of_pos_left bad (show 0 < K by grind)
    grind
  · grind

theorem full_switch {K Y c : R} (lo : 1 ≤ 2*K) (hi : K ≤ 2)
    (cn : 0 ≤ c) (top : c ≤ 1) (prod : K*Y=(K+c)*(K+c)) :
    2*Y ≤ 9 := by
  have := mono (show 0 ≤ K+c by grind) (show 0 ≤ K+c by grind)
    (show K+c ≤ K+1 by grind) (show K+c ≤ K+1 by grind)
  have := mul_nonneg (show 0 ≤ 2*K-1 by grind) (show 0 ≤ 2-K by grind)
  by_cases bad : 9 < 2*Y
  · have := mul_lt_mul_of_pos_left bad (show 0 < K by grind)
    grind
  · grind

theorem three_modes {K Y Z c r : R} (ratio : r ≤ K) (hi : K ≤ 2)
    (cn : 0 ≤ c) (top : c ≤ 1) (prod : 100*K*Y=(10*K+3*c)*(10*K+3*c))
    (full : K*Z=(K+c)*(K+c)) :
    (9*K ≤ 1 ∧ 9*r ≤ 1) ∨ (1 ≤ 9*K ∧ 900*Y ≤ 1369) ∨ 2*Z ≤ 9 := by
  by_cases small : 9*K ≤ 1
  · left; grind
  right
  by_cases mid : 2*K ≤ 1
  · exact Or.inl ⟨by grind,middle_switch (by grind) mid cn top prod⟩
  · exact Or.inr (full_switch (by grind) hi cn top full)

theorem middle_main {K c T : R} (lo : 1 ≤ 9*K) (cn : 0 ≤ c) (top : c ≤ 1)
    (eq : 10*K*T=10*K*c+3*c*c) : 10*T ≤ 37 := by
  have := mono cn cn top top
  have := mul_le_mul_of_nonneg_left top (show 0 ≤ K by grind)
  by_cases bad : 37 < 10*T
  · have := mul_lt_mul_of_pos_left bad (show 0 < K by grind)
    grind
  · grind

theorem middle_secondary {B C D X Y U : R} (bn : 0 ≤ B) (_cn : 0 ≤ C)
    (dn : 0 ≤ D) (_cl : C ≤ B) (dl : D ≤ C) (unit : B+C+D=U)
    (bc : C*X=B*D) (pc : 0 < C) (eq : 10*Y=10*D+10*X+3*B) :
    10*Y ≤ 13*U := by
  have := mul_le_mul_of_nonneg_left dl bn
  by_cases bad : B < X
  · have := mul_lt_mul_of_pos_left bad pc
    grind
  · grind

theorem middle_squares {x y z : R} (a : 0 ≤ x) (b : 0 ≤ y) (c : 0 ≤ z)
    (top : 10*x ≤ 37) (left : 10*y ≤ 13) (right : 10*z ≤ 13) :
    100*(x*x+y*y+z*z) ≤ 1707 := by
  have := mono (show 0 ≤ 10*x by grind) (show 0 ≤ 10*x by grind) top top
  have := mono (show 0 ≤ 10*y by grind) (show 0 ≤ 10*y by grind) left left
  have := mono (show 0 ≤ 10*z by grind) (show 0 ≤ 10*z by grind) right right
  grind

theorem middle_constant {K T U H V : R} (coeff : 900*K ≤ 1369)
    (terms : 100*T ≤ 1707) (tn : 0 ≤ T) (small : 100*U ≤ 1)
    (hn : H ≤ 3) (cost : 16*V ≤ 10*K*(3-H)+25*U*T+12*U) :
    1000*V ≤ 951*(3-H)+275 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 3-H by grind)
  have := mul_le_mul_of_nonneg_right small tn
  grind

theorem middle_start {V R₀ E H : R} (hn : 0 ≤ H)
    (bound : 1000*V ≤ 951*(3-H)+275) (rn : 0 ≤ R₀) (cap : R₀ ≤ 10)
    (charge : E*E ≤ V*R₀) : E ≤ 12 := by
  have := mul_le_mul_of_nonneg_right bound rn
  have := mul_nonneg hn rn
  exact compare_square (by grind) (by grind)

theorem middle_horizontal {x y z a b c H : R}
    (x2 : x*x ≤ a) (y2 : y*y ≤ b) (z2 : z*z ≤ c)
    (weight : 10*H=10*x+10*y+3*z) : 100*H*H ≤ 209*(a+b+c) := by
  have := sq (10*x-10*y)
  have := sq (3*x-10*z)
  have := sq (3*y-10*z)
  have := congrArg (fun t => t*t) weight
  grind

theorem fractional_rows {a b c h k l H V W Y p q r T : R}
    (first : 1 ≤ h+a+p) (second : 1 ≤ k+b+q) (third : 1 ≤ l+c+r)
    (contact : 0 ≤ c) (hh : 10*H=10*h+10*k+3*l)
    (sum : V=a+b+c) (err : 10*W=10*p+10*q+3*r)
    (extra : W ≤ Y) (budget : T=H+V+Y) : 23 ≤ 10*T := by grind

/-- Each of the two endpoints pays for the same horizontal
edge inside its row. The square of its cost occurs in both
denominators. -/
theorem shared_denominator {x y v z d e : R} (cost : v=z*z)
    (one : 8*d ≤ 8-x-v) (two : 8*e ≤ 8-y-v)
    (xn : 0 ≤ x) (yn : 0 ≤ y) : 8*d ≤ 8-z*z ∧ 8*e ≤ 8-z*z := by grind

theorem reduced_norm {p q d e z : R} (unit : p+q=1)
    (left : 8*d ≤ 8-z*z) (right : 8*e ≤ 8-z*z) :
    16*(p*p*d+q*q*e+2*p*q) ≤ 16-z*z := by
  have := mul_le_mul_of_nonneg_left left (sq p)
  have := mul_le_mul_of_nonneg_left right (sq q)
  have := congrArg (fun u => u*u) unit
  have := congrArg (fun u => z*z*(u*u)) unit
  have := sq (z*(p-q))
  grind

theorem three_cauchy {a b c x y z h : R} (hn : 0 ≤ h)
    (sum : h ≤ a*x+b*y+c*z) :
    h*h ≤ (a*a+b*b+c*c)*(x*x+y*y+z*z) := by
  have := mono hn hn sum sum
  have := sq (a*y-b*x)
  have := sq (b*z-c*y)
  have := sq (a*z-c*x)
  grind

theorem class_circle {a b c x y z h p q d e v W : R}
    (hn : 0 ≤ h) (sum : h ≤ a*x+b*y+c*z) (unit : p+q=1)
    (left : 8*d ≤ 8-v*v) (right : 8*e ≤ 8-v*v)
    (ax : a*a=p*p*d) (byy : b*b=q*q*e) (cz : c*c=2*p*q)
    (energy : x*x+y*y+z*z ≤ W) : 16*h*h ≤ (16-v*v)*W := by
  have bound := three_cauchy hn sum
  have := reduced_norm unit left right
  have nr : 0 ≤ a*a+b*b+c*c := by
    have := sq a
    have := sq b
    have := sq c
    grind
  have wt : 0 ≤ W := by
    have := sq x
    have := sq y
    have := sq z
    grind
  have := mul_le_mul_of_nonneg_left energy nr
  have := mul_le_mul_of_nonneg_right (show 16*(a*a+b*b+c*c) ≤ 16-v*v by grind) wt
  grind

theorem combine_two {h k c d x y : R} (cn : 0 ≤ c) (dn : 0 ≤ d)
    (xn : 0 ≤ x) (yn : 0 ≤ y) (one : h*h ≤ c*x) (two : k*k ≤ d*y) :
    (h+k)*(h+k) ≤ (c+d)*(x+y) := by
  have prod := mono (sq h) (sq k) one two
  have diff := sq (c*y-d*x)
  have := compare_square (x := 2*h*k) (y := c*y+d*x)
    (by have := mul_nonneg cn yn; have := mul_nonneg dn xn; grind) (by grind)
  grind

theorem horizontal_rebate {h k x y v w Z : R}
    (xn : 0 ≤ x) (yn : 0 ≤ y) (vn : v*v ≤ 16) (wn : w*w ≤ 16)
    (one : 16*h*h ≤ (16-v*v)*x) (two : 16*k*k ≤ (16-w*w)*y)
    (total : Z=v+w) :
    32*((h+k)*(h+k)) ≤ (64-Z*Z)*(x+y) := by
  have bound := combine_two (h := 4*h) (k := 4*k) (c := 16-v*v) (d := 16-w*w)
    (by grind) (by grind) xn yn (by grind) (by grind)
  have := sq (v-w)
  have := mul_le_mul_of_nonneg_right
    (show 2*((16-v*v)+(16-w*w)) ≤ 64-Z*Z by rw [total]; grind)
    (show 0 ≤ x+y by grind)
  grind

theorem cubic_slope {x y a t : R} (xn : 0 ≤ x) (order : x ≤ y) (top : y ≤ 2)
    (an : 0 ≤ a) (tn : 0 ≤ t) (slope : a ≤ 26*t) :
    (64-x*x)*(a+2*t*x) ≤ (64-y*y)*(a+2*t*y) := by
  have yn : 0 ≤ y := by grind
  have := mono xn xn (show x ≤ 2 by grind) (show x ≤ 2 by grind)
  have := mono xn yn (show x ≤ 2 by grind) top
  have := mono yn yn top top
  have := mul_le_mul_of_nonneg_left (show x+y ≤ 4 by grind) an
  have := mul_le_mul_of_nonneg_left (show x*x+x*y+y*y ≤ 12 by grind) tn
  have := mul_nonneg (show 0 ≤ y-x by grind)
    (show 0 ≤ 128*t-a*(x+y)-2*t*(x*x+x*y+y*y) by grind)
  grind

theorem horizontal_endpoint {Z H a t q hi : R}
    (zn : 0 ≤ Z) (upper : Z+q ≤ 2) (qn : 0 ≤ q)
    (an : 0 ≤ a) (tn : 0 ≤ t) (slope : a ≤ 26*t)
    (cost : 32*(H*H) ≤ (64-Z*Z)*(a+2*t*Z)) (hn : 0 ≤ hi)
    (test : (64-(2-q)*(2-q))*(a+2*t*(2-q)) ≤ 32*(hi*hi)) : H ≤ hi := by
  have := cubic_slope zn (show Z ≤ 2-q by grind) (by grind) an tn slope
  exact compare_square hn (by grind)

theorem step_room {c d u v S T r s L z : R}
    (small : u ≤ L) (light : c+d+2*v ≤ u) (low : r ≤ v) (top : v ≤ s)
    (unit : S+2*(z+v)+2*c+2*d ≤ 1) (step : T=z+v) :
    c+d ≤ L-2*r ∧ S+2*(c+d) ≤ 1-2*z-2*r ∧ T ≤ z+s := by grind

/-- Improved slope for the surplus of an individual loop.
Here x is the lower cost and X is the true cost. -/
theorem circle_slope {x X c C d D z : R} (xn : 0 ≤ x) (cost : x ≤ X)
    (den : 2*x*(X-x) ≤ 8*(d-D)) (positive : 0 < D) (top : d ≤ 1)
    (bound : x*x+z*z ≤ 8*(1-D)) (nc : 0 ≤ c)
    (low : c*d=x) (actual : C*D=X) :
    (X-x)*(8+3*x*x+z*z) ≤ 8*(C-c) := by
  have dx : 0 ≤ X-x := by grind
  have dd := mul_nonneg xn dx
  have := mul_le_mul_of_nonneg_left top nc
  have := mul_le_mul_of_nonneg_left den xn
  have := mul_le_mul_of_nonneg_right (show x ≤ c by grind) (show 0 ≤ d-D by grind)
  have := mul_le_mul_of_nonneg_left bound dx
  have cc : X-x ≤ C-c := by
    have := mul_nonneg nc (show 0 ≤ d-D by grind)
    by_cases bad : C-c < X-x
    · have := mul_lt_mul_of_pos_right bad positive
      have := mul_le_mul_of_nonneg_left (show D ≤ 1 by grind) dx
      grind
    · grind
  have := mul_le_mul_of_nonneg_right cc (show 0 ≤ 1-D by grind)
  grind

theorem slope_inputs {x X z Z f F d D : R} (xn : 0 ≤ x) (cost : x ≤ X)
    (zn : 0 ≤ z) (step : z ≤ Z) (fnn : 0 ≤ f) (energy : f ≤ F)
    (lo : 8*d=8-x*x-z*z-f) (hi : 8*D=8-X*X-Z*Z-F) :
    2*x*(X-x) ≤ 8*(d-D) ∧ x*x+z*z ≤ 8*(1-D) := by
  have := sq (X-x)
  have := mono zn zn step step
  have := mono xn xn cost cost
  grind

theorem surplus_sum {x y X Y c d C D z M g r : R}
    (lx : X ≤ x) (ly : Y ≤ y) (rn : 0 ≤ r) (rx : r ≤ X) (ry : r ≤ Y)
    (left : (x-X)*(8+3*X*X+z*z) ≤ 8*(C-c))
    (right : (y-Y)*(8+3*Y*Y+z*z) ≤ 8*(D-d))
    (gain : X+Y+g ≤ x+y) (budget : C+D+M ≤ 2) :
    8*M ≤ 8*(2-c-d)-g*(8+3*r*r+z*z) := by
  have := mul_le_mul_of_nonneg_right (mono rn rn rx rx) (show 0 ≤ x-X by grind)
  have := mul_le_mul_of_nonneg_right (mono rn rn ry ry) (show 0 ≤ y-Y by grind)
  have := sq r
  have := sq z
  have := mul_le_mul_of_nonneg_right gain (show 0 ≤ 8+3*r*r+z*z by grind)
  grind

theorem four_costs (a b c d : R) :
    (a+b+c+d)*(a+b+c+d) ≤ 4*(a*a+b*b+c*c+d*d) := by
  have := sq (a-b)
  have := sq (a-c)
  have := sq (a-d)
  have := sq (b-c)
  have := sq (b-d)
  have := sq (c-d)
  grind

theorem strip_endpoints {b l h : R} (x : 4 < 3125*b) (y : 1250*b < 621)
    (lower : 3125*l=4) (upper : 1250*h=621) : l ≤ b ∧ b ≤ h := by grind

theorem pair_exclusion {a b U V u v l h K Y Z c r : R}
    (order : u+v ≤ a+b) (top : b ≤ a) (light : U ≤ 5*b)
    (total : a+b+U=1) (other : u+v+V=1) (old : 4 < 625*U)
    (lower : 3125*l=4) (upper : 1250*h=621)
    (ratio : r ≤ K) (hi : K ≤ 2)
    (cn : 0 ≤ c) (mass : c ≤ 1) (prod : 100*K*Y=(10*K+3*c)*(10*K+3*c))
    (full : K*Z=(K+c)*(K+c))
    (two : 100*U ≤ 1 → l ≤ b → b ≤ h → 9*K ≤ 1 → 9*r ≤ 1 → False)
    (mid : 100*U ≤ 1 → l ≤ b → b ≤ h → 1 ≤ 9*K → 900*Y ≤ 1369 → False)
    (three : 100*U ≤ 1 → l ≤ b → b ≤ h → 2*Z ≤ 9 → False) :
    1 < 100*V := by
  apply all_pairs order total other
  intro small
  obtain ⟨x,y,_⟩ := second_strip old top total light
  obtain ⟨lb,bh⟩ := strip_endpoints x y lower upper
  rcases three_modes ratio hi cn mass prod full with z|z|z
  · exact two small lb bh z.1 z.2
  · exact mid small lb bh z.1 z.2
  · exact three small lb bh z

theorem coefficient_identity {B C D U W T L V K Y c : R}
    (up : 0 < U) (sum : W*B*C=B+C) (ratio : U*c=B+C)
    (third : T*D=L) (weight : V=W+T)
    (first : U*K=W*W*B*C*D) (second : U*Y=V*V*B*C*D) :
    K*Y=(K+L*c)*(K+L*c) := by
  have h : W*T*(B*C*D)=U*(L*c) := by
    have := congrArg (fun a => a*L) sum
    have := congrArg (fun a => a*L) ratio
    have := congrArg (fun a => W*B*C*a) third
    grind
  have key := weighted_identity (K := U*K) (Y := U*Y) (d := B*C*D)
    (by grind) weight h (by grind)
  apply cancel_scale (mul_pos up up)
  grind

theorem main_term_identity {B C D U W T L V K X c : R}
    (up : 0 < U) (sum : W*B*C=B+C) (ratio : U*c=B+C)
    (third : T*D=L) (weight : V=W+T)
    (first : U*K=W*W*B*C*D) (term : U*X=V*B*C) :
    K*X=K*c+L*(c*c) := by
  apply cancel_scale (mul_pos up up)
  have h : U*c=W*B*C := by grind
  have eq : (U*K)*(U*X)=(U*K)*(U*c)+L*((U*c)*(U*c)) := by
    rw [first,term,h,weight,←third]
    grind
  grind

theorem fractional_contact {f s a r ε L : R}
    (cn : 0 ≤ a) (_rn : 0 ≤ r) (nn : 0 ≤ L) (top : L ≤ 1)
    (contact : f ≤ a+r) (cap : L*r ≤ ε) (weight : s=L*f) :
    s ≤ a+ε := by
  have := mul_le_mul_of_nonneg_left contact nn
  have := mul_le_mul_of_nonneg_right top cn
  grind

/- The preceding estimates include the three-mode specialization of #8486.
The following four modes use a distinct discrepancy coefficient. -/
theorem contact_low {f s P : R} (sp : 0 < s) (fn : 0 ≤ f) (cost : f*f ≤ s*P) :
    18*f ≤ 100*P+(s-f) := by
  have := sq (10*f-s)
  have := mul_nonneg (show 0 ≤ s by grind) fn
  by_cases bad : 100*P+(s-f) < 18*f
  · have := mul_lt_mul_of_pos_left bad sp
    grind
  · grind

theorem contact_high {f s P : R} (sp : 0 < s) (cost : f*f ≤ s*P) :
    80*f ≤ 200*P+11*(s-f) := by
  have := sq (400*f-91*s)
  have := sq s
  by_cases bad : 200*P+11*(s-f) < 80*f
  · have := mul_lt_mul_of_pos_left bad sp
    grind
  · grind

theorem weighted_arrivals {L B C D x y z H : R}
    (ln : 0 ≤ L) (b : B+x ≤ 1) (c : C+y ≤ 1) (d : D+z ≤ 1)
    (eq : H=x+y+L*z) : B+C+L*D ≤ 2+L-H := by
  have := mul_le_mul_of_nonneg_left d ln
  grind

theorem two_prices {K W Y B C D L H : R}
    (bc : 0 ≤ B+C) (dn : 0 ≤ D) (kn : 0 ≤ K)
    (main : W ≤ L*K) (other : Y ≤ K) (total : B+C+L*D ≤ 2+L-H) :
    W*D+Y*(B+C) ≤ K*(2+L-H) := by
  have := mul_le_mul_of_nonneg_right main dn
  have := mul_le_mul_of_nonneg_right other bc
  have := mul_le_mul_of_nonneg_left total kn
  grind

theorem low_other {k c y : R} (lo : 1 ≤ 20*k) (hi : 20*k ≤ 3)
    (cn : 0 ≤ c) (top : c ≤ 1) (eq : 2500*k*y=(50*k+9*c)*(50*k+9*c)) :
    500*y ≤ 529 := by
  have := mono (show 0 ≤ 50*k+9*c by grind) (show 0 ≤ 50*k+9*c by grind)
    (show 50*k+9*c ≤ 50*k+9 by grind) (show 50*k+9*c ≤ 50*k+9 by grind)
  have := mul_nonneg (show 0 ≤ 20*k-1 by grind) (show 0 ≤ 81-125*k by grind)
  by_cases bad : 529 < 500*y
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem low_main {k c y : R} (lo : 1 ≤ 20*k) (hi : 20*k ≤ 3)
    (cn : 0 ≤ c) (top : c ≤ 1) (eq : 10000*k*y=(100*k+c)*(100*k+c)) :
    25000*y ≤ 4761 := by
  have := mono (show 0 ≤ 100*k+c by grind) (show 0 ≤ 100*k+c by grind)
    (show 100*k+c ≤ 100*k+1 by grind) (show 100*k+c ≤ 100*k+1 by grind)
  have := mul_nonneg (show 0 ≤ 20*k-1 by grind) (show 0 ≤ 3-20*k by grind)
  have := mul_nonneg (show 0 ≤ 20*k by grind) (show 0 ≤ 3-20*k by grind)
  have := mul_nonneg (show 0 ≤ 20*k-1 by grind) (show 0 ≤ (1:R) by grind)
  by_cases bad : 4761 < 25000*y
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem high_other {k c y : R} (lo : 3 ≤ 20*k) (hi : 2*k ≤ 1)
    (cn : 0 ≤ c) (top : c ≤ 1) (eq : 25*k*y=(5*k+2*c)*(5*k+2*c)) :
    60*y ≤ 121 := by
  have := mono (show 0 ≤ 5*k+2*c by grind) (show 0 ≤ 5*k+2*c by grind)
    (show 5*k+2*c ≤ 5*k+2 by grind) (show 5*k+2*c ≤ 5*k+2 by grind)
  have := mul_nonneg (show 0 ≤ 20*k-3 by grind) (show 0 ≤ 16-15*k by grind)
  by_cases bad : 121 < 60*y
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem high_main {k c y : R} (lo : 3 ≤ 20*k) (hi : 2*k ≤ 1)
    (cn : 0 ≤ c) (top : c ≤ 1) (eq : 40000*k*y=(200*k+11*c)*(200*k+11*c)) :
    150*y ≤ 121 := by
  have := mono (show 0 ≤ 200*k+11*c by grind) (show 0 ≤ 200*k+11*c by grind)
    (show 200*k+11*c ≤ 200*k+11 by grind) (show 200*k+11*c ≤ 200*k+11 by grind)
  have := mul_nonneg (show 0 ≤ k by grind) (show 0 ≤ 1-2*k by grind)
  by_cases bad : 121 < 150*y
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem low_BC {k c T : R} (lo : 1 ≤ 20*k) (cn : 0 ≤ c) (top : c ≤ 1)
    (eq : 100*k*T=100*k*c+c*c) : 5*T ≤ 6 := by
  have := mono cn cn top top
  have := mul_le_mul_of_nonneg_left top (show 0 ≤ k by grind)
  by_cases bad : 6 < 5*T
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem high_BC {k c T : R} (lo : 3 ≤ 20*k) (cn : 0 ≤ c) (top : c ≤ 1)
    (eq : 200*k*T=200*k*c+11*c*c) : 30*T ≤ 41 := by
  have := mono cn cn top top
  have := mul_le_mul_of_nonneg_left top (show 0 ≤ k by grind)
  by_cases bad : 41 < 30*T
  · have := mul_lt_mul_of_pos_left bad (show 0 < k by grind)
    grind
  · grind

theorem other_BD {r k L c b T : R} (low : r ≤ k) (rn : 0 ≤ r)
    (ln : 0 ≤ L) (top : c ≤ 1) (bn : b ≤ 1) (eq : T=r*c+L*b) : T ≤ k+L := by
  have := mul_le_mul_of_nonneg_left top rn
  have := mul_le_mul_of_nonneg_left bn ln
  grind

theorem row_reserve {y z Y Q e b U N : R} (ly : Y ≤ y) (lz : Q ≤ z)
    (pos : 0 < b) (nn : 0 ≤ N) (rn : 0 ≤ 2-y-z)
    (row : b*e*e ≤ (2-y-z)*U) (bound : U ≤ b*N) : e*e ≤ (2-Y-Q)*N := by
  have := mono rn (show 0 ≤ b*N from mul_nonneg (show 0 ≤ b by grind) nn)
    (show 2-y-z ≤ 2-Y-Q by grind) (show b*N ≤ b*N by grind)
  have := mul_le_mul_of_nonneg_left bound rn
  by_cases bad : (2-Y-Q)*N < e*e
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem step_reserve {δ i z Q s T P W : R}
    (nn : 0 ≤ i) (lo : i ≤ δ) (zn : 0 ≤ 2-z) (sn : 0 ≤ s) (pn : 0 ≤ P)
    (low : Q ≤ z) (up : s ≤ T) (matching : 4*P ≤ W)
    (cs : δ*δ ≤ (2-z)*s*P) : 4*i*i ≤ (2-Q)*T*W := by
  have := mono nn nn lo lo
  have h := mono zn sn (show 2-z ≤ 2-Q by grind) up
  have := mono (mul_nonneg zn sn) (show 0 ≤ 4*P by grind) h matching
  grind

theorem sparse144 {K T U H V : R} (coeff : 20*K ≤ 1)
    (mass : 625*U ≤ 9) (nu : 0 ≤ U) (term : 200*T ≤ 101)
    (hh : H ≤ 2) (budget : 8*V ≤ 5*K*(5-2*H)+25*U*T+4*U) :
    1000*V ≤ 63*(2-H)+62 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 5-2*H by grind)
  have := mul_le_mul_of_nonneg_left term nu
  grind

theorem low144 {K T U h V : R} (coeff : 500*K ≤ 529)
    (mass : 625*U ≤ 9) (nu : 0 ≤ U) (term : 5000*T ≤ 8289)
    (hn : 0 ≤ h) (budget : 16*V ≤ 10*K*h+25*U*T+12*U) :
    1000*V ≤ 662*h+49 := by
  have := mul_le_mul_of_nonneg_right coeff hn
  have := mul_le_mul_of_nonneg_left term nu
  grind

theorem high144 {K T U h V : R} (coeff : 60*K ≤ 121)
    (mass : 625*U ≤ 9) (nu : 0 ≤ U) (term : 900*T ≤ 3139)
    (hn : 0 ≤ h) (budget : 16*V ≤ 10*K*h+25*U*T+12*U) :
    1000*V ≤ 1261*h+91 := by
  have := mul_le_mul_of_nonneg_right coeff hn
  have := mul_le_mul_of_nonneg_left term nu
  grind

theorem full144 {K T U h V : R} (coeff : 2*K ≤ 9)
    (mass : 625*U ≤ 9) (nu : 0 ≤ U) (term : 4*T ≤ 113)
    (hn : 0 ≤ h) (budget : 16*V ≤ 10*K*h+25*U*T+12*U) :
    1000*V ≤ 2813*h+647 := by
  have := mul_le_mul_of_nonneg_right coeff hn
  have := mul_le_mul_of_nonneg_left term nu
  grind

theorem start144 {V E R₀ : R} (cap : 1000*V ≤ 9086)
    (cost : R₀ ≤ 10) (vn : 0 ≤ V) (charge : E*E ≤ V*R₀) : E ≤ 12 := by
  have := mul_le_mul_of_nonneg_left cost vn
  exact compare_square (by grind) (by grind)

theorem four_modes {K r : R} (ratio : r ≤ K) (hi : K ≤ 2) :
    (20*K ≤ 1 ∧ 20*r ≤ 1) ∨ (1 ≤ 20*K ∧ 20*K ≤ 3 ∧ 20*r ≤ 3) ∨
    (3 ≤ 20*K ∧ 2*K ≤ 1 ∧ 2*r ≤ 1) ∨ (1 ≤ 2*K ∧ K ≤ 2) := by grind

theorem strip144 {a b U : R} (top : b ≤ a) (sum : a+b+U=1)
    (light : U ≤ 5*b) (prior : 1 < 100*U) :
    1 < 500*b ∧ 200*b < 99 := by grind

theorem pair144 {a b U u v V K r : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 1 < 100*U)
    (ratio : r ≤ K) (hi : K ≤ 2)
    (reject : 625*U ≤ 9 → 1 < 500*b → 200*b < 99 →
      ((20*K ≤ 1 ∧ 20*r ≤ 1) ∨ (1 ≤ 20*K ∧ 20*K ≤ 3 ∧ 20*r ≤ 3) ∨
       (3 ≤ 20*K ∧ 2*K ≤ 1 ∧ 2*r ≤ 1) ∨ (1 ≤ 2*K ∧ K ≤ 2)) → False) :
    9 < 625*V := by
  obtain ⟨x,y⟩ := strip144 top sum light prior
  by_cases bad : 625*V ≤ 9
  · exact False.elim (reject (by grind) x y (four_modes ratio hi))
  · grind

theorem face_ten {X Y V x : R} (small : V ≤ 10000)
    (order : x ≤ X) (pair : 14400 < X+x+V) (rest : 14400 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    2200 < X ∧ 4400 < Y ∧ 19272000 < X*Y := by
  by_cases bad : X*Y ≤ 19272000
  · have := mul_pos (show 0 < X-4380 by grind) (show 0 < Y-4400 by grind)
    grind
  · grind

theorem face_twelve {X Y V x : R} (small : V ≤ 12000)
    (order : x ≤ X) (pair : 14400 < X+x+V) (rest : 14400 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1200 < X ∧ 2400 < Y ∧ 5745600 < X*Y := by
  by_cases bad : X*Y ≤ 5745600
  · have := mul_pos (show 0 < X-2394 by grind) (show 0 < Y-2400 by grind)
    grind
  · grind

/-- Box coordinates in the independent traversals. -/
inductive Axis where
  | secondMass | ratio | outside | step
  deriving DecidableEq

structure Region (R : Type) where
  lo : Axis → R
  hi : Axis → R

def Contains (B : Region R) (x : Axis → R) : Prop :=
  ∀ j, B.lo j ≤ x j ∧ x j ≤ B.hi j

def lowerPart (B : Region R) (i : Axis) (t : R) : Region R :=
  ⟨B.lo,fun j => if j=i then t else B.hi j⟩

def upperPart (B : Region R) (i : Axis) (t : R) : Region R :=
  ⟨fun j => if j=i then t else B.lo j,B.hi⟩

/-- Any common pivot works. This covers odd integer widths and rounded
binary midpoints, including partitions chosen by different heuristics. -/
theorem split_axis {B : Region R} {x : Axis → R}
    (mem : Contains B x) (i : Axis) (t : R) :
    Contains (lowerPart B i t) x ∨ Contains (upperPart B i t) x := by
  by_cases h : x i ≤ t
  · left
    intro j
    by_cases eq : j=i
    · subst j
      exact ⟨(mem i).1,by simpa [lowerPart] using h⟩
    · simpa [lowerPart,eq] using mem j
  · right
    intro j
    by_cases eq : j=i
    · subst j
      exact ⟨by simp [upperPart]; grind,(mem i).2⟩
    · simpa [upperPart,eq] using mem j

inductive Tree (bad : Region R → Prop) : Region R → Prop where
  | close {B} : bad B → Tree bad B
  | cut {B i t} : Tree bad (lowerPart B i t) →
      Tree bad (upperPart B i t) → Tree bad B

theorem tree_sound {bad : Region R → Prop} {B : Region R} {x : Axis → R}
    (leaf : ∀ A, bad A → Contains A x → False)
    (tree : Tree bad B) (mem : Contains B x) : False := by
  induction tree with
  | close h => exact leaf _ h mem
  | @cut A i t _ _ left right =>
    rcases split_axis mem i t with m|m
    · exact left m
    · exact right m

theorem low_squares144 {x y z : R} (xn : 0 ≤ x) (yn : 0 ≤ y) (zn : 0 ≤ z)
    (a : 5*x ≤ 6) (b : 100*y ≤ 33) (c : 100*z ≤ 33) :
    5000*(x*x+y*y+z*z) ≤ 8289 := by
  have := mono (show 0 ≤ 5*x by grind) (show 0 ≤ 5*x by grind) a a
  have := mono (show 0 ≤ 100*y by grind) (show 0 ≤ 100*y by grind) b b
  have := mono (show 0 ≤ 100*z by grind) (show 0 ≤ 100*z by grind) c c
  grind

theorem high_squares144 {x y z : R} (xn : 0 ≤ x) (yn : 0 ≤ y) (zn : 0 ≤ z)
    (a : 30*x ≤ 41) (b : 10*y ≤ 9) (c : 10*z ≤ 9) :
    900*(x*x+y*y+z*z) ≤ 3139 := by
  have := mono (show 0 ≤ 30*x by grind) (show 0 ≤ 30*x by grind) a a
  have := mono (show 0 ≤ 10*y by grind) (show 0 ≤ 10*y by grind) b b
  have := mono (show 0 ≤ 10*z by grind) (show 0 ≤ 10*z by grind) c c
  grind


/- The first sections retain the earlier specializations. The
following lemmas address the seven cases at 22500 millionths. -/

theorem largest_head {u M N c q E : R} (order : N ≤ M)
    (others : M+N ≤ u) (nn : 0 ≤ N) (entry : q ≤ c)
    (bound : E ≤ M*(u-M)+N*(M-q)+M*q) :
    2*E ≤ u*u+c*c := by
  have := mul_le_mul_of_nonneg_left entry (show 0 ≤ M-N by grind)
  by_cases h : c ≤ M
  · have := mul_le_mul_of_nonneg_right others (show 0 ≤ M-c by grind)
    have := sq (2*M-u-c)
    grind
  · have := mul_nonneg nn (show 0 ≤ c-M by grind)
    have := sq (2*M-u-c)
    have := sq (u-c)
    grind

theorem reserve_contact {b U e L T : R} (cn : 0 ≤ L) (charge : b*e*e ≤ L*T)
    (packing : 2*T ≤ U*U+(b*e)*(b*e)) :
    b*(2-b*L)*(e*e) ≤ L*(U*U) := by
  have := mul_le_mul_of_nonneg_left packing cn
  grind

theorem reserve_box {b l h R₀ W U L e : R}
    (ln : 0 ≤ l) (rn : 0 ≤ R₀) (un : 0 ≤ U) (lo : l ≤ b) (hi : b ≤ h)
    (cap : U ≤ L) (rw : R₀ ≤ W) (ok : h*W ≤ 2)
    (cost : b*(2-b*R₀)*(e*e) ≤ R₀*(U*U)) :
    l*(2-h*W)*(e*e) ≤ W*(L*L) := by
  have := mono (show 0 ≤ b by grind) rn hi rw
  have h₁ := mono ln (show 0 ≤ 2-h*W by grind) lo (show 2-h*W ≤ 2-b*R₀ by grind)
  have := mul_le_mul_of_nonneg_right h₁ (sq e)
  have := mono rn (sq U) rw (mono un un cap cap)
  grind

/-- Minimize a linear cost on 0 ≤ d ≤ F, 0 ≤ c ≤ L-d.
The four corners include the cut at the reserve F. -/
theorem clipped_triangle {c d F L x y z m : R}
    (cn : 0 ≤ c) (dn : 0 ≤ d) (cap : d ≤ F) (both : c+d ≤ L)
    (a : m ≤ z) (b : m ≤ z+x*L) (u : m ≤ z+y*F)
    (v : m ≤ z+x*(L-F)+y*F) : m ≤ z+x*c+y*d := by
  by_cases hx : 0 ≤ x
  · have := mul_nonneg hx cn
    by_cases hy : 0 ≤ y
    · have := mul_nonneg hy dn
      grind
    · have := mul_le_mul_of_nonneg_left cap (show 0 ≤ -y by grind)
      grind
  · have := mul_le_mul_of_nonneg_left both (show 0 ≤ -x by grind)
    by_cases hy : x ≤ y
    · have := mul_nonneg (show 0 ≤ y-x by grind) dn
      grind
    · have := mul_le_mul_of_nonneg_left cap (show 0 ≤ x-y by grind)
      grind

theorem clipped_gain {c d F L p q k j Δ : R}
    (cn : 0 ≤ c) (dn : 0 ≤ d) (cap : d ≤ F) (both : c+d ≤ L)
    (a : Δ ≤ p*L+q*F) (b : Δ ≤ j*L+q*F) (u : Δ ≤ p*L+k*F)
    (v : Δ ≤ p*F+j*(L-F)+k*F) :
    Δ ≤ p*(L-c)+k*d+q*(F-d)+j*c := by
  have := clipped_triangle (x := j-p) (y := k-q) cn dn cap both a
    (by grind) (by grind) (by grind)
  grind

theorem extra_row_charge {a b A B F G P g : R}
    (fn : 0 ≤ F) (gn : 0 ≤ G) (la : a ≤ A) (lb : b ≤ B)
    (need : P ≤ a*F+b*G) (small : g ≤ G) (order : B ≤ A) :
    P+(A-B)*g ≤ A*(F+G) := by
  have := mul_le_mul_of_nonneg_right la fn
  have := mul_le_mul_of_nonneg_right lb gn
  have := mul_le_mul_of_nonneg_left small (show 0 ≤ A-B by grind)
  grind

theorem dense_discrepancy {f s P : R} (sp : 0 < s) (cost : f*f ≤ s*P) :
    3*f ≤ 4*P+(s-f) := by
  have := sq (2*f-s)
  by_cases bad : 4*P+(s-f) < 3*f
  · have := mul_lt_mul_of_pos_left bad sp
    grind
  · grind

theorem steep_price {s f P : R} (cs : (s-f)*(s-f) ≤ 2*s*P) (sn : 0 ≤ s) (pn : 0 ≤ P) (fn : 0 ≤ f) :
    9*s ≤ 10*f+50*P := by
  have := sq (s-5*(s-f))
  by_cases bad : 10*f+50*P < 9*s
  · have := mul_le_mul_of_nonneg_left (show 10*f+50*P ≤ 9*s by grind) sn
    by_cases pos : 0 < s
    · have := mul_lt_mul_of_pos_left bad pos
      grind
    · grind
  · grind

theorem weighted_label {a x y Z A B X Y : R}
    (xn : 0 ≤ x) (yn : 0 ≤ y) (bound : x ≤ a)
    (price : Z ≤ X+Y) (pos : 0 ≤ X+Y)
    (total : y ≤ B) (cap : a*B ≤ A) :
    x*Z ≤ a*(X+Y) ∧ x*y ≤ A := by
  have := mul_le_mul_of_nonneg_left price xn
  have := mul_le_mul_of_nonneg_right bound pos
  have := mono xn yn bound total
  grind

theorem direct_discount {H h n d t E A k u : R}
    (kn : 0 ≤ k) (top : k ≤ 1) (nonneg : 0 ≤ t*E)
    (direct : A+k*(t*E) ≤ n-H) (need : d ≤ H+t*E)
    (lo : h ≤ H) (gap : u=d-h ∨ u=0) :
    A ≤ n-h-k*u := by
  have := mul_le_mul_of_nonneg_left need kn
  have := mul_le_mul_of_nonneg_right top (show 0 ≤ H-h by grind)
  have := mul_nonneg kn nonneg
  rcases gap with eq|eq <;> rw [eq] <;> grind

theorem direct_BC {k c eta ρ : R} (unit : c ≤ 1)
    (nn : 0 ≤ ρ*eta) (test : ρ*eta ≤ (1-ρ)*k) :
    ρ*(k+eta*c) ≤ k := by
  have := mul_le_mul_of_nonneg_left unit nn
  grind

theorem direct_BD {r L ρ x y : R} (xn : 0 ≤ x) (yn : 0 ≤ y)
    (bound : ρ*r ≤ (1-ρ)*L) (cap : ρ ≤ 1) :
    ρ*(x+L*y+r*y) ≤ x+L*y := by
  have := mul_le_mul_of_nonneg_right bound yn
  have := mul_le_mul_of_nonneg_right cap xn
  grind

theorem density_cap {r l d k : R}
    (rn : 0 ≤ r) (ln : 0 ≤ l) (rh : r ≤ 1) (lh : l ≤ 1)
    (eq : d=1+l+r*l) (id : d*k=r*(1+l)*(1+l)) : 3*k ≤ 4 := by
  have := mul_le_mul_of_nonneg_right lh ln
  have := mul_le_mul_of_nonneg_left rh
    (show 0 ≤ 3+2*l+3*l*l by have := sq l; grind)
  have := mul_nonneg rn ln
  by_cases bad : 4 < 3*k
  · have := mul_lt_mul_of_pos_left bad (show 0 < d by grind)
    grind
  · grind

theorem two_product {a b c d : R} :
    2*(a*c+b*d) ≤ a*a+b*b+c*c+d*d := by
  have := sq (a-c)
  have := sq (b-d)
  grind

theorem matching_factor {a b c d w : R}
    (one : a+b=1) (two : c+d=1) (lo : w ≤ 2*a*b+2*c*d) :
    2*(a*c+b*d) ≤ 2-w := by
  have := two_product (a := a) (b := b) (c := c) (d := d)
  have := congrArg (fun x => x*x) one
  have := congrArg (fun x => x*x) two
  grind

theorem split_half {p q : R} (unit : p+q=1) : 4*p*q ≤ 1 := by
  have := sq (p-q)
  have := congrArg (fun x => x*x) unit
  grind

theorem large_split {p q t : R} (unit : p+q=1)
    (bound : 2*t ≤ 1) (large : 3 ≤ 5*(2*p*q+t)) : 20*p ≤ 19 := by
  by_cases bad : 19 < 20*p
  · have := mul_pos (show 0 < 20*p-19 by grind) (show 0 < 20*p-1 by grind)
    have := congrArg (fun x => x*p) unit
    grind
  · grind

theorem very_large_split {p q t : R} (unit : p+q=1)
    (bound : 2*t ≤ 1) (large : 3 ≤ 4*(2*p*q+t)) : 50*p ≤ 43 := by
  by_cases bad : 43 < 50*p
  · have := mul_pos (show 0 < 50*p-43 by grind) (show 0 < 50*p-7 by grind)
    have := congrArg (fun x => x*p) unit
    grind
  · grind


/-- Pay three halves on the first vector for a nonloop coordinate,
and two thirds on the second. -/
theorem split_price {a b x y h : R} (hn : 0 ≤ h) (dot : h ≤ a*x+b*y) :
    6*h*h ≤ (2*a*a+3*b*b)*(3*x*x+2*y*y) := by
  have := mono hn hn dot dot
  have := sq (2*a*y-3*b*x)
  grind

theorem horizontal_split {A B D m w : R} (low : 5*(A+B) ≤ 3)
    (dn : 2*D ≤ 1) (extra : 0 ≤ w) (_mass : m=2+w) :
    20*(2*m+A+B+w*D) ≤ 40*m+12+10*w := by
  have := mul_le_mul_of_nonneg_left dn extra
  grind

theorem split_circle {x y Z v A B m : R}
    (den : 16*x ≤ 16-A*A) (other : 16*y ≤ 16-B*B)
    (sum : Z=A+B) (mass : m=2+v) :
    32*(x+y+v) ≤ 32*m-Z*Z := by
  have := sq (A-B)
  rw [sum,mass]
  grind

theorem medium_circle {x y Z w A B : R}
    (den : 16*x ≤ 16-A*A) (other : 16*y ≤ 16-B*B)
    (sum : Z=A+B) (bound : 4*w ≤ 3) :
    16*(2*x+2*y+w) ≤ 76-Z*Z := by
  have := sq (A-B)
  rw [sum]
  grind

theorem tilted_row {h H M T S K Z gap W C : R}
    (hn : 0 ≤ h) (lo : h ≤ H) (kp : 0 < K) (tp : 0 < T)
    (cost : 3*H*H ≤ K*(3*S*M+4*T*Z))
    (mn : 0 ≤ M) (cap : M ≤ C) (zn : 0 ≤ Z)
    (gn : 0 ≤ gap) (major : 3*S-2*T ≤ gap)
    (test : 2*K*T*W ≤ 3*h*h-K*gap*C ∨ W=0) : W ≤ M+2*Z := by
  have := mono hn hn lo lo
  have := mul_le_mul_of_nonneg_right major mn
  have := mul_le_mul_of_nonneg_left cap gn
  have := mul_le_mul_of_nonneg_left (show (3*S-2*T)*M ≤ gap*C by grind)
    (show 0 ≤ K by grind)
  by_cases bad : M+2*Z < W
  · have := mul_lt_mul_of_pos_left bad (mul_pos kp tp)
    grind
  · grind

theorem tilted_monotone {x y a t : R} (xn : 0 ≤ x) (order : x ≤ y)
    (top : y ≤ 2) (an : 0 ≤ a) (tn : 0 ≤ t) (slope : a ≤ 17*t) :
    (76-x*x)*(3*a+4*t*x) ≤ (76-y*y)*(3*a+4*t*y) := by
  have yn : 0 ≤ y := by grind
  have := mono xn xn (show x ≤ 2 by grind) (show x ≤ 2 by grind)
  have := mono xn yn (show x ≤ 2 by grind) top
  have := mono yn yn top top
  have := mul_le_mul_of_nonneg_left (show x+y ≤ 4 by grind) an
  have := mul_le_mul_of_nonneg_left (show x*x+x*y+y*y ≤ 12 by grind) tn
  have := mul_nonneg (show 0 ≤ y-x by grind)
    (show 0 ≤ 304*t-3*a*(x+y)-4*t*(x*x+x*y+y*y) by grind)
  grind

theorem weighted_monotone {x y a t m : R} (xn : 0 ≤ x) (order : x ≤ y)
    (top : y ≤ 2) (an : 0 ≤ a) (tn : 0 ≤ t) (slope : a ≤ 26*t)
    (mass : 2 ≤ m) :
    (32*m-x*x)*(a+2*t*x) ≤ (32*m-y*y)*(a+2*t*y) := by
  have := cubic_slope xn order top an tn slope
  have := mul_le_mul_of_nonneg_right order
    (mul_nonneg (show 0 ≤ m-2 by grind) tn)
  grind

theorem reserve_remaining {A B F G g W N M Z R₀ p r : R}
    (cost : R₀+M+2*Z+F+G ≤ N) (used : W ≤ M+2*Z)
    (cap : p+(A-B)*g ≤ A*(F+G)) (pos : 0 < A)
    (test : A*r ≤ p+(A-B)*g) : R₀ ≤ N-W-r := by
  by_cases bad : F+G < r
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

theorem price_spill {a b d A B D L g h s : R}
    (an : 0 ≤ A) (bn : 0 ≤ B) (dn : 0 ≤ D)
    (unit : D ≤ 1) (gn : 0 ≤ g) (sn : 0 ≤ s)
    (one : a ≤ g) (two : b ≤ g) (three : d ≤ g*L+s)
    (arr : A+B+L*D ≤ h) : a*A+b*B+d*D ≤ g*h+s := by
  have := mul_le_mul_of_nonneg_right one an
  have := mul_le_mul_of_nonneg_right two bn
  have := mul_le_mul_of_nonneg_right three dn
  have := mul_le_mul_of_nonneg_left unit sn
  have := mul_le_mul_of_nonneg_left arr gn
  grind

theorem new_strip {a b U : R} (top : b ≤ a) (sum : a+b+U=1)
    (light : U ≤ 5*b) (prior : 9 < 625*U) :
    9 < 3125*b ∧ 625*b < 308 := by grind

theorem pair_two {a b U u v V : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 9 < 625*U)
    (reject : 400*U ≤ 9 → 9 < 3125*b → 625*b < 308 → False) :
    9 < 400*V := by
  obtain ⟨x,y⟩ := new_strip top sum light prior
  by_cases bad : 400*V ≤ 9
  · exact False.elim (reject (by grind) x y)
  · grind

theorem face_eighteen {X Y V x : R} (small : V ≤ 18000)
    (order : x ≤ X) (pair : 22500 < X+x+V) (rest : 22500 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    2250 < X ∧ 4500 < Y ∧ 20155500 < X*Y := by
  by_cases bad : X*Y ≤ 20155500
  · have := mul_pos (show 0 < X-4479 by grind) (show 0 < Y-4500 by grind)
    grind
  · grind

theorem face_twenty {X Y V x : R} (small : V ≤ 20000)
    (order : x ≤ X) (pair : 22500 < X+x+V) (rest : 22500 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1250 < X ∧ 2500 < Y ∧ 6232500 < X*Y := by
  by_cases bad : X*Y ≤ 6232500
  · have := mul_pos (show 0 < X-2493 by grind) (show 0 < Y-2500 by grind)
    grind
  · grind


/-- Bound the quadratic after clearing the positive K₀ denominator.
Linear interpolation of its endpoint values leaves a nonnegative gap. -/
theorem price_chord {x l h v A B : R} (lo : l ≤ x) (hi : x ≤ h)
    (an : 0 ≤ A) (left : A*(l+v)*(l+v) ≤ B*l)
    (right : A*(h+v)*(h+v) ≤ B*h) :
    A*(x+v)*(x+v) ≤ B*x := by
  by_cases same : l = h
  · have eq : x=l := by grind
    rw [eq]
    exact left
  have := mul_le_mul_of_nonneg_left left (show 0 ≤ h-x by grind)
  have := mul_le_mul_of_nonneg_left right (show 0 ≤ x-l by grind)
  have gap := mul_nonneg (mul_nonneg an (show 0 ≤ h-l by grind))
    (mul_nonneg (show 0 ≤ x-l by grind) (show 0 ≤ h-x by grind))
  by_cases bad : B*x < A*(x+v)*(x+v)
  · have := mul_lt_mul_of_pos_left bad (show 0 < h-l by grind)
    grind
  · grind

theorem price_interior {x c v A B K : R} (xp : 0 < x)
    (cn : 0 ≤ c) (unit : c ≤ 1) (vn : 0 ≤ v) (an : 0 ≤ A)
    (bound : A*(x+v)*(x+v) ≤ B*x) (identity : x*K=(x+v*c)*(x+v*c)) :
    A*K ≤ B := by
  have := mul_le_mul_of_nonneg_left unit vn
  have := mul_nonneg vn cn
  have h := mono (show 0 ≤ x+v*c by grind) (show 0 ≤ x+v*c by grind)
    (show x+v*c ≤ x+v by grind) (show x+v*c ≤ x+v by grind)
  have := mul_le_mul_of_nonneg_left h an
  have := congrArg (fun y => A*y) identity
  by_cases bad : B < A*K
  · have := mul_lt_mul_of_pos_left bad xp
    grind
  · grind
/- Exact rational table. The two fractions in the matching columns
are upper bounds for BC and for the two pairs containing D. -/
def priceTest (l h w e bc side I J rho spill : Rat) (split : Bool) : Bool :=
  let U : Rat := 289/10000
  let main := 1+e/l
  let r := min h 1
  let aux := r+w
  let steep := w != 3/4
  let a : Rat := if steep then 5/9 else 5/8
  let b : Rat := if steep then 25/9 else 25/16
  let cost := U*((25/16)*bc*main*main+2*b*side*aux*aux+
    (if split then 0 else 3/4))
  let point := fun k =>
    decide (5*bc*(k+e)*(k+e) ≤ 8*k*(I*w+spill)) &&
    decide (a*side*(k+w)*(k+w) ≤ k*I)
  decide ((w+e)*(w+e) ≤ 4*e) && point l && point h &&
    decide (rho*(l+e) ≤ l) && decide (rho*(r+w) ≤ w) &&
    decide (cost+spill ≤ J) && decide (10*((2+w)*I+J) ≤ 144)

def sparseTest (bc side I J : Rat) (split : Bool) : Bool :=
  let U : Rat := 289/10000
  let k : Rat := 1/20
  let cost := bc*5*k/8+U*(25/8*(bc/2+2*side*k*k)+(if split then 0 else 1/2))
  decide (5*k*side ≤ 4*I) && decide (cost ≤ J)

set_option maxHeartbeats 6000000 in
theorem price_table :
    sparseTest 1 1 (63/1000) (93/1000) false = true ∧
    priceTest (1/20) (9/100) (7/50) (53/10000) 1 1 (402/1000) (93/1000) (60/100) (17/2500) false = true ∧
    priceTest (9/50) (1/2) (43/100) (601/10000) 1 1 (1149/1000) (241/1000) (46/100) 0 false = true ∧
    priceTest (1/2) (4/3) (3/4) (1/4) 1 1 (2036/1000) (401/1000) (42/100) 0 false = true ∧
    sparseTest (7/10) (19/20) (60/1000) (62/1000) true = true ∧
    priceTest (1/20) (9/100) (7/50) (53/10000) (7/10) (19/20) (382/1000) (47/1000) (60/100) 0 true = true ∧
    sparseTest (5/8) (43/50) (54/1000) (51/1000) true = true ∧
    priceTest (9/100) (9/50) (23/100) (151/10000) 1 1 (633/1000) (111/1000) (56/100) 0 false = true ∧
    priceTest (9/100) (9/50) (23/100) (151/10000) (7/10) (19/20) (601/1000) (69/1000) (56/100) 0 true = true ∧
    priceTest (9/50) (1/2) (43/100) (601/10000) (7/10) (19/20) (1092/1000) (189/1000) (46/100) 0 true = true ∧
    priceTest (1/20) (9/100) (7/50) (53/10000) (5/8) (43/50) (345/1000) (42/1000) (60/100) 0 true = true := by decide +kernel

/-- Split the actual contact mass, measured relative to the residual
allowance U-2δ. Both endpoints may be zero. -/
theorem contact_halves {c A B M : R} (lo : A ≤ c) (hi : c ≤ B)
    (_mid : 2*M=A+B) : (A ≤ c ∧ c ≤ M) ∨ (M ≤ c ∧ c ≤ B) := by
  grind

theorem scaled_bracket {a b U l L i j δ c C D : R}
    (un : 0 ≤ U-2*δ) (an : 0 ≤ a) (bn : 0 ≤ b)
    (lo : l ≤ U) (hi : U ≤ L) (dl : i ≤ δ) (dh : δ ≤ j)
    (left : a*(U-2*δ) ≤ 16*c) (right : 16*c ≤ b*(U-2*δ))
    (floor : 16*C ≤ a*(l-2*j) ∨ C=0) (cap : b*(L-2*i) ≤ 16*D) :
    C ≤ c ∧ c ≤ D := by
  have := mul_le_mul_of_nonneg_left (show l-2*j ≤ U-2*δ by grind) an
  have := mul_le_mul_of_nonneg_left (show U-2*δ ≤ L-2*i by grind) bn
  have := mul_nonneg an un
  grind

theorem shared_contact {s S c d v V δ i A : R}
    (budget : s+2*(c+d+v+δ) ≤ 1) (floor : A ≤ c+d)
    (step : V ≤ v) (dl : i ≤ δ) (reserve : 1-2*V-2*i-2*A ≤ S) :
    s ≤ S ∧ s+2*(c+d-A) ≤ S := by grind

theorem packed_labels {c d U L r s δ i : R}
    (mass : c+d+2*r+2*δ ≤ U) (labels : s ≤ c+d+r)
    (cap : c+d ≤ L) (low : i ≤ δ) :
    2*s ≤ U-2*i+L := by grind

theorem packed_charge {b e P g G s t : R}
    (bp : 0 < b) (gn : 0 ≤ g) (sn : 0 ≤ s)
    (budget : b*e*e ≤ g*P) (packing : P ≤ b*s)
    (row : g ≤ G) (bound : s ≤ t) : e*e ≤ G*t := by
  have := mul_le_mul_of_nonneg_left packing gn
  have := mul_le_mul_of_nonneg_left (mono gn sn row bound) (show 0 ≤ b by grind)
  by_cases bad : G*t < e*e
  · have := mul_lt_mul_of_pos_left bad bp
    grind
  · grind

theorem contact_cases {g y z : R} (unit : y+z+g ≤ 2) :
    (g ≤ 1 ∧ g ≤ 2-y-z) ∨ (1 ≤ g ∧ g ≤ 2-y-z) := by grind

/-- Keep the actual excess of contacts over the slice floor. -/
theorem slice_tangent {s S h x k t c d L A : R}
    (sn : 0 ≤ s) (xn : 0 ≤ x) (cost : s*x=h*h)
    (label : s+2*(c+d-A) ≤ S) (minor : k*k*S+t*(L-c) ≤ k*h) :
    k*k*S+2*(t*(L-c)+k*k*(c+d-A)) ≤ x := by
  have := tangent_zero (k := k) sn xn cost
  have := mul_le_mul_of_nonneg_left label (sq k)
  grind

theorem slice_first {S k t L c d A x : R}
    (tn : k*k ≤ t) (cap : c ≤ L) (dn : 0 ≤ d)
    (lower : k*k*S+2*(t*(L-c)+k*k*(c+d-A)) ≤ x) :
    k*k*(S+2*(L-A)) ≤ x := by
  have := mul_nonneg (show 0 ≤ t-k*k by grind) (show 0 ≤ L-c by grind)
  have := mul_nonneg (sq k) dn
  grind

theorem slice_second {S j u F c d A y B : R}
    (un : j*j ≤ u) (cap : d ≤ F) (cn : 0 ≤ c) (floor : A ≤ c+d)
    (free : B=F-A ∨ B=0)
    (lower : j*j*S+2*(u*(F-d)+j*j*(c+d-A)) ≤ y) :
    j*j*(S+2*B) ≤ y := by
  have := slice_first un cap cn (d := c) (A := A) (S := S) (x := y) (by grind)
  have := mul_nonneg (sq j) (show 0 ≤ c+d-A by grind)
  have := mul_nonneg (show 0 ≤ u by have := sq j; grind) (show 0 ≤ F-d by grind)
  rcases free with h|h <;> rw [h] <;> grind

theorem slice_polygon {S k j t u L F A c d x y H B : R}
    (left : k*k*S+2*(t*(L-c)+k*k*(c+d-A)) ≤ x)
    (right : j*j*S+2*(u*(F-d)+j*j*(c+d-A)) ≤ y)
    (poly : H ≤ (t-k*k)*(L-c)+k*k*d+(u-j*j)*(F-d)+j*j*c) :
    k*k*(S+2*(L-A))+j*j*(S+2*B)+2*(H+j*j*(F-B-A)) ≤ x+y := by grind

theorem slice_price {S k j t u L F A c d x y v B : R}
    (left : k*k*S+2*(t*(L-c)+k*k*(c+d-A)) ≤ x)
    (right : j*j*S+2*(u*(F-d)+j*j*(c+d-A)) ≤ y)
    (floor : A ≤ c+d) (top : c+d ≤ L) (cap : d ≤ F) (dn : 0 ≤ d)
    (vn : 0 ≤ v) (vt : v ≤ t) (vu : v ≤ u) :
    k*k*(S+2*(L-A))+j*j*(S+2*B)+2*(v*F-k*k*(L-A)-j*j*B) ≤ x+y := by
  have := mul_nonneg (sq k) (show 0 ≤ c+d-A by grind)
  have := mul_nonneg (sq j) (show 0 ≤ c+d-A by grind)
  have := mul_le_mul_of_nonneg_right vt (show 0 ≤ L-c by grind)
  have := mul_le_mul_of_nonneg_right vu (show 0 ≤ F-d by grind)
  have := mul_le_mul_of_nonneg_left top vn
  grind

theorem light_step_reserve {T P Z M i δ W : R} (tp : 0 < T) (pp : 0 < P)
    (mn : 0 ≤ M) (lo : 0 ≤ i) (low : i ≤ δ)
    (cost : 4*δ*δ ≤ Z*T*P) (test : W*T*P ≤ 8*i*i) :
    W ≤ M+2*Z := by
  have := mono lo lo low low
  by_cases bad : M+2*Z < W
  · have := mul_lt_mul_of_pos_right (show 2*Z < W by grind) (mul_pos tp pp)
    grind
  · grind

theorem tilt_singleton {x y a t w : R} (xn : 0 ≤ x) (order : x ≤ y)
    (top : y ≤ 2) (an : 0 ≤ a) (tn : 0 ≤ t) (slope : a ≤ 17*t) :
    (76+32*w*w-x*x)*(3*a+4*t*x) ≤ (76+32*w*w-y*y)*(3*a+4*t*y) := by
  have := tilted_monotone xn order top an tn slope
  have := mul_le_mul_of_nonneg_left order (mul_nonneg (sq w) tn)
  grind

theorem pair289 {a b U u v V : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 9 < 400*U)
    (reject : 10000*U ≤ 289 → 9 < 2000*b → 800*b < 391 → False) :
    289 < 10000*V := by
  by_cases bad : 10000*V ≤ 289
  · exact False.elim (reject (by grind) (by grind) (by grind))
  · grind

theorem face_twenty_four {X Y V x : R} (small : V ≤ 24000)
    (order : x ≤ X) (pair : 28900 < X+x+V) (rest : 28900 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    2450 < X ∧ 4900 < Y ∧ 23892400 < X*Y := by
  by_cases bad : X*Y ≤ 23892400
  · have := mul_pos (show 0 < X-4876 by grind) (show 0 < Y-4900 by grind)
    grind
  · grind

theorem face_twenty_six {X Y V x : R} (small : V ≤ 26000)
    (order : x ≤ X) (pair : 28900 < X+x+V) (rest : 28900 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1450 < X ∧ 2900 < Y ∧ 8383900 < X*Y := by
  by_cases bad : X*Y ≤ 8383900
  · have := mul_pos (show 0 < X-2891 by grind) (show 0 < Y-2900 by grind)
    grind
  · grind

theorem slice_denominator {U u i j δ b c A p S : R}
    (step : 2*(b+δ) < 1) (labels : 2*(b+δ+c) ≤ 1)
    (positive : A ≤ 0 ∨ (0 < p ∧ 16*A ≤ p*(u-2*j)))
    (slice : p*(U-2*δ) ≤ 16*c) (lower : u ≤ U)
    (width : i < j) (dh : δ ≤ j) (dl : i ≤ δ)
    (bound : 1-2*b-2*i-2*A ≤ S) : 0 < S := by
  rcases positive with h|⟨hp,h⟩
  · grind
  · by_cases eq : δ=j
    · rw [eq] at slice labels
      have := mul_le_mul_of_nonneg_left lower (show 0 ≤ p by grind)
      grind
    · have := mul_lt_mul_of_pos_left (show u-2*j < U-2*δ by grind) hp
      grind

theorem slice_cover {r c l h m : R} (lo : l*r ≤ 16*c)
    (hi : 16*c ≤ h*r) :
    (l*r ≤ 16*c ∧ 16*c ≤ m*r) ∨ (m*r ≤ 16*c ∧ 16*c ≤ h*r) := by grind

theorem contact_extra {a b A B F G g P r : R}
    (fn : 0 ≤ F) (gn : 0 ≤ G) (la : a ≤ A) (lb : b ≤ B)
    (other : b ≤ A) (need : P ≤ a*F+b*G) (small : g ≤ G)
    (test : (B ≤ A ∧ A*r ≤ P+(A-B)*g) ∨ A*r ≤ P) :
    A*r ≤ A*(F+G) := by
  have := mul_le_mul_of_nonneg_right la fn
  have := mul_le_mul_of_nonneg_right other gn
  rcases test with ⟨ord,h⟩|h
  · have := extra_row_charge fn gn la lb need small ord
    grind
  · grind

/-- Composition of the discounted crossing price with the contact
reserve, allowing any of the certified lower bounds W. -/
theorem priced_iteration {n D H a b F G t u E old hi h P A B g r
    N M Z W R₀ arrivals ρ gap V I₀ J next : R}
    (split : n ≤ H+(a*F+b*G)+t*E) (budget : D+(a*F+b*G) ≤ n)
    (an : 0 ≤ a) (bn : 0 ≤ b) (fn : 0 ≤ F) (gn : 0 ≤ G)
    (la : a ≤ A) (lb : b ≤ B) (other : b ≤ A) (ap : 0 < A)
    (tu : t ≤ u) (tn : 0 ≤ t) (en : 0 ≤ E) (prior : E ≤ old)
    (hn : 0 ≤ H) (upper : H ≤ hi)
    (hdef : h ≤ D-u*old ∨ h=0) (pdef : P ≤ n-hi-u*old ∨ P=0)
    (small : g ≤ G) (test : (B ≤ A ∧ A*r ≤ P+(A-B)*g) ∨ A*r ≤ P)
    (rows : R₀+M+2*Z+F+G ≤ N) (used : W ≤ M+2*Z)
    (kn : 0 ≤ ρ) (top : ρ ≤ 1) (cut : gap=D-h ∨ gap=0)
    (direct : arrivals+ρ*(t*E) ≤ n-H)
    (vn : 0 ≤ V) (coef : 0 ≤ I₀) (bound : V ≤ I₀*arrivals+J)
    (rn : 0 ≤ R₀) (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (I₀*(n-h-ρ*gap)+J)*(N-W-r) ≤ next*next) :
    h ≤ H ∧ P ≤ a*F+b*G ∧ R₀ ≤ N-W-r ∧ E ≤ next ∧ D ≤ hi+u*next := by
  have fpos : 0 ≤ a*F+b*G := by
    have := mul_nonneg an fn
    have := mul_nonneg bn gn
    grind
  obtain ⟨_,hl,pl⟩ := envelope (J := 0) (E := E) (t := t) (by grind) budget
    fpos hn tu tn (by grind) (show E+0 ≤ old by grind) upper hdef pdef
  have cap := contact_extra fn gn la lb other pl small test
  have cost : r ≤ F+G := by
    by_cases bad : F+G < r
    · have := mul_lt_mul_of_pos_left bad ap
      grind
    · grind
  have rem : R₀ ≤ N-W-r := by grind
  have q := direct_discount kn top (mul_nonneg tn en) direct (by grind) hl cut
  have := mul_le_mul_of_nonneg_left q coef
  have := mono vn rn (show V ≤ I₀*(n-h-ρ*gap)+J by grind) rem
  have upd : E ≤ next := compare_square nn (by grind)
  have := mono tn en tu upd
  exact ⟨hl,pl,rem,upd,by grind⟩

/- The coefficient of the fixed cost uses the sum of the two
squares. Above K=1 interpolate the share bound from 1 to 3/4. -/
def jointPrice (l h w e bc side I J rho spill : Rat) (split : Bool) : Bool :=
  let U : Rat := 81/2500
  let main := 1+e/l
  let r := min h 1
  let aux := r+w
  let steep := w != 7/10
  let a : Rat := if steep then 5/9 else 5/8
  let b : Rat := if steep then 25/9 else 25/16
  let cost := U*((25/16)*bc*main*main+b*side*aux*aux+
    (if split then 0 else 3/4))
  let point := fun k c =>
    decide (5*bc*(k+e*c)*(k+e*c) ≤ 8*k*(I*w+spill)) &&
    decide (a*side*(k+w*c)*(k+w*c) ≤ k*I)
  decide ((w+e)*(w+e) ≤ 4*e) && point l 1 && point r 1 &&
    (decide (h ≤ 1) || (decide (h = 4/3) && point h (3/4))) &&
    decide (rho*(l+e) ≤ l) && decide (rho*(r+w) ≤ w) &&
    decide (cost+spill ≤ J) && decide (10*((2+w)*I+J) ≤ 144)

def sparse324 (bc side I J : Rat) (split : Bool) : Bool :=
  let U : Rat := 81/2500
  let k : Rat := 1/20
  let cost := bc*5*k/8+U*(25/8*(bc/2+2*side*k*k)+(if split then 0 else 1/2))
  decide (5*k*side ≤ 4*I) && decide (cost ≤ J)

set_option maxHeartbeats 10000000 in
theorem table324 :
    sparse324 1 1 (63/1000) (99/1000) false = true ∧
    jointPrice (1/20) (9/100) (7/50) (53/10000) 1 1 (402/1000) (98/1000) (60/100) (17/2500) false = true ∧
    jointPrice (9/50) (1/2) (43/100) (601/10000) 1 1 (1149/1000) (193/1000) (46/100) 0 false = true ∧
    jointPrice (1/2) (4/3) (7/10) (1023/5000) 1 1 (1807/1000) (272/1000) (41/100) 0 false = true ∧
    sparse324 (7/10) (19/20) (60/1000) (59/1000) true = true ∧
    jointPrice (1/20) (9/100) (7/50) (53/10000) (7/10) (19/20) (382/1000) (48/1000) (60/100) 0 true = true ∧
    sparse324 (5/8) (43/50) (54/1000) (52/1000) true = true ∧
    jointPrice (9/100) (9/50) (23/100) (151/10000) 1 1 (633/1000) (109/1000) (56/100) 0 false = true ∧
    jointPrice (9/100) (9/50) (23/100) (151/10000) (7/10) (19/20) (601/1000) (63/1000) (56/100) 0 true = true ∧
    jointPrice (9/50) (1/2) (43/100) (601/10000) (7/10) (19/20) (1092/1000) (138/1000) (46/100) 0 true = true ∧
    jointPrice (1/20) (9/100) (7/50) (53/10000) (5/8) (43/50) (345/1000) (43/1000) (60/100) 0 true = true ∧
    jointPrice (9/100) (9/50) (23/100) (151/10000) (5/8) (43/50) (544/1000) (57/1000) (56/100) 0 true = true ∧
    jointPrice (1/2) (4/3) (7/10) (1023/5000) (7/10) (19/20) (1716/1000) (210/1000) (41/100) 0 true = true := by decide +kernel

theorem paired_small {x y t K w c : R} (xn : 0 ≤ x)
    (yn : 0 ≤ y) (_tn : 0 ≤ t) (wn : 0 ≤ w) (cap : c ≤ 1)
    (ratio : y=t*x) (mass : (1+t)*x=K+w*c) :
    x*x+y*y ≤ (K+w)*(K+w) := by
  have := mul_le_mul_of_nonneg_left cap wn
  have := mul_nonneg xn yn
  have p : x+y ≤ K+w := by grind
  have := mono (show 0 ≤ x+y by grind) (show 0 ≤ x+y by grind) p p
  grind

theorem shape_square {t : R} (tn : 0 ≤ t) (cap : t ≤ 1) :
    (1+t)*(1+t)*(1+t*t) ≤ (1+2*t)*(1+2*t) := by
  have t2 := mono tn tn cap cap
  have t3 := mono (sq t) tn t2 cap
  have := mul_le_mul_of_nonneg_left t3 tn
  have := mul_le_mul_of_nonneg_left t2 tn
  have := mul_nonneg (sq t) (show 0 ≤ 1-t by grind)
  grind

theorem shape_linear {t r w x : R} (tn : 0 ≤ t) (rn : 0 ≤ r) (cap : r ≤ 1)
    (wn : 0 ≤ w) (wc : w ≤ 1)
    (mass : (1+t+r*t)*x=r*(1+t)+w) :
    (1+2*t)*x ≤ (1+t)*(1+w) := by
  have := mul_nonneg rn tn
  have := mul_le_mul_of_nonneg_left wc tn
  have := mul_nonneg (show 0 ≤ 1-r by grind) (show 0 ≤ (1+t)*(1+t)-w*t by have := sq t; grind)
  have := mul_nonneg (mul_nonneg tn wn) (show 0 ≤ 1+t+r*t by grind)
  have := congrArg (fun u => (1+2*t)*u) mass
  by_cases bad : (1+t)*(1+w) < (1+2*t)*x
  · have := mul_lt_mul_of_pos_left bad (show 0 < 1+t+r*t by grind)
    grind
  · grind

theorem paired_large {t x y w : R} (tn : 0 ≤ t) (cap : t ≤ 1) (xn : 0 ≤ x)
    (ratio : y=t*x) (major : (1+2*t)*x ≤ (1+t)*(1+w)) :
    x*x+y*y ≤ (1+w)*(1+w) := by
  have a := mul_nonneg (show 0 ≤ 1+2*t by grind) xn
  have := mul_le_mul_of_nonneg_right (mono a a major major) (show 0 ≤ 1+t*t by have := sq t; grind)
  have := mul_le_mul_of_nonneg_right (shape_square tn cap) (sq (1+w))
  rw [ratio]
  by_cases bad : (1+w)*(1+w) < x*x+t*x*(t*x)
  · have := mul_lt_mul_of_pos_left bad (show 0 < (1+2*t)*(1+2*t) by
      exact mul_pos (by grind) (by grind))
    grind
  · grind

theorem shape_cube {t : R} (tn : 0 ≤ t) (top : t ≤ 1) :
    (1+t)*(1+t)*(1+t) ≤ (1+2*t)*(1+2*t) := by
  have := mul_nonneg (sq t) (show 0 ≤ 1-t by grind)
  grind

theorem product_cap {K c t r d : R} (tn : 0 ≤ t) (top : t ≤ 1)
    (rn : 0 ≤ r) (rc : r ≤ 1) (den : d=1+t+r*t)
    (share : d*c=1+t) (price : d*K=r*(1+t)*(1+t)) : K*c ≤ 1 := by
  have := mul_nonneg rn tn
  have := mul_le_mul_of_nonneg_left (shape_cube tn top) rn
  have := mul_le_mul_of_nonneg_right rc (sq t)
  have := mul_nonneg (show 0 ≤ 1-r by grind) (show 0 ≤ (1+t)*(1+t)-r*t*t by grind)
  have := congrArg (fun z => z*(d*c)) price
  have := congrArg (fun z => r*(1+t)*(1+t)*z) share
  rw [den] at *
  by_cases bad : 1 < K*c
  · have := mul_lt_mul_of_pos_left bad (show 0 < (1+t+r*t)*(1+t+r*t) by
      exact mul_pos (by grind) (by grind))
    grind
  · grind

theorem high_share {K c : R} (lo : 1 ≤ K) (hi : 3*K ≤ 4)
    (cap : K*c ≤ 1) : 4*c ≤ 7-3*K := by
  have := mul_nonneg (show 0 ≤ K-1 by grind) (show 0 ≤ 4-3*K by grind)
  by_cases bad : 7-3*K < 4*c
  · have := mul_lt_mul_of_pos_left bad (show 0 < K by grind)
    grind
  · grind

theorem upper_chord {K v a b : R} (lo : 1 ≤ K) (hi : 3*K ≤ 4)
    (an : 0 ≤ a) (first : a*(1+v)*(1+v) ≤ b)
    (last : a*(16+9*v)*(16+9*v) ≤ 192*b) :
    a*(4*K+v*(7-3*K))*(4*K+v*(7-3*K)) ≤ 16*b*K := by
  have := mul_le_mul_of_nonneg_left first (show 0 ≤ 4-3*K by grind)
  have := mul_le_mul_of_nonneg_left last (show 0 ≤ K-1 by grind)
  have := mul_nonneg (mul_nonneg an (sq (4-3*v))) (mul_nonneg
    (show 0 ≤ 4-3*K by grind) (show 0 ≤ K-1 by grind))
  grind

theorem upper_price {K v a b c z : R} (lo : 1 ≤ K) (hi : 3*K ≤ 4)
    (an : 0 ≤ a) (cn : 0 ≤ c) (vn : 0 ≤ v) (cap : K*c ≤ 1)
    (first : a*(1+v)*(1+v) ≤ b) (last : a*(16+9*v)*(16+9*v) ≤ 192*b)
    (identity : K*z=(K+v*c)*(K+v*c)) : a*z ≤ b := by
  have := mul_le_mul_of_nonneg_left (high_share lo hi cap) vn
  have := mul_nonneg vn cn
  have order : 4*(K+v*c) ≤ 4*K+v*(7-3*K) := by grind
  have n : 0 ≤ 4*(K+v*c) := by grind
  have := mul_le_mul_of_nonneg_left (mono n n order order) an
  have := upper_chord lo hi an first last
  have := congrArg (fun u => 16*a*u) identity
  by_cases bad : b < a*z
  · have := mul_lt_mul_of_pos_left bad (show 0 < K by grind)
    grind
  · grind

/-- A distinguished step of cost z and six other entries. -/
theorem slack_square {h z d : R} (cost : (h-z)*(h-z) ≤ 6*(8*d-z*z)) :
    336*d ≥ 6*h*h+(7*z-h)*(7*z-h) := by grind

theorem slack_row {h z d e : R} (top : h ≤ 2)
    (cost : (h-z)*(h-z) ≤ 6*(8*d-z*z))
    (part : e=0 ∨ 7*e=7*z-2) (en : 0 ≤ e) :
    24*(1-(2-h))+49*e*e ≤ 336*d := by
  have := slack_square cost
  have := sq (2-h)
  have : 49*e*e ≤ (7*z-h)*(7*z-h) := by
    rcases part with empty|eq
    · rw [empty]
      have := sq (7*z-h)
      grind
    · have := mono (show 0 ≤ 7*e by grind) (show 0 ≤ 7*e by grind)
        (show 7*e ≤ 7*z-h by grind) (show 7*e ≤ 7*z-h by grind)
      grind
  grind

/-- Pay the unused row budget once. The excess over 2/7 can
still be charged even if the base term is clipped to zero. -/
theorem slack_clip {h z d e : R} (top : h ≤ 2)
    (cost : (h-z)*(h-z) ≤ 6*(8*d-z*z))
    (part : e=0 ∨ 7*e=7*z-2) (en : 0 ≤ e) :
    49*e*e ≤ 336*d := by
  have := slack_square cost
  have := sq h
  rcases part with empty|eq
  · rw [empty]
    have := sq (7*z-h)
    grind
  · have := mono (show 0 ≤ 7*e by grind) (show 0 ≤ 7*e by grind)
      (show 7*e ≤ 7*z-h by grind) (show 7*e ≤ 7*z-h by grind)
    grind

theorem weighted_slack {h z d e u : R} (top : h ≤ 2)
    (cost : (h-z)*(h-z) ≤ 6*(8*d-z*z))
    (part : e=0 ∨ 7*e=7*z-2) (en : 0 ≤ e)
    (un : 0 ≤ u) (bound : u ≤ 1) :
    24*(u-(2-h))+49*u*e*e ≤ 336*u*d ∧ 49*u*e*e ≤ 336*u*d := by
  have := mul_le_mul_of_nonneg_left (slack_row top cost part en) un
  have := mul_le_mul_of_nonneg_left (slack_clip top cost part en) un
  have := mul_le_mul_of_nonneg_right bound (show 0 ≤ 2-h by grind)
  grind

/-- Summands contain squared coefficient, row slack, weighted step
excess squared and weighted denominator loss respectively. -/
def slackSum (xs : List (R × R × R × R)) (f : R → R → R → R → R) : R :=
  (xs.map fun (u,s,e,d) => f u s e d).sum

theorem slack_sum (xs : List (R × R × R × R))
    (localCost : ∀ x ∈ xs, 24*(x.1-x.2.1)+49*x.2.2.1 ≤ 336*x.2.2.2 ∧
        49*x.2.2.1 ≤ 336*x.2.2.2) :
    let U := slackSum xs (fun u _ _ _ => u)
    let S := slackSum xs (fun _ s _ _ => s)
    let E := slackSum xs (fun _ _ e _ => e)
    let D := slackSum xs (fun _ _ _ d => d)
    24*(U-S)+49*E ≤ 336*D ∧ 49*E ≤ 336*D := by
  induction xs with
  | nil => simp [slackSum] <;> grind
  | cons x xs ih =>
    have := localCost x (by simp)
    have := ih (fun y hy => localCost y (by simp [hy]))
    obtain ⟨u,s,e,d⟩ := x
    simp only [slackSum, List.map_cons, List.sum_cons] at *
    grind

theorem pair_excess {p q z : R} (unit : p+q=1) :
    z*z ≤ 2*(p*p*z*z+q*q*z*z) := by
  have := sq ((p-q)*z)
  rw [show q=1-p by grind] at *
  grind

theorem two_excess {a b x y Z e : R} (xn : 0 ≤ x) (yn : 0 ≤ y)
    (step : Z=a+b) (first : 7*a-2 ≤ 7*x) (second : 7*b-2 ≤ 7*y)
    (part : e=0 ∨ 7*e=7*Z-4) (en : 0 ≤ e) :
    e*e ≤ 2*(x*x+y*y) := by
  have up : e ≤ x+y := by grind
  have := mono en en up up
  have := sq (x-y)
  grind

theorem circle_penalty {m sigma split s S E d e loss : R}
    (main : 24*(m-sigma-s)+49*E ≤ 336*d) (base : 49*E ≤ 336*d)
    (excess : e*e ≤ 4*E) (bound : sigma ≤ split) (slack : s ≤ S)
    (branch : 14*loss ≤ m-split-S ∨ loss=0) :
    192*loss+7*e*e ≤ 192*d := by grind

theorem circle_factor {m sigma split scale d e loss K : R}
    (hs : sigma ≤ split) (sn : 0 ≤ scale)
    (penalty : 192*loss+7*e*e ≤ 192*d)
    (norm : K ≤ m+scale*sigma-d) :
    192*K ≤ 192*(m+scale*split-loss)-7*e*e := by
  have := mul_le_mul_of_nonneg_left hs sn
  grind

/-- Secant estimate for 7/192 (Z−4/7)₊². -/
theorem excess_slope {x y X Y : R} (ord : x ≤ y) (cap : y ≤ 2)
    (xn : 0 ≤ X) (yn : 0 ≤ Y) (_left : X=0 ∨ 7*X=7*x-4)
    (right : Y=0 ∨ 7*Y=7*y-4) (low : 7*x-4 ≤ 7*X) :
    7*(Y*Y-X*X) ≤ 24*(y-x) := by
  have := sq X
  by_cases bad : X ≤ Y
  · have diff : Y-X ≤ y-x := by grind
    have := mono (show 0 ≤ Y-X by grind) (show 0 ≤ Y+X by grind)
      diff (show Y+X ≤ 3 by grind)
    grind
  · have := mono yn yn (show Y ≤ X by grind) (show Y ≤ X by grind)
    grind

theorem factor_floor {m scale split loss y e : R} (mass : 2 ≤ m)
    (sn : 0 ≤ scale) (bn : 0 ≤ split) (ln : 14*loss ≤ m)
    (cap : y ≤ 2) (en : 0 ≤ e) (part : e=0 ∨ 7*e=7*y-4) :
    288 ≤ 192*(m+scale*split-loss)-7*e*e := by
  have := mul_nonneg sn bn
  have := mono en en (show e ≤ 2 by grind) (show e ≤ 2 by grind)
  grind

theorem slack_monotone {x y K L C T r : R}
    (xn : 0 ≤ x) (order : x ≤ y) (top : y ≤ 2)
    (floor : 288 ≤ L) (slope : K-L ≤ 24*(y-x))
    (cn : 0 ≤ C) (tn : 0 ≤ T) (guard : C ≤ 10*T)
    (rn : 4*T ≤ 3*r) (rc : r ≤ 2*T) :
    K*(C+r*x) ≤ L*(C+r*y) := by
  have := mono (show 0 ≤ r by grind) xn rc (show x ≤ 2 by grind)
  have cap : C+r*x ≤ 14*T := by grind
  have := mul_nonneg (show 0 ≤ r by grind) xn
  have := mul_le_mul_of_nonneg_right slope (show 0 ≤ C+r*x by grind)
  have := mul_le_mul_of_nonneg_left cap (show 0 ≤ y-x by grind)
  have := mul_le_mul_of_nonneg_right floor (mul_nonneg (show 0 ≤ r by grind)
    (show 0 ≤ y-x by grind))
  have := mul_le_mul_of_nonneg_right rn (show 0 ≤ y-x by grind)
  have := mul_nonneg tn (show 0 ≤ y-x by grind)
  grind

theorem clipped_reserve {R₀ W M Z F G N slack s : R}
    (used : W ≤ M+2*Z) (floor : s ≤ slack)
    (rows : R₀+M+2*Z+F+G+slack ≤ N) :
    R₀+W+F+G ≤ N-s := by grind

theorem slack_windows {s : R} (lo : 0 ≤ s) (hi : s ≤ 10) :
    (0 ≤ 4*s ∧ 4*s ≤ 1) ∨ (1 ≤ 4*s ∧ 4*s ≤ 2) ∨
    (2 ≤ 4*s ∧ 4*s ≤ 3) ∨ (3 ≤ 4*s ∧ 4*s ≤ 4) ∨
    (4 ≤ 4*s ∧ 4*s ≤ 5) ∨ (5 ≤ 4*s ∧ 4*s ≤ 6) ∨
    (6 ≤ 4*s ∧ 4*s ≤ 7) ∨ (7 ≤ 4*s ∧ 4*s ≤ 8) ∨ (8 ≤ 4*s ∧ 4*s ≤ 40) := by grind

theorem pair324 {a b U u v V : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 289 < 10000*U)
    (reject : 2500*U ≤ 81 → 289 < 50000*b → 20000*b < 9711 → False) :
    81 < 2500*V := by
  by_cases bad : 2500*V ≤ 81
  · exact False.elim (reject (by grind) (by grind) (by grind))
  · grind

theorem six_rest {a b c d e f z h D : R}
    (sum : h=z+a+b+c+d+e+f) (energy : z*z+a*a+b*b+c*c+d*d+e*e+f*f ≤ 8*D) :
    (h-z)*(h-z) ≤ 6*(8*D-z*z) := by
  have := sq (a-b)
  have := sq (a-c)
  have := sq (b-c)
  have := sq (d-e)
  have := sq (d-f)
  have := sq (e-f)
  have := sq (a+b+c-d-e-f)
  rw [sum]
  grind

theorem pad_norm {U m sigma s E D : R} (room : U ≤ m-sigma)
    (main : 24*(U-s)+49*E ≤ 336*D) (base : 49*E ≤ 336*D) :
    24*(m-sigma-s)+49*E ≤ 336*(D+(m-sigma-U)) ∧
    49*E ≤ 336*(D+(m-sigma-U)) := by grind

theorem slack_norm {U m sigma split s S E D e loss scale K : R}
    (room : U ≤ m-sigma)
    (main : 24*(U-s)+49*E ≤ 336*D) (base : 49*E ≤ 336*D)
    (excess : e*e ≤ 4*E) (bound : sigma ≤ split) (slack : s ≤ S)
    (branch : 14*loss ≤ m-split-S ∨ loss=0)
    (sn : 0 ≤ scale) (norm : K ≤ U+(1+scale)*sigma-D) :
    192*K ≤ 192*(m+scale*split-loss)-7*e*e := by
  obtain ⟨p,q⟩ := pad_norm room main base
  exact circle_factor bound sn (circle_penalty p q excess bound slack branch) (by grind)

theorem five_fourths {a b x y h : R} (hn : 0 ≤ h) (up : h ≤ a*x+b*y) :
    20*h*h ≤ (4*a*a+5*b*b)*(5*x*x+4*y*y) := by
  have := sq (4*a*y-5*b*x)
  have := mono hn hn up up
  grind

theorem slack_endpoint {x y X Y m scale split loss C T r : R}
    (xn : 0 ≤ x) (order : x ≤ y) (top : y ≤ 2)
    (px : 0 ≤ X) (py : 0 ≤ Y) (left : X=0 ∨ 7*X=7*x-4)
    (right : Y=0 ∨ 7*Y=7*y-4) (low : 7*x-4 ≤ 7*X)
    (mass : 2 ≤ m) (sn : 0 ≤ scale) (bn : 0 ≤ split) (ln : 14*loss ≤ m)
    (cn : 0 ≤ C) (tn : 0 ≤ T) (guard : C ≤ 10*T)
    (rn : 4*T ≤ 3*r) (rc : r ≤ 2*T) :
    (192*(m+scale*split-loss)-7*X*X)*(C+r*x) ≤
    (192*(m+scale*split-loss)-7*Y*Y)*(C+r*y) := by
  have := excess_slope order top px py left right low
  exact slack_monotone xn order top (factor_floor mass sn bn ln top py right)
    (by grind) cn tn guard rn rc

theorem split_schedule {k s : R} (_kl : 0 ≤ k) (ku : 3*k ≤ 4)
    (_sl : 0 ≤ s) (_su : s ≤ 1) :
    (((20*k ≤ 1) ∨ (1 ≤ 20*k ∧ 100*k ≤ 9) ∨ (9 ≤ 100*k ∧ 50*k ≤ 9)) ∧
      (5*s ≤ 3 ∨ (3 ≤ 5*s ∧ 4*s ≤ 3) ∨ 3 ≤ 4*s)) ∨
    (((9 ≤ 50*k ∧ 2*k ≤ 1) ∨ (1 ≤ 2*k ∧ 3*k ≤ 4)) ∧
      (5*s ≤ 3 ∨ 3 ≤ 5*s)) := by grind

theorem face_thirty {X Y V x : R} (small : V ≤ 30000)
    (order : x ≤ X) (pair : 32400 < X+x+V) (rest : 32400 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1200 < X ∧ 2400 < Y ∧ 5745600 < X*Y := by
  by_cases bad : X*Y ≤ 5745600
  · have := mul_pos (show 0 < X-2394 by grind) (show 0 < Y-2400 by grind)
    grind
  · grind


theorem face_thirty_one {X Y V x : R} (small : V ≤ 31000)
    (order : x ≤ X) (pair : 32400 < X+x+V) (rest : 32400 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    700 < X ∧ 1400 < Y ∧ 1957200 < X*Y := by
  by_cases bad : X*Y ≤ 1957200
  · have := mul_pos (show 0 < X-1398 by grind) (show 0 < Y-1400 by grind)
    grind
  · grind

/-- A dot product and the two energies, for arbitrary finite families. -/
def energy (L : List (R × R)) : R := (L.map fun p => p.1*p.1).sum
def dualEnergy (L : List (R × R)) : R := (L.map fun p => p.2*p.2).sum
def dotSum (L : List (R × R)) : R := (L.map fun p => p.1*p.2).sum

theorem dot_residual (L : List (R × R)) (x y : R) :
    2*x*y*dotSum L ≤ y*y*energy L + x*x*dualEnergy L := by
  induction L with
  | nil => simp [energy,dualEnergy,dotSum] <;> grind
  | cons p L ih =>
    have := sq (p.1*y-p.2*x)
    simp only [energy,dualEnergy,dotSum,List.map_cons,List.sum_cons] at *
    grind

theorem dot_cauchy (L : List (R × R)) :
    dotSum L * dotSum L ≤ energy L * dualEnergy L := by
  induction L with
  | nil => simp [dotSum,energy,dualEnergy]
  | cons p L ih =>
    have := dot_residual L p.1 p.2
    simp only [energy,dualEnergy,dotSum,List.map_cons,List.sum_cons] at *
    grind

theorem dot_norms (L : List (R × R)) : 0 ≤ energy L ∧ 0 ≤ dualEnergy L := by
  induction L with
  | nil => simp [energy,dualEnergy]
  | cons p L ih =>
    have := sq p.1
    have := sq p.2
    simp only [energy,dualEnergy,List.map_cons,List.sum_cons] at *
    grind

/-- Combine all loop and step entries, with step energy rescaled
by a factor t > 0 in one vector and 1/t in its partner. -/
theorem dot_tilt (loops steps : List (R × R)) {H t A B : R}
    (tp : 0 < t) (hn : 0 ≤ H) (dot : H ≤ dotSum loops + dotSum steps)
    (first : energy loops+t*energy steps ≤ A)
    (second : t*dualEnergy loops+dualEnergy steps ≤ t*B) :
    H*H ≤ A*B := by
  have c := dot_cauchy loops
  have d := dot_cauchy steps
  obtain ⟨p,q⟩ := dot_norms loops
  obtain ⟨u,v⟩ := dot_norms steps
  have tn : 0 ≤ t := by grind
  have e := mul_nonneg tn u
  have f := mul_nonneg tn q
  have cross : 2*t*dotSum loops*dotSum steps ≤
      energy loops*dualEnergy steps+t*t*energy steps*dualEnergy loops := by
    have a := mono (sq (dotSum loops)) (sq (dotSum steps)) c d
    have b := mul_le_mul_of_nonneg_left a (sq t)
    by_cases bad : energy loops*dualEnergy steps+t*t*energy steps*dualEnergy loops <
        2*t*dotSum loops*dotSum steps
    · have h := mul_nonneg p v
      have k := mul_nonneg (mul_nonneg (sq t) u) q
      have r := mul_pos (show 0 < 2*t*dotSum loops*dotSum steps -
          (energy loops*dualEnergy steps+t*t*energy steps*dualEnergy loops) by grind)
        (show 0 < 2*t*dotSum loops*dotSum steps +
          (energy loops*dualEnergy steps+t*t*energy steps*dualEnergy loops) by grind)
      have := sq (energy loops*dualEnergy steps-t*t*energy steps*dualEnergy loops)
      grind
    · grind
  have := mul_le_mul_of_nonneg_left c tn
  have := mul_le_mul_of_nonneg_left d tn
  have := mul_le_mul_of_nonneg_left (mono hn hn dot dot) tn
  have := mono (show 0 ≤ energy loops+t*energy steps by grind)
    (show 0 ≤ t*dualEnergy loops+dualEnergy steps by grind) first second
  by_cases bad : A*B < H*H
  · have := mul_lt_mul_of_pos_left bad tp
    grind
  · grind

theorem joint_crossing {t r w x y K c : R} (tn : 0 ≤ t) (tc : t ≤ 1)
    (rn : 0 ≤ r) (rc : r ≤ 1) (wn : 0 ≤ w) (wc : w ≤ 1)
    (xn : 0 ≤ x) (yn : 0 ≤ y) (cap : c ≤ 1) (ratio : y=t*x)
    (mass : (1+t+r*t)*x=r*(1+t)+w) (pair : (1+t)*x=K+w*c) :
    x*x+y*y ≤ (K+w)*(K+w) ∧ x*x+y*y ≤ (1+w)*(1+w) :=
  ⟨paired_small xn yn tn wn cap ratio pair,
    paired_large tn tc xn ratio (shape_linear tn rn rc wn wc mass)⟩

/- Charge both light endpoints on the same real label. The heavy
contact is kept in the quadratic until after the square is completed. -/
theorem fee_square {P A W L f q : R} (pp : 0 < P) (ap : 0 < A)
    (fee : P*W*W ≤ 4*A*L) :
    P*(W*f*q-A*f*f) ≤ L*q*q := by
  have := mul_le_mul_of_nonneg_right fee (sq q)
  have := mul_le_mul_of_nonneg_left (sq (2*A*f-W*q)) (show 0 ≤ P by grind)
  by_cases bad : L*q*q < P*(W*f*q-A*f*f)
  · have := mul_lt_mul_of_pos_left bad (show 0 < 4*A by grind)
    grind
  · grind

theorem crossing_fee {P X w d t f q : R} (pp : 0 < P) (wc : w < 1)
    (fee : P*(X*d+w)*(X*d+w) ≤ 4*(1-w)*(X*(2*t-d*P))) :
    P*((X*d*q+w*f)*(f+q)-f*f) ≤ 2*t*X*(q*q) := by
  have := fee_square (f:=f) (q:=q) pp (show 0 < 1-w by grind) fee
  grind

theorem crossing_label {P X w d t f q s C Z : R} (pp : 0 < P)
    (xp : 0 < X) (wc : w < 1) (tn : 0 ≤ t)
    (label : s=f+q) (sp : 0 < s)
    (heavy : f*f ≤ X*s*C) (light : q*q ≤ P*s*Z)
    (fee : P*(X*d+w)*(X*d+w) ≤ 4*(1-w)*(X*(2*t-d*P))) :
    X*d*q+w*f ≤ X*(C+2*t*Z) := by
  have := crossing_fee (q:=q) (f:=f) pp wc fee
  have := mul_le_mul_of_nonneg_left heavy (show 0 ≤ P by grind)
  have := mul_le_mul_of_nonneg_left light
    (show 0 ≤ 2*t*X by have := mul_nonneg tn (show 0 ≤ X by grind); grind)
  by_cases bad : X*(C+2*t*Z) < X*d*q+w*f
  · have := mul_lt_mul_of_pos_left bad (mul_pos pp sp)
    rw [label] at *
    grind
  · grind

theorem empty_label {X w d t f q C Z : R} (xp : 0 ≤ X)
    (fn : 0 ≤ f) (qn : 0 ≤ q) (empty : f+q=0)
    (cn : 0 ≤ C) (tn : 0 ≤ t) (zn : 0 ≤ Z) :
    X*d*q+w*f ≤ X*(C+2*t*Z) := by
  rw [show f=0 by grind,show q=0 by grind]
  have := mul_nonneg xp (show 0 ≤ C+2*t*Z by have := mul_nonneg tn zn; grind)
  grind

theorem only_contact {w f X s C : R} (wn : w ≤ 1) (sp : 0 < s)
    (alone : s=f) (heavy : f*f ≤ X*s*C) : w*f ≤ X*C := by
  have := mul_le_mul_of_nonneg_right wn (show 0 ≤ f by grind)
  by_cases bad : X*C < w*f
  · have := mul_lt_mul_of_pos_left bad sp
    have := mul_le_mul_of_nonneg_left (show w*f ≤ f by grind) (show 0 ≤ s by grind)
    rw [alone] at *
    grind
  · grind

theorem internal_price {q X s z a : R} (xp : 0 < X)
    (product : 4*q*q ≤ X*X*s*z) (share : X*a=2*q) :
    a*a ≤ s*z := by
  have := congrArg (fun u => u*u) share
  by_cases bad : s*z < a*a
  · have := mul_lt_mul_of_pos_left bad (mul_pos xp xp)
    grind
  · grind

theorem internal_sum {a b s z y : R} (first : a*a ≤ s*z) (second : b*b ≤ s*y) :
    (a+b)*(a+b) ≤ 2*s*(z+y) := by
  have := sq (a-b)
  grind

theorem internal_mass {s Z P U : R} (sp : 0 < s) (zn : 0 ≤ Z)
    (matching : 4*P ≤ U*U) (cost : s*s ≤ P*s*Z) : 4*s ≤ U*U*Z := by
  have := mul_le_mul_of_nonneg_right matching (mul_nonneg (show 0 ≤ s by grind) zn)
  by_cases bad : U*U*Z < 4*s
  · have := mul_lt_mul_of_pos_left bad sp
    grind
  · grind

theorem internal_fee {A s Z U t : R} (tn : 0 ≤ t) (zn : 0 ≤ Z)
    (mass : 4*s ≤ U*U*Z) (localBound : A*A ≤ 2*s*Z)
    (price : U*U ≤ 8*t*t) : A ≤ 2*t*Z := by
  have := mul_le_mul_of_nonneg_right mass zn
  have := mul_le_mul_of_nonneg_right price (sq Z)
  have := mul_nonneg tn zn
  by_cases bad : 2*t*Z < A
  · have := mul_pos (show 0 < A-2*t*Z by grind) (show 0 < A+2*t*Z by grind)
    grind
  · grind

theorem side_share {t r l R₀ M y : R} (tn : 0 ≤ t) (tc : t ≤ 1)
    (rc : r ≤ R₀) (mc : M ≤ 1) (first : l ≤ M)
    (last : l+R₀ ≤ M*(2+R₀)) (pos : 0 < 1+t+r*t)
    (eq : (1+t+r*t)*y=l+r*t) : y ≤ M := by
  have := mul_le_mul_of_nonneg_right first (show 0 ≤ 1-t by grind)
  have := mul_le_mul_of_nonneg_right last tn
  have := mul_nonneg (mul_nonneg (show 0 ≤ R₀-r by grind) tn) (show 0 ≤ 1-M by grind)
  by_cases bad : M < y
  · have := mul_lt_mul_of_pos_left bad pos
    grind
  · grind

/-- Normalized per-label condition, with U ≤ 1/25. -/
theorem price_budget {U v m M K w t : R}
    (uc : 25*U ≤ 1) (_wc : w < 1) (_tn : 0 ≤ t)
    (nonneg : 0 ≤ m*(4*(1-w)*M+v*K))
    (cert : m*(4*(1-w)*M+v*K) ≤ 200*(1-w)*t) :
    U*m*(4*(1-w)*M+v*K) ≤ 8*(1-w)*t := by
  have := mul_le_mul_of_nonneg_right uc nonneg
  grind

/-- d is the discounted direct price. Y bounds the normalized
undiscounted direct term, K the squared joint price. -/
theorem fee_bridge {X P w v d Y K U m t : R}
    (xp : 0 < X) (vp : 0 ≤ v) (wc : w < 1)
    (direct : P*d ≤ U*m*v*Y)
    (joint : P*(X*d+w)*(X*d+w) ≤ X*U*m*v*v*K)
    (price : U*m*(4*(1-w)*Y+v*K) ≤ 8*(1-w)*t) :
    P*(X*d+w)*(X*d+w) ≤ 4*(1-w)*(X*(2*(v*t)-d*P)) := by
  have := mul_le_mul_of_nonneg_left direct
    (mul_nonneg (show 0 ≤ X by grind) (show 0 ≤ 1-w by grind))
  have := mul_le_mul_of_nonneg_left price (mul_nonneg (show 0 ≤ X by grind) vp)
  grind

/-- The four intervals cover (0,4/3]. K is a bound on K_lambda. -/
def dualRate (lo hi l v K mu nu rate extra : Rat) (sparse : Bool) : Bool :=
  let r := min 1 hi
  let M := max l ((r+l)/(2+r))
  let t := rate/1000000
  let z := t+extra/4000000
  let w := v*l
  let point := fun x c => decide ((x+l*c)*(x+l*c) ≤ K*x)
  decide (0 < v ∧ v < 1 ∧ 0 ≤ l ∧ l ≤ 1 ∧ 0 ≤ extra ∧ 0 ≤ t) &&
  decide (l ≤ M ∧ M ≤ 1 ∧ l+r ≤ M*(2+r)) &&
  point lo 1 && point r 1 && (decide (hi ≤ 1) || point (4/3) (3/4)) &&
  decide (mu*(4*(1-w)+v*K) ≤ 200*(1-w)*t) &&
  decide (nu*(4*(1-v)*M+v*K) ≤ 200*(1-v)*z) &&
  decide (10*t+extra/1000000 ≤ 1) &&
  (!sparse || decide (1 ≤ 5000*t*t ∧ extra=0))

set_option maxHeartbeats 10000000 in
theorem dual_rates :
    dualRate 0 (2/25) 0 (487/500) (2/25) 1 1 20390 0 true = true ∧
    dualRate (2/25) (1/5) (3/25) (439/500) (64/125) 1 1 22513 0 true = true ∧
    dualRate (1/5) (1/2) (2/5) (39/50) (9/5) 1 1 39910 0 true = true ∧
    dualRate (1/2) (4/3) 1 (71/100) (9/2) 1 1 75087 0 true = true ∧
    dualRate 0 (2/25) 0 (487/500) (2/25) (7/10) (19/20) 14273 2774 false = true ∧
    dualRate (2/25) (1/5) (3/25) (439/500) (64/125) (7/10) (19/20) 15759 18030 false = true ∧
    dualRate (1/5) (1/2) (2/5) (39/50) (9/5) (7/10) (19/20) 21143 67085 false = true ∧
    dualRate (1/2) (4/3) 1 (71/100) (9/2) (7/10) (19/20) 52561 75087 false = true ∧
    dualRate 0 (2/25) 0 (487/500) (2/25) (5/8) (43/50) 12744 3220 false = true ∧
    dualRate (2/25) (1/5) (3/25) (439/500) (64/125) (5/8) (43/50) 14071 17104 false = true ∧
    dualRate (1/5) (1/2) (2/5) (39/50) (9/5) (5/8) (43/50) 18878 61779 false = true ∧
    dualRate (1/2) (4/3) 1 (71/100) (9/2) (5/8) (43/50) 46929 70582 false = true := by decide +kernel

theorem rate_cover {k s : R} (top : 3*k ≤ 4) :
    (25*k ≤ 2 ∨ (2 ≤ 25*k ∧ 5*k ≤ 1) ∨ (1 ≤ 5*k ∧ 2*k ≤ 1) ∨
      (1 ≤ 2*k ∧ 3*k ≤ 4)) ∧
    (5*s ≤ 3 ∨ (3 ≤ 5*s ∧ 4*s ≤ 3) ∨ 3 ≤ 4*s) := by grind

theorem label_sum (xs : List (R × R × R × R)) (v t b : R)
    (point : ∀ x ∈ xs, x.1 ≤ x.2.1+v*t*x.2.2.1+v*b*x.2.2.2) :
    slackSum xs (fun a _ _ _ => a) ≤ slackSum xs (fun _ c _ _ => c) +
      v*t*slackSum xs (fun _ _ r _ => r)+v*b*slackSum xs (fun _ _ _ z => z) := by
  induction xs with
  | nil => simp [slackSum] <;> grind
  | cons x xs ih =>
    have := point x (by simp)
    have := ih (fun y hy => point y (by simp [hy]))
    obtain ⟨a,c,r,z⟩ := x
    simp only [slackSum,List.map_cons,List.sum_cons] at *
    grind

theorem singleton_spend {z y T : R} (row : z+y ≤ 2)
    (counts : T=2*z+2*y) : T ≤ 4 := by grind

theorem absorb_side {v t b n H A R₀ T e : R}
    (vn : 0 ≤ v) (bn : 0 ≤ b)
    (label : v*(n-H) ≤ A+v*t*R₀+v*b*T)
    (cap : b=0 ∨ T ≤ 4) (upper : t*R₀+4*b ≤ e) :
    v*(n-H-e) ≤ A := by
  have charge : b*T ≤ 4*b := by
    rcases cap with zero|bound
    · rw [zero]; grind
    · have := mul_le_mul_of_nonneg_left bound bn
      grind
  have := mul_le_mul_of_nonneg_left charge vn
  have := mul_le_mul_of_nonneg_left upper vn
  grind

theorem dual_start {R₀ t b : R} (tn : 0 ≤ t)
    (rows : R₀ ≤ 10) (price : 10*t+4*b ≤ 1) :
    t*R₀+4*b ≤ 1 := by
  have := mul_le_mul_of_nonneg_left rows tn
  grind

theorem dual_bounds {v n H A D e h P hi : R} (vp : 0 < v)
    (priced : v*(n-H-e) ≤ A) (budget : A ≤ v*(n-D))
    (an : 0 ≤ A) (hn : 0 ≤ H) (upper : H ≤ hi)
    (ldef : h=0 ∨ h ≤ D-e) (pdef : P=0 ∨ P ≤ v*(n-hi-e)) :
    D ≤ hi+e ∧ h ≤ H ∧ P ≤ A := by
  have := mul_le_mul_of_nonneg_left upper (show 0 ≤ v by grind)
  have d : D ≤ H+e := by
    by_cases bad : H+e < D
    · have := mul_lt_mul_of_pos_left bad vp
      grind
    · grind
  grind

theorem dual_iteration {v t b n D H a c F G A B g P r h hi e W R₀ M Z s sl T next : R}
    (vp : 0 < v) (tn : 0 ≤ t) (bn : 0 ≤ b)
    (an : 0 ≤ a) (cn : 0 ≤ c) (fn : 0 ≤ F) (gn : 0 ≤ G)
    (la : a ≤ A) (lb : c ≤ B) (other : c ≤ A) (ap : 0 < A)
    (hn : 0 ≤ H) (upper : H ≤ hi)
    (label : v*(n-H) ≤ a*F+c*G+v*t*R₀+v*b*T)
    (cap : b=0 ∨ T ≤ 4) (prior : t*R₀+4*b ≤ e)
    (budget : a*F+c*G ≤ v*(n-D))
    (ldef : h=0 ∨ h ≤ D-e) (pdef : P=0 ∨ P ≤ v*(n-hi-e))
    (small : g ≤ G) (test : (B ≤ A ∧ A*r ≤ P+(A-B)*g) ∨ A*r ≤ P)
    (rows : R₀+M+2*Z+F+G+s ≤ 10) (floor : sl ≤ s)
    (used : W ≤ M+2*Z) (price : t*(10-sl-W-r)+4*b ≤ next) :
    h ≤ H ∧ P ≤ a*F+c*G ∧ R₀ ≤ 10-sl-W-r ∧ t*R₀+4*b ≤ next ∧ D ≤ hi+next := by
  have vn : 0 ≤ v := by grind
  have cost : 0 ≤ a*F+c*G := by
    have := mul_nonneg an fn
    have := mul_nonneg cn gn
    grind
  obtain ⟨_,hl,pl⟩ := dual_bounds vp (absorb_side vn bn label cap prior)
    budget cost hn upper ldef pdef
  have rc := contact_extra fn gn la lb other pl small test
  have pay : r ≤ F+G := by
    by_cases bad : F+G < r
    · have := mul_lt_mul_of_pos_left bad ap
      grind
    · grind
  have room : R₀ ≤ 10-sl-W-r := by grind
  have := mul_le_mul_of_nonneg_left room tn
  have up : t*R₀+4*b ≤ next := by grind
  have := absorb_side vn bn label cap up
  have := mul_le_mul_of_nonneg_left upper vn
  by_cases bad : hi+next < D
  · have := mul_lt_mul_of_pos_left bad vp
    grind
  · grind

theorem pair400 {a b U u v V : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 81 < 2500*U)
    (reject : 25*U ≤ 1 → 81 < 12500*b → 5000*b < 2419 → False) :
    1 < 25*V := by
  by_cases bad : 25*V ≤ 1
  · exact False.elim (reject (by grind) (by grind) (by grind))
  · grind

theorem face_38 {X Y V x : R} (small : V ≤ 38000)
    (order : x ≤ X) (pair : 40000 < X+x+V) (rest : 40000 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    1000 < X ∧ 2000 < Y ∧ 3992000 < X*Y := by
  by_cases bad : X*Y ≤ 3992000
  · have := mul_pos (show 0 < X-1996 by grind) (show 0 < Y-2000 by grind)
    grind
  · grind

theorem face_39 {X Y V x : R} (small : V ≤ 39000)
    (order : x ≤ X) (pair : 40000 < X+x+V) (rest : 40000 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    500 < X ∧ 1000 < Y ∧ 999000 < X*Y := by
  by_cases bad : X*Y ≤ 999000
  · have := mul_pos (show 0 < X-999 by grind) (show 0 < Y-1000 by grind)
    grind
  · grind

def dualRate484 (lo hi l v K mu nu rate extra : Rat) (sparse : Bool) : Bool :=
  let r := min 1 hi
  let M := max l ((r+l)/(2+r))
  let t := rate/1000000
  let z := t+extra/4000000
  let w := v*l
  let point := fun x c => decide ((x+l*c)*(x+l*c) ≤ K*x)
  decide (0 < v ∧ v < 1 ∧ 0 ≤ l ∧ l ≤ 1 ∧ 0 ≤ extra ∧ 0 ≤ t) &&
  decide (l ≤ M ∧ M ≤ 1 ∧ l+r ≤ M*(2+r)) &&
  point lo 1 && point r 1 && (decide (hi ≤ 1) || point (4/3) (3/4)) &&
  decide (121*mu*(4*(1-w)+v*K) ≤ 20000*(1-w)*t) &&
  decide (121*nu*(4*(1-v)*M+v*K) ≤ 20000*(1-v)*z) &&
  decide (10*t+extra/1000000 ≤ 1) &&
  (!sparse || decide (14641 ≤ 50000000*t*t ∧ extra=0))

set_option maxHeartbeats 10000000 in
theorem dual_rates484 :
    dualRate484 0 (3/100) (0/1000) (989/1000) (3/100) 1 1 24380 0 true = true ∧
    dualRate484 (3/100) (2/25) (50/1000) (935/1000) (16/75) 1 1 25466 0 true = true ∧
    dualRate484 (2/25) (1/5) (120/1000) (878/1000) (64/125) 1 1 27240 0 true = true ∧
    dualRate484 (1/5) (1/2) (400/1000) (780/1000) (9/5) 1 1 48290 0 true = true ∧
    dualRate484 (1/2) (4/3) (1000/1000) (650/1000) (9/2) 1 1 74761 0 true = true ∧
    dualRate484 0 (3/100) (0/1000) (989/1000) (3/100) (3/4) 1 18285 0 false = true ∧
    dualRate484 (3/100) (2/25) (50/1000) (935/1000) (16/75) (3/4) 1 19100 3916 false = true ∧
    dualRate484 (2/25) (1/5) (120/1000) (878/1000) (64/125) (3/4) 1 20430 21531 false = true ∧
    dualRate484 (1/5) (1/2) (400/1000) (780/1000) (9/5) (3/4) 1 27410 83522 false = true ∧
    dualRate484 (1/2) (4/3) (1000/1000) (650/1000) (9/2) (3/4) 1 56071 74761 false = true ∧
    dualRate484 0 (3/100) (0/1000) (989/1000) (3/100) (5/8) (43/50) 15238 0 false = true ∧
    dualRate484 (3/100) (2/25) (50/1000) (935/1000) (16/75) (5/8) (43/50) 15917 5405 false = true ∧
    dualRate484 (2/25) (1/5) (120/1000) (878/1000) (64/125) (5/8) (43/50) 17025 20696 false = true ∧
    dualRate484 (1/5) (1/2) (400/1000) (780/1000) (9/5) (5/8) (43/50) 22842 74753 false = true ∧
    dualRate484 (1/2) (4/3) (1000/1000) (650/1000) (9/2) (5/8) (43/50) 46726 70276 false = true ∧
    dualRate484 0 (3/100) (0/1000) (989/1000) (3/100) (9/16) (3/4) 13714 0 false = true ∧
    dualRate484 (3/100) (2/25) (50/1000) (935/1000) (16/75) (9/16) (3/4) 14325 2937 false = true ∧
    dualRate484 (2/25) (1/5) (120/1000) (878/1000) (64/125) (9/16) (3/4) 15323 16148 false = true ∧
    dualRate484 (1/5) (1/2) (400/1000) (780/1000) (9/5) (9/16) (3/4) 20558 62642 false = true ∧
    dualRate484 (1/2) (4/3) (1000/1000) (650/1000) (9/2) (9/16) (3/4) 42053 56071 false = true := by decide +kernel

theorem price_budget484 {U v m M K w t : R}
    (uc : 2500*U ≤ 121) (nonneg : 0 ≤ m*(4*(1-w)*M+v*K))
    (cert : 121*m*(4*(1-w)*M+v*K) ≤ 20000*(1-w)*t) :
    U*m*(4*(1-w)*M+v*K) ≤ 8*(1-w)*t := by
  have := mul_le_mul_of_nonneg_right uc nonneg
  grind

theorem ratio_screen {U B C D b r : R} (sum : B+C+D=U)
    (bc : B ≤ 2*b) (cc : C ≤ 2*b) (rn : 0 ≤ r) (dc : D ≤ r*C) :
    U ≤ (4+2*r)*b := by
  have := mul_le_mul_of_nonneg_left cc rn
  grind

theorem class_geometry {B C D U p c k : R}
    (up : 0 < U) (cp : 0 < B+C) (sum : B+C+D=U)
    (pn : p*(B+C)=B) (cn : c*U=B+C)
    (kn : k*B*C*U=(B+C)*(B+C)*D) : 1-c=k*p*(1-p) := by
  have q : (1-p)*(B+C)=C := by grind
  have z : (1-c)*U=D := by grind
  have eq : k*p*(1-p)*((B+C)*(B+C)*U)=(1-c)*((B+C)*(B+C)*U) := by
    calc
      _ = k*(p*(B+C))*((1-p)*(B+C))*U := by grind
      _ = (B+C)*(B+C)*D := by rw [pn,q,kn]
      _ = _ := by rw [← z]; grind
  have pos := mul_pos (mul_pos cp cp) up
  by_cases h : 1-c < k*p*(1-p)
  · have := mul_lt_mul_of_pos_right h pos
    grind
  · by_cases j : k*p*(1-p) < 1-c
    · have := mul_lt_mul_of_pos_right j pos
      grind
    · grind

theorem side_geometry {p c l k y : R}
    (eq : 1-c=k*p*(1-p)) (yn : y=1-c+l*p*c)
    (ln : 0 ≤ l) (pn : 0 ≤ p) (cc : c ≤ 1) :
    y ≤ l*p+k*p*(1-p) := by
  have := mul_nonneg (mul_nonneg ln pn) (show 0 ≤ 1-c by grind)
  grind

theorem quadratic_side {p l k h y : R} (pn : 0 ≤ p) (pc : p ≤ 1)
    (kh : k ≤ h) (yc : y ≤ l*p+k*p*(1-p)) :
    (0 ≤ h → h ≤ l → y ≤ l) ∧ (0 ≤ h → 4*h*y ≤ (l+h)*(l+h)) := by
  have := mul_le_mul_of_nonneg_right kh (mul_nonneg pn (show 0 ≤ 1-p by grind))
  constructor
  · intro hn hl
    have := mul_nonneg hn (sq (1-p))
    have := mul_nonneg (show 0 ≤ l-h by grind) (show 0 ≤ 1-p by grind)
    grind
  · intro hp
    have := mul_le_mul_of_nonneg_left (show y ≤ l*p+h*p*(1-p) by grind) hp
    have := sq (2*h*p-l-h)
    grind

theorem joint_saving {l c k K F : R}
    (kp : 0 < k) (cn : 0 ≤ c) (cc : c ≤ 1)
    (price : k*K=(k+l*c)*(k+l*c)) (full : k*F=(k+l)*(k+l)) :
    K+2*l*(1-c) ≤ F := by
  have := mul_nonneg (sq l) (mul_nonneg (show 0 ≤ 1-c by grind) (show 0 ≤ 1+c by grind))
  by_cases bad : F < K+2*l*(1-c)
  · have := mul_lt_mul_of_pos_left bad kp
    grind
  · grind

theorem joint_direct {l c k K F p a y : R}
    (eq : 1-c=k*p*(1-p)) (an : 0 ≤ a)
    (side : y ≤ l*p+k*p*(1-p)) (saving : K+2*l*(1-c) ≤ F) :
    y+a*K ≤ a*F+l*p+(1-2*a*l)*k*p*(1-p) := by
  have := mul_le_mul_of_nonneg_left saving an
  have := congrArg (fun z => a*l*z) eq
  grind

theorem split_threshold {s t : R} (sc : 2*s ≤ 1) (tc : 2*t ≤ 1)
    (dense : 1 < 2*(s+t)) : 0 < s ∧ 0 < t := by grind

theorem dense_share {p q t : R} (sum : p+q=1) (tc : 2*t ≤ 1)
    (dense : 7 ≤ 8*(2*p*q+t)) : 4*p ≤ 3 := by
  by_cases bad : 3 < 4*p
  · have := mul_pos (show 0 < 4*p-3 by grind) (show 0 < 4*p-1 by grind)
    rw [show q=1-p by grind] at dense
    grind
  · grind

theorem sparse_schedule484 {s t l m : R} (low : 2*s ≤ 1) (tc : 2*t ≤ 1)
    :
    2*(s+l*l*t) ≤ 1+l*l ∧ 4*(m+(s+l*l*t)) ≤ 4*m+2+2*l*l := by
  have := mul_le_mul_of_nonneg_left tc (sq l)
  grind

theorem doubled_step (loops steps : List (R × R)) {H m s S M T Z : R}
    (hn : 0 ≤ H) (dot : H ≤ dotSum loops + dotSum steps)
    (first : energy loops+energy steps ≤ m) (cap : energy steps ≤ s)
    (loop : dualEnergy loops ≤ S*M) (step : dualEnergy steps ≤ 2*T*Z) :
    H*H ≤ (m+s)*(S*M+T*Z) :=
  dot_tilt loops steps (t:=2) (by grind) hn dot (by grind) (by grind)

theorem doubled_reserve {H h A S T M P Z V : R}
    (hn : 0 ≤ h) (low : h ≤ H) (an : 0 ≤ A)
    (mc : M ≤ P) (mn : 0 ≤ M) (vc : 2*S-T ≤ V) (vn : 0 ≤ V)
    (bound : H*H ≤ A*(S*M+T*Z)) :
    2*h*h ≤ A*(T*(M+2*Z)+V*P) := by
  have := mono hn hn low low
  have := mul_le_mul_of_nonneg_right vc mn
  have := mul_le_mul_of_nonneg_left mc vn
  have := mul_le_mul_of_nonneg_left (show 2*(S*M+T*Z) ≤ T*(M+2*Z)+V*P by grind) an
  grind

theorem doubled_circle {H A S C T Z P m s loss : R}
    (an : 0 ≤ A) (tn : 0 ≤ T) (zc : Z ≤ P)
    (norm : 192*A ≤ 192*(m+s-loss)) (bn : 0 ≤ S*C+T*Z)
    (bound : H*H ≤ A*(S*C+T*Z)) :
    H*H ≤ (m+s-loss)*(S*C+T*P) := by
  have := mul_le_mul_of_nonneg_right (show A ≤ m+s-loss by grind) bn
  have := mul_le_mul_of_nonneg_left zc (mul_nonneg (show 0 ≤ m+s-loss by grind) tn)
  grind

theorem pair484 {a b U u v V : R} (order : u+v ≤ a+b)
    (top : b ≤ a) (light : U ≤ 5*b) (sum : a+b+U=1)
    (other : u+v+V=1) (prior : 1 < 25*U)
    (reject : 2500*U ≤ 121 → 1 < 125*b → 25*b < 12 → False) :
    121 < 2500*V := by
  by_cases bad : 2500*V ≤ 121
  · exact False.elim (reject (by grind) (by grind) (by grind))
  · grind
theorem mixed_capacity {Q X D c U a b e : R} (deficit : D=c-Q)
    (anchors : Q+X < c) (total : a+b+e=U)
    (first : Q+a < c) (second : Q+b < c) (third : Q+e < c) :
    X < D ∧ U < 3*D := by grind

theorem mixed_large {Q X Y D c d : R}
    (deficit : D=c-Q) (dp : 0 < D) (xn : 0 ≤ X)
    (mass : d < X*(1+Y)) (large : D ≤ Q*Y) :
    d*D < c*X*Y := by
  have := mul_lt_mul_of_pos_right mass dp
  have := mul_le_mul_of_nonneg_left large xn
  rw [deficit] at *
  grind

theorem mixed_small {Q X Y D c d : R}
    (deficit : D=c-Q) (dp : 0 < D) (_anchors : X ≤ D)
    (mass : d+D ≤ X*(1+Y)+Q*Y) (small : Q*Y < D)
    (strict : X < D) : d*D < c*X*Y := by
  have := mul_le_mul_of_nonneg_right mass (show 0 ≤ D by grind)
  have := mul_pos (show 0 < D-X by grind) (show 0 < D-Q*Y by grind)
  rw [deficit] at *
  grind

theorem mixed_product {Q X x y Y D c d : R}
    (deficit : D=c-Q) (xn : 0 ≤ X)
    (pair : d < X+x) (anchors : Q+X < c)
    (total : X+x+Q+y=c+d)
    (sat : x ≤ X*Y) (other : y ≤ Q*Y) : d*D < c*X*Y := by
  have dp : 0 < D := by grind
  by_cases large : D ≤ Q*Y
  · exact mixed_large deficit dp xn (by grind) large
  · exact mixed_small deficit dp (by grind) (by grind) (by grind) (by grind)

theorem mixed_light {Q X x y Y c d U a b e : R}
    (xn : 0 ≤ X) (dn : 0 < d)
    (pair : d < X+x) (anchors : Q+X < c)
    (total : X+x+Q+y=c+d)
    (sat : x ≤ X*Y) (other : y ≤ Q*Y) (lights : a+b+e=U)
    (first : Q+a < c) (second : Q+b < c) (third : Q+e < c) :
    d*U < 3*c*X*Y := by
  have h := mixed_capacity (D:=c-Q) rfl anchors lights first second third
  have := mul_lt_mul_of_pos_left h.2 dn
  have := mixed_product (D:=c-Q) rfl xn pair anchors total sat other
  grind

theorem band_product {U c d X Y : R} (lo : 39 ≤ 1000*U) (hi : 1000*U ≤ 48)
    (value : 2500*c=2379) (gap : c+d+U=1) (mixed : d*U < 3*c*X*Y) :
    40 < 5947500*X*Y := by
  have := mul_nonneg (show 0 ≤ 48-1000*U by grind) (show 0 ≤ 2500*U-1 by grind)
  have := congrArg (fun z => z*(X*Y)) value
  have := congrArg (fun z => z*U) gap
  have := congrArg (fun z => z*U) value
  grind

theorem band_ratio {U c d X Q x y Y : R}
    (hi : 1000*U ≤ 48) (value : 2500*c=2379) (gap : c+d+U=1)
    (anchors : Q+X < c) (total : X+x+Q+y=c+d)
    (yn : 0 ≤ Y) (sat : x ≤ X*Y) (other : y ≤ Q*Y) : 1 < 2379*Y := by
  have := mul_le_mul_of_nonneg_right (show Q+X ≤ c by grind) yn
  have := congrArg (fun z => z*Y) value
  grind

theorem scaled_satellite {X Y m w : R}
    (prod : 40 < 5947500*X*Y) (mass : m=X*Y*(w*w)) :
    40*w*w ≤ 5947500*m := by
  have := mul_le_mul_of_nonneg_right (show 40 ≤ 5947500*X*Y by grind) (sq w)
  grind

theorem sharp_vector {X Q Y b e : R} (ratio : 2339*Y=40) (light : 2500*b=40)
    (ep : 0 < e) (tiny : 2500*e ≤ 1)
    (first : 5947500*(X-e)=2339) (second : 2500*(Q+e)=2339) :
    0 < X ∧ X < b ∧ b < Q ∧ 0 < X*Y ∧ X*Y < b ∧
    0 < Q*Y ∧ Q*Y < b ∧ 2500*(Q+b) < 2379 ∧
    X+X*Y+Q+Q*Y+3*b=1 ∧ 5947500*(X*Y-e*Y)=40 := by
  have := congrArg (fun z => z*Y) first
  have := congrArg (fun z => z*Y) second
  have := mul_pos ep (show 0 < Y by grind)
  have := mul_le_mul_of_nonneg_right tiny (show 0 ≤ Y by grind)
  grind

theorem vector_pairs {X Q Y b a z : R} (xb : X < b) (xy : X*Y < b)
    (qy : Q*Y < b) (order : b < Q) (top : 2500*(Q+b) < 2379)
    (first : a=Q ∨ a=X ∨ a=X*Y ∨ a=Q*Y ∨ a=b)
    (second : z=Q ∨ z=X ∨ z=X*Y ∨ z=Q*Y ∨ z=b)
    (distinct : a ≠ Q ∨ z ≠ Q) : 2500*(a+z) < 2379 := by grind

theorem rate_cover484 {k s : R} (kp : 0 < k) (top : 3*k ≤ 4)
    (sn : 0 ≤ s) (sc : s ≤ 1) :
    ((0 < k ∧ 100*k ≤ 3) ∨ (3 ≤ 100*k ∧ 25*k ≤ 2) ∨
      (2 ≤ 25*k ∧ 5*k ≤ 1) ∨ (1 ≤ 5*k ∧ 2*k ≤ 1) ∨
      (1 ≤ 2*k ∧ 3*k ≤ 4)) ∧
    ((0 ≤ s ∧ 2*s ≤ 1) ∨ (1 < 2*s ∧ 4*s ≤ 3) ∨
      (3 ≤ 4*s ∧ 8*s ≤ 7) ∨ (7 ≤ 8*s ∧ s ≤ 1)) := by grind

/-- Cauchy in two stages. Each label contributes a mass x,
a total s and a cost r. The coefficient p is common to all labels. -/
def pool (xs : List (R × R × R)) (f : R → R → R → R) : R :=
  (xs.map (fun t => f t.1 t.2.1 t.2.2)).sum

theorem pool_add {x s r X S T p : R}
    (pn : 0 ≤ p) (sn : 0 ≤ s) (rn : 0 ≤ r) (hn : 0 ≤ S) (tn : 0 ≤ T)
    (first : x*x ≤ p*s*r) (rest : X*X ≤ p*S*T) :
    (x+X)*(x+X) ≤ p*(s+S)*(r+T) := by
  have h := mono (sq x) (sq X) first rest
  have u := mul_nonneg (mul_nonneg pn sn) tn
  have v := mul_nonneg (mul_nonneg pn hn) rn
  by_cases bad : p*s*T+p*S*r < 2*x*X
  · have := mul_lt_mul_of_pos_right bad (show 0 < 2*x*X+p*s*T+p*S*r by grind)
    have := sq (p*s*T-p*S*r)
    grind
  · grind

theorem pool_charge (xs : List (R × R × R)) {p : R} (pn : 0 ≤ p)
    (point : ∀ t ∈ xs, 0 ≤ t.2.1 ∧ 0 ≤ t.2.2 ∧ t.1*t.1 ≤ p*t.2.1*t.2.2) :
    0 ≤ pool xs (fun _ s _ => s) ∧ 0 ≤ pool xs (fun _ _ r => r) ∧
    pool xs (fun x _ _ => x)*pool xs (fun x _ _ => x) ≤
      p*pool xs (fun _ s _ => s)*pool xs (fun _ _ r => r) := by
  induction xs with
  | nil => simp [pool] <;> grind
  | cons t xs ih =>
    obtain ⟨s,r,e⟩ := point t (by simp)
    obtain ⟨u,v,w⟩ := ih (fun a h => point a (by simp [h]))
    have := pool_add pn s r u v e w
    simp only [pool,List.map_cons,List.sum_cons] at *
    grind

theorem pool_root {x p t : R} (pn : 0 ≤ p) (tn : 0 ≤ t)
    (upper : x*x ≤ p*p*(t*t)) : x ≤ p*t := by
  have := mul_nonneg pn tn
  by_cases h : p*t < x
  · have := mul_pos (show 0 < x-p*t by grind) (show 0 < x+p*t by grind)
    grind
  · grind

theorem pool_cap {t f g w a b d : R}
    (tn : 0 ≤ t) (total : t*t=f+g+w)
    (first : f ≤ a*t) (second : g ≤ b*t) (other : w ≤ d*t) :
    t*t ≤ (a+b+d)*(a+b+d) := by
  by_cases h : t ≤ a+b+d
  · exact mono tn tn h h
  · by_cases z : t=0
    · have := sq (a+b+d)
      grind
    · have := mul_lt_mul_of_pos_right (show a+b+d < t by grind) (show 0 < t by grind)
      grind

theorem pool_slice {t h a b f g A : R} (th : t ≤ h)
    (pn : 0 ≤ a+b) (first : f ≤ a*t) (second : g ≤ b*t)
    (floor : A ≤ f+g) : A ≤ (a+b)*h := by
  have := mul_le_mul_of_nonneg_left th pn
  grind

theorem pool_loops {U c w z l B C Z D L H : R}
    (mass : U=c+2*w+2*z+l) (floor : B ≤ U)
    (contact : c ≤ C) (step : z ≤ Z) (walk : w ≤ D)
    (amount : L=0 ∨ L=B-2*Z-C-2*D) (ln : 0 ≤ L) (loop : 0 ≤ l)
    (bound : l*l ≤ H) : L*L ≤ H := by
  have m : L ≤ l := by grind
  have := mono ln ln m m
  grind
end Pair484
