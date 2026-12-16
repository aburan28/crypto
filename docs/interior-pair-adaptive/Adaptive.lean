import Std

namespace Adaptive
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

theorem switch_bound {a b c : R} (lo : 1 ≤ 20*a) (hi : a ≤ 2)
    (bn : 0 ≤ b) (eq : a*c=b*b) (bridge : b ≤ 1+a) : 20*c ≤ 441 := by
  have := mono bn bn bridge bridge
  have := mul_nonneg (show 0 ≤ 20*a-1 by grind) (show 0 ≤ 20-a by grind)
  by_cases bad : 441 < 20*c
  · have := mul_lt_mul_of_pos_left bad (show 0 < a by grind)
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
    (hn : 0 ≤ h) (bound : h ≤ H) (casesN : n=2 ∨ n=3) (cost : H*H ≤ n*(S*L+2*T*Z))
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
    (top : x ≤ 1) (left : 20*y ≤ 1) (right : 20*z ≤ 1) :
    100*(x*x+2*y*y+2*z*z) ≤ 101 := by
  have := mono a a top top
  have := mono (show 0 ≤ 20*y by grind) (show 0 ≤ 20*y by grind) left left
  have := mono (show 0 ≤ 20*z by grind) (show 0 ≤ 20*z by grind) right right
  grind

theorem dense_squares {x y z : R} (a : 0 ≤ x) (b : 0 ≤ y) (c : 0 ≤ z)
    (top : 20*x ≤ 441) (left : y ≤ 2) (right : z ≤ 2) :
    400*(x*x+y*y+z*z) ≤ 197681 := by
  have := mono (show 0 ≤ 20*x by grind) (show 0 ≤ 20*x by grind) top top
  have := mono b b left left
  have := mono c c right right
  grind

theorem sparse_constant {K T U H V : R} (coeff : 20*K ≤ 1)
    (terms : 100*T ≤ 101) (tn : 0 ≤ T) (small : 15625*U ≤ 64)
    (hn : H ≤ 2) (cost : 16*V ≤ 10*K*(5-2*H)+25*U*T+8*U) :
    1000*V ≤ 63*(2-H)+40 := by
  have := mul_le_mul_of_nonneg_right coeff (show 0 ≤ 5-2*H by grind)
  have := mul_le_mul_of_nonneg_right small tn
  grind

theorem dense_constant {K T U H V : R} (coeff : 20*K ≤ 441)
    (terms : 400*T ≤ 197681) (tn : 0 ≤ T) (small : 15625*U ≤ 64)
    (hn : H ≤ 3) (cost : 16*V ≤ 10*K*(3-H)+25*U*T+12*U) :
    5*V ≤ 69*(3-H)+16 := by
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
    (bound : 1000*V ≤ 63*(2-H)+40) (rn : 0 ≤ R₀) (cap : R₀ ≤ 8)
    (charge : E*E ≤ V*R₀) : E ≤ 2 := by
  have := mul_le_mul_of_nonneg_right bound rn
  have := mul_nonneg hn rn
  exact compare_square (by grind) (by grind)

theorem dense_start {V R₀ E H : R} (hn : 0 ≤ H)
    (bound : 5*V ≤ 69*(3-H)+16) (rn : 0 ≤ R₀) (cap : R₀ ≤ 10)
    (charge : E*E ≤ V*R₀) : E ≤ 22 := by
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
theorem second_strip {a b U : R} (old : 1 < 400*U) (top : b ≤ a)
    (total : a+b+U=1) (order : U ≤ 5*b) :
    1 < 2000*b ∧ 800*b < 399 ∧ 400*(a+b) < 399 := by grind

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

theorem adaptive {r t d a b c : R} (rp : 0 < r) (tn : 0 ≤ t)
    (rh : r ≤ 1) (th : t ≤ 1) (den : d=1+t+r*t)
    (two : d*a=r*((1+t)*(1+t))) (three : d*r*c=(1+r+r*t)*(1+r+r*t))
    (root : d*b=(1+t)*(1+r+r*t)) :
    (20*a ≤ 1 ∧ 20*r ≤ 1) ∨ 20*c ≤ 441 := by
  have rn : 0 ≤ r := by grind
  have := mul_nonneg rn tn
  have dp : 0 < d := by grind
  have bn : 0 ≤ b := by
    have := mul_nonneg (show 0 ≤ 1+t by grind) (show 0 ≤ 1+r+r*t by grind)
    by_cases bad : b < 0
    · have := mul_lt_mul_of_pos_left bad dp
      grind
    · grind
  by_cases small : 20*a ≤ 1
  · have := small_ratio rn tn rh den two
    exact Or.inl ⟨small,by grind⟩
  · exact Or.inr (switch_bound (by grind) (small_bound rn tn rh th den two)
      bn (mixed_square rp dp two three root) (bridge rn tn den two root))

/-- Express the class products directly, using the last
reciprocal in W to bound the largest T term. -/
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
    (cut : 20*D ≤ C) (weight : W*B*C=B+C) :
    W*B*C ≤ U ∧ 20*(W*B*D) ≤ U ∧ 20*(W*C*D) ≤ U := by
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

theorem mass_switch {B C D U W V b r t K L : R}
    (bp : 0 < B) (cp : 0 < C) (up : 0 < U) (unit : B+C+D=U)
    (part : U*b=B) (rp : 0 < r) (tn : 0 ≤ t) (rh : r ≤ 1) (th : t ≤ 1)
    (tdef : B*t=C) (rdef : C*r=D)
    (two : W*B*C=B+C) (three : V*B*C*D=B*C+B*D+C*D)
    (kdef : U*K=W*W*B*C*D) (ldef : U*L=V*V*B*C*D) :
    (20*K ≤ 1 ∧ 20*D ≤ C) ∨ 20*L ≤ 441 := by
  let d := 1+t+r*t
  have den : d*b=1 := by
    have := quotient_normalizer up unit part tdef rdef
    unfold d
    grind
  obtain ⟨w,v⟩ := quotient_weights bp cp two three tdef rdef
  have ke := sparse_identity up part w (show r*C=D by grind) kdef
  have le := dense_identity up part v (show r*C=D by grind) ldef
  have one : d*K=r*((1+t)*(1+t)) := by
    rw [ke]
    have := congrArg (fun z => r*z*((1+t)*(1+t))) den
    grind
  have both : d*r*L=(1+r+r*t)*(1+r+r*t) := by
    have := congrArg (fun z => d*z) le
    have := congrArg (fun z => z*((1+r+r*t)*(1+r+r*t))) den
    grind
  let y := b*((1+t)*(1+r+r*t))
  have mix : d*y=(1+t)*(1+r+r*t) := by
    unfold y
    have := congrArg (fun z => z*((1+t)*(1+r+r*t))) den
    grind
  rcases adaptive rp tn rh th rfl one both mix with h|h
  · have := mul_le_mul_of_nonneg_left h.2 (show 0 ≤ C by grind)
    exact Or.inl ⟨h.1,by grind⟩
  · exact Or.inr h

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

theorem next_product {X Y V x : R} (small : V ≤ 3000)
    (order : x ≤ X) (pair : 4096 < X+x+V) (rest : 4096 < Y+V)
    (ratio : 1000000*x ≤ X*Y) :
    548 < X ∧ 1096 < Y ∧ 1199000 < X*Y := by
  by_cases bad : X*Y ≤ 1199000
  · have := mul_pos (show 0 < X-1094 by grind) (show 0 < Y-1096 by grind)
    grind
  · grind

/-- Either bound on the contact loss can supply the ceiling.
Both alternatives must hold before choosing the smaller root. -/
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
theorem rectangle_step {n N H F G a b β D E t u old hi h P S T M C Z z
    gap W p R₀ I₀ J V next : R}
    (casesN : n=2 ∨ n=3)
    (split : n ≤ H+(a*F+b*G)+t*E) (budget : D+(a*F+b*G) ≤ n)
    (an : 0 ≤ a) (bn : 0 ≤ b) (fa : 0 ≤ F) (fg : 0 ≤ G)
    (la : a ≤ β) (lb : b ≤ β) (bp : 0 < β)
    (tu : t ≤ u) (tn : 0 ≤ t) (en : 0 ≤ E) (prior : E ≤ old)
    (hn : 0 ≤ H) (cost : H*H ≤ n*(S*M+2*T*Z))
    (mn : 0 ≤ M) (zn : 0 ≤ Z) (cap : M ≤ C) (label : Z+z ≤ 2)
    (sn : 0 ≤ S) (tp : 0 < T) (hnn : 0 ≤ hi)
    (test : n*(S*C+2*T*(2-z)) ≤ hi*hi)
    (hdef : h ≤ D-u*old ∨ h=0) (pdef : P ≤ n-hi-u*old ∨ P=0)
    (nh : 0 ≤ h) (major : S-T ≤ gap) (gn : 0 ≤ gap)
    (wdef : n*T*W ≤ h*h-n*gap*C ∨ W=0) (pdiv : β*p=P)
    (rows : R₀+M+2*Z+F+G ≤ N) (rn : 0 ≤ R₀)
    (vn : 0 ≤ V) (coef : 0 ≤ I₀) (bound : V ≤ I₀*(n-H)+J)
    (charge : E*E ≤ V*R₀) (nn : 0 ≤ next)
    (root : (I₀*(n-h)+J)*(N-W-p) ≤ next*next) :
    h ≤ H ∧ P ≤ a*F+b*G ∧ R₀ ≤ N-W-p ∧ E ≤ next ∧ D ≤ hi+u*next := by
  have upper := horizontal_cap casesN cost sn (by grind) cap label hnn test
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

end Adaptive
