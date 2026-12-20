import Std

namespace PairGeometry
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

/-- Scale a crossing label by B. The heavy contacts contribute
at most one. The missing light contacts satisfy a matching bound. -/
theorem crossing {s f U : R} (s0 : 0 ≤ s) (f1 : f ≤ 1)
    (light : (s-f)*(s-f) ≤ 2*s*U)
    (small : 62500*U ≤ 81) : 100*s ≤ 106 := by
  by_cases bad : 106 < 100*s
  · have := mono (show 0 ≤ s-1 by grind) (show 0 ≤ s-1 by grind)
      (show s-1 ≤ s-f by grind) (show s-1 ≤ s-f by grind)
    have := mul_le_mul_of_nonneg_left small s0
    have := mul_pos (show 0 < 100*s-106 by grind) (show 0 < s-1 by grind)
    grind
  · grind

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

theorem weighted_degree (is : List I) (m neighbors : I → R)
    (B : R) (nn : ∀ i, 0 ≤ m i) (cap : ∀ i, neighbors i ≤ 2*B) :
    total is (fun i => m i*neighbors i) ≤ 2*B*total is m := by
  induction is with
  | nil => simp only [total]; grind
  | cons i js ih =>
    have := mul_le_mul_of_nonneg_left (cap i) (nn i)
    simp only [total]
    grind


/-- Charge at most 2B at each contributing vertex. First-class
vertices are isolated in the first contact graph. -/
theorem degree_pair {p q r i o : R}
    (first : 2*p ≤ 2*o) (secondIn : q ≤ 2*i) (secondOut : 2*r ≤ 2*o)
    (unit : i+o=1) : p ≤ 1-i ∧ q+r ≤ 1+i := by grind

theorem contact_pair {e f i a b H : R}
    (lo : 0 ≤ i) (hi : i ≤ 1) (na : 0 ≤ a) (nb : 0 ≤ b)
    (first : e*e ≤ 2*a*(1-i)) (second : f*f ≤ 2*b*(1+i))
    (split : a+b ≤ 2-H) : (e+f)*(e+f) ≤ 4*(2-H) := by
  have := merge_errors na nb (by grind) (by grind) first second
  grind

theorem no_contact {s U : R} (energy : s*s ≤ 2*s*U*U) :
    s ≤ 2*U*U := by
  by_cases bad : 2*U*U < s
  · have := mul_pos (show 0 < s by have := sq U; grind) (show 0 < s-2*U*U by grind)
    grind
  · grind

theorem compare_square {x y : R} (nn : 0 ≤ y) (cap : x*x ≤ y*y) : x ≤ y := by
  by_cases bad : y < x
  · have := mul_pos (show 0 < x-y by grind) (show 0 < x+y by grind)
    grind
  · grind

theorem scale {t U : R} (small : 62500*U ≤ 81) (root : t*t=U) :
    250*t ≤ 9 :=
  compare_square (by grind) (by grind)

theorem minor_mass {a b U : R} (single : 1 < 400*(1-a))
    (norm : a+b+U=1) (small : 62500*U ≤ 81) : 3 < 2500*b := by grind

theorem minor_loss {b U e : R} (mass : 3 < 2500*b)
    (u : 0 ≤ U) (small : 62500*U ≤ 81) (cost : e*e ≤ 2*b*U*U) :
    50*e ≤ 3*b := by
  have := mono (show 0 ≤ 62500*U by grind) (show 0 ≤ 62500*U by grind) small small
  have := mul_le_mul_of_nonneg_left (show 5000*U*U ≤ 9*b by grind) (show 0 ≤ b by grind)
  exact compare_square (by grind) (by grind)

theorem mutual_bound {r v b l U s : R} (lv : 0 ≤ v) (rv : v ≤ r)
    (lb : 0 ≤ l) (bl : l ≤ b) (u : 0 ≤ U) (step : 2*s ≤ 2*b*r+U) :
    2*l*v*v*s ≤ b*r*r*(2*l*v+U) := by
  have := mul_le_mul_of_nonneg_left step (mul_nonneg lb (sq v))
  have := mul_le_mul_of_nonneg_left rv (mul_nonneg (mul_nonneg lb (show 0 ≤ b by grind))
    (mul_nonneg lv (show 0 ≤ r by grind)))
  have := mul_le_mul_of_nonneg_right (mono lb (sq v) bl (mono lv lv rv rv)) u
  grind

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

theorem refinement {n N I Jc E J H h R₀ V W a b : R}
    (ic : 0 ≤ I) (jc : 0 ≤ Jc)
    (first : 2*(E*E) ≤ I*(n-H)) (second : 20*(J*J) ≤ Jc*R₀)
    (low : h ≤ H) (rem : R₀ ≤ N-W-V)
    (na : 0 ≤ a) (nb : 0 ≤ b)
    (root : I*(n-h) ≤ 2*(a*a)) (other : Jc*(N-W-V) ≤ 20*(b*b)) :
    E+J ≤ a+b := by
  have := mul_le_mul_of_nonneg_left low ic
  have := mul_le_mul_of_nonneg_left rem jc
  have := compare_square (x := E) (y := a) (by grind) (by grind)
  have := compare_square (x := J) (y := b) nb (by grind)
  grind

theorem strict_rejection {n D H F t u E J err hi : R}
    (split : n ≤ H+F+t*(E+J)) (budget : D+F ≤ n)
    (tu : t ≤ u) (tn : 0 ≤ t) (nn : 0 ≤ E+J)
    (old : E+J ≤ err) (upper : H ≤ hi)
    (reject : hi+u*err < D) : False := by
  have := mono tn nn tu old
  grind


/- The full cube after sending the two distinguished sites to
0 and d by bit complements and axis permutations. The deleted vertex
can be omitted after checking the whole light list. -/
namespace Geometry
abbrev V := Int × Int
def points (d : Nat) := (List.range 8).filter (fun n => n != 0 && n != d)
def proj (d n : Nat) : V :=
  let x : Int := n%2
  let y : Int := n/2%2
  let z : Int := n/4%2
  if d=1 then (y,z) else if d=3 then (x-y,z) else (x-y,x-z)
def same (a b : V) : Bool := a == b || a == (-b.1,-b.2)
def parallel (a b : V) : Bool := a.1*b.2 == a.2*b.1
def step (a b : V) : V := (a.1-b.1,a.2-b.2)
def vectors (d : Nat) := (points d).map (proj d)
def lines (vs : List V) := vs.all (fun v =>
  v != (0,0) && ((vs.filter (same v)).length ≤ 2) &&
  vs.all (fun w => parallel v w == same v w) &&
  vs.any (fun w => !(parallel v w)))
def noDouble (vs : List V) := vs.all (fun v =>
  vs.all (fun w => !(same (2*v.1,2*v.2) w)))
def isolated (vs : List V) := vs.all (fun v => vs.all (fun w =>
  !(same v w) || !(vs.any (same (step v w)))))
def neighbors (vs : List V) := vs.all (fun v => vs.all (fun c =>
  vs.all (fun w => !(same (step v w) c) ||
    (same w (step v c) || same w (v.1+c.1,v.2+c.2)))))
set_option maxRecDepth 4096
set_option maxHeartbeats 4000000
theorem axis_lines : lines (vectors 1) = true := by decide +kernel
theorem face_lines : lines (vectors 3) = true := by decide +kernel
theorem space_lines : lines (vectors 7) = true := by decide +kernel
theorem no_doubling : [1,3,7].all (fun d => noDouble (vectors d)) = true :=
  by decide +kernel
theorem axis_isolated : isolated (vectors 1) = true := by decide +kernel
theorem face_isolated : isolated (vectors 3) = true := by decide +kernel
theorem space_isolated : isolated (vectors 7) = true := by decide +kernel
theorem axis_degree : neighbors (vectors 1) = true := by decide +kernel
theorem face_degree : neighbors (vectors 3) = true := by decide +kernel
theorem space_degree : neighbors (vectors 7) = true := by decide +kernel
end Geometry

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

theorem combine_fractions {H F h k a b j l e f t : R}
    (first : 1=a+h+t*j) (second : 1=b+k+t*l)
    (horiz : H=h+k) (contact : a+b ≤ F+t*(e+f)) :
    2 ≤ H+F+t*((e+f)+(j+l)) := by grind

/-- One iteration of the error update. The pricing and normalized
equations refer to the same fixed law throughout all rounds. -/
theorem update {n N I Jc D H F G a b A t u E J err hi h P
    S T C L Z M W V R₀ x y : R}
    (split : n ≤ H+(a*F+b*G)+t*(E+J))
    (budget : D+(a*F+b*G) ≤ n)
    (na : 0 ≤ a) (nb : 0 ≤ b) (nf : 0 ≤ F) (ng : 0 ≤ G)
    (la : a ≤ A) (lb : b ≤ A) (pa : 0 < A)
    (tu : t ≤ u) (tn : 0 ≤ t) (nn : 0 ≤ E+J)
    (old : E+J ≤ err) (upper : H ≤ hi) (hn : 0 ≤ H)
    (hdef : h ≤ D-u*err ∨ h=0) (pdef : P ≤ n-hi-u*err ∨ P=0)
    (low : 0 ≤ h) (casesN : n=2 ∨ n=3) (horiz : H*H ≤ n*(S*L+2*T*Z))
    (ln : 0 ≤ L) (zn : 0 ≤ Z) (cap : L ≤ C)
    (major : S-T ≤ M) (mn : 0 ≤ M) (tp : 0 < T)
    (test : n*T*W ≤ h*h-n*M*C ∨ W=0) (ratio : A*V=P)
    (rows : R₀+L+2*Z+F+G ≤ N)
    (ic : 0 ≤ I) (jc : 0 ≤ Jc)
    (first : 2*(E*E) ≤ I*(n-H)) (second : 20*(J*J) ≤ Jc*R₀)
    (nx : 0 ≤ x) (ny : 0 ≤ y)
    (root : I*(n-h) ≤ 2*(x*x)) (other : Jc*(N-W-V) ≤ 20*(y*y)) :
    E+J ≤ x+y := by
  have nonneg : 0 ≤ a*F+b*G := by
    have := mul_nonneg na nf
    have := mul_nonneg nb ng
    grind
  obtain ⟨_,hh,pp⟩ := envelope split budget nonneg hn tu tn nn old upper hdef pdef
  have w := horizontal_charge low hh casesN horiz ln zn cap major mn tp test
  have v := unweighted nf ng la lb pp pa ratio
  exact refinement ic jc first second hh (remaining rows w v) nx ny root other


/- Singleton improvement. The three selected singleton rows
must pay for both contact costs and loop costs. -/
theorem single_crossing {s f U : R} (s0 : 0 ≤ s) (f1 : f ≤ 1)
    (light : (s-f)*(s-f) ≤ 2*s*U)
    (small : 400*U ≤ 1) : 25*s ≤ 27 := by
  by_cases bad : 27 < 25*s
  · have := mono (show 0 ≤ s-1 by grind) (show 0 ≤ s-1 by grind)
      (show s-1 ≤ s-f by grind) (show s-1 ≤ s-f by grind)
    have := mul_le_mul_of_nonneg_left small s0
    have := mul_pos (show 0 < 25*s-27 by grind) (show 0 < s-1 by grind)
    grind
  · grind

theorem three_square (a b c : R) :
    (a+b+c)*(a+b+c) ≤ 3*(a*a+b*b+c*c) := by
  have := sq (a-b)
  have := sq (b-c)
  have := sq (c-a)
  grind

theorem single_start {E J A R₀ : R}
    (contact : E*E ≤ 6*A) (other : 25*(J*J) ≤ 129*R₀)
    (cap : A ≤ 3) (rows : R₀ ≤ 6) : E+J ≤ 10 := by
  have := compare_square (x := 10*E) (y := 43) (by grind) (by grind)
  have := compare_square (x := 10*J) (y := 56) (by grind) (by grind)
  grind

theorem single_contact {E t A F x : R} (contact : E*E ≤ 6*A)
    (loss : A ≤ F+t*E) (budget : x+F ≤ 2) (floor : 100*x ≥ 99)
    (small : 20*t ≤ 1) (nn : 0 ≤ E) : 10*E ≤ 27 := by
  have := mul_le_mul_of_nonneg_right small nn
  have := sq (10*E-27)
  grind

theorem single_other {E J H t F M R₀ : R}
    (contact : 3 ≤ H+F+t*(E+J)) (loop : H*H ≤ 3*M)
    (rows : R₀+F+M ≤ 6) (other : 25*(J*J) ≤ 129*R₀)
    (tn : 0 ≤ t) (en : 0 ≤ E+J) (small : 20*t ≤ 1) (rough : E+J ≤ 10) :
    10*J ≤ 47 := by
  have := mono (show 0 ≤ 20*t by grind) en small rough
  have := sq (2*H-3)
  exact compare_square (by grind) (by grind)

theorem single_loop {x c : R} (floor : 99 ≤ 100*x)
    (circle : 8*x ≤ c*(8-x*x)) (cn : 0 ≤ c) : 141 ≤ 125*c := by
  have := mono (show (0:R) ≤ 99 by grind) (show (0:R) ≤ 99 by grind) floor floor
  have := mul_le_mul_of_nonneg_left (show 9801 ≤ 10000*x*x by grind) cn
  grind

theorem single_exclusion {E J H t F M R₀ x c A : R}
    (split : 3 ≤ H+F+t*(E+J)) (loop : H*H ≤ 3*M)
    (rows : R₀+F+M ≤ 6) (other : 25*(J*J) ≤ 129*R₀)
    (tn : 0 ≤ t) (en : 0 ≤ E) (jn : 0 ≤ J) (small : 20*t ≤ 1)
    (contact : E*E ≤ 6*A) (cap : A ≤ 3) (rn : R₀ ≤ 6)
    (loss : A ≤ F+t*E) (budget : x+F ≤ 2) (floor : 99 ≤ 100*x)
    (circle : 8*x ≤ c*(8-x*x)) (cn : 0 ≤ c) (total : M+c ≤ 2) : False := by
  have rough := single_start contact other cap rn
  have je := single_other split loop rows other tn (by grind) small rough
  have ee := single_contact contact loss budget floor small en
  have := single_loop floor circle cn
  have := mul_le_mul_of_nonneg_right small (show 0 ≤ E+J by grind)
  have := compare_square (x := 1000*H) (y := 1618) (by grind) (by grind)
  grind

/-- Label totals in units of the second class mass. -/
theorem between_classes {s f U : R} (s0 : 0 ≤ s) (f1 : 8*f ≤ 1)
    (light : (s-f)*(s-f) ≤ 2*s*U)
    (small : 62500*U ≤ 81) : 200*s ≤ 37 := by
  have := crossing s0 (show f ≤ 1 by grind) light small
  have := mul_le_mul_of_nonneg_left small s0
  have := compare_square (x := 100*(s-f)) (y := 6) (by grind) (by grind)
  grind

/-- The first two contact product sums, normalized by their
respective class masses and U. B,C,D are the largest three masses. -/
theorem sparse_products {B C D V U p q : R}
    (total : U=B+C+V) (order : C ≤ B) (pos : 0 < C)
    (vn : 0 ≤ V) (cut : 8*D ≤ C)
    (pn : 0 ≤ p) (first : p*B*U ≤ D*(2*C+V))
    (second : q*C*U ≤ D*(2*B+V)) : 4*(p+q) ≤ 1 := by
  have un : 0 < U := by grind
  have := mul_le_mul_of_nonneg_left order (mul_nonneg pn (show 0 ≤ U by grind))
  have := mul_le_mul_of_nonneg_right cut (show 0 ≤ U by grind)
  have := congrArg (fun x => D*x) total
  by_cases bad : 1 < 4*(p+q)
  · have := mul_lt_mul_of_pos_right bad (mul_pos pos un)
    grind
  · grind

/-- Contributions from own, opposite and remaining classes,
cleared of the row normalization. -/
theorem sparse_partners {B C D U p q : R}
    (pos : 0 < C) (order : C ≤ B) (total : B+C ≤ U)
    (cut : 8*D ≤ C) (small : 62500*U ≤ 81)
    (first : 200*p*B*U ≤ 400*B*U*U+37*C*C+200*D*U)
    (second : 200*q*C*U ≤ 400*C*U*U+37*B*C+200*D*U) :
    20*(p+q) ≤ 9 := by
  have un : 0 < U := by grind
  have nn : 0 ≤ U := by grind
  have cn : 0 ≤ C := by grind
  have b : 200*(p-2*U)*C*U ≤ 37*C*C+200*D*U ∨ p ≤ 2*U := by
    by_cases h : 2*U < p
    · have := mul_le_mul_of_nonneg_left order
        (mul_nonneg (show 0 ≤ p-2*U by grind) nn)
      grind
    · grind
  have := mul_le_mul_of_nonneg_left total cn
  have := mul_le_mul_of_nonneg_right cut nn
  have := mul_le_mul_of_nonneg_right small (mul_nonneg cn nn)
  have := mul_le_mul_of_nonneg_right (show B ≤ U by grind) cn
  have := mul_pos pos un
  by_cases bad : 9 < 20*(p+q)
  · have := mul_lt_mul_of_pos_right bad (mul_pos pos un)
    rcases b with b | b
    · grind
    · have := mul_le_mul_of_nonneg_right b (mul_nonneg cn nn)
      grind
  · grind

theorem sparse_contact {e f p q a b H : R}
    (na : 0 ≤ a) (nb : 0 ≤ b) (np : 0 ≤ p) (nq : 0 ≤ q)
    (first : e*e ≤ 2*a*p) (second : f*f ≤ 2*b*q)
    (cap : 4*(p+q) ≤ 1) (split : a+b ≤ 2-H) :
    2*((e+f)*(e+f)) ≤ 2-H := by
  have := merge_errors na nb np nq first second
  have := mul_le_mul_of_nonneg_left cap (show 0 ≤ a+b by grind)
  grind

theorem combine_costs {j k p q r s : R} (np : 0 ≤ p) (nq : 0 ≤ q)
    (nr : 0 ≤ r) (ns : 0 ≤ s)
    (first : j*j ≤ r*p) (second : k*k ≤ s*q) :
    (j+k)*(j+k) ≤ (r+s)*(p+q) := by
  have := merge_errors (e := 2*j) (g := 2*k) nr ns
    (show 0 ≤ 2*p by grind) (show 0 ≤ 2*q by grind) (by grind) (by grind)
  grind

theorem sparse_other {J R₀ K : R}
    (nn : 0 ≤ R₀) (cap : 20*K ≤ 9) (energy : J*J ≤ R₀*K) :
    20*(J*J) ≤ 9*R₀ := by
  have := mul_le_mul_of_nonneg_right cap nn
  grind

/-- For the third class charge from the first class at most
twice C, and from all remaining classes at most C on average. -/
theorem third_products {B C D U p : R}
    (pos : 0 < D) (un : 0 < U) (cn : 0 ≤ C) (total : B ≤ U)
    (cut : C ≤ 8*D) (third : p*D*U ≤ C*(U+B)) : p ≤ 16 := by
  have := mul_le_mul_of_nonneg_left total cn
  have := mul_le_mul_of_nonneg_right cut (show 0 ≤ U by grind)
  by_cases bad : 16 < p
  · have := mul_lt_mul_of_pos_right bad (mul_pos pos un)
    grind
  · grind

theorem dense_contact {e f a b H : R}
    (na : 0 ≤ a) (nb : 0 ≤ b)
    (pair : e*e ≤ 4*a) (third : f*f ≤ 32*b)
    (split : a+b ≤ 3-H) : (e+f)*(e+f) ≤ 36*(3-H) := by
  have := merge_errors (e := e) (g := f) na nb (show (0:R) ≤ 2 by grind)
    (show (0:R) ≤ 16 by grind) (by grind) (by grind)
  grind

theorem dense_other {p q r i C D : R}
    (pos : 0 < D) (cut : C ≤ 8*D)
    (first : 100*p ≤ 106*(1-i)+1) (second : 100*q ≤ 100+106*i)
    (third : 100*r*D ≤ 206*C) :
    20*(p+q+r) ≤ 372 := by
  have : 100*r ≤ 1648 := by
    by_cases bad : 1648 < 100*r
    · have := mul_lt_mul_of_pos_right bad pos
      grind
    · grind
  grind

theorem sparse_start {E J H R₀ : R}
    (hn : 0 ≤ H) (rn : R₀ ≤ 8)
    (first : 2*(E*E) ≤ 2-H) (second : 20*(J*J) ≤ 9*R₀) : E+J ≤ 3 := by
  have := compare_square (x := E) (y := 1) (by grind) (by grind)
  have := compare_square (x := J) (y := 2) (by grind) (by grind)
  grind

theorem dense_start {E J H R₀ : R}
    (hn : 0 ≤ H) (rn : R₀ ≤ 10)
    (first : E*E ≤ 36*(3-H)) (second : 20*(J*J) ≤ 372*R₀) : E+J ≤ 25 := by
  have := compare_square (x := E) (y := 11) (by grind) (by grind)
  have := compare_square (x := J) (y := 14) (by grind) (by grind)
  grind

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

theorem third_fractions {H F h k l a b c j m o e f g t : R}
    (first : 1=a+h+t*j) (second : 1=b+k+t*m)
    (third : 1=c+l+t*o) (horiz : H=h+k+l)
    (contact : a+b+c ≤ F+t*(e+f+g)) :
    3 ≤ H+F+t*((e+f+g)+(j+m+o)) := by grind

namespace Geometry
/-- Contacts on an edge between distinct light classes can only
come from a third class. The projection takes both signs into account. -/
def thirdOnly (vs : List V) := vs.all (fun u => vs.all (fun v =>
  same u v || !(same (step u v) u || same (step u v) v)))
theorem third_class : [1,3,7].all (fun d => thirdOnly (vectors d)) = true :=
  by decide +kernel
end Geometry

/-- Consequence for the millionth coordinates of #8476 at U ≤ .001. -/
theorem next_product {X Y V x y : R}
    (small : V ≤ 1000) (order : x ≤ X) (sat : x+y ≤ Y)
    (ratio : 1000000*x ≤ X*Y) (pair : 1296 < X+x+V)
    (anchors : 1296 < x+y+V) (single : 2500 < X+x+y+V) :
    148 < X ∧ 296 < Y ∧ 355000 < X*Y := by
  have : 355000 < X*Y := by
    by_cases low : X*Y ≤ 355000
    · have := mul_pos (show 0 < 2*X-591 by grind) (show 0 < 2*Y-591 by grind)
      grind
    · grind
  grind

end PairGeometry
