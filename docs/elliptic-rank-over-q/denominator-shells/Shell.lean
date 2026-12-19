import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.SetTheory.Cardinal.Finite
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! Counting rational points at an exact denominator depth. -/
namespace EllipticRank.Shell

/-- A bounded multiple of the second coefficient is never a bounded
signed residue at the scale used in the pigeonhole argument. -/
def Separated (N J a : ℕ) :=
  ∀ i j : ℕ, i ≤ J → j ≤ J → i ≠ j → a*j % N ≤ a*i % N →
    J*J ≤ a*i % N - a*j % N

theorem small_shift {N J W a : ℕ} (hj : 0 < J) (hw : 0 < W)
    (hn : N = J*W) (sep : Separated N J a) (t : ℕ) (ht : t < N) :
    ∃ x y z : ℕ, x ≤ W ∧ y ≤ W ∧ z ≤ W ∧
      (x : ZMod N) + a*y = t + (a : ZMod N)*z := by
  have pos : 0 < N := hn.symm ▸ Nat.mul_pos hj hw
  let f : Fin (J+1) → Fin J := fun i =>
    ⟨a*i.val % N / W, (Nat.div_lt_iff_lt_mul hw).mpr (hn ▸ Nat.mod_lt _ pos)⟩
  obtain ⟨i,j,hij,hf⟩ := Fintype.exists_ne_map_eq_of_card_lt f (by simp)
  have pair : ∃ u v : ℕ, u ≤ J ∧ v ≤ J ∧ u ≠ v ∧
      a*v % N ≤ a*u % N ∧ a*u % N / W = a*v % N / W := by
    have hne : i.val ≠ j.val := fun e => hij (Fin.ext e)
    have eq : a*i.val % N / W = a*j.val % N / W := congrArg Fin.val hf
    rcases le_total (a*j.val % N) (a*i.val % N) with h | h
    · exact ⟨i.val,j.val,by omega,by omega,hne,h,eq⟩
    · exact ⟨j.val,i.val,by omega,by omega,hne.symm,h,eq.symm⟩
  obtain ⟨u,v,hu,hv,ne,ord,eq⟩ := pair
  let d := a*u % N - a*v % N
  have low : J*J ≤ d := sep u v hu hv ne ord
  have dp := lt_of_lt_of_le (Nat.mul_pos hj hj) low
  have small : d < W := by
    have em := Nat.mod_add_div (a*u % N) W
    rw [eq] at em
    have en := Nat.mod_add_div (a*v % N) W
    have lm := Nat.mod_lt (a*u % N) hw
    unfold d
    omega
  let m := t / d
  have l : m*J ≤ W := by
    have lt : m*d < J*W := (Nat.div_mul_le_self t d).trans_lt (ht.trans_eq hn)
    have h : m*J*J < W*J := by
      rw [mul_comm W, mul_assoc m]
      exact (Nat.mul_le_mul_left m low).trans_lt lt
    exact (lt_of_mul_lt_mul_right h (Nat.zero_le _)).le
  refine ⟨t % d, m*u, m*v, (Nat.mod_lt _ dp).le.trans small.le,
    (Nat.mul_le_mul_left m hu).trans l, (Nat.mul_le_mul_left m hv).trans l, ?_⟩
  have e : (d : ZMod N) + a*v = a*u := by
    have h : d + a*v % N = a*u % N := Nat.sub_add_cancel ord
    have hh := congrArg (fun x : ℕ => (x : ZMod N)) h
    simpa using hh
  have ht' : (↑(t%d) : ZMod N) + d*m = t := by
    rw [← Nat.cast_mul,← Nat.cast_add,Nat.mod_add_div]
  rw [Nat.cast_mul,Nat.cast_mul,← ht']
  linear_combination -(m : ZMod N) * e

/-- No approximation-rate hypothesis is required. Fix the grid denominator
first, then separate its finitely many possible short relations. -/
theorem eventual_dist {G : Type} [AddCommGroup G] {M : ℕ → ℕ}
    (q : ∀ n, G →+ ZMod (M n)) (P Q : G)
    (indep : ∀ i j b : ℕ, i ≠ j → i • Q ≠ j • Q + b • P)
    (separate : ∀ x y, x ≠ y → ∃ k, ∀ n ≥ k, q n x ≠ q n y) (J : ℕ) :
    ∃ k, ∀ n ≥ k, ∀ i j b : ℕ, i ≤ J → j ≤ J → b < J*J → i ≠ j →
      q n (i • Q) ≠ q n (j • Q + b • P) := by
  classical
  let T := Fin (J+1) × Fin (J+1) × Fin (J*J)
  have one (t : T) : ∃ k, ∀ n ≥ k, t.1.val ≠ t.2.1.val →
      q n (t.1.val • Q) ≠ q n (t.2.1.val • Q + t.2.2.val • P) := by
    by_cases e : t.1.val = t.2.1.val
    · exact ⟨0,fun _ _ h => (h e).elim⟩
    obtain ⟨k,hk⟩ := separate _ _ (indep _ _ t.2.2.val e)
    exact ⟨k,fun n hn _ => hk n hn⟩
  choose k hk using one
  refine ⟨Finset.univ.sup k, ?_⟩
  intro n hn i j b hi hj hb ne
  let t : T := (⟨i,by omega⟩,⟨j,by omega⟩,⟨b,hb⟩)
  exact hk t n ((Finset.le_sup (f := k) (Finset.mem_univ t)).trans hn) ne

section Count
variable {G : Type} [AddCommGroup G] {N : ℕ} [NeZero N]

/-- Represent every local label using small integer coefficients on two points. -/
theorem translates (q : G →+ ZMod N) (P Q : G) {J W a : ℕ}
    (p1 : q P = 1) (qa : q Q = a)
    (hj : 0 < J) (hw : 0 < W) (hn : N = J*W) (sep : Separated N J a)
    (ok : G → Prop)
    (fits : ∀ x y z : ℕ, x ≤ W → y ≤ W → z ≤ W → ok (x • P + y • Q - z • Q)) :
    ∀ t : ZMod N, ∃ g, q g = t ∧ ok g := by
  intro t
  obtain ⟨x,y,z,hx,hy,hz,h⟩ := small_shift hj hw hn sep t.val (ZMod.val_lt t)
  refine ⟨_,?_,fits x y z hx hy hz⟩
  rw [map_sub,map_add,map_nsmul,map_nsmul,map_nsmul,p1,qa]
  rw [nsmul_eq_mul,nsmul_eq_mul,nsmul_eq_mul,mul_one,
    mul_comm (y : ZMod N),mul_comm (z : ZMod N),sub_eq_iff_eq_add]
  rwa [ZMod.natCast_zmod_val] at h

/-- Compare a single residue class inside a ball to two unrestricted balls. -/
theorem cell_bounds (q : G →+ ZMod N) (c : ZMod N)
    (L C U : Set G) (hc : C.Finite) (hu : U.Finite)
    (fiber : ∀ x ∈ C, q x = c)
    (shifts : ∀ t : ZMod N, ∃ g, q g = t ∧
      (∀ x ∈ L, q x = t+c → x-g ∈ C) ∧ (∀ x ∈ C, g+x ∈ U)) :
    Nat.card L ≤ N * Nat.card C ∧ N * Nat.card C ≤ Nat.card U := by
  classical
  choose s hs using shifts
  let _ : Finite C := hc
  let _ : Finite U := hu
  let f : ZMod N × C → U := fun p => ⟨s p.1 + p.2.val,(hs p.1).2.2 _ p.2.property⟩
  have fi : Function.Injective f := by
    rintro ⟨t,x⟩ ⟨u,y⟩ h
    have he : s t + x.val = s u + y.val := congrArg Subtype.val h
    have hq := congrArg q he
    rw [map_add,map_add,(hs t).1,(hs u).1,fiber x.val x.property,fiber y.val y.property] at hq
    have ht := add_right_cancel hq
    subst u
    exact Prod.ext rfl (Subtype.ext (add_left_cancel he))
  let tag : L → ZMod N := fun x => q x.val - c
  let j : L → ZMod N × C := fun x =>
    (tag x,⟨x.val - s (tag x),(hs (tag x)).2.1 _ x.property (sub_add_cancel _ _).symm⟩)
  have ji : Function.Injective j := by
    intro x y he
    have ht : tag x = tag y := congrArg Prod.fst he
    have hv : x.val - s (tag x) = y.val - s (tag y) :=
      congrArg (fun p : ZMod N × C => p.2.val) he
    rw [ht] at hv
    exact Subtype.ext (sub_left_inj.mp hv)
  have l := Nat.card_le_card_of_injective j ji
  have u := Nat.card_le_card_of_injective f fi
  rw [Nat.card_prod,Nat.card_zmod] at l u
  exact ⟨l,u⟩

omit [NeZero N] in
/-- The separation needed for small shifts follows by distinguishing
only finitely many nonzero linear combinations of two generators. -/
theorem separation (q : G →+ ZMod N) (P Q : G) {a J : ℕ}
    (p1 : q P = 1) (qa : q Q = a)
    (dist : ∀ i j b : ℕ, i ≤ J → j ≤ J → b < J*J → i ≠ j →
      q (i • Q) ≠ q (j • Q + b • P)) : Separated N J a := by
  intro i j hi hj ne ord
  by_contra! bad
  apply dist i j _ hi hj bad ne
  rw [map_add,map_nsmul,map_nsmul,map_nsmul,p1,qa,nsmul_eq_mul,nsmul_eq_mul,
    nsmul_eq_mul,mul_one,Nat.cast_sub ord]
  simp
  ring

/-- A height cut inside one local class, bracketed by unrestricted sets.
The margins only need to absorb small combinations of P and Q. -/
structure Window (G : Type) [AddCommGroup G] (N : ℕ) where
  q : G →+ ZMod N
  P : G
  Q : G
  a : ℕ
  J : ℕ
  W : ℕ
  c : ZMod N
  L : Set G
  C : Set G
  U : Set G
  p1 : q P = 1
  qa : q Q = a
  hj : 0 < J
  hw : 0 < W
  factor : N = J*W
  dist : ∀ i j b : ℕ, i ≤ J → j ≤ J → b < J*J → i ≠ j →
    q (i • Q) ≠ q (j • Q + b • P)
  finiteC : C.Finite
  finiteU : U.Finite
  fiber : ∀ x ∈ C, q x = c
  margin : ∀ x y z : ℕ, x ≤ W → y ≤ W → z ≤ W →
    let g := x • P + y • Q - z • Q
    (∀ u ∈ L, q (u-g) = c → u-g ∈ C) ∧ (∀ u ∈ C, g+u ∈ U)

theorem Window.bounds (w : Window G N) :
    Nat.card w.L ≤ N * Nat.card w.C ∧ N * Nat.card w.C ≤ Nat.card w.U := by
  have sep := separation w.q w.P w.Q w.p1 w.qa w.dist
  let ok (g : G) := (∀ u ∈ w.L, w.q (u-g) = w.c → u-g ∈ w.C) ∧
    (∀ u ∈ w.C, g+u ∈ w.U)
  apply cell_bounds w.q w.c w.L w.C w.U w.finiteC w.finiteU w.fiber
  intro t
  obtain ⟨g,hg,hL,hU⟩ :=
    translates w.q w.P w.Q w.p1 w.qa w.hj w.hw w.factor sep ok w.margin t
  refine ⟨g,hg,fun x hx e => hL x hx ?_,hU⟩
  rw [map_sub,hg,e,add_comm,add_sub_cancel_right]

/-- A pair of unrestricted growth comparisons decides the rank threshold
from the counts at a single scale. N labels suffice for the half-points
and 2N for the points being halved. -/
theorem threshold (half : Window G N) (full : Window G (2*N)) (r B : ℕ)
    (pos : 0 < Nat.card half.L)
    (hi : 5 * Nat.card full.U ≤ 6 * 2^r * Nat.card half.L)
    (lo : 5 * 2^r * Nat.card half.U ≤ 6 * Nat.card full.L) :
    r ≤ B ↔ 4 * Nat.card full.C ≤ 3 * 2^B * Nat.card half.C := by
  obtain ⟨hL,hU⟩ := half.bounds
  obtain ⟨fL,fU⟩ := full.bounds
  have hn : 0 < N := Nat.pos_of_ne_zero (NeZero.ne N)
  have hp : 0 < N * Nat.card half.C := pos.trans_le hL
  constructor
  · intro le
    have e := calc
      5 * (2*N*Nat.card full.C) ≤ 5 * Nat.card full.U := Nat.mul_le_mul_left _ fU
      _ ≤ 6 * 2^r * Nat.card half.L := hi
      _ ≤ 6 * 2^B * (N * Nat.card half.C) := Nat.mul_le_mul
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) le)) hL
    apply Nat.le_of_mul_le_mul_left _ hn
    nlinarith only [e,Nat.zero_le (2^B * (N * Nat.card half.C))]
  · intro test
    by_contra! h
    have e := calc
      5 * 2^(B+1) * (N * Nat.card half.C) ≤ 5 * 2^r * Nat.card half.U := Nat.mul_le_mul
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) h)) hU
      _ ≤ 6 * Nat.card full.L := lo
      _ ≤ 6 * (2*N*Nat.card full.C) := Nat.mul_le_mul_left _ fL
    rw [pow_succ] at e
    have strict := Nat.mul_pos (show 0 < 2^B from Nat.pow_pos (by decide)) hp
    nlinarith only [e,Nat.mul_le_mul_left N test,strict]

end Count

def cubic (A B x : ℚ) := x^3 + A*x + B
def quartic (A B x u : ℚ) :=
  u^4 - 2*A*u^2 - 8*B*u + A^2 - 4*x*cubic A B u

/-- Recover the ordinate of a rational half from a rational quartic root. -/
theorem half_ordinate (A B x y u : ℚ) (onCurve : y^2 = cubic A B x)
    (ny : y ≠ 0) (root : quartic A B x u = 0) :
    ∃ w : ℚ, w^2 = cubic A B u ∧ 2*w*y = (3*u^2+A)*(u-x) - 2*cubic A B u := by
  let c := (3*u^2+A)*(u-x) - 2*cubic A B u
  have e : c^2 = 4*y^2*cubic A B u := by
    rw [onCurve]
    unfold c
    unfold quartic cubic at root
    unfold cubic
    linear_combination (u-x)^2 * root
  refine ⟨c/(2*y), ?_,?_⟩
  · rw [div_pow,e]
    field_simp
    ring
  · change 2*(c/(2*y))*y = c
    field_simp

theorem root_iff (A B x y u : ℚ) (onCurve : y^2 = cubic A B x) (ny : y ≠ 0)
    (smooth : cubic A B u = 0 → 3*u^2+A ≠ 0) :
    quartic A B x u = 0 ↔ ∃ w : ℚ, w ≠ 0 ∧ w^2 = cubic A B u ∧
      4*w^2*(x+2*u) = (3*u^2+A)^2 ∧ 2*w*y = (3*u^2+A)*(u-x) - 2*w^2 := by
  have id : (3*u^2+A)^2 - 4*cubic A B u*(x+2*u) = quartic A B x u := by
    unfold quartic cubic
    ring
  constructor
  · intro root
    obtain ⟨w,hw,hy⟩ := half_ordinate A B x y u onCurve ny root
    have eq := sub_eq_zero.mp (id.trans root)
    refine ⟨w,?_,hw,by rw [hw,eq],by rw [hw]; exact hy⟩
    intro z
    have h : cubic A B u = 0 := by rw [← hw,z]; norm_num
    rw [h] at eq
    exact (pow_ne_zero 2 (smooth h)) (by simpa using eq)
  · rintro ⟨w,_,hw,h,_⟩
    rw [← id,← hw,h,sub_self]

structure Model where
  A : ℤ
  B : ℤ
  nonsingular : 4*A^3+27*B^2 ≠ 0

/-- Exact depth n means the reduced denominator of x has valuation 2n. -/
def depth (x : ℚ) (n : ℕ) :=
  2^(2*n) ∣ x.den ∧ ¬ 2^(2*n+1) ∣ x.den

def points (E : Model) (n : ℕ) : Set (ℚ × ℚ) :=
  {p | p.2^2 = cubic E.A E.B p.1 ∧ depth p.1 n ∧
    max p.1.num.natAbs p.1.den ≤ 2^(4^n : ℕ)}

def successes (E : Model) (n : ℕ) : Set (ℚ × ℚ) :=
  {p | p ∈ points E n ∧ ∃ u, quartic E.A E.B p.1 u = 0 ∧ depth u (n-1)}

def passes (E : Model) (B n : ℕ) :=
  4 * Nat.card (points E n) ≤ 3 * 2^B * Nat.card (successes E n)

/-- Arithmetic input for one sufficiently large n. Only unrestricted
height counts enter the growth estimates. -/
structure Stage (E : Model) (r n K : ℕ) where
  G : Type
  group : AddCommGroup G
  N : ℕ
  nz : NeZero N
  half : @Window G group N
  full : @Window G group (2*N)
  points_eq : Nat.card (points E n) = Nat.card full.C
  halves_eq : Nat.card (successes E n) = Nat.card half.C
  pos : 0 < Nat.card half.L
  hi : K * Nat.card full.U ≤ (K+1) * 2^r * Nat.card half.L
  lo : K * 2^r * Nat.card half.U ≤ (K+1) * Nat.card full.L

def Realized (E : Model) (r : ℕ) := ∀ K : ℕ, 1 ≤ K → ∃ n₀, ∀ n ≥ n₀,
  (r ≤ 1 ∧ Nat.card (points E n) = Nat.card (successes E n)) ∨
  Nonempty (Stage E r n K)

/-- The two inequalities express convergence of the fraction of successes
to 2 / 2^r without division or an assumed lower bound on the sample size. -/
theorem fraction (E : Model) (r : ℕ) (hr : 2 ≤ r) (h : Realized E r)
    (K : ℕ) (hk : 1 ≤ K) :
    ∃ m, ∀ n ≥ m,
      0 < Nat.card (successes E n) ∧
      K * 2 * Nat.card (points E n) ≤ (K+1) * 2^r * Nat.card (successes E n) ∧
      K * 2^r * Nat.card (successes E n) ≤ (K+1) * 2 * Nat.card (points E n) := by
  obtain ⟨m,hm⟩ := h K hk
  refine ⟨m,fun n hn => ?_⟩
  rcases hm n hn with low | hs
  · exact False.elim ((not_lt_of_ge low.1) hr)
  obtain ⟨w⟩ := hs
  let _ := w.group
  let _ := w.nz
  have nz : 0 < w.N := Nat.pos_of_ne_zero (NeZero.ne w.N)
  obtain ⟨a,b⟩ := w.half.bounds
  obtain ⟨c,d⟩ := w.full.bounds
  rw [w.points_eq,w.halves_eq]
  refine ⟨Nat.pos_of_mul_pos_left (w.pos.trans_le a),?_,?_⟩
  · apply Nat.le_of_mul_le_mul_left _ nz
    have e := (Nat.mul_le_mul_left K d).trans (w.hi.trans
      (Nat.mul_le_mul_left ((K+1)*2^r) a))
    simpa only [mul_assoc,mul_left_comm,mul_comm] using e
  · apply Nat.le_of_mul_le_mul_left _ nz
    have e := (Nat.mul_le_mul_left (K*2^r) b).trans (w.lo.trans
      (Nat.mul_le_mul_left (K+1) c))
    simpa only [mul_assoc,mul_left_comm,mul_comm] using e

theorem criterion (E : Model) (r B : ℕ) (hb : 1 ≤ B) (h : Realized E r) :
    ∃ n₀, ∀ n ≥ n₀, (r ≤ B ↔ passes E B n) := by
  obtain ⟨m,hm⟩ := h 5 (by decide)
  refine ⟨m,fun n hn => ?_⟩
  unfold passes
  rcases hm n hn with ⟨hr,he⟩ | hs
  · rw [he]
    have le : 4 ≤ 3 * 2^B := by
      have := Nat.pow_le_pow_right (show 0 < 2 by decide) hb
      omega
    exact iff_of_true (hr.trans hb) (Nat.mul_le_mul_right _ le)
  · obtain ⟨w⟩ := hs
    let _ := w.group
    let _ := w.nz
    rw [w.points_eq,w.halves_eq]
    exact threshold w.half w.full r B w.pos w.hi w.lo

theorem uniform_iff (rank : Model → ℕ) (h : ∀ E, Realized E (rank E))
    (B : ℕ) (hb : 1 ≤ B) :
    (∀ E, rank E ≤ B) ↔ ∀ E, ∀ m, ∃ n ≥ m, passes E B n := by
  constructor
  · intro ub E m
    obtain ⟨k,hk⟩ := criterion E _ B hb (h E)
    exact ⟨max m k,le_max_left _ _,(hk _ (le_max_right _ _)).mp (ub E)⟩
  · intro test E
    obtain ⟨k,hk⟩ := criterion E _ B hb (h E)
    obtain ⟨n,hn,p⟩ := test E k
    exact (hk n hn).mpr p

end EllipticRank.Shell
