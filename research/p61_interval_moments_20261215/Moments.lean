import Interval

namespace FirstMoment
open IntervalClip

private def sevenFactors (a : Rat → Rat) : Rat :=
  a 0 * a 2 * a 4 * a 5 * a 6 * a 7 * a 8

private theorem multiply {a b d e : Rat} (ha : 0 ≤ a) (hd : 0 ≤ d)
    (ab : a ≤ b) (de : d ≤ e) : a*d ≤ b*e :=
  Rat.le_trans (Rat.mul_le_mul_of_nonneg_left de ha)
    (Rat.mul_le_mul_of_nonneg_right ab (Rat.le_trans hd de))

private theorem step {c a b u v : Rat} {k : Nat} (hc : 0 ≤ c)
    (p : 0 ≤ a ∧ c^k*a ≤ b) (q : 0 ≤ u ∧ c*u ≤ v) :
    0 ≤ a*u ∧ c^(k+1)*(a*u) ≤ b*v := by
  refine ⟨Rat.mul_nonneg p.1 q.1, ?_⟩
  have t := multiply (Rat.mul_nonneg (Rat.pow_nonneg hc) p.1)
    (Rat.mul_nonneg hc q.1) p.2 q.2
  rw [Rat.pow_succ, show c^k*c*(a*u) = c^k*a*(c*u) by grind]
  exact t

-- A factorwise lower ratio c costs c^14 after squaring.
private theorem squareBound (a : Rat → Rat) {x c d : Rat} (hc : 0 ≤ c)
    (hd : 0 ≤ d) (price : 1 ≤ d*c^14)
    (factors : ∀ i : Rat, i ≤ 8 → 0 ≤ a i ∧ c*a i ≤ x-i) :
    (sevenFactors a)^2 ≤ d*(J x)^2 := by
  have p : 0 ≤ a 0 ∧ c^1*a 0 ≤ x := by
    rw [Rat.pow_one]
    simpa only [show x - 0 = x by grind] using factors 0 (by decide)
  have r := step hc p (factors 2 (by decide))
  have s := step hc r (factors 4 (by decide))
  have t := step hc s (factors 5 (by decide))
  have u := step hc t (factors 6 (by decide))
  have v := step hc u (factors 7 (by decide))
  have b : 0 ≤ sevenFactors a ∧ c^7*sevenFactors a ≤ J x :=
    step hc v (factors 8 (by decide))
  have nn := Rat.mul_nonneg (Rat.pow_nonneg (n:=7) hc) b.1
  have sq := multiply nn nn b.2 b.2
  have first := Rat.mul_le_mul_of_nonneg_right price
    (Rat.pow_nonneg (n:=2) b.1)
  rw [Rat.one_mul] at first
  apply Rat.le_trans first
  rw [Rat.mul_assoc, show c^14*(sevenFactors a)^2 =
    (c^7*sevenFactors a)*(c^7*sevenFactors a) by grind,
    Rat.pow_succ (J x) 1, Rat.pow_one]
  exact Rat.mul_le_mul_of_nonneg_left sq hd

theorem topBound {h z : Rat} (hh : 32 ≤ h) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    h^13 ≤ 64 * W h z := by
  have hn : 0 < n h z := by unfold n; grind
  have hn' : n h z ≤ h := by unfold n; grind
  have h0 : 0 ≤ h := by grind
  have sq := squareBound (fun _ => h) (x:=h) (c:=3/4) (d:=64)
    (by decide +kernel) (by decide) (by decide +kernel) (by intro i hi; grind)
  rw [show sevenFactors (fun _ => h) = h^7 by unfold sevenFactors; grind,
    show (h^7)^2 = h^13*h by grind] at sq
  apply Rat.le_of_mul_le_mul_right _ hn
  unfold W
  rw [Rat.mul_assoc, Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp hn).2.symm]
  exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hn' (Rat.pow_nonneg h0)) sq

theorem nearBound {h z f : Rat} (hh : 32 ≤ h) (hz : 0 ≤ z)
    (w0 : 0 ≤ W h z) (hf : 9*h ≤ 10*f) (fh : f ≤ h) : W h z ≤ 11 * W f z := by
  have hn : 0 < n f z := by unfold n; grind
  have hn' : n f z ≤ n h z := by unfold n; grind
  have nh : 0 < n h z := by unfold n; grind
  have sq := squareBound (fun i => h-i) (x:=f) (c:=13/15) (d:=11)
    (by decide +kernel) (by decide) (by decide +kernel) (by intro i hi; grind)
  rw [show sevenFactors (fun i => h-i) = J h by
    unfold sevenFactors J; simp only [show h - 0 = h by grind]] at sq
  apply Rat.le_of_mul_le_mul_right _ hn
  apply Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hn' w0)
  unfold W
  rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp nh).2.symm,
    Rat.mul_assoc, Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp hn).2.symm]
  exact sq

#print axioms topBound
#print axioms nearBound
end FirstMoment

namespace FirstMoment
open IntervalClip
variable {h z : Rat}

/-- Pointwise comparison. Below 9h/10 the affine lower bound is nonpositive. -/
theorem affine (m : IntervalEnergy.Model h) (hh : 32 ≤ h) (hz : 0 ≤ z) (ht : 0 ≤ W h z)
    (cap : m.f ≤ 2*h)
    (mid : 9*h ≤ 10*m.f → m.f ≤ h → m.w = W m.f z)
    (high : h ≤ m.f → m.w = W h z) :
    (10*m.f - 9*h) * W h z ≤ 11*h * m.w := by
  have pos : 0 ≤ h := by grind
  rcases Rat.le_total (a := 10*m.f) (b := 9*h) with lo | lo
  · have left := Rat.mul_le_mul_of_nonneg_right (show 10*m.f - 9*h ≤ 0 by grind) ht
    have right := Rat.mul_nonneg (show 0 ≤ 11*h by grind) m.hw
    rw [Rat.zero_mul] at left
    exact Rat.le_trans left right
  rcases Rat.le_total (a := m.f) (b := h) with hi | hi
  · have left := Rat.mul_le_mul_of_nonneg_right (show 10*m.f - 9*h ≤ h by grind) ht
    have right := Rat.mul_le_mul_of_nonneg_left (nearBound hh hz ht lo hi) pos
    rw [mid lo hi]
    grind
  · rw [high hi]
    exact Rat.mul_le_mul_of_nonneg_right (by grind) ht

/-- The scalar assumptions are on lift counts and the weights of large models. -/
def Fits (z : Rat) (m : IntervalEnergy.Model h) : Prop :=
  m.f ≤ 2*h ∧ m.n = n m.f z ∧
  (9*h ≤ 10*m.f → m.f ≤ h → m.w = W m.f z) ∧
  (h ≤ m.f → m.w = W h z)

theorem affineSum (es : List (IntervalEnergy.Model h)) (hh : 32 ≤ h) (hz : 0 ≤ z) (ht : 0 ≤ W h z)
    (fits : ∀ m ∈ es, Fits z m) :
    (10*(es.map IntervalEnergy.Model.f).sum - 9*h*(es.length:Rat)) * W h z ≤
      11*h*(es.map IntervalEnergy.Model.w).sum := by
  induction es with
  | nil => simp [Rat.mul_zero]; grind
  | cons e es ih =>
    have info := fits e (List.mem_cons_self ..)
    have rest := ih fun a ha => fits a (List.mem_cons_of_mem _ ha)
    have first := affine e hh hz ht info.1 info.2.2.1 info.2.2.2
    have together := IntervalEnergy.addBounds first rest
    simp only [List.map_cons, List.sum_cons, List.length_cons, Rat.natCast_add,
      Rat.natCast_ofNat]
    grind

theorem acceptance (es : List (IntervalEnergy.Model h)) (hh : 32 ≤ h) (hz : 0 ≤ z) (ht : 0 ≤ W h z)
    (fits : ∀ m ∈ es, Fits z m)
    (mean : 119*h*(es.length:Rat) ≤ 120*(es.map IntervalEnergy.Model.f).sum) :
    (es.length:Rat) * W h z ≤ 12 * (es.map IntervalEnergy.Model.w).sum := by
  have s := affineSum es hh hz ht fits
  have a := Rat.mul_le_mul_of_nonneg_right mean ht
  apply Rat.le_of_mul_le_mul_left _ (show 0 < 11*h by grind)
  grind

#print axioms affine
#print axioms affineSum
#print axioms acceptance
end FirstMoment

namespace FirstMoment
open IntervalClip

variable {h z r d : Rat}

theorem rows {ms es} (matchRows : Cold.Match h r d ms es)
    (hz' : z ≤ 1) (fits : ∀ m ∈ es, Fits z m) :
    Cold.total ms (fun m => m.rows * m.mass) ≤
      (h+2) * Cold.total ms Cold.Model.mass := by
  induction matchRows with
  | nil => simp [Cold.total, Rat.mul_zero]
  | @cons a e xs es _ same _ _ ih =>
    have info := fits e (List.mem_cons_self ..)
    have rest := ih fun m hm => fits m (List.mem_cons_of_mem _ hm)
    have maxRow : a.rows ≤ h+2 := by
      rw [same, info.2.1]
      unfold n
      have bound := info.1
      grind
    have top := Rat.mul_le_mul_of_nonneg_right maxRow a.nn.1
    change a.rows * a.mass + Cold.total xs _ ≤ (h+2)*(a.mass + Cold.total xs _)
    rw [Rat.mul_add]
    exact IntervalEnergy.addBounds top rest

theorem rowScale (b : Cold.Book) {es} (pairs : Cold.Match h r d b.models es)
    (hh : 32 ≤ h) (hz' : z ≤ 1) (fits : ∀ m ∈ es, Fits z m) :
    Cold.count b ≤ (Cold.generous:Rat) * (h+1) := by
  have row := rows pairs hz' fits
  have mass := Rat.mul_le_mul_of_nonneg_left b.massOK (show 0 ≤ h+2 by grind)
  have step := Rat.mul_le_mul_of_nonneg_right
    (show (2:Rat) ≤ (Cold.generous:Rat) by decide) (show 0 ≤ h+1 by grind)
  exact Rat.le_trans row (Rat.le_trans mass (by grind))

theorem setupFactor {amount cap factor : Rat} (pos : 0 < cap)
    (fit : cap ≤ 12*amount) (price : factor*amount ≤ cap) :
    factor ≤ 12 := by
  apply Rat.le_of_mul_le_mul_right _ (show 0 < amount by grind)
  exact Rat.le_trans price fit

theorem setupPrice {c t : Rat} (b : Cold.Book) (hh : 32 ≤ h) (hc : 0 ≤ c) (ht : 0 ≤ t)
    (price : b.test ≤ c*(h+1)*t) (fac : b.factor ≤ 12) :
    b.test * b.factor ≤ c*(h+1)^2*t := by
  have bound := Rat.mul_le_mul_of_nonneg_left fac b.testOK
  have twelve := Rat.mul_le_mul_of_nonneg_right price (by decide : (0:Rat) ≤ 12)
  have base := Rat.mul_nonneg (Rat.mul_nonneg hc (show 0 ≤ h+1 by grind)) ht
  have grow := Rat.mul_le_mul_of_nonneg_left (show 12 ≤ h+1 by grind) base
  grind

#print axioms rows
#print axioms rowScale
#print axioms setupFactor
#print axioms setupPrice
end FirstMoment

namespace FirstMoment
open IntervalClip

/-- Arithmetic assumptions before estimating the acceptance probability
or expected row and draw counts. -/
def Conditions (b : Cold.Book) (h r c t z R : Rat)
    (es : List (IntervalEnergy.Model h)) : Prop :=
  32 ≤ h ∧ 0 ≤ r ∧ 0 ≤ c ∧ 0 ≤ t ∧ 0 ≤ z ∧ z ≤ 1 ∧
  0 ≤ R ∧ r ≤ 256*h^7 ∧ R ≤ 28*4^7*h^7 ∧
  es ≠ [] ∧ (∀ m ∈ es, Fits z m) ∧
  119*h*(es.length:Rat) ≤ 120*(es.map IntervalEnergy.Model.f).sum ∧
  (es.map IntervalEnergy.Model.R).sum ≤ (es.length:Rat)*R ∧
  Cold.Match h r (es.map IntervalEnergy.Model.w).sum b.models es ∧
  b.factor*(es.map IntervalEnergy.Model.w).sum ≤ (es.length:Rat)*W h z ∧
  b.test ≤ c*(h+1)*t ∧ b.once ≤ c*(h+1)^2*t ∧
  b.prices.draw ≤ c*(h+1)*t ∧ b.prices.witness ≤ c*(h+1)*t ∧
  b.prices.matrix ≤ c*(h+1)^2*t ∧ b.prices.verify ≤ c*(h+1)^2*t

theorem weightFloor {h z : Rat} (hh : 32 ≤ h) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    0 < W h z ∧ 0 < W h z / 12 ∧ h^13 ≤ 4^14*(W h z / 12) := by
  have bound := topBound hh hz hz'
  have pos := Rat.pow_pos (n:=13) (show 0 < h by grind)
  have wp : 0 < W h z := by grind
  have eq := Rat.div_mul_cancel (a:=W h z) (show (12:Rat) ≠ 0 by decide)
  have large : (768:Rat) ≤ 4^14 := by decide +kernel
  have small : 0 < W h z / 12 := by grind
  exact ⟨wp, small, Rat.le_trans (show h^13 ≤ 768*(W h z / 12) by grind)
    (Rat.mul_le_mul_of_nonneg_right large (Rat.le_of_lt small))⟩

theorem assemble {b : Cold.Book} {h r c t z R : Rat} {es}
    (input : Conditions b h r c t z R es) :
    Nonempty (Cold.Inputs b h r c Cold.generous t) := by
  obtain ⟨hh,hr,hc,ht,hz,hz',hR,ord,res,hne,fits,mean,avg,pairs,fac,
    price,once,draw,extra,mat,v⟩ := input
  have nonneg : 0 ≤ h := by grind
  obtain ⟨wp,small,scale⟩ := weightFloor hh hz hz'
  have bound := acceptance es hh hz (Rat.le_of_lt wp) fits mean
  have size : 0 < (es.length:Rat) := Rat.natCast_pos.mpr (by cases es <;> simp_all)
  have setup := setupFactor (Rat.mul_pos size wp) bound fac
  have mass : (es.length:Rat)*(W h z / 12) ≤ (es.map IntervalEnergy.Model.w).sum := by
    have eq := Rat.div_mul_cancel (a:=W h z) (show (12:Rat) ≠ 0 by decide)
    apply Rat.le_of_mul_le_mul_right _ (show (0:Rat) < 12 by decide)
    rw [Rat.mul_assoc, eq, Rat.mul_comm _ (12:Rat)]
    exact bound
  exact ⟨⟨es, W h z / 12, R, nonneg, hr, hc, (by decide), ht, hne, small, hR, mass,
    avg, pairs, Cold.energyScale nonneg hr ord res scale, rowScale b pairs hh hz' fits,
    once, setupPrice b hh hc ht price setup, draw, extra, mat, v⟩⟩

theorem uniform (k c : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ (b : Cold.Book) (r z R : Rat) (es : List (IntervalEnergy.Model h)),
        Conditions b h r c (((L+1 : Nat) : Rat)^k) z R es →
        ∃ upper : Nat, Cold.work b ≤ (upper : Rat) ∧ upper^3 ≤ K*p := by
  obtain ⟨K, w⟩ := Cold.uniform k c Cold.generous
  refine ⟨K, ?_⟩
  intro h p L hh hp hL b r z R es a
  obtain ⟨charges⟩ := assemble a
  exact w h p L hh hp hL b r charges

theorem p61 (k c : Nat) :
    ∃ K : Nat, ∀ (b : Cold.Book) (R : Rat) (es : List (IntervalEnergy.Model 420)),
      Conditions b 420 2305843010027268529 c ((62:Rat)^k) 1 R es →
      ∃ upper : Nat, Cold.work b ≤ (upper : Rat) ∧ upper^3 ≤ K*(2^61-1) := by
  obtain ⟨K, w⟩ := uniform k c
  exact ⟨K, fun b R es => w 420 (2^61-1) 61 (by decide) IntervalLength.p61.1
    (by decide) b 2305843010027268529 1 R es⟩

#print axioms weightFloor
#print axioms assemble
#print axioms uniform
#print axioms p61
end FirstMoment

namespace MomentDual
open Cold

variable {α : Type} {a b c μ V t : Rat} {X T B w : α → Rat} {xs : List α}

/-- Average the residual inequality with nonnegative masses. -/
theorem integrate
    (nonneg : ∀ i ∈ xs, 0 ≤ w i)
    (point : ∀ i ∈ xs, T i - t*B i ≤ a+b*X i+c*(X i)^2) :
    total xs (fun i => w i*T i) - t*total xs (fun i => w i*B i) ≤
      a*total xs w + b*total xs (fun i => w i*X i) +
        c*total xs (fun i => w i*(X i)^2) := by
  induction xs with
  | nil => simp [total, Rat.mul_zero]; grind
  | cons x xs ih =>
    have head := Rat.mul_le_mul_of_nonneg_left
      (point x (List.mem_cons_self ..)) (nonneg x (List.mem_cons_self ..))
    have tail := ih (fun i hi => nonneg i (List.mem_cons_of_mem _ hi))
      (fun i hi => point i (List.mem_cons_of_mem _ hi))
    have both := IntervalEnergy.addBounds head tail
    simp only [total, List.map_cons, List.sum_cons] at both ⊢
    grind

/-- The signed first-moment premise selects the appropriate end of the
allowed interval, using its upper end for b positive and lower otherwise. -/
theorem ratio
    (nonneg : ∀ i ∈ xs, 0 ≤ w i) (norm : total xs w = 1)
    (point : ∀ i ∈ xs, T i - t*B i ≤ a+b*X i+c*(X i)^2)
    (first : b*total xs (fun i => w i*X i) ≤ b*μ)
    (second : total xs (fun i => w i*(X i)^2) ≤ V)
    (pos : 0 ≤ c) (cap : a+b*μ+c*V ≤ 0)
    (den : 0 < total xs (fun i => w i*B i)) :
    total xs (fun i => w i*T i) / total xs (fun i => w i*B i) ≤ t := by
  have s := integrate nonneg point
  rw [norm, Rat.mul_one] at s
  have limits := IntervalEnergy.addBounds first (Rat.mul_le_mul_of_nonneg_left second pos)
  apply Rat.le_of_mul_le_mul_right _ den
  rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp den).2.symm]
  grind

#print axioms integrate
#print axioms ratio
end MomentDual
