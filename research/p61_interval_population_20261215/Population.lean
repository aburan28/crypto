import Adaptive
import Moments

/-! Expected event charges for the full and retained populations. -/
namespace Population
open Flow (Chance)
open IntervalEnergy (addBounds)

theorem enough (s : Chance) {x : Rat} (hx : 0 ≤ x) : x ≤ x / s.val := by
  have h := Rat.mul_le_mul_of_nonneg_left s.le (Flow.Price.per s hx)
  rw [Flow.Price.cancel, Rat.mul_one] at h
  exact h

theorem twice (s : Chance) {x : Rat} (hx : 0 ≤ x) (hs : 1 ≤ 2*s.val) :
    x / s.val ≤ 2*x := by
  have h := Rat.mul_le_mul_of_nonneg_left hs (Flow.Price.per s hx)
  rw [Rat.mul_one, Rat.mul_comm 2, ← Rat.mul_assoc, Flow.Price.cancel, Rat.mul_comm x] at h
  exact h

/-- Base is charged at every start, extra at every exit. These are
accounting prices and need not be the two conditional running times. -/
def trial (s : Chance) (x d e : Rat) (hx : 0 ≤ x) (hd : 0 ≤ d) (he : 0 ≤ e) :
    Cold.Trial where
  starts := x / s.val
  exits := x
  failed := (x / s.val - x)*d
  passed := x*(d+e)
  good := ⟨hx, enough s hx, Rat.mul_nonneg
    ((Rat.le_iff_sub_nonneg _ _).mp (enough s hx)) hd,
    Rat.mul_nonneg hx (Rat.add_nonneg hd he)⟩

variable {x d e : Rat}

theorem valid (s : Chance) (hx : 0 ≤ x) (hd : 0 ≤ d) (he : 0 ≤ e)
    (mult : Rat) (h : x / s.val ≤ mult*x) :
    Cold.Valid [trial s x d e hx hd he] mult d e := by
  intro t ht
  rw [List.mem_singleton] at ht
  subst t
  refine ⟨h,?_⟩
  change (x / s.val - x)*d + x*(d+e) ≤ d*(x/s.val) + e*x
  grind

theorem paid (s : Chance) (hx : 0 ≤ x) (hd : 0 ≤ d) (he : 0 ≤ e) :
    Cold.spent [trial s x d e hx hd he] = (x/s.val)*d + x*e := by
  change (x/s.val - x)*d + x*(d+e) + 0 = _
  grind

theorem starts (s : Chance) (hx : 0 ≤ x) (hd : 0 ≤ d) (he : 0 ≤ e) :
    Cold.entered [trial s x d e hx hd he] = x/s.val := Rat.add_zero _
theorem exits (s : Chance) (hx : 0 ≤ x) (hd : 0 ≤ d) (he : 0 ≤ e) :
    Cold.completed [trial s x d e hx hd he] = x := Rat.add_zero _

structure Fees where
  once : Rat
  test : Rat
  price : Cold.Prices
  initNN : 0 ≤ once
  testNN : 0 ≤ test

def Fees.event (u : Fees) : Flow.Price where
  test := u.test
  draw := fun m => u.price.draw + m.hit.val*u.price.witness
  attempt := fun _ => u.price.matrix
  check := fun _ => u.price.verify
  nn := ⟨u.testNN,fun m => ⟨Rat.add_nonneg u.price.hd
    (Rat.mul_nonneg m.hit.nn u.price.hw),u.price.hm,u.price.hv⟩⟩

def blocks (m : Flow.Model) := m.weight / m.exit.val
def hits (m : Flow.Model) := (m.rows:Rat)*blocks m

theorem blocksNN (m : Flow.Model) : 0 ≤ blocks m := Flow.Price.per m.exit m.nn
theorem hitsNN (m : Flow.Model) : 0 ≤ hits m :=
  Rat.mul_nonneg Rat.natCast_nonneg (blocksNN m)

def active (u : Fees) (m : Flow.Model) : Cold.Model where
  mass := m.weight
  rows := m.rows
  wait := 1/m.hit.val
  blocks := [trial m.exit m.weight u.price.verify 0 m.nn u.price.hv Rat.le_refl]
  draws := [trial m.hit (hits m) u.price.draw u.price.witness (hitsNN m) u.price.hd u.price.hw]
  attempts := [trial m.matrix (blocks m) u.price.matrix 0 (blocksNN m) u.price.hm Rat.le_refl]
  nn := ⟨m.nn,Rat.natCast_nonneg,Flow.Price.per m.hit (by decide)⟩

theorem activeValid (u : Fees) (m : Flow.Model)
    (mat : 1 ≤ 2*m.matrix.val) (done : 1 ≤ 2*m.exit.val) :
    Cold.ValidModel u.price (active u m) := by
  have draw : hits m / m.hit.val ≤ (1/m.hit.val)*hits m := by
    rw [Rat.div_def, Rat.div_def, Rat.one_mul, Rat.mul_comm]
    exact Rat.le_refl
  refine ⟨valid m.exit _ _ _ 2 (twice m.exit m.nn done),?_,
    valid m.hit _ _ _ _ draw,?_,valid m.matrix _ _ _ 2
      (twice m.matrix (blocksNN m) mat),?_⟩ <;>
    simp only [active, exits, starts, hits, blocks] <;> exact Rat.le_refl

theorem drawIdentity (s : Chance) (d e : Rat) :
    (d+s.val*e)/s.val = d/s.val + e := by
  have h := Rat.mul_inv_cancel s.val (Rat.lt_iff_le_and_ne.mp s.pos).2.symm
  rw [Rat.div_def, Rat.div_def, Rat.add_mul, Rat.mul_comm s.val, Rat.mul_assoc e,
    h, Rat.mul_one]

theorem activeCost (u : Fees) (m : Flow.Model) :
    Cold.cost (active u m) = m.weight * u.event.online m := by
  simp only [Cold.cost, active, paid, hits, blocks, Flow.Price.online,
    Flow.Price.block, Fees.event, drawIdentity, Rat.mul_zero, Rat.add_zero]
  simp only [Rat.div_def]
  grind

/-- No event ever runs here. The wait field is arithmetic padding for
Cold.Match, including when S = 0. It is never an expected waiting time. -/
def omitted {h : Rat} (r : Rat) (hr : 0 ≤ r) (a : IntervalEnergy.Model h) : Cold.Model where
  mass := 0
  rows := a.n
  wait := r/a.S
  blocks := []
  draws := []
  attempts := []
  nn := by
    refine ⟨Rat.le_refl,Rat.le_of_lt a.hn,?_⟩
    rcases Rat.le_iff_lt_or_eq.mp a.hS with pos|z
    · exact Rat.mul_nonneg hr (Rat.le_of_lt (Rat.inv_pos.mpr pos))
    · rw [← z,Rat.div_def,Rat.inv_zero,Rat.mul_zero]; exact Rat.le_refl

theorem omittedValid {h : Rat} (r : Rat) (hr : 0 ≤ r) (a : IntervalEnergy.Model h)
    (p : Cold.Prices) : Cold.ValidModel p (omitted r hr a) := by
  simp [Cold.ValidModel, Cold.Valid, omitted, Cold.entered, Cold.completed,
    Cold.total, Rat.mul_zero]

theorem omittedCost {h : Rat} (r : Rat) (hr : 0 ≤ r) (a : IntervalEnergy.Model h) :
    Cold.cost (omitted r hr a) = 0 := by
  simp [Cold.cost, omitted, Cold.spent, Cold.total, Rat.add_zero]

/-- Entries are occurrences. A drop consumes a raw occurrence and no
accepted occurrence. Denominators are shared across the entire list. -/
inductive Correspond (h r den : Rat) :
    List (IntervalEnergy.Model h) → List Flow.Model → Prop where
  | nil : Correspond h r den [] []
  | drop {a : IntervalEnergy.Model h} {es ms} :
      a.w = 0 → Correspond h r den es ms → Correspond h r den (a::es) ms
  | keep {a : IntervalEnergy.Model h} {m : Flow.Model} {es ms} :
      0 < a.w → m.weight = a.w/den → (m.rows:Rat) = a.n →
      m.hit.val * r = a.S → 1 ≤ 2*m.matrix.val → 1 ≤ 2*m.exit.val →
      Correspond h r den es ms → Correspond h r den (a::es) (m::ms)

theorem waiting {h r : Rat} {a : IntervalEnergy.Model h} {s : Chance}
    (w : 0 < a.w) (rel : s.val * r = a.S) :
    1/s.val = r/a.S := by
  have v := IntervalEnergy.hitsPositive a w
  have le : (1/s.val)*a.S = r/a.S*a.S := by
    rw [Rat.div_mul_cancel (Rat.lt_iff_le_and_ne.mp v).2.symm,
      ← rel, ← Rat.mul_assoc, Flow.Price.cancel, Rat.one_mul]
  exact Rat.le_antisymm (Rat.le_of_mul_le_mul_right (by rw [le];exact Rat.le_refl) v)
    (Rat.le_of_mul_le_mul_right (by rw [le];exact Rat.le_refl) v)

variable {h r den : Rat}

theorem align (u : Fees) (hr : 0 ≤ r) {es ms} (p : Correspond h r den es ms) :
    ∃ xs : List Cold.Model, Cold.Match h r den xs es ∧
      (∀ x ∈ xs, Cold.ValidModel u.price x) ∧
      Cold.total xs Cold.Model.mass = Cold.total ms Flow.Model.weight ∧
      Cold.total xs Cold.cost = Flow.mix ms u.event.online := by
  induction p with
  | nil => exact ⟨[],.nil,by simp,rfl,rfl⟩
  | @drop a es ms zero _ ih =>
    obtain ⟨xs,link,ok,mass,cost⟩ := ih
    have hw : (omitted r hr a).mass = a.w / den := by
      rw [zero, Rat.div_def, Rat.zero_mul]; rfl
    refine ⟨omitted r hr a :: xs,.cons hw rfl rfl link,?_,?_,?_⟩
    · intro x hx
      rcases List.mem_cons.mp hx with e|e
      · rw [e]; exact omittedValid _ _ _ _
      · exact ok _ e
    · change 0 + Cold.total xs Cold.Model.mass = _
      rw [Rat.zero_add,mass]
    · change Cold.cost (omitted r hr a) + Cold.total xs Cold.cost = _
      rw [omittedCost, Rat.zero_add, cost]
  | @keep a m es ms w prob rows hit mat done _ ih =>
    obtain ⟨xs,link,ok,mass,cost⟩ := ih
    refine ⟨active u m :: xs,.cons prob rows (waiting w hit) link,?_,?_,?_⟩
    · intro x hx
      rcases List.mem_cons.mp hx with e|e
      · rw [e]; exact activeValid _ _ mat done
      · exact ok _ e
    · change m.weight + Cold.total xs Cold.Model.mass =
        m.weight + Cold.total ms Flow.Model.weight
      rw [mass]
    · change Cold.cost (active u m) + Cold.total xs Cold.cost =
        m.weight * u.event.online m + Flow.mix ms u.event.online
      rw [activeCost, cost]

def account (u : Fees) (a : Flow.Setup) (xs : List Cold.Model)
    (ok : ∀ x ∈ xs, Cold.ValidModel u.price x)
    (mass : Cold.total xs Cold.Model.mass = 1) : Cold.Book where
  once := u.once
  setup := [trial a.accept 1 u.test 0 (by decide) u.testNN Rat.le_refl]
  models := xs
  prices := u.price
  factor := 1/a.accept.val
  test := u.test
  onceOK := u.initNN
  testOK := u.testNN
  setupOK := valid _ _ _ _ _ (by rw [Rat.mul_one]; exact Rat.le_refl)
  singleSetup := by rw [exits]; exact Rat.le_refl
  factorOK := Flow.Price.per a.accept (by decide)
  massOK := by rw [mass]; exact Rat.le_refl
  runs := ok

theorem accountCost (u : Fees) (a : Flow.Setup) (xs : List Cold.Model)
    (ok : ∀ x ∈ xs, Cold.ValidModel u.price x)
    (mass : Cold.total xs Cold.Model.mass = 1)
    (price : Cold.total xs Cold.cost = Flow.mix a.models u.event.online) :
    Cold.work (account u a xs ok mass) = u.once + u.event.reserve a .setup := by
  simp only [Cold.work, account, paid, price, Flow.Price.reserve]
  change u.once + (1/a.accept.val*u.test + 1*0) + Flow.mix a.models u.event.online =
    u.once + (u.test/a.accept.val + Flow.mix a.models u.event.online)
  simp only [Rat.div_def]; grind

def weight (es : List (IntervalEnergy.Model h)) := (es.map IntervalEnergy.Model.w).sum

/-- Uniform proposals before rejection, weighted occurrences after it.
The geometric count inequalities are fields of IntervalEnergy.Model. -/
structure Population (a : Flow.Setup) (h r z R : Rat)
    (es : List (IntervalEnergy.Model h)) : Prop where
  large : 32 ≤ h
  order : 0 < r
  zeroLabel : 0 ≤ z ∧ z ≤ 1
  residual : 0 ≤ R
  orderCap : r ≤ 256*h^7
  resCap : R ≤ 28*4^7*h^7
  nonempty : es ≠ []
  fit : ∀ e ∈ es, FirstMoment.Fits z e
  cap : ∀ e ∈ es, e.w ≤ IntervalClip.W h z
  mean : 119*h*(es.length:Rat) ≤ 120*(es.map IntervalEnergy.Model.f).sum
  average : (es.map IntervalEnergy.Model.R).sum ≤ (es.length:Rat)*R
  accept : a.accept.val * ((es.length:Rat)*IntervalClip.W h z) = weight es
  support : Correspond h r (weight es) es a.models

theorem normalization {a : Flow.Setup} {z R : Rat} {es}
    (p : Population a h r z R es) :
    0 < weight es ∧ (1/a.accept.val) * weight es =
      (es.length:Rat)*IntervalClip.W h z ∧ 1/a.accept.val ≤ 12 := by
  have pos := (FirstMoment.weightFloor p.large p.zeroLabel.1 p.zeroLabel.2).1
  have len : 0 < (es.length:Rat) := Rat.natCast_pos.mpr
    (List.length_pos_iff.mpr p.nonempty)
  have l := Rat.mul_pos len pos
  have e : (1/a.accept.val) * weight es = (es.length:Rat)*IntervalClip.W h z := by
    rw [← p.accept, ← Rat.mul_assoc, Flow.Price.cancel, Rat.one_mul]
  have q := FirstMoment.acceptance es p.large p.zeroLabel.1 (Rat.le_of_lt pos) p.fit p.mean
  refine ⟨?_,e,FirstMoment.setupFactor l q (by unfold weight at e; rw [e]; exact Rat.le_refl)⟩
  rw [← p.accept]
  exact Rat.mul_pos a.accept.pos l

/-- These are local price caps, with separate base and hit charges. -/
structure Local (u : Fees) (h c t : Rat) : Prop where
  hc : 0 ≤ c
  ht : 0 ≤ t
  test : u.test ≤ c*(h+1)*t
  once : u.once ≤ c*(h+1)^2*t
  draw : u.price.draw ≤ c*(h+1)*t
  witness : u.price.witness ≤ c*(h+1)*t
  matrix : u.price.matrix ≤ c*(h+1)^2*t
  verify : u.price.verify ≤ c*(h+1)^2*t

theorem book {u : Fees} {a : Flow.Setup} {z R c t : Rat} {es}
    (p : Population a h r z R es) (q : Local u h c t) :
    ∃ b : Cold.Book, FirstMoment.Conditions b h r c t z R es ∧
      Cold.work b = u.once + u.event.reserve a .setup := by
  obtain ⟨xs,link,ok,mass,cost⟩ := align u (Rat.le_of_lt p.order) p.support
  rw [a.norm] at mass
  refine ⟨account u a xs ok mass,?_,accountCost u a xs ok mass cost⟩
  have fac : 1/a.accept.val * weight es ≤ (es.length:Rat)*IntervalClip.W h z := by
    rw [(normalization p).2.1]; exact Rat.le_refl
  exact ⟨p.large,Rat.le_of_lt p.order,q.hc,q.ht,p.zeroLabel.1,p.zeroLabel.2,p.residual,
    p.orderCap,p.resCap,p.nonempty,p.fit,p.mean,p.average,link,fac,
    q.test,q.once,q.draw,q.witness,q.matrix,q.verify⟩

/-- The raw trial accepts this occurrence with probability w/W.
It is selected for the trial with probability 1/N. -/
theorem proposal {a : Flow.Setup} {z R : Rat} {es} (p : Population a h r z R es)
    {e : IntervalEnergy.Model h} (he : e ∈ es) :
    0 ≤ e.w/IntervalClip.W h z ∧ e.w/IntervalClip.W h z ≤ 1 ∧
    a.accept.val * (e.w/weight es) =
      (e.w/IntervalClip.W h z)/(es.length:Rat) := by
  have pos := (FirstMoment.weightFloor p.large p.zeroLabel.1 p.zeroLabel.2).1
  have len : 0 < (es.length:Rat) :=
    Rat.natCast_pos.mpr (List.length_pos_iff.mpr p.nonempty)
  have w := (normalization p).1
  have pn := (Rat.lt_iff_le_and_ne.mp pos).2.symm
  have ln := (Rat.lt_iff_le_and_ne.mp len).2.symm
  have wn := (Rat.lt_iff_le_and_ne.mp w).2.symm
  refine ⟨Rat.mul_nonneg e.hw (Rat.le_of_lt (Rat.inv_pos.mpr pos)),?_,?_⟩
  · apply Rat.le_of_mul_le_mul_right _ pos
    rw [Rat.div_mul_cancel pn, Rat.one_mul]
    exact p.cap e he
  have h1 : a.accept.val * (e.w/weight es) * weight es =
      ((e.w/IntervalClip.W h z)/(es.length:Rat)) * weight es := by
    rw [Rat.mul_assoc, Rat.div_mul_cancel wn, ← p.accept, Rat.mul_comm _ (a.accept.val * _),
      Rat.mul_assoc a.accept.val, Rat.mul_comm ((es.length:Rat)*_), ← Rat.mul_assoc
        (_/(es.length:Rat)), Rat.div_mul_cancel ln, Rat.div_mul_cancel pn]
  exact Rat.le_antisymm (Rat.le_of_mul_le_mul_right (by rw [h1]; exact Rat.le_refl) w)
    (Rat.le_of_mul_le_mul_right (by rw [h1]; exact Rat.le_refl) w)

/-- One ceiling for the fixed-rate mean and all matrix rates above
the stated floors. It includes the charge paid before setup starts. -/
def Ceiling (a : Flow.Setup) (u : Fees) (p K : Nat) : Prop :=
  Flow.Mean a u.event (u.event.reserve a .setup) ∧
  ∃ U : Nat, U^3 ≤ K*p ∧ u.once + u.event.reserve a .setup ≤ (U:Rat) ∧
    ∀ j v, Flow.Prefix a u.event j .setup v → u.once + v ≤ (U:Rat)

theorem uniform (k c : Nat) :
    ∃ K : Nat, ∀ h p L : Nat, 1 ≤ h → h^7 ≤ p → 2^L ≤ 2*p →
      ∀ u a r z R es, Population a h r z R es →
      Local u h c (((L+1:Nat):Rat)^k) → Ceiling a u p K := by
  obtain ⟨K,w⟩ := FirstMoment.uniform k c
  refine ⟨K,?_⟩
  intro h p L hh lo top u a r z R es data fees
  obtain ⟨b,s,e⟩ := book data fees
  obtain ⟨U,le,g⟩ := w h p L hh lo top b r z R es s
  rw [e] at le
  exact ⟨Flow.exactMean a u.event,U,g,le,fun _ _ path =>
    Rat.le_trans (addBounds Rat.le_refl (Flow.priced path trivial)) le⟩

end Population
#print axioms Population.enough
#print axioms Population.twice
#print axioms Population.valid
#print axioms Population.paid
#print axioms Population.starts
#print axioms Population.exits
#print axioms Population.blocksNN
#print axioms Population.hitsNN
#print axioms Population.activeValid
#print axioms Population.drawIdentity
#print axioms Population.activeCost
#print axioms Population.omittedValid
#print axioms Population.omittedCost
#print axioms Population.waiting
#print axioms Population.align
#print axioms Population.accountCost
#print axioms Population.normalization
#print axioms Population.book
#print axioms Population.proposal
#print axioms Population.uniform
