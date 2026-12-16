import Population
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.Order.BigOperators.Group.List
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace SetupCost
open Population
variable {h : ℚ}

/-- Matrix and verification success probabilities can depend on the model.
Both are conditional on reaching their respective phases. -/
structure Rates (h : ℚ) where
  matrix : IntervalEnergy.Model h → Flow.Chance
  exit : IntervalEnergy.Model h → Flow.Chance
  mat : ∀ e, 1 ≤ 2*(matrix e).val
  ver : ∀ e, 1 ≤ 2*(exit e).val

/-- Unnormalized online charge. A dropped entry contributes zero even
when it has no successful targets. -/
def bill (p : Rates h) (r : ℚ) (u : Fees) (e : IntervalEnergy.Model h) : ℚ :=
  if e.w = 0 then 0 else
    e.w * (e.n * (u.price.draw * (r/e.S) + u.price.witness) +
      u.price.matrix/(p.matrix e).val + u.price.verify) / (p.exit e).val

private theorem keepCost (p : Rates h) (r den : ℚ) (u : Fees)
    (e : IntervalEnergy.Model h) (m : Flow.Model) (pos : 0 < e.w)
    (wt : m.weight = e.w / den) (rows : (m.rows : ℚ) = e.n)
    (hit : m.hit.val * r = e.S) (mat : m.matrix = p.matrix e) (ver : m.exit = p.exit e) :
    m.weight * u.event.online m = bill p r u e / den := by
  have ch := m.hit.pos
  have wait := waiting pos hit
  rw [bill, ite_eq_right pos.ne', ← wait]
  unfold Flow.Price.online Flow.Price.block
  simp only [Fees.event, mat, ver, wt, rows]
  rw [add_div u.price.draw, mul_div_cancel_left₀ _ ch.ne']
  ring

/-- The rate evidence travels with each occurrence, including repeats. -/
inductive Matched (p : Rates h) (r den : ℚ) :
    List (IntervalEnergy.Model h) → List Flow.Model → Prop where
  | nil : Matched p r den [] []
  | drop {e : IntervalEnergy.Model h} {es ms} :
      e.w = 0 → Matched p r den es ms → Matched p r den (e::es) ms
  | keep {e : IntervalEnergy.Model h} {m : Flow.Model} {es ms} :
      0 < e.w → m.weight = e.w/den → (m.rows:ℚ) = e.n →
      m.hit.val * r = e.S → m.matrix = p.matrix e → m.exit = p.exit e →
      Matched p r den es ms → Matched p r den (e::es) (m::ms)

theorem Matched.support {p : Rates h} {r den : ℚ} {es ms}
    (w : Matched p r den es ms) : Correspond h r den es ms := by
  induction w with
  | nil => exact .nil
  | drop z _ ih => exact .drop z ih
  | @keep e m es ms pos wt rows hit mat ver _ ih =>
    exact .keep pos wt rows hit (by rw [mat]; exact p.mat e) (by rw [ver]; exact p.ver e) ih

/-- Denominators are global throughout the recursion, including tails of
zero mass. Every positive occurrence appears once, in the original order. -/
theorem retain (p : Rates h) (r den : ℚ) (hr : 0 < r) (hd : 0 < den)
    (es : List (IntervalEnergy.Model h))
    (integer : ∀ e ∈ es, ∃ n : ℕ, (n : ℚ) = e.n)
    (capacity : ∀ e ∈ es, e.S ≤ r) :
    ∃ ms : List Flow.Model, Matched p r den es ms ∧
      Cold.total ms Flow.Model.weight = weight es / den ∧
      ∀ u : Fees, Flow.mix ms u.event.online = (es.map (bill p r u)).sum / den := by
  induction es with
  | nil =>
    refine ⟨[], .nil, ?_, ?_⟩
    · simp [Cold.total, weight]
    · simp [Flow.mix, Cold.total]
  | cons e es ih =>
    obtain ⟨ms,cor,mass,cost⟩ := ih
      (fun x hx => integer x (List.mem_cons_of_mem _ hx))
      (fun x hx => capacity x (List.mem_cons_of_mem _ hx))
    rcases e.hw.eq_or_lt with zero|pos
    · refine ⟨ms, .drop zero.symm cor, ?_, ?_⟩
      · rw [mass]; simp [weight, ← zero]
      · intro u; rw [cost]; simp [bill, ← zero]
    obtain ⟨n,hn⟩ := integer e List.mem_cons_self
    have good := IntervalEnergy.hitsPositive e pos
    let m : Flow.Model := ⟨e.w/den, (div_pos pos hd).le, n,
      ⟨e.S/r,div_pos good hr,(div_le_one hr).mpr (capacity e List.mem_cons_self)⟩,
      p.matrix e,p.exit e⟩
    have hit : m.hit.val*r = e.S := div_mul_cancel₀ _ hr.ne'
    refine ⟨m::ms, .keep pos rfl hn hit rfl rfl cor, ?_, ?_⟩
    · change e.w/den + Cold.total ms Flow.Model.weight = (e.w + weight es)/den
      rw [mass, add_div]
    · intro u
      change m.weight * u.event.online m + Flow.mix ms u.event.online =
        (bill p r u e + (es.map (bill p r u)).sum)/den
      rw [cost, add_div, keepCost p r den u e m pos rfl hn hit rfl rfl]

def capacityWeight (es : List (IntervalEnergy.Model h)) (z : ℚ) :=
  (es.length : ℚ) * IntervalClip.W h z

theorem upper (es : List (IntervalEnergy.Model h)) (z : ℚ)
    (cap : ∀ e ∈ es, e.w ≤ IntervalClip.W h z) :
    weight es ≤ capacityWeight es z := by
  induction es with
  | nil => simp [weight, capacityWeight]
  | cons e es ih =>
    have b := add_le_add (cap e List.mem_cons_self)
      (ih fun x hx => cap x (List.mem_cons_of_mem _ hx))
    simp only [capacityWeight, List.length_cons, Nat.cast_add, Nat.cast_one, add_mul, one_mul,
      weight, List.map_cons, List.sum_cons] at b ⊢
    rwa [add_comm _ (IntervalClip.W h z)]

/-- The law and the price identity are derived together. -/
structure Prepared (p : Rates h) (r z : ℚ) (es : List (IntervalEnergy.Model h))
    (a : Flow.Setup) : Prop where
  accept : a.accept.val * capacityWeight es z = weight es
  matched : Matched p r (weight es) es a.models
  online : ∀ u : Fees, Flow.mix a.models u.event.online =
    (es.map (bill p r u)).sum / weight es

theorem prepare (p : Rates h) (r z : ℚ) (hr : 0 < r) (es : List (IntervalEnergy.Model h))
    (positive : 0 < weight es)
    (cap : ∀ e ∈ es, e.w ≤ IntervalClip.W h z)
    (integer : ∀ e ∈ es, ∃ n : ℕ, (n : ℚ) = e.n)
    (capacity : ∀ e ∈ es, e.S ≤ r) :
    ∃ a, Prepared p r z es a := by
  have up := upper es z cap
  have hp := lt_of_lt_of_le positive up
  obtain ⟨ms,cor,mass,cost⟩ := retain p r (weight es) hr positive es integer capacity
  let accept : Flow.Chance := ⟨weight es / capacityWeight es z,
    div_pos positive hp,(div_le_one hp).mpr up⟩
  refine ⟨⟨accept,ms,mass.trans (div_self positive.ne')⟩, ?_, cor, cost⟩
  exact div_mul_cancel₀ _ hp.ne'

end SetupCost
#print axioms SetupCost.Matched.support
#print axioms SetupCost.retain
#print axioms SetupCost.prepare
