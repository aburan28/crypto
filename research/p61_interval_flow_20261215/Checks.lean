import Adaptive

namespace Fixture
open Flow

def third : Chance := ⟨1/3,by decide +kernel,by decide +kernel⟩
def half : Chance := ⟨1/2,by decide +kernel,by decide +kernel⟩
def certain : Chance := ⟨1,by decide,by decide⟩
def threeFourths : Chance := ⟨3/4,by decide +kernel,by decide +kernel⟩

def A : Model := ⟨2/3,by decide +kernel,2,third,half,threeFourths⟩
def B : Model := ⟨1/3,by decide +kernel,1,half,certain,half⟩
def toy : Setup := ⟨half,[A,B],by decide +kernel⟩

/-- The two model types deliberately have different identity probabilities. -/
def charge (m : Model) := if m.rows = 2 then (19:Rat)/6 else 17/4
theorem chargeNN (m : Model) : 0 ≤ charge m := by
  unfold charge; split <;> decide +kernel

theorem disjoint :
    1/6 + A.hit.val ≤ 1 ∧ 1/4 + B.hit.val ≤ 1 ∧
    charge A = calls (1/6) 7 A ∧ charge B = calls (1/4) 7 B := by decide +kernel

def price : Price := ⟨3, fun m => 2 + charge m, fun _ => 5, fun _ => 4,
  ⟨by decide,fun m => ⟨Rat.add_nonneg (by decide) (chargeNN m),by decide,by decide⟩⟩⟩

def queries : Price := ⟨0,charge,fun _ => 0,fun _ => 0,
  ⟨Rat.le_refl,fun m => ⟨chargeNN m,Rat.le_refl,Rat.le_refl⟩⟩⟩

def setupOnly : Price := ⟨3,fun _ => 0,fun _ => 0,fun _ => 0,
  ⟨by decide,fun _ => ⟨Rat.le_refl,Rat.le_refl,Rat.le_refl⟩⟩⟩

theorem fixed :
    Mean toy price (181/3) ∧ Mean toy queries (203/9) ∧
    Mean toy clock (38/3) ∧ Mean toy setupOnly 6 := by
  have e (c : Price) (v : Rat) (h : c.reserve toy .setup = v) : Mean toy c v := by
    rw [← h]; exact exactMean toy c
  exact ⟨e _ _ (by decide +kernel),e _ _ (by decide +kernel),
    e _ _ (by decide +kernel),e _ _ (by decide +kernel)⟩

/-- The analyst's five separate allowances apply to an actual kernel. -/
theorem budget : Budget toy price 1 32 := by
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel,
    by decide +kernel, by decide +kernel, ?_⟩
  intro m h
  change m ∈ [A,B] at h
  simp only [List.mem_cons,List.not_mem_nil,or_false] at h
  rcases h with e|e <;> rw [e] <;> decide +kernel

theorem worseFloor : ¬floorOK (.rows B 0) half := by
  change ¬ B.matrix.val ≤ half.val
  decide +kernel

theorem mixtureError :
    (1:Rat)/2 * (1/1) + (1:Rat)/2 * (1/(1/2)) = 3/2 ∧
    (1:Rat)/((1+1/2)/2) = 4/3 ∧ (4:Rat)/3 < 3/2 := by decide +kernel

theorem fifth :
    live toy 5 .setup = 65/72 ∧
    cut toy price 5 .setup = 42335/1944 ∧ cut toy queries 5 .setup = 8257/972 := by
  decide +kernel

/-- One independent block is redrawn from the accepted mixture each time.
This expression is the block cost divided by its mean exit probability. -/
def redraw (c : Price) :=
  c.test/toy.accept.val + mix toy.models c.block / mix toy.models (fun m => m.exit.val)

theorem redrawn :
    redraw price = 247/4 ∧ redraw clock = 13 ∧ redraw queries = 93/4 ∧
    redraw price - price.reserve toy .setup = 17/12 := by decide +kernel

def sample (j : Nat) :=
  let init := cut toy setupOnly j .setup
  let total := cut toy price j .setup
  [1-live toy j .setup, cut toy clock j .setup, init, total-init, total,
    cut toy queries j .setup]

/-- Start at the first matrix trial. At this cutoff a faster matrix can
already reach another draw on a failed verification. -/
theorem differentPrefixes :
    Exact toy queries 3 (.rows A 0) (19/48) ∧
    Exact toy queries 3 (.rows A 0) (19/24) ∧
    AdaptiveMean toy queries (203/9) := by
  have e := fixedExact toy queries 3 (.rows A 0)
  have r : floorOK (.rows A 0) certain := A.matrix.le
  have f := Exact.step (a:=toy) (c:=queries) (j:=2) (f:=cut toy queries 2)
    r (fun t _ => fixedExact toy queries 2 t)
  have h := adaptive toy queries (fun _ => rfl)
  rw [show cut toy queries 3 (.rows A 0) = 19/48 by decide +kernel] at e
  rw [show queries.immediate (.rows A 0) + adjust toy (cut toy queries 2)
    (.rows A 0) certain = 19/24 by decide +kernel] at f
  rw [show queries.reserve toy .setup = 203/9 by decide +kernel] at h
  exact ⟨e,f,h⟩

end Fixture
#print axioms Fixture.differentPrefixes

#print axioms Fixture.chargeNN
#print axioms Fixture.disjoint
#print axioms Fixture.fixed
#print axioms Fixture.budget
#print axioms Fixture.worseFloor
#print axioms Fixture.mixtureError
#print axioms Fixture.fifth
#print axioms Fixture.redrawn
