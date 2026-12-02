import ECDLPCompiledRegisterResources
import FactoringAux.Time
import FactoringAux.Simulate.Main

namespace Factoring.Aux
open Copied Copied.PLib
/-- Exposes the explicit compiler coefficient used by timeComp_wrapFn. -/
theorem steps_wrapFn_le_explicit (s : Cmd) (out : Nat) (xs : List Bool) :
    steps (wrapFn s out) xs ≤
      (preK (layOf s out) + costK (layOf s out) + 7 + epiK (layOf s out) + 2) *
        (xs.length + s.kmax + srcCost s xs + 1)^2 := by
  have hb := Cmd.run_bnd s (St.init xs) (xs.length+s.kmax)
    ((bnd_init xs).mono (Nat.le_add_right _ _)) (by omega)
  have hlen : (srcOut s xs).ar out 0 ≤ xs.length+s.kmax+srcCost s xs := hb.2 out 0
  have h1 := (run_wrapFn s out xs).2
  have h2 : preK (layOf s out)*(xs.length+1)+4+
      costK (layOf s out)*(xs.length+s.kmax+srcCost s xs)*srcCost s xs+3 ≤
      (preK (layOf s out)+costK (layOf s out)+7)*(xs.length+s.kmax+srcCost s xs+1)^2 := sq_bound
  have h3 : epiK (layOf s out)*((srcOut s xs).ar out 0+1) ≤
      epiK (layOf s out)*(xs.length+s.kmax+srcCost s xs+1)^2 := by
    apply Nat.mul_le_mul_left
    nlinarith
  have h4 : 1 ≤ (xs.length+s.kmax+srcCost s xs+1)^2 := by nlinarith
  nlinarith
end Factoring.Aux

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
/-- Original full compiled driver, charging actual source execution. -/
theorem decompositionDriverCode_steps_le (r : Nat) (xs : List Bool) :
    let s := decompositionDriverCode r
    let S := sizeOf s
    steps (wrapFn s 2) xs ≤ (28*S+345)*(xs.length+S+srcCost s xs+1)^2 := by
  dsimp only
  have h := steps_wrapFn_le_explicit (decompositionDriverCode r) 2 xs
  have hv := Cmd.nvars_le_sizeOf (decompositionDriverCode r)
  have ha := Cmd.narrs_le_sizeOf (decompositionDriverCode r)
  have hk := Cmd.kmax_le_sizeOf (decompositionDriverCode r)
  have hQ : preK (layOf (decompositionDriverCode r) 2)+costK (layOf (decompositionDriverCode r) 2)+7+
      epiK (layOf (decompositionDriverCode r) 2)+2 ≤ 28*sizeOf (decompositionDriverCode r)+345 := by
    simp only [preK, costK, epiK, layOf]
    omega
  exact h.trans (Nat.mul_le_mul hQ (Nat.pow_le_pow_left (by omega) 2))

/-- Original bit-stack simulation, including setup and output execution. -/
theorem decompositionDriverCode_simulation_cost_le (r : Nat) (xs : List Bool) :
    let s := decompositionDriverCode r
    let S := sizeOf s
    (Sim.fullP (wrapFn s 2)).cost (SProg.initStacks xs) ≤
      2000*(60+6*S+(S+4)*S+1)*
        ((28*S+345)*(xs.length+S+srcCost s xs+1)^2+xs.length+1)^3 := by
  dsimp only
  have hr := decompositionDriverCode_wrapFn_lits_le r
  dsimp only at hr
  have hs := decompositionDriverCode_steps_le r xs
  dsimp only at hs
  exact (Sim.fullP_spec (wrapFn (decompositionDriverCode r) 2) xs).2.trans
    (Nat.mul_le_mul (Nat.mul_le_mul_left 2000 (Nat.add_le_add_right hr 1))
      (Nat.pow_le_pow_left (by omega) 3))
end TensorBoundaryBounds

namespace Factoring.Aux.Sim
open Factoring.Aux.Copied
/-- The existing simulation bound under three scaled resource envelopes. -/
theorem fullP_cost_le_scaled {P : Program} {xs : List Bool} {E R T L : Nat}
    (hr : lits P+1 ≤ R*E^2) (ht : steps P xs ≤ T*E^3)
    (hl : xs.length+1 ≤ L*E^3) :
    (fullP P).cost (SProg.initStacks xs) ≤ 2000*R*(T+L)^3*E^11 := by
  have hsum : steps P xs+xs.length+1 ≤ (T+L)*E^3 := by nlinarith
  calc
    _ ≤ 2000*(lits P+1)*(steps P xs+xs.length+1)^3 := (fullP_spec P xs).2
    _ ≤ 2000*(R*E^2)*((T+L)*E^3)^3 :=
      Nat.mul_le_mul (Nat.mul_le_mul_left 2000 hr) (Nat.pow_le_pow_left hsum 3)
    _ = _ := by ring
end Factoring.Aux.Sim

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L77
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
/-- Scale the actual compiled driver's resources, retaining actual source cost. -/
theorem decompositionDriverCode_simulation_cost_scaled (r : Nat) (xs : List Bool)
    (E A B D : Nat) (hE : 1 ≤ E)
    (hS : sizeOf (decompositionDriverCode r) ≤ A*E)
    (hL : xs.length ≤ B*E) (hT : srcCost (decompositionDriverCode r) xs ≤ D*E) :
    (Sim.fullP (wrapFn (decompositionDriverCode r) 2)).cost (SProg.initStacks xs) ≤
      2000*(61+10*A+A^2)*((28*A+345)*(B+A+D+1)^2+B+1)^3*E^11 := by
  have hE2 : E ≤ E^2 := Nat.le_self_pow (by norm_num) E
  have hE3 : E ≤ E^3 := Nat.le_self_pow (by norm_num) E
  have hone2 : 1 ≤ E^2 := hE.trans hE2
  have hone3 : 1 ≤ E^3 := hE.trans hE3
  have hS2 : sizeOf (decompositionDriverCode r)^2 ≤ A^2*E^2 := by
    calc
      _ ≤ (A*E)^2 := Nat.pow_le_pow_left hS 2
      _ = _ := by ring
  have hSE2 := hS.trans (Nat.mul_le_mul_left A hE2)
  have hreg := decompositionDriverCode_wrapFn_lits_le r
  dsimp only at hreg
  have hr : Sim.lits (wrapFn (decompositionDriverCode r) 2)+1 ≤ (61+10*A+A^2)*E^2 := by
    nlinarith
  have hq : 28*sizeOf (decompositionDriverCode r)+345 ≤ (28*A+345)*E := by nlinarith
  have hin : xs.length+sizeOf (decompositionDriverCode r)+srcCost (decompositionDriverCode r) xs+1 ≤
      (B+A+D+1)*E := by nlinarith
  have ht : steps (wrapFn (decompositionDriverCode r) 2) xs ≤
      ((28*A+345)*(B+A+D+1)^2)*E^3 := by
    calc
      _ ≤ (28*sizeOf (decompositionDriverCode r)+345)*
          (xs.length+sizeOf (decompositionDriverCode r)+srcCost (decompositionDriverCode r) xs+1)^2 :=
        decompositionDriverCode_steps_le r xs
      _ ≤ ((28*A+345)*E)*((B+A+D+1)*E)^2 :=
        Nat.mul_le_mul hq (Nat.pow_le_pow_left hin 2)
      _ = _ := by ring
  have hl : xs.length+1 ≤ (B+1)*E^3 := by
    have h := hL.trans (Nat.mul_le_mul_left B hE3)
    nlinarith
  simpa only [Nat.add_assoc] using Sim.fullP_cost_le_scaled hr ht hl

/-- Canonical input and actual command resources have any fixed exponential rate. -/
theorem prefix_driver_resource_rate (k : Nat) (hk : 1 ≤ k) :
    ∃ A B : Nat, ∀ x : Inst, pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      sizeOf (decompositionDriverCode (PrefixGrowingSchedule (Nat.size x.1))) ≤ A*2^(Nat.size x.1/k) ∧
      (encB x).length ≤ B*2^(Nat.size x.1/k) := by
  obtain ⟨C, hC⟩ := decompositionDriverCode_sizeOf_quadratic
  obtain ⟨P2, hP2⟩ := ECDLP.L80.poly_subexp 2 k hk
  obtain ⟨P1, hP1⟩ := ECDLP.L80.poly_subexp 1 k hk
  refine ⟨C*P2, 16*P1, fun x hpre ha hb hx hy => ?_⟩
  have hm := prefixGrowingSchedule_le (Nat.size x.1)
  have hsize : sizeOf (decompositionDriverCode (PrefixGrowingSchedule (Nat.size x.1))) ≤
      (C*P2)*2^(Nat.size x.1/k) := by
    calc
      _ ≤ C*(PrefixGrowingSchedule (Nat.size x.1)+1)^2 := hC _
      _ ≤ C*(Nat.size x.1+1)^2 := Nat.mul_le_mul_left C (Nat.pow_le_pow_left (by omega) 2)
      _ ≤ C*(P2*2^(Nat.size x.1/k)) := Nat.mul_le_mul_left C (hP2 _)
      _ = _ := by ring
  have hlen : (encB x).length ≤ 16*(Nat.size x.1+1) := by
    obtain ⟨p, a, b, xR, yR, π⟩ := x
    have hπ : π = [] := hpre
    subst π
    exact canonical_encB_length p a b xR yR ha.le hb.le hx.le hy.le
  have hp := hP1 (Nat.size x.1)
  simp only [pow_one] at hp
  exact ⟨hsize, hlen.trans (by nlinarith)⟩

/-- Correct output and bit-stack execution for the actual scheduled program family.
Program construction and schedule evaluation are not counted by this statement. -/
theorem prefix_driver_simulation_canonical :
    ∀ k, 1 ≤ k → ∃ N C, ∀ x : Inst,
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      let r := PrefixGrowingSchedule (Nat.size x.1)
      let p := Sim.fullP (wrapFn (decompositionDriverCode r) 2)
      p.exec (SProg.initStacks (encB x)) = SProg.initStacks (encOut (lexLeast (r+1) x)) ∧
      p.cost (SProg.initStacks (encB x)) ≤ C*2^(Nat.size x.1/k) := by
  intro k hk
  obtain ⟨A, B, hR⟩ := prefix_driver_resource_rate (11*k) (by omega)
  obtain ⟨N, D, hD⟩ := prefix_driver_code_canonical (11*k) (by omega)
  refine ⟨N, 2000*(61+10*A+A^2)*((28*A+345)*(B+A+D+1)^2+B+1)^3, ?_⟩
  intro x hn hG hpre ha hb hx hy
  dsimp only
  obtain ⟨hout, hcost⟩ := hD x hn hG hpre ha hb hx hy
  obtain ⟨hsize, hlen⟩ := hR x hpre ha hb hx hy
  have hsim := decompositionDriverCode_simulation_cost_scaled
    (PrefixGrowingSchedule (Nat.size x.1)) (encB x) (2^(Nat.size x.1/(11*k)))
    A B D Nat.one_le_two_pow hsize hlen hcost
  have he : (2^(Nat.size x.1/(11*k)))^11 ≤ 2^(Nat.size x.1/k) := by
    rw [← pow_mul]
    apply Nat.pow_le_pow_right (by omega)
    simpa only [Nat.mul_comm] using Factoring.Aux.mul_div_mul_le 11 k (Nat.size x.1)
  constructor
  · rw [(Sim.fullP_spec (wrapFn (decompositionDriverCode (PrefixGrowingSchedule (Nat.size x.1))) 2) (encB x)).1,
      outOf_wrapFn, hout]
  · exact hsim.trans (Nat.mul_le_mul_left _ he)
end TensorBoundaryBounds
