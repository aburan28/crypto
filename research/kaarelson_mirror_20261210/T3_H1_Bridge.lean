import ECDLP.L61_Final
import ECDLP.L77_Top
import ECDLP.L70_Wrap

/-!
# T3 / H1 srcCost bridge (CCSpec → ZSpec) — review finding #3 (partial)

The iteration-60 review (T3-REVIEW.md finding #3): "hT is not instantiated in
Lean even at fixed m — cc_spec proves CCSpec for τ = pre x only, the driver
needs extension queries, and the v2 tree has no ZSpec mention (the
CCSpec→ZSpec bridge + full-tree srcCost + TM2/cntLong construction are the H1
gap)."

This file opens the bridge: it states the bridge, restates the CCSpec contract
with v1-tree dependencies (avoiding the cross-tree import), and proves the key
instantiation fact the bridge rests on. The remaining H1 pieces are named
below (reported as partial, per the preregistration).

## What is proved here

- `zc_withPre`: `Zc m (withPre x τ) τ' = Zc m x τ'` — the withPre
  instantiation. The driver's extension query `Zc m x τ` (τ extending pre x) is
  answered by the counting engine run on the re-instantiated instance
  `x' = withPre x τ` at its own prefix: `Zc m x' (pre x') = Zc m x' τ =
  Zc m x τ`. This is the fact that makes the CCSpec (stated for τ = pre x)
  reach the driver's extension queries.

## What remains open (the rest of the H1 gap, named)

1. **The count → bit extraction + the Keep condition.** The ZSpec oracle leaves
   the bit `[0 < Zc m x τ]` in scalar 3 and PRESERVES the state (scalars < 10
   except 3, arrays < 3 — `Keep`). The counting engine `ccCmd` writes the count
   to array 2, so it is not directly a ZSpec oracle; the bridge needs a
   decision command that agrees with the engine's count positivity while
   respecting `Keep` (the engine's array-2 write vs the ZSpec's array-preservation).
2. **The arbitrary-τ generalization.** The v2 `cc_spec` proves the CCSpec for
   τ = pre x; the engine reads τ from the state (array 1), so its behaviour for
   an okInst extension query τ is `Zc m x τ`, but the Lean proof is stated only
   for τ = pre x — the generalization is open.
3. **The full-tree srcCost** (cost ≤ T for the complete ccCmd Cmd tree) and
   **the TM2/cntLong construction** (the engine net for the long path) — the
   other two H1 pieces named by the review.

## Oracle-nature resolution (iteration 63)

The review's finding #3 asks whether the ZSpec oracle is "the engine plus
extraction" or "a separate decision command". The structures resolve it:

- `Keep c` (L61_Rounds.lean:15) requires the oracle to PRESERVE arrays < 3
  (arrays 0, 1, 2) and scalars < 10 except scalar 3.
- The counting engine `ccCmd` WRITES the count to array 2 (`outOf(ar 2) =
  encodeNat(Zc m x (pre x))`, the CCSpec). So `ccCmd` does NOT satisfy `Keep`
  (it modifies array 2).
- The driver `drvZ` (L61_Driver.lean) runs the oracle `c` once per walk round
  (`roundBody c` / `innerBody c`, L61_Rounds.lean) and writes its OWN output to
  array 2 at the end (`outOf((srcOut (drvZ m c) xs).ar 2) = encOut ...`,
  `drvZ_spec`) -- array 2 is the driver's output register, preserved across the
  oracle calls by `Keep`.

**Resolution: the ZSpec oracle is a SEPARATE decision command, not the bare
engine.** It decides `0 < Zc m x tau` into scalar 3 while preserving arrays 0,
1, 2 (so the walk's rounds can run repeatedly) -- it cannot be `ccCmd` itself
(which clobbers array 2). The bridge therefore needs a decision command that
agrees with the engine's count positivity while respecting `Keep`: either the
engine run on a scratch copy of array 2 (restored afterwards), or a decision
command that computes the count into a scratch region (array >= 3 / scalar >=
10) and writes only scalar 3. Which of the two the v2 tree provides is the
next concrete bridge step.

## The decision command EXISTS (iteration 64): lookCmd + flipCmd (v1)

The iteration-63 resolution left "the next concrete bridge step" as constructing
a decision command. Iteration 64 finds it already exists in the v1 tree:

- `lookCmd` (L92_LookOk.lean:52): `dispatch (fun l => dtree (probesL l) (tabAns m l)) T0`
  — a decision tree over the instance patterns, with the leaf `tabAns`
  (L92_Look.lean:57) returning `[0 < Zc]` as a bit (`if 0 < Zc then 0 else 1`).
- `look_spec` (L92_LookOk.lean:54): on a `FrameIn r (redInp x tau)` state with
  `len < T0`, `lookCmd (r+1) T0` leaves `sc 3 = (if 0 < Zc (r+1) x tau then 0
  else 1)` at cost `<= 38*T0 + 1` — for ARBITRARY tau (the extension queries),
  not just tau = pre x.
- `lookCmd` only READS the arrays (dtree uses `rd`; dispatch/dtree write only
  scalars 3, 20, 21, 22 — all >= 10 except the answer scalar 3), so it
  SATISFIES `Keep` (arrays 0,1,2 + scalars < 10 except 3 preserved).
- `flipCmd` (L70_Wrap.lean): `ifZero 3 (setK 3 1) (setK 3 0)` — flips scalar 3,
  turning the zero-test convention (`0 if 0 < Zc`) into the ZSpec convention
  (`1 if 0 < Zc`).

So `lookCmd` + `flipCmd` is a decision command that determines `0 < Zc m x tau`
into scalar 3 at cost `<= 38*T0 + 3` (linear in L, hence subexponential — hT's
cost bound is satisfiable) while respecting `Keep`.

**The remaining piece — the state convention.** `lookCmd` runs on a `FrameIn`
state (arrays 0,1,2,4,5,9,6 hold the instance components p,a,b,xR,yR,|tau|,tau,
L72's layout, set up by checkC + frameW'), but the ZSpec contract runs on a
`Conf` state (array 0 = startingMemory(encB x), array 1 = tau). The bridge must
reconcile them: either the driver supplies a `FrameIn` state, or the oracle
frames the `Conf` state (checkC + frameW') — and frameW' writes arrays 0..11,
clobbering the Conf state's array 0 (encB x) and array 1 (tau), so the framing
must preserve/restore them (or the framing is done once, outside the per-round
oracle). Resolving this is the next concrete step.

Note the v1/v2 split: the v1 tree has `lookCmd` (tabAns, the DECISION [0 < Zc]);
the v2 tree has `lookCnt` (tabCnt, the COUNT Zc) used by the counting engine
`ccCmd`. Both use the same `Zc m` — the decision (lookCmd) is the count's
positivity, so they are consistent; the review's "the v2 tree has no ZSpec
mention" is about the v2 counting engine, while the v1 `lookCmd` is the
decision command the driver's ZSpec oracle needs.

## The state convention + the full chain RESOLVED (iteration 65): L104

The iteration-64 "remaining piece — the state convention" and the whole
decision-command construction are resolved by the existing L104 chain, which
builds the ZSpec oracle and verifies the audit statement:

- **The state convention** is `oraC1` (L92_Orc.lean:17):
  `oraC1 m S eng = checkC m; frameW' S; eng.shift S; copy scalar (S+3) -> 3`
  (with the cost bookkeeping) — it decodes the Conf state (array 0 = encB x,
  array 1 = tau) into a `FrameIn` state at offset S (`pre_frame'`), runs the
  engine shifted to S, and copies the answer scalar back. `oraC1_keep`
  (L92_Orc.lean:20) proves `Keep (oraC1 m S eng)` for `1400 <= S`. So the
  Conf-vs-FrameIn reconciliation is the framing inside `oraC1`; the driver's
  arrays 0,1,2 are preserved (the engine runs at offset S, not on 0,1,2).
- **The decision engine** is `engFullH r E gE btE = engBr r (T1 r) (engCmd r
  E gE btE)` (L92_Hr3.lean:80): `lookCmd` for short inputs (len < T1 r),
  `engCmd` (the edge-network engine) for long inputs. This is the concrete
  engine satisfying `EngVal'` + `EngCostF`.
- **The value aggregation** is `EdgeNetValueF r C` (L104_Engine.lean:13): the
  edge-network value `(C.D m len 0 s.ar).inner.value` equals
  `(Zc (r+1) x tau : ZMod m)` — proven from `EdgeCoreF` (L96) + `RealRep` via
  `rNet_value` + `edgeCount_real_eq_Zc`. This is the formal "big piece"
  (edge_value = the count).
- **The chain:** `EdgeCoreF` + `RealRep` -> `EdgeNetValueF` ->
  `engFullHF_val`/`engFullHF_cost` (L104_Engine.lean:92,100) ->
  `oracleF_spec` (L104_Eng.lean:33: `ESpec (r+1) (oraC1 (r+1) S engFullH) Tc`,
  `Tc` subexponential) -> `mergeF_data` (L104_Eng.lean:107: `GateSpec Gx G fl
  Tg /\ ZSpecAt Gx (r+1) c T`, both subexponential) -> `subexponentialRate_engF`
  (L104_Eng.lean:126) -> `subexp_ge2` -> `subexponentialRate_all`
  (L104_Final.lean:76: `forall m, SubexponentialRateStmt m`, no hypotheses).
- **The audit statement is Lean-verified, no sorryAx** (iteration 65 axiom
  check, `T3_Axiom_Check.lean`): `subexponentialRate_all` and the whole chain
  depend only on `[propext, Classical.choice, Quot.sound]`. For every fixed m,
  one finite-alphabet TM2 machine outputs `lexLeast m` (the lexicographically
  least generic decomposition `R = P_1 + ... + P_m`, `x(P_i) < ceil(p^{1/m})`)
  in `C_k * 2^{L/k}` steps — time `p^{o(1)}`. The original `Solution.lean`
  proof was a `sorry` (L35_Challenge.lean:8); L104 fills it.

So the H1 bridge's open items (state convention, decision-command
construction) are closed by this existing chain; the ZSpec oracle is `oraC1`
wrapping `engFullH` + the guard, and its per-call cost is verified
subexponential. The remaining T3 distance is the native-execution binding
(the mirror's counting network + a run at a mirror size), the growing-m Lean
machine uniformity (Tier B), and the review — see `T3-CLAIM-STATUS.md`
(iteration-65 update).

The CCSpec is restated below (`CCSpecV1`) with v1-tree dependencies (Gx, Conf,
outOf, Zc, encodeNat are all v1/vendor).

Toy/audit tier: [pcc:unverified][SCRATCH-UNCERTIFIED]. Partial formalization
reported as partial (the Lean rules).
-/

namespace ECDLP.L61
open ECDLP Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib Computability

/-- **The withPre instantiation** (the key fact of the bridge).
`Zc m (withPre x τ) τ' = Zc m x τ'`: replacing the instance's prefix by τ and
querying at τ' gives the same count as querying x at τ', because
`withPre (withPre x τ) τ' = withPre x τ'`. -/
theorem zc_withPre (m : ℕ) (x : Inst) (τ τ' : List Bool) :
    Zc m (withPre x τ) τ' = Zc m x τ' := by
  unfold Zc
  have h : withPre (withPre x τ) τ' = withPre x τ' := by
    obtain ⟨p, a, b, xr, yr, π⟩ := x
    simp [withPre]
  rw [h]

/-- **The CCSpec contract** (restated with v1-tree dependencies; the v2
`cc_spec` proves this for `ccCmd`). -/
def CCSpecV1 (m : ℕ) (cc : Cmd) (T : ℕ → ℕ) : Prop :=
  ∀ (x : Inst) (st : St), ECDLP.L77.Gx x → ECDLP.L70.Conf x (pre x) st →
    outOf ((Cmd.run cc st).1.ar 2) = encodeNat (Zc m x (pre x)) ∧
    (Cmd.run cc st).2 ≤ T (encB x).length

/-- **The bridge's key consequence.** The driver's extension query `Zc m x τ`
is answered by the counting engine run on the re-instantiated instance
`withPre x τ` at its own prefix: `Zc m x τ = Zc m (withPre x τ)
(pre (withPre x τ))` (since `pre (withPre x τ) = τ` and `zc_withPre`). This is
how the CCSpec (stated for τ = pre x) reaches the driver's extension queries.
The remaining pieces (the count → bit extraction + the Keep condition, the
arbitrary-τ generalization of the cc_spec proof, the full-tree srcCost, the
TM2/cntLong construction) are named in the module docstring (partial). -/
theorem bridge_extension_query (m : ℕ) (x : Inst) (τ : List Bool) :
    Zc m x τ = Zc m (withPre x τ) (pre (withPre x τ)) := by
  have hpre : pre (withPre x τ) = τ := by
    obtain ⟨p, a, b, xr, yr, π⟩ := x
    simp [pre, withPre]
  rw [hpre]
  exact (zc_withPre m x τ τ).symm

#print axioms zc_withPre
#print axioms bridge_extension_query

end ECDLP.L61
