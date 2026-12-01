import MachineCollectorBridge
import MachineToyCurve
import ECDLPv2.L116_Alg

/-!
Executable checks for the encoded native collector transcript. These use the
existing machine decoder, acceptance predicate, row decoder and multiplicity
function. D2 records also carry presented coordinates, independently checked
with Mathlib curve operations and the typed finite decomposition oracle.
The position-check theorem connects the executable prefix test to
noncomputable `posAlg`. This is finite replay evidence, not a refinement proof
for Rust curve arithmetic, the decomposition oracle or its runtime.
-/
namespace TensorBoundaryBounds.CollectorReplay
open ECDLP.L116

/-- Executable certificate for one selected accepted draw. -/
def selectedPositionCheck {O : Type*} {m f s Nd : Nat}
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (r : Fin f ⊕ Fin s) (d : Fin Nd) : Bool :=
  decide (d.val ≤ w.length ∧ accD dec w d.val ∧
    nColl dec (w.take d.val) = rowIdx r)

/-- Every accepted executable position certificate agrees with upstream posAlg,
including on transcripts whose remaining rows have not filled yet. -/
theorem selectedPositionCheck_sound {O : Type*} {m f s Nd : Nat} [NeZero Nd]
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (r : Fin f ⊕ Fin s) (d : Fin Nd)
    (h : selectedPositionCheck dec w r d = true) :
    (posAlg dec w r : Fin Nd).val = d.val := by
  obtain ⟨hlen, hacc, hcount⟩ := of_decide_eq_true h
  have hc := nColl_take dec w d.val hlen
  have hn : Nat.nth (accD dec w) (rowIdx r) = d.val := by
    rw [← hcount, hc]
    exact Nat.nth_count hacc
  simp [posAlg, hn, d.isLt]

/-- Decode the exact output tag and witness payload; malformed success payloads
are errors, never silently reclassified as failed oracle answers. -/
def parseCode (s : String) : Except String (MachineDecompositionAnswer 1) := do
  if s == "0" then return none
  let '1' :: rest := s.toList | throw "invalid output tag"
  let bits ← rest.mapM fun c =>
    if c == '0' then pure false else if c == '1' then pure true else throw "non-bit"
  let some witness := parseMachineWitness 2 bits | throw "malformed witness"
  if (machineAnswerDecoder 5 1 (some witness)).isNone then throw "invalid label bounds"
  return some witness

def natField (s : String) : IO Nat :=
  match s.toNat? with
  | some n => pure n
  | none => throw (IO.userError "invalid natural")

def require (b : Bool) (message : String) : IO Unit :=
  if b then pure () else throw (IO.userError message)

abbrev Answer := MachineDecompositionAnswer 1
abbrev Selected := Nat × Nat × List Nat

def checkRound (nu : Nat) (history : List Answer) (selected : List Selected)
    (accepted retained : Nat) : IO Unit := do
  let dec := machineAnswerDecoder 5 1
  require (history.length == 512) "truncated or surplus round"
  require (nColl dec history == accepted) "accepted count mismatch"
  require (selected.length == retained && retained == min accepted 14) "retained count mismatch"
  letI : Decidable (AccAlg (s := 4) (Nd := 512) dec history) := by
    unfold AccAlg
    infer_instance
  require ((decide (AccAlg (s := 4) (Nd := 512) dec history)) == (retained == 14))
    "upstream acceptance mismatch"
  for (draw,index,expectedRow) in selected do
    if hd : draw < 512 then
      if hi : index < 14 then
        let slot : Fin 10 ⊕ Fin 4 := if h : index < 10 then Sum.inl ⟨index,h⟩
          else Sum.inr ⟨index-10,by omega⟩
        require (selectedPositionCheck dec history slot ⟨draw,hd⟩) "selected position mismatch"
        let labels := rowDec dec (fun _ => (0 : Fin 10)) history draw
        let row := ECDLP.L114.multRow labels
        let actual := (List.finRange 10).map fun col =>
          let entry : Int := row col - if index < 10 && col.val == index then (nu : Int) else 0
          (entry % 19).toNat
        require (actual == expectedRow) "upstream multiplicity/planted row mismatch"
      else throw (IO.userError "selected index out of range")
    else throw (IO.userError "selected draw out of range")

/-- Local negative controls for strict parsing and accepted-position checking. -/
def negativeControls : IO Unit := do
  for code in ["", "00", "1", "10000000", "1000000000", "111100000", "1x0000000"] do
    require (!(parseCode code).isOk) s!"malformed code accepted: {code}"
  let answer ← match parseCode "100000110" with
    | .ok a => pure a
    | .error e => throw (IO.userError e)
  let dec := machineAnswerDecoder 5 1
  let history := [none,answer]
  require (selectedPositionCheck dec history (Sum.inl (0 : Fin 10) : Fin 10 ⊕ Fin 4)
    (1 : Fin 3)) "valid selected position rejected"
  require (!(selectedPositionCheck dec history (Sum.inl (1 : Fin 10) : Fin 10 ⊕ Fin 4)
    (1 : Fin 3))) "wrong accepted ordinal accepted"
  require (!(selectedPositionCheck dec history (Sum.inl (0 : Fin 10) : Fin 10 ⊕ Fin 4)
    (0 : Fin 3))) "rejected draw selected"
  let fullHistory := history ++ List.replicate 510 none
  let correctRow := [0,0,0,0,0,0,1,0,0,0]
  checkRound 1 fullHistory [(1,0,correctRow)] 1 1
  let badRowRejected ← try
      checkRound 1 fullHistory [(1,0,List.replicate 10 0)] 1 1
      pure false
    catch _ => pure true
  require badRowRejected "corrupted multiplicity row accepted"
  let truncatedRejected ← try
      checkRound 1 (fullHistory.take 511) [(1,0,correctRow)] 1 1
      pure false
    catch _ => pure true
  require truncatedRejected "truncated round accepted"
  let wrongCountRejected ← try
      checkRound 1 fullHistory [(1,0,correctRow)] 2 1
      pure false
    catch _ => pure true
  require wrongCountRejected "wrong acceptance summary accepted"
  require ((ToyCurve.ofCoords? 17 1).isNone && (ToyCurve.ofCoords? 1 1).isNone)
    "invalid affine coordinates accepted"
  require ((ToyCurve.fromWire? [0,5,1]).isNone && (ToyCurve.fromWire? [2,0,0]).isNone)
    "invalid infinity encoding accepted"
  require ((ToyCurve.oracle 0).isNone) "identity decomposition accepted"
  let sum := ToyCurve.basePoint 0 + ToyCurve.basePoint 6
  require (ToyCurve.oracle sum == some (0,6)) "valid generic point decomposition rejected"
  require (!(decide (ToyCurve.GenericSum (sum + ToyCurve.generator) (0,6))))
    "wrong decomposition sum accepted"
  require (!(decide (ToyCurve.GenericSum (ToyCurve.basePoint 0 + ToyCurve.basePoint 1) (0,1))))
    "nongeneric equal-x pair accepted"
  for point in [ToyCurve.generator,ToyCurve.auxiliary1,ToyCurve.auxiliary2] do
    require ((19 : Nat) • point == 0) "fixed-point order mismatch"

end TensorBoundaryBounds.CollectorReplay

open TensorBoundaryBounds TensorBoundaryBounds.CollectorReplay

/-- Replay the full record stream; separated from file I/O for adversarial controls. -/
def replayText (text : String) : IO Unit := do
  let mut active := false
  let mut nu := 0
  let mut previous : Option (Nat × Nat) := none
  let mut targets : List (Nat × Nat) := []
  let mut history : List Answer := []
  let mut selected : List Selected := []
  let mut count := 0
  let mut rounds := 0
  let mut draws := 0
  let mut selectedTotal := 0
  let mut targetPoint : ToyCurve.Point := 0
  for line in text.splitOn "\n" do
    if line == "" then continue
    match line.splitOn " " with
    | ["R",xs,ys,ns] =>
      require (!active) "unfinished round"
      let x ← natField xs; let y ← natField ys; let n ← natField ns
      require (x < 17 && y < 17 && y*y%17 == (x*x*x+2*x+2)%17 && n < 19) "invalid round header"
      let some point := ToyCurve.ofCoords? x y | throw (IO.userError "invalid typed curve point")
      require ((19 : Nat) • point == 0) "target order mismatch"
      targetPoint := point
      if previous == some (x,y) then
        require (n == nu+1) "nonconsecutive shift"
      else
        require (n == 0 && !targets.contains (x,y)) "duplicate target or missing initial shift"
        targets := (x,y) :: targets
      previous := some (x,y)
      nu := n; active := true; history := []; selected := []; count := 0
    | "D2" :: code :: indexText :: fields =>
      require (active && history.length < 512 && fields.length == 17) "invalid draw record"
      let index ← natField indexText
      let values ← fields.mapM natField
      require (values.all (· < 19)) "unreduced transcript data"
      let draw := history.length
      let number := (1009*draw+37)%19^4
      require (values.take 4 == (List.range 4).map (fun j => number / 19^j % 19)) "tag stream mismatch"
      let answer ← match parseCode code with
        | .ok a => pure a
        | .error e => throw (IO.userError e)
      let accepted := (machineAnswerDecoder 5 1 answer).isSome
      let tags : Fin 4 → Nat := fun i => values[i.val]?.getD 0
      let presented := ToyCurve.presentedPoint targetPoint tags nu count
      let some nativePoint := ToyCurve.fromWire? (values.drop 14) |
        throw (IO.userError "invalid native presented point")
      require (nativePoint == presented) "native/Mathlib presented-point mismatch"
      let decoded := (machineAnswerDecoder 5 1 answer).map fun labels => (labels 0,labels 1)
      require (ToyCurve.oracle presented == decoded) "typed generic decomposition mismatch"
      let expectedIndex := if accepted && count < 14 then count else 14
      require (index == expectedIndex) "wrong accepted-row selection"
      if expectedIndex < 14 then
        selected := selected ++ [(draw,index,(values.drop 4).take 10)]
      else require (((values.drop 4).take 10).all (· == 0)) "unused row data"
      history := history ++ [answer]
      if accepted then count := count+1
    | ["S",as,rs] =>
      require active "summary outside round"
      let a ← natField as; let r ← natField rs
      checkRound nu history selected a r
      require (a == count) "stream count mismatch"
      rounds := rounds+1; draws := draws+history.length; selectedTotal := selectedTotal+selected.length
      active := false
    | _ => throw (IO.userError "invalid transcript record")
  require (!active && targets.length == 18) "incomplete target panel"
  IO.println s!"PASS: {targets.length} targets, {rounds} full rounds, {draws} typed point/oracle checks, {selectedTotal} selected rows"


def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "expected transcript file")
  negativeControls
  let record := fun (code : String) (x y : Nat) =>
    let fields := [18,1,0,0] ++ List.replicate 10 0 ++ [1,x,y]
    "R 5 1 0\nD2 " ++ code ++ " 14 " ++ String.intercalate " " (fields.map toString) ++ "\n"
  for (text,reason) in [
      (record "0" 6 3, "native/Mathlib presented-point mismatch"),
      (record "100000110" 5 1, "typed generic decomposition mismatch")] do
    let observed ← try
        replayText text
        pure ""
      catch error => pure error.toString
    require ((observed.splitOn reason).length > 1) "corrupted point record escaped its semantic check"
  let text ← IO.FS.readFile path
  replayText text
