import MachineCollectorBridge
import MachineToyCurve
import MachineMatrixCertificate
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

def selectedDraw (selected : List Selected) (i : Nat) : Nat :=
  (selected[i]?.getD (0,0,[])).1

def topMatrix (history : List Answer) (selected : List Selected) : Matrix (Fin 10) (Fin 10) Int :=
  fun i => ECDLP.L114.multRow
    (ECDLP.L116.rowDec (machineAnswerDecoder 5 1) (fun _ => 0) history (selectedDraw selected i.val))

def lowerMatrix (history : List Answer) (selected : List Selected) : Matrix (Fin 4) (Fin 10) Int :=
  fun i => ECDLP.L114.multRow
    (ECDLP.L116.rowDec (machineAnswerDecoder 5 1) (fun _ => 0) history (selectedDraw selected (10+i.val)))

def plantedMatrix (nu : Nat) (history : List Answer) (selected : List Selected) :
    Matrix (Fin 10) (Fin 10) (ZMod 19) :=
  (topMatrix history selected - Matrix.scalar (Fin 10) (nu : Int)).map (Int.castRingHom (ZMod 19))

def rowNumber : Fin 10 ⊕ Fin 4 → Nat
  | .inl i => i.val
  | .inr i => 10+i.val

def selectedTags (selected : List Selected) : (Fin 10 ⊕ Fin 4) → Fin 4 → ZMod 19 :=
  fun i j => (((1009*selectedDraw selected (rowNumber i)+37)%19^4) / 19^j.val % 19 : Nat)

/-- The concrete acceptance predicate used by successful transcript replay. -/
def acceptedRecoveryCheck (nu : Nat) (history : List Answer) (selected : List Selected)
    (target : ToyCurve.Point) (inverse : Matrix (Fin 10) (Fin 10) (ZMod 19))
    (kernel : Matrix (Fin 4) (Fin 10 ⊕ Fin 4) (ZMod 19))
    (projected : Matrix (Fin 4) (Fin 4) (ZMod 19)) (z : ZMod 19) : Bool :=
  MatrixCertificate.recoveryCheck
    ![ToyCurve.auxiliary1,ToyCurve.auxiliary2,ToyCurve.generator,target]
    ToyCurve.basePoint (topMatrix history selected) (lowerMatrix history selected)
    (nu : Int) (selectedTags selected) inverse kernel projected z

/-- Concrete accepted certificates imply the scalar equation with no ambient
curve-order assumption. Raw-text parser refinement is a separate obligation. -/
theorem acceptedRecoveryCheck_sound (nu : Nat) (history : List Answer) (selected : List Selected)
    (target : ToyCurve.Point) (inverse : Matrix (Fin 10) (Fin 10) (ZMod 19))
    (kernel : Matrix (Fin 4) (Fin 10 ⊕ Fin 4) (ZMod 19))
    (projected : Matrix (Fin 4) (Fin 4) (ZMod 19)) (z : ZMod 19)
    (h : acceptedRecoveryCheck nu history selected target inverse kernel projected z = true) :
    z.val • ToyCurve.generator = target :=
  MatrixCertificate.recoveryCheck_sound ToyCurve.auxiliary1 ToyCurve.auxiliary2
    ToyCurve.generator target ToyCurve.group_torsion ToyCurve.basePoint
    (topMatrix history selected) (lowerMatrix history selected) (nu : Int)
    (selectedTags selected) inverse kernel projected z h

/-- The fixed certificate wire layout, decoded once for all stage checks. -/
structure DecodedCertificate where
  flag : Nat
  scalar : ZMod 19
  inverse : Matrix (Fin 10) (Fin 10) (ZMod 19)
  kernel : Matrix (Fin 4) (Fin 10 ⊕ Fin 4) (ZMod 19)
  projected : Matrix (Fin 4) (Fin 4) (ZMod 19)

def decodeCertificate (fields : List Nat) : Option DecodedCertificate :=
  if fields.length == 174 && fields.all (· < 19) && fields[0]?.getD 2 < 2 then
    some {
      flag := fields[0]?.getD 2
      scalar := (fields[1]?.getD 0 : Nat)
      inverse := fun i j => (fields[2+i.val*10+j.val]?.getD 0 : Nat)
      kernel := fun i j => (fields[102+i.val*14+rowNumber j]?.getD 0 : Nat)
      projected := fun i j => (fields[158+i.val*4+j.val]?.getD 0 : Nat) }
  else none

/-- Pure successful recovery from arbitrary natural-number certificate fields.
This endpoint does not assume valid parsing, reduced fields, or final scalar equality. -/
def recoverCertificate (nu : Nat) (history : List Answer) (selected : List Selected)
    (target : ToyCurve.Point) (fields : List Nat) : Option Nat :=
  match decodeCertificate fields with
  | none => none
  | some c =>
    if c.flag = 1 ∧ acceptedRecoveryCheck nu history selected target
        c.inverse c.kernel c.projected c.scalar = true then some c.scalar.val
    else none

theorem recoverCertificate_sound (nu : Nat) (history : List Answer) (selected : List Selected)
    (target : ToyCurve.Point) (fields : List Nat) (z : Nat)
    (h : recoverCertificate nu history selected target fields = some z) :
    z • ToyCurve.generator = target := by
  cases hd : decodeCertificate fields with
  | none => simp [recoverCertificate, hd] at h
  | some c =>
    simp only [recoverCertificate, hd] at h
    split at h
    · rename_i good
      have hz := Option.some.inj h
      rw [← hz]
      exact acceptedRecoveryCheck_sound nu history selected target
        c.inverse c.kernel c.projected c.scalar good.2
    · contradiction

/-- Parse the exact space-delimited C record using the same natural-number
parser as the remaining transcript fields. Empty tokens are rejected. -/
def parseCertificateRecord (record : String) : Option (List Nat) :=
  match record.splitOn " " with
  | "C" :: fields => fields.mapM String.toNat?
  | _ => none

/-- Coordinate-input successful recovery from an arbitrary raw C record.
History/selected rows are checked again by the underlying certificate predicate. -/
def recoverRecord (x y nu : Nat) (history : List Answer) (selected : List Selected)
    (record : String) : Option Nat :=
  match ToyCurve.ofCoords? x y, parseCertificateRecord record with
  | some target, some fields => recoverCertificate nu history selected target fields
  | _, _ => none

/-- Any returned scalar corresponds to the input coordinates, without a
well-formed-record assumption or an assumed final point comparison. -/
theorem recoverRecord_sound (x y nu : Nat) (history : List Answer) (selected : List Selected)
    (record : String) (z : Nat)
    (h : recoverRecord x y nu history selected record = some z) :
    ToyCurve.ofCoords? x y = some (z • ToyCurve.generator) := by
  cases hpoint : ToyCurve.ofCoords? x y with
  | none => simp [recoverRecord, hpoint] at h
  | some target =>
    cases hfields : parseCertificateRecord record with
    | none => simp [recoverRecord, hpoint, hfields] at h
    | some fields =>
      simp only [recoverRecord, hpoint, hfields] at h
      have correct := recoverCertificate_sound nu history selected target fields z h
      rw [correct]

/-- Check the native inverse/kernel/projection and the actual field Howell
output, then check the claimed scalar against the typed curve target. -/
def checkCertificate (nu : Nat) (history : List Answer) (selected : List Selected)
    (target : ToyCurve.Point) (fields : List Nat) : IO Bool := do
  require (selected.length == 14) "invalid matrix certificate shape"
  let decoded ← match decodeCertificate fields with
    | none => throw (IO.userError "invalid matrix certificate shape")
    | some c => pure c
  let flag := decoded.flag
  let scalar := decoded.scalar.val
  let inverse := decoded.inverse
  let kernel := decoded.kernel
  let projected := decoded.projected
  let top := plantedMatrix nu history selected
  let lower := (lowerMatrix history selected).map (Int.castRingHom (ZMod 19))
  require (MatrixCertificate.inverseCheck top inverse) "inverse certificate mismatch"
  require (MatrixCertificate.kernelCheck lower inverse kernel) "kernel certificate mismatch"
  require (decide (kernel * Matrix.fromRows top lower = 0)) "kernel product mismatch"
  let expected : Matrix (Fin 4) (Fin 4) (ZMod 19) :=
    ECDLP.L114.combHom (AddMonoidHom.id (Fin 4 → ZMod 19)) kernel (selectedTags selected)
  require (decide (projected = expected)) "combHom projection mismatch"
  for i in List.finRange 4 do
    require (ToyCurve.evaluateTags target (fun j => (projected i j).val) == 0)
      "projected curve relation mismatch"
  let recovered := PrimeHowell.fieldHowell projected
  if flag == 0 then
    require (scalar == 0 && recovered.isNone) "missing-scalar certificate mismatch"
    return false
  else
    require (flag == 1 && recovered == some (scalar : ZMod 19)) "Howell scalar mismatch"
    require (recoverCertificate nu history selected target fields == some scalar)
      "combined recovery certificate mismatch"
    require (scalar • ToyCurve.generator == target) "final scalar multiplication mismatch"
    return true

/-- Local negative controls for strict parsing and accepted-position checking. -/
def negativeControls : IO Unit := do
  for bad in ["", "Z 0", "C -1", "C 1 x", "C  1", "C 1 ", " C 1"] do
    require ((parseCertificateRecord bad).isNone) "malformed raw certificate parsed"
    require ((recoverRecord 5 1 0 [] [] bad).isNone) "malformed raw record returned scalar"
  let zeroFields := List.replicate 174 0
  let zeroRecord := "C " ++ String.intercalate " " (zeroFields.map toString)
  require (parseCertificateRecord zeroRecord == some zeroFields) "valid raw fields rejected"
  for (x,y) in [(17,1),(1,1)] do
    require ((recoverRecord x y 0 [] [] zeroRecord).isNone) "invalid coordinates accepted"
  require ((decodeCertificate zeroFields).isSome) "valid field shape rejected"
  for bad in [[], zeroFields.take 173, zeroFields ++ [0],
      zeroFields.set 0 2, zeroFields.set 1 19, zeroFields.set 173 19] do
    require ((decodeCertificate bad).isNone) "malformed certificate fields accepted"
    require ((recoverCertificate 0 [] [] ToyCurve.generator bad).isNone)
      "malformed fields returned a scalar"
  require ((recoverCertificate 0 [] [] ToyCurve.generator zeroFields).isNone)
    "failure flag returned a scalar"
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
  let identity : Matrix (Fin 2) (Fin 2) (ZMod 19) := 1
  let vector : Fin 2 → ZMod 19 := ![1,0]
  require (MatrixCertificate.inverseCheck identity identity) "valid inverse rejected"
  require (!(MatrixCertificate.inverseCheck identity 0)) "bad inverse accepted"
  require (MatrixCertificate.singularCheck (0 : Matrix (Fin 2) (Fin 2) (ZMod 19)) vector)
    "valid singularity witness rejected"
  require (!(MatrixCertificate.singularCheck identity vector)) "false singularity accepted"
  require (!(MatrixCertificate.singularCheck (0 : Matrix (Fin 2) (Fin 2) (ZMod 19)) 0))
    "zero singularity witness accepted"
  let weights : Fin 4 → ZMod 19 := ![0,0,1,7]
  let top : Matrix (Fin 1) (Fin 1) Int := 1
  let lower : Matrix (Fin 1) (Fin 1) Int := 0
  let tags : (Fin 1 ⊕ Fin 1) → Fin 4 → ZMod 19 :=
    Sum.elim (fun _ => 0) (fun _ => ![0,0,7,-1])
  let kernel : Matrix (Fin 1) (Fin 1 ⊕ Fin 1) (ZMod 19) := Matrix.fromCols 0 1
  let projected : Matrix (Fin 1) (Fin 4) (ZMod 19) := fun _ => ![0,0,7,-1]
  let check := MatrixCertificate.recoveryCheck weights (fun _ : Fin 1 => (0 : ZMod 19))
    top lower 0
  require (check tags 1 kernel projected 7) "valid combined certificate rejected"
  let badTags : (Fin 1 ⊕ Fin 1) → Fin 4 → ZMod 19 :=
    Sum.elim (fun _ => ![0,0,1,0]) (fun _ => ![0,0,7,-1])
  require (!(check badTags 1 kernel projected 7)) "bad input relation accepted"
  require (!(check tags 0 kernel projected 7)) "combined bad inverse accepted"
  require (!(check tags 1 0 projected 7)) "combined bad kernel accepted"
  require (!(check tags 1 kernel 0 7)) "combined bad projection accepted"
  require (!(check tags 1 kernel projected 8)) "combined bad scalar accepted"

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
  let mut pending := false
  let mut targetSolved := false
  let mut inverses := 0
  let mut singular := 0
  let mut solved := 0
  for line in text.splitOn "\n" do
    if line == "" then continue
    match line.splitOn " " with
    | ["R",xs,ys,ns] =>
      require (!active && !pending) "unfinished round or missing certificate"
      let x ← natField xs; let y ← natField ys; let n ← natField ns
      require (x < 17 && y < 17 && y*y%17 == (x*x*x+2*x+2)%17 && n < 19) "invalid round header"
      let some point := ToyCurve.ofCoords? x y | throw (IO.userError "invalid typed curve point")
      require ((19 : Nat) • point == 0) "target order mismatch"
      targetPoint := point
      if previous == some (x,y) then
        require (!targetSolved && n == nu+1) "nonconsecutive shift or retry after success"
      else
        require (previous.isNone || targetSolved) "target ended without scalar certificate"
        require (n == 0 && !targets.contains (x,y)) "duplicate target or missing initial shift"
        targets := (x,y) :: targets
        targetSolved := false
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
        let row := (values.drop 4).take 10
        let rowPoint := (List.finRange 10).foldl (fun sum j =>
          sum + (row[j.val]?.getD 0) • ToyCurve.basePoint j) 0
        require (rowPoint == ToyCurve.evaluateTags targetPoint tags) "selected curve row mismatch"
        selected := selected ++ [(draw,index,row)]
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
      pending := true
    | ["X"] =>
      require (pending && !active && selected.length < 14) "false exhaustion certificate"
      pending := false
    | "Z" :: fields =>
      require (pending && !active && selected.length == 14 && fields.length == 10)
        "invalid singularity certificate state"
      let values ← fields.mapM natField
      require (values.all (· < 19)) "unreduced singularity certificate"
      let vector : Fin 10 → ZMod 19 := fun i => (values[i.val]?.getD 0 : Nat)
      require (MatrixCertificate.singularCheck (plantedMatrix nu history selected) vector)
        "singularity certificate mismatch"
      singular := singular+1
      pending := false
    | "C" :: _ =>
      require (pending && !active) "matrix certificate outside round"
      let some values := parseCertificateRecord line | throw (IO.userError "invalid raw certificate")
      targetSolved ← checkCertificate nu history selected targetPoint values
      if targetSolved then
        let some (x,y) := previous | throw (IO.userError "missing target coordinates")
        require (recoverRecord x y nu history selected line == some (values[1]?.getD 0))
          "raw coordinate/certificate recovery mismatch"
      inverses := inverses+1
      if targetSolved then solved := solved+1
      pending := false
    | _ => throw (IO.userError "invalid transcript record")
  require (!active && !pending && targetSolved && targets.length == 18 && solved == 18)
    "incomplete certified target panel"
  IO.println s!"PASS: {solved} scalar certificates, {inverses} inverse/kernel certificates, {singular} singularity witnesses, {rounds} full rounds, {draws} point/oracle checks, {selectedTotal} selected rows"


/-- Mutate a valid certificate in memory for an adversarial replay test. -/
def corruptCertificate (text recordPrefix : String) (field : Option Nat) : IO String := do
  let mut changed := false
  let mut lines : Array String := #[]
  for line in text.splitOn "\n" do
    if !changed && line.startsWith recordPrefix then
      let tokens := line.splitOn " "
      let replaced ← match field with
        | none => pure (tokens.take 1 ++ (tokens.drop 1).map (fun _ => "0"))
        | some index => do
          let some old := tokens[index]? | throw (IO.userError "missing mutation field")
          let value ← natField old
          pure (tokens.set index (toString ((value+1)%19)))
      lines := lines.push (String.intercalate " " replaced)
      changed := true
    else lines := lines.push line
  require changed "missing certificate mutation target"
  return String.intercalate "\n" lines.toList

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
  for (recordPrefix,field,reason) in [
      ("C ",some 3,"inverse certificate mismatch"),
      ("C ",some 103,"kernel certificate mismatch"),
      ("C ",some 159,"combHom projection mismatch"),
      ("C 1 ",some 2,"Howell scalar mismatch"),
      ("Z ",none,"singularity certificate mismatch")] do
    let corrupted ← corruptCertificate text recordPrefix field
    let observed ← try
        replayText corrupted
        pure ""
      catch error => pure error.toString
    require ((observed.splitOn reason).length > 1) "corrupted matrix record escaped its intended check"
  replayText text
