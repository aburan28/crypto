import LeanExport.Parse
import Lake.Check.Compare

/-! Compare `fb` and recursively visited dependencies across two exports. -/

def main (args : List String) : IO Unit := do
  let [semanticPath, coveragePath] := args
    | throw <| IO.userError "expected semantic and coverage export paths"
  let semantic ← LeanExport.parseStream <|
    .ofHandle (← IO.FS.Handle.mk semanticPath .read)
  let coverage ← LeanExport.parseStream <|
    .ofHandle (← IO.FS.Handle.mk coveragePath .read)
  IO.ofExcept <| Lake.Check.compareAt semantic coverage #[] #[] #[`ECDLP.L43.fb]
  IO.println "fb and its recursively visited declarations match"
  match Lake.Check.compareAt semantic coverage #[] #[] #[`A0SemanticBridge.shortFb_iff] with
  | .error message => IO.println s!"negative control rejected: {message}"
  | .ok _ => throw <| IO.userError "negative control unexpectedly matched"
