import LeanExport.Parse
import Lake.Check.Compare

/-! Compare `FiniteBase` and recursively visited dependencies across exports. -/

def main (args : List String) : IO Unit := do
  let [semanticPath, scaledPath] := args
    | throw <| IO.userError "expected tuple and scaled-factor-base export paths"
  let semantic ← LeanExport.parseStream <|
    .ofHandle (← IO.FS.Handle.mk semanticPath .read)
  let scaled ← LeanExport.parseStream <|
    .ofHandle (← IO.FS.Handle.mk scaledPath .read)
  IO.ofExcept <| Lake.Check.compareAt semantic scaled #[] #[] #[`A0SemanticBridge.FiniteBase]
  IO.println "FiniteBase and its recursively visited declarations match"
  match Lake.Check.compareAt semantic scaled #[] #[] #[`A0SemanticBridge.semanticDec_iff_mem] with
  | .error message => IO.println s!"negative control rejected: {message}"
  | .ok _ => throw <| IO.userError "negative control unexpectedly matched"
