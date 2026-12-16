import ConLeche.Driver.Cli
import ConLeche.Verify.Frontend.ModelIO

namespace ConLeche.Driver

open ConLeche Frontend Cached

/-- The literal `--jobs=1` value parses as one worker.  `String.toNat?` is an
`@[extern]`-backed slice fold, opaque to the kernel's default reduction; the
`Init.Data.String.Lemmas` spec lemmas rewrite its slice iterator and fold to
list operations on `copy.toList`, after which the literal decides. -/
theorem jobsCount_one : jobsCount "1" = .ok 1 := by
  simp [jobsCount, String.toNat?, String.Slice.toNat?, String.Slice.isNat]

/-- The literal `--progress=10000` value is a declaration count, not a
percentage or a seconds pace.  `String.endsWith` is likewise opaque to the
kernel, so its `Init.Data.String.Lemmas` suffix characterization is applied to
the two concrete suffixes first. -/
theorem progressPace_10000 : progressPace "10000" = .ok (.every 10000) := by
  simp only [progressPace]
  rw [String.endsWith_eq_endsWith_toSlice,
    show "10000".toSlice.endsWith "%" = false from by
      rw [String.Slice.endsWith_string_eq_false_iff]; decide]
  rw [String.endsWith_eq_endsWith_toSlice,
    show "10000".toSlice.endsWith "s" = false from by
      rw [String.Slice.endsWith_string_eq_false_iff]; decide]
  simp only [Bool.false_eq_true, ↓reduceIte]
  simp [String.toNat?, String.Slice.toNat?, String.Slice.isNat]

theorem parseArgs_flagged_compare (c s : String) :
    parseArgs ["--verified", "--jobs=1", "--progress=10000", "--compare", "--", c, s] {} =
      { compare := true, jobs := some 1, progress := .every 10000, files := #[c, s] } := by
  simp [parseArgs, Args.closed, flagValue, jobsCount_one, progressPace_10000]

theorem helpWanted_flagged_compare (c s : String) :
    helpWanted ["--verified", "--jobs=1", "--progress=10000", "--compare", "--", c, s] = false := by
  simp [helpWanted]

theorem runArgs_flagged_compare_run {c s : String} {fs : FS} {hs hs' : HS}
    (h : (runArgs ["--verified", "--jobs=1", "--progress=10000", "--compare", "--", c, s] :
      ModelIO _) fs hs (.ok 0) hs') :
    ModelIO.CanGive (compareJsonG ⟨c, s⟩ .verified Cached.maxNatSizeDefault (.every 10000) 1)
      fs 0 := by
  suffices H : ModelIO.AllOk
      (runArgs ["--verified", "--jobs=1", "--progress=10000", "--compare", "--", c, s]) fs hs
      (fun x => x = 0 → ModelIO.CanGive
        (compareJsonG ⟨c, s⟩ .verified Cached.maxNatSizeDefault (.every 10000) 1) fs 0) from
    H 0 hs' h rfl
  refine ModelIO.allOk_tryCatch ?_ fun _ _ _ => ?_
  · simp only [helpWanted_flagged_compare, parseArgs_flagged_compare]
    intro x hs₂ hx h0
    subst h0
    simp only [Bool.false_eq_true, ↓reduceIte, Array.isEmpty, List.isEmpty, Bool.not_true,
      Array.size_empty, decide_true, Bool.or_false] at hx
    split at hx
    · simp [eprintln] at hx
    · exact ⟨_, _, hx⟩
  · simp

#print axioms jobsCount_one
#print axioms progressPace_10000
#print axioms parseArgs_flagged_compare
#print axioms helpWanted_flagged_compare
#print axioms runArgs_flagged_compare_run

end ConLeche.Driver
