# Errata: the E' engine check

The independent validation (`validator-report.md`, `validator-report.json`, standing
`pass_with_errata`) raised five errata, all of severity low. None changes a prediction, the
verdict or the headline [pcc:unverified]. This file records them and what was done.

## Corrected in README.md after validation

- **E1.** The cost-neutrality wording ("does not depend on the curve at all", "to within 1e-5 in
  all 9 cells", "exactly neutral", "identically 1") is wrong as a literal bound at (18, 6), where
  the E'/E ratio of mean `field_ops` per target is 1.0000420 (E 3,030,831,824.9, E'
  3,030,959,163.96), 4.2 times the bound stated; the other eight cells are within 6.12e-6. The
  README now says "to within 5e-5 in all 9 cells, and to within 1e-5 in 8", names the (18, 6) gap
  and its consistency with the per-target spread there (z = 0.52). P3's band is [0.90, 1.10], so
  P3 is unaffected [pcc:unverified].
- **E2.** The "Run" section gave the yield phase as 23:01 to 01:29; the first yield cell started at
  2026-12-05T22:59:53Z. Corrected to 22:59.
- **E3.** Result sentences in "Reading" bullets 1 and 2, in the "Unit note" and in the figure
  caption carried no `[pcc:unverified]` tag, which PROTOCOL.md requires of every result sentence.
  Tags added.
- **E5.** The "Answer" headline called the failures "failures of the preregistered magnitudes, not
  of the direction". At (16, 5) P2's CI-excludes-1 clause also failed, and the interval at (16, 6)
  includes 1. The headline and "Reading" bullet 1 now say so, and the direction is stated as
  resting on the 7 of 9 cells whose intervals exclude 1 [pcc:unverified].

## Not corrected: a frozen file

- **E4.** The frozen `analyse.py` implements three clauses of PROTOCOL.md more weakly than the
  protocol states: its P7 reads `control_check.json["ok"]` and does not check that every cell's
  `ext.bin_sha256` equals the freeze value; its P4 "held" ignores the "transport share below 1e-3"
  clause; and it compares the four system descriptors on the last cell of each (k, t, arm) rather
  than on every frame. `analyse.py` is pinned by `FREEZE.sha256`, so it is left byte-identical and
  this note stands in place of an edit.
  The validation verified all three omitted clauses independently and each holds: the freeze
  binary's sha256 is in 5,557 of 5,557 cell records, the largest transport share is 2.77e-6, and
  the descriptor set is single-valued over every frame of each cell [pcc:unverified]. So the three
  predictions would have held under the stricter reading too.
  `analysis.md` also prints "P7 ... held ()" with an empty parenthesis, and `analysis.json`'s
  verdict string says "report which prediction failed" instead of naming P2 and P4; the README
  names them.

## Scope of the validation

The validation ran in two parts by two agents, each with its own code, kept outside the study
directory and copied here under `validation/` after the fact. What it did not do, in its own words:
the binary was not rebuilt from the engine commit 2de7c113d3; the README's test and clippy claims
were not re-run; 132 of the 150 cost cells were not replayed; and it could not run
`tools/lessons.py`, because its brief forbade repository edits.
