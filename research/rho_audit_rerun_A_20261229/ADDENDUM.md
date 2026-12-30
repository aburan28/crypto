# ADDENDUM — 2026-12-29 (Plan A)

Written by the lead session after the independent verification, which returned
**ok = true** with four nits and no defect affecting a number or the verdict.
`PROTOCOL.md` and `seeds.json` are unedited and still verify against
`FROZEN.sha256`.

## 1. `posthoc.json` has no committed generating script

`posthoc.json` holds the post-hoc, descriptive reading (the IC held at row 32's
own arm, IC-B, against the strengthened rho). Neither `analyze.py` nor
`plot.py` produces it, and the script that did was not retained, so the file is
not reproducible from this directory alone. [pcc:unverified]

The verifier recomputed every number in it from the retained raw data
(`results/main/runs.jsonl`) with its own script and found them correct
[pcc:unverified]; that recomputation lives outside this directory and is not
evidence this study carries. No frozen decision rule uses `posthoc.json`: it is
descriptive only, and §"Distance remaining to rho" of `RESULTS.md` marks it as
such.

## 2. `PROTOCOL.md` §4 names the wrong Python version

§4 says python3 3.12; `FROZEN.sha256` records python3 3.13.18 and the host ran
3.13.18. The frozen file carries the wrong string. No result depends on it, and
`PROTOCOL.md` is not edited, per the freeze rule.

## 3. The frozen SURVIVES rule is narrower than AUDIT.md's

`PROTOCOL.md` §7 drops AUDIT.md's sub-clause "with the per-instance ratios below
the A/A spread" and tightens its per-cell phrasing to "all six cells". Neither
change affects this study's outcome: the verdict is UNRESOLVED because the
wall-time control fails, and that clause is common to both wordings.

## 4. One sentence in RESULTS.md overstates a cell

`RESULTS.md` says that at cI = 30 every cell is unranked "because at h = 0 the
IC is dearer there (1.07-1.19 and 1.00-1.03)". At cI = 30 the 2^28 / T = 4096
cell is 0.998, a 4-of-4 split rather than dearer. [pcc:unverified] The table in
the same section carries the correct value; only the prose generalises.
