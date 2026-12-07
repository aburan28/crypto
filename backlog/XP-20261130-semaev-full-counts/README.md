# Native record of the monomial counts of the full Semaev polynomials and their elementary-symmetric encodings

**Status:** draft. **Created:** 2026-11-30. **Source:** `research/summation_polynomial_alternatives_20261130/SURVEY.md` and its notes.

## Question

What are the monomial counts, per-variable degrees and elementary-symmetric encoding counts of the full S_3, S_4 and S_5, and of the target-specialised S_4, when the repository's own tools compute them?

## Why it changes a decision

The verified-tooling skill lists this quantity as a registry gap: three survey agents re-derived 13 / 439 / 54777 and 5 / 43 / 1100 in scratch code, and FHJRV Table 2 reports 5 / 36 / 940 for objects nobody has matched to a native run. A recorded native value closes the gap, settles or scopes the disagreement, and stops the next survey from writing sympy for it.

## Prerequisites

No checked-in tool computes the elementary-symmetric encoding of the full S_n; write the example and its test before ready.

## Cost

Not estimated: the examples have not been timed at a recorded commit. A cold release build of the crate is about 8 GB of target; the examples themselves are expected to run in seconds to minutes.

## What "done" means

The outputs land under `research/native_semaev_counts_20261130` with the exact commands and commit, the
independent check named in `outputs.verify` passes, and the result is recorded in the
survey's follow-up and in the `verified-tooling` registry (isogeny-labs/workspace).

## Not done yet

`PROTOCOL.md` is not frozen and `code.commit` is not pinned, so the card cannot be
promoted to `ready` as written.
