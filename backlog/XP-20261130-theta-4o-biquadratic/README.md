# Build the |4O| biquadratic addition-law system and check that its x-elimination ideal is exactly S_{m+1}

**Status:** draft. **Created:** 2026-11-30. **Source:** `research/summation_polynomial_alternatives_20261130/SURVEY.md` and its notes.

## Question

Does the structure-free level-4 embedding (1 : x : x^2 : y) with Riemann's biquadratic addition law give a decomposition system whose x-projection is S_{m+1} and whose solver profile is at or above the complete-addition tree's, on a prime-order, a cofactor-2 and a cofactor-4 curve?

## Why it changes a decision

It is the one theta-type system the repository has never built. An exact x-projection with a solver profile at or above the tree's closes the level-4 addition-law encoding on every curve class; a projection that is a proper multiple is an instrument defect; a quotient that beats the flat system by two or more degrees would be new and would be a property of the FGHR/FHJRV quotient.

## Prerequisites

No checked-in tool builds the |4O| system; it needs an example, tests and an identity certificate before ready.

## Cost

Estimate from the tier-0 campaign of 2026-11-05, where comparable m = 3, 4 systems with B at most 12 took seconds to about 150 s each in Sage; nine curves-times-m cells times three B values, plus msolve cross-checks. Extrapolation, not a measurement.

## What "done" means

The outputs land under `research/theta_4o_biquadratic_20261130` with the exact commands and commit, the
independent check named in `outputs.verify` passes, and the result is recorded in the
survey's follow-up and in the `verified-tooling` registry (isogeny-labs/workspace).

## Not done yet

`PROTOCOL.md` is not frozen and `code.commit` is not pinned, so the card cannot be
promoted to `ready` as written.
