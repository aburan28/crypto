# Run cuso's Groebner-optimal shift search on S_3, S_4 and S_5 in both encodings

**Status:** draft. **Created:** 2026-11-30. **Source:** `research/summation_polynomial_alternatives_20261130/SURVEY.md` and its notes.

## Question

Does any Groebner-optimal (non-triangular) shift set reach a delta above 1/6, 1/24, 1/80 on the target-specialised S_3, S_4 and S_5, in the x-encoding and in the elementary-symmetric encoding?

## Why it changes a decision

The recorded W10 closure covers full-rank triangular single-polynomial lattices; Groebner-optimal shifts are the first route its own section 7 leaves open. A value above 1/6 on S_3 beats the recorded closure and locates where its charging argument fails, since that argument assumes each shift's support lies in the monomial set. A value at most 1/6 closes the strongest published non-triangular strategy and shrinks the open list to non-top-corner leading monomials and sublattices.

## Prerequisites

cuso (keeganryan/cuso, ePrint 2024/1577) needs Sage; inputs are the support JSON written by lit2026_w10_coppersmith_bound --part support.

## Cost

Estimate from the survey's assessment (about one day of symbolic computation, no lattice reduction); not a measurement.

## What "done" means

The outputs land under `research/cuso_semaev_20261130` with the exact commands and commit, the
independent check named in `outputs.verify` passes, and the result is recorded in the
survey's follow-up and in the `verified-tooling` registry (isogeny-labs/workspace).

## Not done yet

`PROTOCOL.md` is not frozen and `code.commit` is not pinned, so the card cannot be
promoted to `ready` as written.
