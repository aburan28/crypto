# Measure the first-fall and MutantXL degree at j = 0 and j = 1728 against generic j at fixed order

**Status:** draft. **Created:** 2026-11-30. **Source:** `research/summation_polynomial_alternatives_20261130/ADDENDUM_lab_thesaurus_20261201.md` §4 and the thesaurus entry
`isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md` ("Special-j curves and S3 support").

## Question

At fixed group order N, does the prime-field Semaev system for a j = 0 or j = 1728 curve have a lower first-fall and MutantXL closure degree, and a lower counted F4 cost, than a generic-j curve of the same order?

## Why it changes a decision

The lab's thesaurus records this as OPEN-NEXT-STEP and the only Part-1 lead aimed at the solving degree rather than the yield. The measured yield/wall side loses to rho-cubic (89–141× on the V5 crater), and the survey measured only the Macaulay memory split from the automorphism weights (2.2×). A degree drop at fixed N would be the first representation effect on solving degree not excluded by the x-line universality; a null closes the lead.

## Prerequisites

The thesaurus entry lives in isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md ('Special-j curves and S3 support'); no checked-in example measures the prime-field first-fall/MutantXL degree at fixed order yet.

## Cost

Estimate: four matched-order families (generic, j=0, j=1728, and a control) times three sizes, MutantXL closure at small N; no value measured. MutantXL is a calibrated F4 proxy, so the F4 cost must be counted in a second arm.

## What "done" means

Matched-order systems for a generic curve, a j = 0 curve and a j = 1728 curve at the same `N`;
the first-fall degree and the MutantXL closure degree per system, with a counted F4 arm on the
same systems; the result under `research/special_j_degree_20261130` with the exact commands and commit, and an independent
recomputation named in `outputs.verify`.

## Not done yet

`PROTOCOL.md` is not frozen, `code.commit` is not pinned and the example does not exist.
