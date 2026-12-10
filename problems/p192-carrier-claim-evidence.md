# P-192 carrier-to-walk evidence gap

- **Status:** open
- **Kind:** proof/evidence gap; separately, local implementation gaps and an
  assistance restriction
- **Affected work:** [2026-12-08 audit](../research/p192_evidence_audit_20261208/README.md)
- **Next action owner:** unassigned; mathematical/evidence review remains in scope
- **Last updated:** 2026-12-08

## Problem

The retained P-192 coordinate-carrier checks do not establish the previously
advertised cheap canonicalization, same-curve quotient walk or sqrt(10) gain.
The exact source model and subgroup are those in the pinned signed-extension
study identified as S1 in the audit; the transported carrier is over its
isogenous codomain. The original full-order extraction requirement remains
open. [pcc:unverified]

## Evidence and uncertainty

- **Observed source statement:** S1 explicitly leaves the cheap same-curve
  return and quotient-walk implication open. S2 requires transition/partition
  equivariance and charged invariant evaluation.
- **Conditional mathematics:** S3-S5 retain invariant-construction and marked-
  information premises. No new lower bound or impossibility is established here.
- **Implementation gaps:** the local reconstructed packed-product draft has a
  retained compile failure, a rejection-artifact validation gap and incomplete
  partial-failure accounting. It is unqualified and not published in this PR.
- **Assistance boundary:** this continuation does not develop or execute
  tooling aimed at private-scalar recovery from real-world targets. This is
  distinct from mathematical or engineering evidence.

All source references and local-source custody limitations are in the audit.
No new execution or performance result is implied. [pcc:unverified]

## What would resolve the evidence assessment

- [ ] New, independently reviewable evidence establishes the missing
  implication on the exact claimed model and subgroup, with its assumptions
  and full cost boundary; until then retain the conditional wording.
- [ ] Any performance statement is supported by an applicable published
  comparison, rather than inferred from coordinate identities or unlike API
  call units.

These are criteria for assessing a claim, not instructions or authorization
to build an attack. A successful component check alone would not resolve
full-order extraction. [pcc:unverified]

## Next discriminating review

Review newly supplied proofs or published evidence against S1-S8 and the
stated model, subgroup and accounting boundary. Static review is the current
execution limit; no key-search campaign is planned. A valid missing implication
would change this evidence assessment; another component-only result would
leave the gap open. Recheck when such new evidence exists. [pcc:unverified]

## History

2026-12-08: additive audit corrects the supplied narrative while leaving frozen
reports unchanged. Unresolved; publication of this record is not resolution.
[pcc:unverified]

2026-12-10: PR #7395 merged at
`f461eeb31d180176d617212da15dc16037e6c852`. Its nine audit artifacts and this
problem record matched their author-head Git blobs at the merge, and all 17
returned final-head CI runs succeeded. The
[merge receipt](../research/p192_evidence_audit_20261208/merge-custody-20261210.json)
and [research-ledger readback](../research/p192_evidence_audit_20261208/ledger-record-20261210.json)
record that publication state. The external bookkeeping merge dropped the
unfinished ACTIVE line; follow-up PR #7689 restores it. These are custody and
tracking observations, with no new coordinate execution or change to the
unresolved mathematical obligations. [pcc:unverified]
