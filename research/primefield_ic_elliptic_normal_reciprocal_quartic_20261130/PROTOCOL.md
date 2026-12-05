# Reciprocal-quartic sector protocol

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008`

Status: frozen before implementation output. [pcc:unverified]

## Question and construction

On the unchanged Protocol-004 cells, restrict root quartics to sets closed
under `x -> x^-1`. Remove self-inverse roots, partition the remaining `mu_n`
roots into two-element inverse orbits, choose two orbits, form their monic
quartic, and apply Protocol 005's exact triangular inverse and witness replay.

This visits one quartic at `n=5` and six at `n=10`, versus 5 and 210 complete
quartics. It is a sector/coverage experiment, not a complete locator.

## Controls and metrics

- Reconstruct complete Protocol-005 and generic 2+2 witness sets.
- Report reciprocal candidates, inverse trials, retained witnesses, total
  witnesses, target-level and witness-level recall, false positives, and exact
  hashes in every fresh/planted cell.
- For `n=10`, deterministically shuffle the eight non-self-inverse roots into
  four unordered pairs and evaluate all six two-pair unions through the same
  inverse and recovery code. Reject an accidental equality with the true
  inverse pairing. For `n=5`, label the shuffled control degenerate because
  every pairing union is the same four-root set.
- Retain empty sectors and missed planted witnesses. No target or pairing seed
  replacement is allowed.
- Require byte-identical replay, a separate certificate verifier, and mutations
  of a target, pair, quartic, section, witness, control hash, and decision.

## Frozen interpretation

- `RECIPROCAL_SECTOR_COVERAGE` reports exact nonzero recall with zero false
  positives and fewer quartics than the complete arm.
- `RECIPROCAL_SECTOR_EMPTY` reports zero recall with valid controls.
- `INVALID` reports any custody, replay, or correctness failure.

No coverage level is promoted to a complete relation locator, asymptotic
speedup, or scalar-recovery claim. [pcc:unverified]

## Sources

The KB remains unavailable. The source boundary is Protocols 004--007 and the
standard reciprocal pairing of roots of unity. The exact sector experiment was
not located in the fallback repository search; this is not a novelty claim.
