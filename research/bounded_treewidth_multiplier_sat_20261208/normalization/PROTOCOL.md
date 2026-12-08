# BTMS1 semantic-normalization falsification

Frozen: 2026-12-08T08:40:44Z, before any retained-candidate normalization
command

Status: successor finite analysis; no new SAT or proof-checker call

## Question

Does terminal width-two model 14 retain its strict-width advantage after
semantic identity buffers and constant/alias degeneracies are removed, or is
the observed width 4 an artifact of representing wires as extra Boolean
factors?

This experiment is deliberately narrower than a family or scaling test. The
frozen `w=2,k=2` timeout still blocks `w=3` and held-out `w=4`. The inputs are
the registered width-two control and all 16 already retained width-two
circuits; no solver is invoked and no candidate is selected or edited by hand.
`[pcc:unverified]`

## Frozen transform

For each gate, remap already normalized inputs and compute its complete truth
function over its distinct nonconstant sources. Replace it by the first exact
match in this fixed order:

1. constant false or true;
2. a direct source;
3. `NOT1` of one source;
4. `AND2`, `OR2`, or `XOR2` of a source pair; or
5. `XOR3` or `MAJ3` of three sources.

If none matches, retain the original operation over the remapped inputs. Then
remove gates unreachable from outputs, preserve topological order, pad the
frozen slot count with `CONST0`, and compute a fresh shared-signal order. The
transform performs no common-subexpression elimination, reassociation,
global rewrite search, candidate-specific rule, or strict-order tuning.

The implementation and this protocol must be committed and remotely
published before the first command over a retained candidate.

## Required controls

- Exhaustively compare every normalized candidate with its source on all 16
  width-two assignments.
- Independently replay every normalized candidate as exact multiplication.
- Exhaustively test every local gate operation over constants and aliased
  inputs against the emitted replacement.
- Show that two planted identity buffers on the registered control disappear
  while multiplication remains exact.
- Require an output mutation of a normalized control to produce a semantic
  difference.
- Apply the same binary and transform to the registered control and models
  0 through 15; failures or missing candidates invalidate the panel.

## Measurements

Record, before and after normalization:

- live nonconstant gates and direct/operation rewrites;
- strict vertices, edges, interface edges and maximum degree;
- strict lower and upper width with explicit elimination order;
- exact table-operation count and canonical digest; and
- source/normalized candidate hashes plus exhaustive-equivalence result.

Score remains the frozen lexicographic tuple: strict width, exact table
operations, strict edges, maximum degree, live nonconstant gates and canonical
digest. Wall time is not an outcome.

## Decision rule

- **SURVIVES FINITELY:** normalized model 14 still has strict width at least
  one below the normalized control. The corner-product carry topology remains
  a finite lead, but no larger cell opens under this protocol.
- **OPERATION-ONLY:** normalized model 14 has the control's strict width but a
  lower exact operation count. The width breakthrough is disproved; preserve
  the carry identity only as a finite constant-factor rewrite candidate.
- **NORMALIZATION STOP:** normalized model 14 is no better than the normalized
  control under the frozen score. Classify the terminal win as representation
  padding and close this topology lane.
- Any semantic mismatch, mutation-control failure, missing input, or
  non-reproducible report is **INVALID**, never a favorable result.

Regardless of outcome, do not claim a multiplier family, scaling law,
prime-field index-calculus improvement or complete relation-cost improvement.
`[pcc:unverified]`
