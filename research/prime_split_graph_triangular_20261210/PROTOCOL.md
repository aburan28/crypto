# Frozen protocol: shared split-graph triangular extraction

Version 1, frozen before a scientific extraction run on 2026-12-10.
`[pcc:unverified]`

## Question and competing hypotheses

The prior split-graph panel established a presentation-specific degree
reduction but left 26 F127 degree-5 F4 outputs at a recursive root-assignment
cap. It also measured more branch-summed F4 pairs and rows for candidate
secant systems than for their same-base dense systems. This experiment asks
whether exact extraction shared across all four sign branches supplies a
split-graph-specific operational advantage that can compensate for that loss.

- H1, exact shared extraction: a single pass over the public signed factor
  base can recover every finite root in all four secant branches without a
  coordinate cube or pair table.
- H2, special advantage: that pass removes at least one charged discovery
  primitive relative to the best same-base dense extractor.
- H0, generic two-sum lookup: the pass is exact, but the dense arm can use the
  identical public point index and identical pass. In that case the missing
  extractor is repaired, but the split graph gains no extraction advantage.

This is a two-summand relation-oracle component. It does not test higher-arity
relation collection, independent-row yield, linear algebra, scalar recovery,
or an end-to-end comparison with Pollard rho.

## Frozen inputs

Regenerate the unchanged ladder at
`../prime_factor_base_degree_20261031/parallel_20261031/ladder` with its frozen
seed 315 specification and explicit local admission. Use every accepted cell:
F83, F101 and F127 at graph degrees 3, 4 and 5. For every cell retain the
candidate, low-x and hash-x bases, every finite target, one dense system and
all four secant sign systems. The required total is nine `systems.json` files
and 14,040 systems.

The F17 theorem fixture is a development calibration, not a substitute for
the scientific population. Its tests must cover an ordinary secant, a double,
an inverse pair at infinity and a target with no control relation.

The input generator's pair-reference files, saved F4 bases and original F4
results are forbidden discovery inputs. The extractor may read only public
curve, target, factor-base, graph and polynomial fields in `systems.json`.
It reads `expected_roots` only after constructing a target's roots, for exact
comparison. No secret scalar, target pair table or coordinate cube may enter.

## Exact triangular pass

For target `R=(r,s)` and each public signed base point `P=(x,y)`, use the line
through `P` and `-R`.

- If `x != r`, set `m=(y+s)/(x-r)`.
- If `P=R`, the other summand is the identity; record and skip it because the
  finite systems have no identity variable.
- If `P=-R`, use the tangent at `-R`,
  `m=(3r^2+A)/(2(-s))`.

Then set `z=m^2-x-r` and `w=m(z-r)-s`. Look up `(z,w)` in the public signed
factor-base index. A hit yields the dense root `(x,z)` and, after classifying
the two signs against `h`, exactly one secant root `(x,z,m)`. This orders the
unknowns as `x -> m -> z -> sign`, hence “triangular” in this protocol; it does
not claim an FGLM complexity theorem.

The same-base dense control receives the entire setup and scan cost again. A
shared implementation is allowed internally, but its charged discovery tuple
must be copied in full to both arms; no division by the number of systems or
targets is allowed.

## Observables and accounting

Record separately, by field/degree/base and in total:

- field additions, multiplications and inversions in discovery;
- public signed-point candidates, point-index inserts, lookups and hits;
- ordinary-line, tangent, finite-identity-skip, relation and double counts;
- dense and four-branch secant roots;
- polynomial evaluations and monomial terms in post-discovery replay;
- independent group checks and their separately implemented field work;
- empty finite targets and identity inverse pairs;
- the unexecuted coordinate-cube, four-branch-rescan and pair-table candidate
  counts, clearly labelled as exact structural counts rather than timings.

Do not combine additions, multiplications, inversions, lookups, F4 rows or F4
pairs with an invented weight. Wall time and RSS are operational diagnostics
only and cannot support a speed claim at this isolation level. Input parsing,
serialization bytes and source hashing are reported separately or left null;
they are not silently folded into field counts.

## Correctness and mutation controls

The run passes exactness only if all 14,040 producer root sets match, every
reported root zeros every corresponding input polynomial, and an independent
group-law implementation replays every relation. It must also verify every
base point's inverse at the identity, retain empty targets and doubles, and
reject deterministic dropped-root, extra-root and wrong-branch mutations.

Execute the committed release instrument twice into fresh directories. The
canonical `result.json` bytes and SHA-256 digest must match. Any mismatch,
panic, malformed group, missing cell, resource cap or mutation survival is a
failed outcome and is retained without relaxing this protocol.

## Decision rule

Advance the special extraction mechanism only if exactness passes and, on all
three degree-5 fields, at least one secant discovery primitive is at most 0.90
of same-base dense while no other discovery primitive increases. A sparse
polynomial representation or lower degree alone does not pass.

Reject the split-graph-specific extraction advantage if exactness passes but
no charged discovery primitive is strictly lower than dense on all three
degree-5 fields while the already frozen same-cell secant F4 pair and row
proxies remain above dense. This rejects only the proposed compensation
mechanism, not all sparse FGLM methods or all index calculus.

The December lead report's sufficient kill condition—shared total at least
1.10 times dense on three consecutive sizes—also remains valid. An exact
ratio between 0.90 and 1.10 is neutral by itself and must be interpreted with
the frozen F4 proxy direction, not rounded into a win or loss.

## Resources and admission

Use one local process and one logical CPU. Cap the deterministic ladder at
180 seconds and each extractor replay at 300 seconds, with a 2 GiB address
space limit. The user explicitly requested local execution, Git-resident
compact artifacts and no S3. The admission receipt must truthfully record the
failed/unavailable checkpoint gate and the explicit override; it must never
claim that S3 passed. No SAT or CAS call, paid resource or network service is
authorized by this protocol.

Primary antecedents reviewed before freeze: MIT 18.783 Lecture 2 for the
chord/tangent cases; Petit--Kosters--Messeng, PKC 2016, for prime-field
factor-base relation systems; the exact repository theorem and independent
review; and the pinned msolve/F4 panel source. The local research-KB wrapper
was unavailable, so the current repository's pinned December KB source IDs
and the connected owner-private research ledger were used and this gap is
retained in the session log.
