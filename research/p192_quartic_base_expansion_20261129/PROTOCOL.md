# P-192 quartic 2x-abscissa factor-base expansion protocol — 29 November 2026

## Requested scope and fixed decision rule

Change the residual universe after the completed 9,978-point fixed-base line
and 512-edge partial-relation runs.  Expand the deterministic vertical search
from integer abscissae `0 <= x < 10000` to `0 <= x < 20000`, retain the old
pool as an exact prefix, and exhaust every line section that becomes possible
only after adding the new points.  Check new principal divisor relations in
the retained quartic Jacobian, apply the actual back map `B=f_*`, independently
replay the P-192 relations, and report yield, rank, dependencies, recovery and
complete cost.

The primary positive result is a nonvertical line section newly closed by the
expanded factor base whose transported row raises rank above the expanded
vertical baseline.  A verified dependency is replayed, but scalar recovery is
`not reached` unless a dependency contains the separately declared target
coefficient; this bounded relation input contains no such coefficient.  A run
with no new section or no rank gain is accepted as the finite result.  The
range, enumeration and decision rule are not extended after observation.

This is a bounded factor-base expansion, not the asymptotic `sqrt(p)` base in
Diem's algorithm and not a P-192 speedup claim.

## Requirement-to-evidence table

| Requirement | Predeclared evidence |
| --- | --- |
| change the residual universe | exact new points above the accepted 9,978-point prefix from `10000 <= x < 20000` |
| actual target relations | every new split vertical section and every newly closed nonvertical section, with complete support/multiplicity records |
| quartic correctness | actual Khuri--Makdisi zero check for every admitted new relation |
| transport correctness | retained `B=f_*`, order-`r` checks and zero sums for every new point and row |
| independent replay | separate GMP restriction/slope path and OpenSSL `prime192v1` arithmetic |
| yield and independence | new points/fibres/sections, expanded vertical rank, combined rank/nullity and witness replay |
| recovery | explicit reached/not-reached state; no fabricated zero cost |
| total cost | strict builds, producer, checker, failures, peak RSS and retained-path/program ledgers |

## Immutable inputs and transfer

The accepted old relation input is
`p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json`
with SHA-256

```
2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
```

It records 9,978 points from `0 <= x < 10000`, 429 fully split vertical
sections, 428 independent transported rows and 9,977 projected P-192 columns.
The quartic model and back map have SHA-256
`38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540`
and `72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129`.
The prior fixed-line closure has producer/checker output hashes
`3074cf390d2c3cbc40e63f6bb33fa0e6327db02f8103c4996aba814a8afa9b6f`
and `83ec11b5cfb9c5f1e7edf4e5a2a0c3b1a20acf8769ebaad65ce15fcc1e96a906`.

The typed transfer remains

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p)
B F = [6] on E[r].
```

The earlier accepted composition suite covers infinity, old-shift, local
chart, repeated support, special Riemann--Roch and triple-pole representations.
This continuation does not present that suite as new work.  The checker must
re-evaluate the accepted old images, all new images and four public `[6]`
companions before admitting new rows.

## Expanded pool and vertical relations

Over

```
p = 6277101735386680763835789423207666416083908700390324961279
r = 6277101735386680763835789423176059013767194773182842284081,
```

factor every `C(x,Y)` for integer `0 <= x < 20000`.  Retain all distinct
simple rational affine roots in increasing `x`, then increasing `y`.  The
first 10,000 abscissae, point list, split fibres, images and projected rows
must match the accepted input exactly.  Any mismatch invalidates the run.

A restriction with four distinct rational roots is a split vertical section.
Keep the accepted first section as `H_ref`.  Reuse the 428 old checked rows;
for every new split section at `10000 <= x < 20000`, verify

```
H_x - H_ref = div((X-x)/(X-x_ref)) = 0
```

with actual Khuri--Makdisi arithmetic.  Evaluate every new point through `B`,
check curve membership and order `r`, canonicalize the image, construct the
new sparse row and require its P-192 sum to be infinity.  Compute the exact
rank and dependencies of old plus new vertical rows.

## Complete incremental line closure

Let `S_old` be the accepted prefix and `S_new` the new points.  Do not rerun
the completed old-old secant domain.  For every anchor `P` in `S_new`, compute
the exact slope to every other expanded point with different x-coordinate,
sort the full field residues and retain every repeated-slope line.  Normalize
and deduplicate line equations.  This is complete for every newly supported
nonvertical section with at least three distinct points: such a line contains
a new point, and the slope repeats at that new anchor.

Evaluate the tangent at every expanded point, including old points.  This is
necessary because an old tangent may acquire new support, and it completes the
repeated-support patterns `(2,2)`, `(3,1)` and `(4)`.  Vertical sections are
handled separately.  For every candidate, reconstruct the full quartic
restriction and require its complete root multiset, multiplicities and any
point at infinity to lie in the expanded pool.  Multiply all factors back.

Each newly accepted section `H_L` must pass the actual KM identity
`H_L-H_ref=0`, the transported P-192 zero sum and sparse-row reconstruction.
Append it to the expanded vertical rows, compute exact combined rank and left
nullity, and multiply every dependency witness into the original matrix.

## Separate checker and controls

The checker shares typed JSON only.  It uses a separate GMP field/polynomial
path for all 20,000 restrictions, prefix matching, new-anchor slopes, all
tangents, complete support and sparse rank; OpenSSL's named `prime192v1` group
checks maps, subgroup membership, every new row and four public companions.
It binds the producer's KM check count but does not claim a second independent
KM implementation.

Frozen controls recover all accepted prefix counts and the old fixed-closure
hashes; recover an injected collinear-triple toy fixture; verify one accepted
new vertical section; and reject a changed new point, omitted anchor, changed
tangent, support multiplicity, transported coefficient and dependency
coefficient when applicable.  Control rows never enter the research matrix.

## Cost ledger, limits and interpretation

Record command, source/input/binary SHA-256, exit, wall/user/system seconds and
peak RSS for strict producer/checker builds and both workers.  Internal clocks
separate input/prefix validation, expansion root collection, KM setup, new
vertical KM checks, map/row construction, incremental secants, tangents,
candidate restrictions, nonvertical KM/transport, elimination, witness replay
and controls.

The accepted path ledger is

```
C_path = retained construction/fixed closure 2139.284 s + new accepted run.
```

The exploratory-program ledger additionally charges the preserved PP v2/v3
work (`251.573196201 s`).  Nested clocks are not added twice.  Recovery is
`not reached`, not zero-cost, unless a declared target coefficient is present.
Workers use one selected CPU, a 1 GiB virtual-memory limit, 900-second strict
build limits and 7,200-second producer/checker limits.  The exact x range is
the stopping rule; no random seed is used.

## Literature, nonlinear control and exploration boundary

Diem's stagewise plane-curve algorithm expands the factor base and large-prime
tree and, for a quartic, requires an asymptotic base on the order of `sqrt(p)`:
Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
(2012), Sections 1 and 3.2, <https://doi.org/10.5802/jtnb.815>.

The repository's earlier `closed_rank_20261127` study already measured fixed,
same-image, mixed-sign, mixed-image, product-free, tangent, bitangent and
higher-contact conic pencils on its different 652/1,434-point pools.  A generic
conic has projective dimension five and meets a quartic in degree eight, so
five simple base constraints leave three residual points; it does not improve
the line family's two-residual arity without additional structure.  This is a
family-selection control, not a theorem against all nonlinear sections.

The KB MCP surface, repository KB executable, local lead-atlas wrapper and
Conductor are unavailable, as recorded in the session log.  Primary sources
and exact retained artifacts are the fallback.  The completed scope is only
the deterministic 20,000-abscissa pool and its incremental line closure.  A
null result is not a statement about larger/random expansions, FP-rooted
stagewise trees, or a new nonlinear family with a proven smaller residual
universe.  Evidence remains `[pcc:unverified]`.

