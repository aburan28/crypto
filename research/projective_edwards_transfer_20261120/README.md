# Projective Edwards transfer adapter

This directory records the bounded assessment of the projective
Edwards implementation slice specified in PR #4835 and reconstructed in the
producer tree at commit
0ef48efe0ae9593e2420f3b3795e6b5530684606. The runtime accepts the declared
deterministic-prime inputs, constructs the normalized degree-two cover, and
uses a branch-complete projective Edwards adapter with per-input validation and
checked round trips.

That is an implementation result, not a proof of a global projective
isomorphism. The adapter reference harness is independent of the production
field and group helpers but mirrors the same formulas. A separately specified
principal-divisor/Picard-class oracle now checks two complete frozen F7
fixtures before crossing into production code. This is fixed-fixture evidence,
not an independent family-wide theorem, a global inverse-atlas proof, a live-
subgroup certificate, a scaling result, a solver, or an advantage result.
[pcc:unverified]

## Requirement-to-evidence ledger

| Requirement | Final bounded state | Acceptance evidence and boundary |
| --- | --- | --- |
| Exact supported models and fields | supported for explicit runtime construction | Deterministically proved prime p > 3 in the repository proof range; canonical nonsingular twisted and scaled Edwards parameters; rejected inputs return typed errors |
| Projective representation | implemented, branch-complete per accepted input | Both defining quadrics, canonical projective normalization, identity, rational two-torsion, and both Z=0 boundary charts; bounded adapter suite passed 4/4 |
| Forward and inverse coordinate maps | partial map-correctness evidence | Every runtime branch checks its result and round trip; the bounded production-independent adapter harness passed, but there is no global formal proof |
| Composed cover and induced maps | partial map-correctness evidence | Exact-source isolated suite passed 10/10 for typed pullback, arbitrary-class pushforward, target arithmetic, and the two degree-two composition identities; two fixed F7 fixtures also have the separate oracle evidence below, but no family-wide result follows |
| Independent divisor-map oracle | exhaustive fixed-fixture evidence only | Twisted fixture: 2,581 principal zero divisors, 72 source classes, 5,184 ordered sums, 373,248 associativity triples, 12 target points, and 144 target pairs; support counters `(22,6,645,645)`. Scaled fixture: 2,479 principal zero divisors, 24 classes, 576 sums, 13,824 triples, 4 target points, and 16 target pairs; support counters `(21,0,21,21)`. Every source-class push/deck/pull comparison and both composition identities are checked. The fixtures share one oracle core and published forward Edwards formulas; neither supplies a global inverse atlas or a rational `Z=0,Y=0` witness |
| Adapter reference harness | passed in its bounded scope | Four of four tests passed over all admitted models at p in {5,7,11}; the reference field/group implementation does not reuse production helpers, but its formulas are not an independent specification or theorem |
| CLI integration | passed in its focused scope | Four of four tests passed for original-coordinate construction and verification, including malformed and unsupported inputs |
| Sweeper integration | passed in its focused scope | Two of two tests passed for deterministic Edwards enumeration and structured results |
| Catalog and release wiring | passed in its focused scope | Normalized catalog tests passed 5/5, the exact live-partition test passed 1/1, and binary inventory passed 1/1 |
| Live normalized bindings | unsupported pending proof evidence | The canonical corpus contains 30 normalized maps and 22 named normalized bindings; every binding remains proof-gated, and none is promoted |
| Subgroup preservation | unknown for every live normalized binding | Requires accepted field and annihilator primality evidence, then a checked generated-subgroup path and replay for each binding |
| Advantage, scaling, and costs | unknown / unmeasured | Algebraic availability and passing bounded tests are not speed, asymptotic, memory, or total-runtime results |
| Full Jacobian index-calculus solver | separate deliverable | No relation collection, linear algebra, target decomposition, or key-recovery claim is made |

## Final focused verification

The final focused run on the recorded producer source reported:

| Check | Result |
| --- | --- |
| Serialized cargo check for hyperelliptic-cover, curve-transfer-sweep, and odd-transfer-catalog | 3 binaries passed |
| Normalized catalog unit tests | 5/5 passed |
| Exact canonical live-partition test | 1/1 passed |
| Exact-source isolated composed-cover module | 10/10 passed |
| Production-independent adapter harness | 4/4 passed |
| Hyperelliptic-cover CLI Edwards tests | 4/4 passed |
| Curve-transfer-sweep Edwards tests | 2/2 passed |
| Binary transfer-catalog inventory | 1/1 passed |

The separately specified divisor-map replay passed on workflow head
`5a30dc6ac830c1e230432d7b47cb3830d296cee4`, with oracle source head
`c2c81ba53512483c235484494f97e9297fabe310`. The focused Rust 1.98 job is
[Edwards divisor-map oracles](https://github.com/isogeny-labs/crypto/actions/runs/46364740607/job/141667706949).
[pcc:unverified]

| Independent fixture | Native result | Emitted counters |
| --- | --- | --- |
| Twisted F7 | 1/1 passed in 1.49 seconds; 72 source classes, 5,184 ordered sums, 373,248 associativity triples, 12 target points, 144 target pairs, 2 boundary points | principal `2581`; support `(22,6,645,645)` |
| Scaled F7 | 1/1 passed in 0.23 seconds; 24 source classes, 576 ordered sums, 13,824 associativity triples, 4 target points, 16 target pairs, 0 boundary points | principal `2479`; support `(21,0,21,21)` |

The cold release build took 44 minutes 12 seconds before those test bodies
ran. These are validation runtimes, not transfer-cost, scaling, or advantage
measurements. In the same exact-head run, deterministic assessment generation,
negative membership controls, schema validation, typed evidence bindings, the
fresh-kernel Lean theorem build, and its transitive-axiom audit all passed.
The workflow's overall conclusion was nevertheless `failure`: the unrelated
legacy certificates job read `docs/curves/registry.json` (34,688,802 bytes)
through the generic 33,554,432-byte input path. The 500,924-byte pinned
certificate corpus was within its bound, and the focused Edwards job remained
successful.
[pcc:unverified]

The adapter harness census covered 264 nonsingular twisted or scaled models
over p in {5,7,11}, 2,792 canonical P3 points, 33,120 ordered addition pairs,
and 25,088 scalar representatives. It included malformed-input,
model-confusion, noncanonical-coordinate, and known-false mutation controls.

The composed-cover fixtures cover a noncanonical identity representative,
generic affine points, and both rational Z=0 boundary charts across suitable
smooth F7 fixtures. The scaled fixture contains 4 target points and 24
balanced source classes. Its focused checks include 4 pull-push identities,
16 pullback homomorphism checks, 24 push-pull identities, and 576 pushforward
homomorphism checks. These counts are correctness-test coverage, not cost or
performance measurements.

The separate principal-divisor oracle first enumerates exact prime-place
valuations, principal zero divisors from `L(3D0)=<1,x,x^2,x^3,y>`, canonical
Picard classes, the complete source group table, and independent short-
Weierstrass target arithmetic. It then checks every source-class pushforward,
deck action, and pullback; every target pullback; both degree-two composition
identities; and only afterward compares those results with production. The two
Edwards wrappers reuse that oracle core and independently enumerate the full
target P3 set from the two defining quadrics. They do not implement a separate
global inverse atlas, and neither fixture contains a rational `Z=0,Y=0`
boundary point. [pcc:unverified]

The support-counter tuple records irreducible-quadratic classes, repeated-
support classes, ordered shared-support pairs, and ordered conjugate-support
pairs. The scaled fixture's zero repeated-support count is an expected and
pinned geometric absence: its source has no rational affine point. It is not
reported as an unexecuted exceptional-support check. [pcc:unverified]

## Evidence boundary

The bounded evidence supports explicit construction for accepted inputs in the
deterministic-prime runtime scope. It supports only partial map correctness:
the implementation is branch-complete for those inputs, validates each
produced point or class, and checks round trips and composition identities in
the tested fixtures.

It does not support any of the following stronger statements:

- a global or formally proved Edwards/Montgomery projective isomorphism;
- an independent CAS, proof-assistant, family-wide divisor-map oracle, or
  formal divisor-map proof beyond the two frozen fixtures; [pcc:unverified]
- subgroup preservation for any of the 22 live normalized bindings;
- computational advantage, asymptotic scaling, or measured transfer cost;
- nonexistence when a construction is rejected or a search is exhausted; or
- completion of the separate full Jacobian index-calculus solver.

Static and adversarial review found no concrete algebraic defect in the core
formulas. That review is self-produced and unsigned, so it is retained as
unverified supporting evidence rather than promoted to a proof claim.

## Sources checked

The repository knowledge-base wrapper was unavailable in the original
research runtime: scripts/research-kb status exited 127 with
no executable found. The audit therefore used the committed evidence and
primary or official sources below; this is not a novelty claim.
[pcc:unverified]

- Bernstein, Birkner, Joye, Lange, and Peters, Twisted Edwards Curves,
  [IACR ePrint 2008/013](https://eprint.iacr.org/2008/013), DOI
  10.1007/978-3-540-68164-9_26. The official page identifies the twisted
  Edwards/Montgomery equivalence and projective coordinates. The PDF endpoint
  returned an HTML denial in the research runtime, so no inaccessible page is
  cited as having been read.
- Bernstein and Lange, Faster addition and doubling on elliptic curves,
  [IACR ePrint 2007/286](https://eprint.iacr.org/2007/286). The official
  abstract states the birational Edwards model scope and distinguishes
  complete addition hypotheses from arbitrary model conversion.
  [pcc:unverified]
- [RFC 7748](https://www.rfc-editor.org/rfc/rfc7748), Sections 3 and 4.1,
  gives concrete Montgomery/twisted-Edwards equations, restrictions, and
  affine maps. The fetched text had SHA-256
  279ca0ecc5e92e2962e27b846986aeb74729d9dd34bd4a04a362f80dcb596ad3.
- The [Explicit-Formulas Database twisted-Edwards entry](https://www.hyperelliptic.org/EFD/g1p/auto-twisted.html)
  and [projective-coordinate entry](https://www.hyperelliptic.org/EFD/g1p/auto-twisted-projective.html)
  record the equation, coordinate conventions, and source-linked formulas.
  The generic-coordinate data fetched with SHA-256
  14a962a51db3d4b8e02775735cd46c1a788df9b61945cc82941655580d51d2fd.
- [docs/curves/COVERS.md](../../docs/curves/COVERS.md),
  [src/bin/curve_cover_check/models.rs](../../src/bin/curve_cover_check/models.rs),
  and [src/prime_hyperelliptic/model_transfer.rs](../../src/prime_hyperelliptic/model_transfer.rs)
  provide the coefficient normalization, catalog formulas, prime-proof
  boundary, and existing projective Montgomery adapter.
- [research/efd_coordinate_charts_20261108/Charts.lean](../efd_coordinate_charts_20261108/Charts.lean)
  proves only denominator-qualified affine chart round trips. It does not
  establish the global completion or exceptional branches.
- [tests/common/prime_split_sextic_oracle.rs](../../tests/common/prime_split_sextic_oracle.rs),
  [tests/prime_edwards_twisted_transfer_oracle.rs](../../tests/prime_edwards_twisted_transfer_oracle.rs),
  and [tests/prime_edwards_scaled_transfer_oracle.rs](../../tests/prime_edwards_scaled_transfer_oracle.rs)
  specify the independent finite-fixture Picard/divisor-map replay and its
  production comparison.

## Exact model and parameter boundary

For a*x^2+y^2=1+d*x^2*y^2, set c=1, a0=a, and d0=d. For
x^2+y^2=c^2*(1+d*x^2*y^2), set a0=1 and d0=d*c^4. Require a
deterministically proved prime p>3, canonical coefficients, c != 0,
a0 != 0, d0 != 0, and a0 != d0. The Montgomery parameters are
[pcc:unverified]

    A = 2*(a0+d0)/(a0-d0),       B = 4/(a0-d0),
    B*w^2 = u^3 + A*u^2 + u.

For each accepted input, the adapter reconstructs the existing
short-Weierstrass intermediate and checks the coefficient identities rather
than trusting catalog metadata.

Use homogeneous Edwards coordinates [X:Y:Z:T], modulo nonzero common scale.
The twisted model is

    a*X^2 + Y^2 = Z^2 + d*T^2,   X*Y = Z*T,

and the scaled model is

    X^2 + Y^2 = c^2*Z^2 + c^2*d*T^2,   X*Y = Z*T.

The affine chart is x=X/Z, y=Y/Z, T/Z=x*y. The four-coordinate completion is
the graph closure of the affine model; unlike the singular plane-quartic
closure, its two Z=0 families remain distinct typed points.

## Branch-complete runtime table

Write a Montgomery projective point as [U:W:V]. Away from the two base points,
the runtime uses

    [c*U*(U+V) : c*W*(U-V) : W*(U+V) : c^2*U*(U-V)].

The forward base-point branches are

    [0:1:0] -> [0:c:1:0]       (identity)
    [0:0:1] -> [0:-c:1:0]      (rational two-torsion).

The inverse atlas is

    Z=0, X=0: [X:Y:Z:T] -> [-T : -c*Y : T]
    Z=0, Y=0: [X:Y:Z:T] -> [c*X+T : 0 : c*X-T]
    X=0, Y=-c*Z:          -> [0:0:1]
    otherwise:            -> [X*(c*Z+Y) : c*Z*(c*Z+Y) : X*(c*Z-Y)].

The identity is accepted by the final branch and maps to [0:1:0]; an explicit
identity branch may be retained for diagnostics. Every runtime branch
validates its output and both compositions by projective equality, not raw
coordinate equality. Omitting either base point or either boundary chart is a
known-false control. This branch table and its tests do not by themselves
constitute a global formal proof.

## Canonical corpus identity and live partition

The final canonical artifact is
[docs/curves/odd-subgroup-transfer-certificates.json](../../docs/curves/odd-subgroup-transfer-certificates.json):

- schema: odd-subgroup-transfer-certificates/v1;
- size: 25,939,897 bytes;
- SHA-256:
  fc6c144a1dffde21c0a25186d6cfcd607c2028660ada7afbaba33bb4fb928728;
- producer commit:
  0ef48efe0ae9593e2420f3b3795e6b5530684606;
- producer source SHA-256:
  ce15e6cdcf45735cb0368ddd75d6538a0b22a69b6393d6f08b0ad8c5c2a89752;
- Rust compiler: rustc 1.98.1 (48a229cea 2026-09-01);
- input registry SHA-256:
  2e927513f51802827ee918068a71462b86ef07601e8f236b987508b2eb2195f0;
  and
- input cover-graph SHA-256:
  13273d6361fa6166cef3ef1690639e747e99a65674dba90bbfb4d4672039f348.

The artifact passed its Draft 2020-12 schema validation. Its exact partition
is:

| Partition | Count |
| --- | ---: |
| Odd maps, total | 33,697 |
| Direct prime maps | 32,262 |
| Normalized prime maps | 30 |
| Odd extension maps | 1,405 |
| Maps with named subgroups | 1,078 |
| Maps without named subgroups | 32,619 |
| Named subgroup records | 1,084 |
| Supported named subgroup records | 816 |
| Supported ordinary-fiber records | 664 |
| Supported ramified repeated-support records | 152 |
| Unsupported without accepted primality certificate | 258 |
| Unsupported nonprime-order records | 0 |
| Unsupported kernel-intersection records | 0 |
| Unsupported normalized-backend records | 0 |
| Unsupported extension-backend records | 9 |
| Invalid target generators | 1 |
| Transfer arithmetic failures | 0 |
| Other invalid named-subgroup data | 0 |

The 30 normalized prime-field maps comprise 6 Montgomery and 24 Edwards maps
(20 twisted and 4 scaled). They contain 22 named live bindings, including 15
Edwards bindings (11 twisted and 4 scaled). All 22 are classified
unsupported_without_primality_certificate. The normalized backend count is
zero, so backend implementation no longer gates them, but no binding is
promoted to supported.

Two checked receipts preserve the replay boundary:

- [odd-transfer-catalog-canonical-replay-0ef48efe.json](../curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-0ef48efe.json)
  has status verified_named_subgroup_incomplete. It regenerated the exact
  corpus bytes, cover graph, maps, and bindings. Its exit status is
  intentionally nonzero because named-subgroup support is incomplete.
- [odd-transfer-catalog-source-replay-0ef48efe.json](../curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-0ef48efe.json)
  has status source_manifest_bound_to_recorded_git_tree. It checked 29 source
  files and one proof artifact against the recorded Git tree and exited zero.

The canonical receipt does not itself bind the source tree; the separate
source receipt supplies that check. Neither receipt proves the concrete
geometry, subgroup preservation for gated rows, advantage, or solver
completion. [pcc:unverified]

## Next action and open obligations

The next evidence-producing action is to obtain admissible field and
annihilator primality certificates for the 22 normalized live bindings, then
rerun each generated-subgroup certificate path and canonical replay without
promoting any row that remains gated.

The remaining obligations are:

- add an independent CAS/specification implementation or a formal proof of the
  complete projective atlas if theorem-level coordinate-map correctness is
  required; [pcc:unverified]
- extend the separately specified divisor-map oracle beyond the two frozen
  fixtures, or add a formal divisor-map proof, if family-wide induced-map
  correctness is required;
- measure construction, transfer, destination computation, recovery,
  verification, failures, duplicates, memory, setup reuse, and a matched
  baseline before making any cost or advantage claim;
- preserve structured unsupported outcomes and never interpret a failed search
  or rejected input as proof of nonexistence;
- complete required packaging, CI, review, and evidence-signing gates before
  any official status change; and
- treat the full Jacobian index-calculus solver, including real relations,
  verified linear algebra, target decomposition, independent output checks,
  and complete runtime accounting, as a separate deliverable.
