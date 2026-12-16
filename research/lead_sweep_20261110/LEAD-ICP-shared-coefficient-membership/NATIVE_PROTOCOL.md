# Native shared-divisor-coefficient membership census protocol

Status: **frozen before native outcomes**, 2026-12-11T06:43:34Z. This freezes the
native execution and analysis contract for PR #7797. The historical `PROTOCOL.md`,
`run.py`, `RESULT.json`, and `RESULT.md` remain immutable evidence; this document
replaces only the execution path for new work.

## 1. Question and scope

On a short-Weierstrass curve `E: y^2 = f(x) = x^3 + a*x + b` over a prime field,
draw `A(X) = A0 + A1*X + A2*X^2 + A3*X^3` with `A3 != 0` and
`B(X) = B0 + B1*X`. For `L = A + B*y`, let
`N(X) = A(X)^2 - B(X)^2*f(X)`. Test whether the nondegenerate affine zero set of
`L` is exactly reconstructed by the nondegenerate roots of `N`, and whether the
six zero points sum to the identity whenever `N` has six distinct rational roots.
Measure the fully split frequency against the generic degree-6 prediction `1/720`.

This is a correctness and yield census on toy public curves. It is not a solver,
runtime, asymptotic, PCC, or matched-rho result. The divisor identity alone cannot
establish a decomposition or solver advantage. A matched native `m=3` cost control
is considered only after every census acceptance check passes; it requires its own
pre-outcome protocol and must charge setup, membership, root/y recovery, failed
queries, and verification.

## 2. Frozen arms and random streams

The three arms and all logical draws are exactly those in `seed-manifest.json`:

| arm | p | seed | trials |
| --- | ---: | ---: | ---: |
| p521-s11 | 521 | 11 | 60,000 |
| p521-s12 | 521 | 12 | 60,000 |
| p1031-s13 | 1031 | 13 | 20,000 |

Each arm has one independent CPython-`random.Random(seed)`-compatible MT19937
stream. Integer seeding uses `init_by_array` on the little-endian 32-bit absolute
integer words (one word for each frozen seed). `randbelow(n)` for positive `n`
draws `getrandbits(bit_length(n))`, implemented as the high `k` bits of the next
32-bit MT output, until the value is below `n`. Thus `randrange(p)` is
`randbelow(p)` and `randrange(1,p)` is `1 + randbelow(p-1)`.

Curve generation draws `a` and then `b` by `randrange(p)` until
`4*a^3 + 27*b^2 != 0 (mod p)`. Each trial then draws, in order, `A0`, `A1`, `A2`
by `randrange(p)`, `A3` by `randrange(1,p)`, and `B0`, `B1` by `randrange(p)`.
No draw is skipped, reordered, repaired, or selected after seeing an outcome.
There is no smoke arm in the reported census and no scientific retry.

The historical arm identities are replay-consistency controls, not new outcomes:
`(p,seed,a,b,affine_points)` must equal `(521,11,463,476,514)`,
`(521,12,485,275,535)`, and `(1031,13,530,595,1004)`. The historical primary
counts (`split = 71,88,28`, zero chart/Abel violations, and zero negative-control
hits) must also reproduce exactly under the unchanged nondegenerate semantics.
A discrepancy stops interpretation pending an implementation or semantics audit.
Degenerate-chart counts are new fields and have no historical comparator.

## 3. Exact trial semantics

All arithmetic is canonical unsigned modular arithmetic in `F_p`; intermediate
products use at least 128 bits. Enumerate every affine curve point by exhaustive
`x,y` enumeration. The point at infinity is represented separately in group
addition.

For each trial:

1. Evaluate `A`, `B`, `f`, and `N` at every `x in F_p`.
2. A **degenerate chart root** is an `x` with `B(x)=0` and `N(x)=0`; because
   `N=A^2` there, this forces `A(x)=0`. Count trials containing such roots,
   degenerate roots, and their affine zero points separately. These roots and
   points are excluded from the correspondence, split yield, and Abel tests.
3. A **nondegenerate root** is an `x` with `N(x)=0` and `B(x)!=0`. Recover
   `y = -A(x)/B(x)` by one modular inversion. Check that `(x,y)` is on `E`.
4. The **nondegenerate zero set** contains every affine `(x,y)` on `E` with
   `L(x,y)=0` and `B(x)!=0`. Sort both point vectors lexicographically by `(x,y)`
   and require exact equality with the reconstructed root-point vector. Any
   missing, spurious, off-curve, or unequal point is one chart violation for the
   trial; retain a witness.
5. `A3 != 0` makes `deg(N)=6`. A trial is **fully split** exactly when it has six
   distinct nondegenerate roots and six reconstructed zero points. Repeated-root
   and degenerate trials are not fully split.
6. For every fully split trial, sum the six sorted zero points with affine
   chord-tangent addition. Any non-infinity result is one Abel violation. For the
   negative control, negate the first sorted zero point, leave the other five
   unchanged, and sum again. An infinity result is one negative-control hit.
7. Emit one JSONL row per trial containing the arm, trial index, all six `A/B`
   coefficients, nondegenerate root/zero counts, degenerate trial/root/point
   counts, split flag, chart/Abel/negative-control outcomes, and any witness.
   Rows are never filtered by outcome.

The native tests must include modular arithmetic, MT19937/randbelow vectors,
curve generation identities, point addition edge cases, a planted fully split
divisor, a degenerate-chart example, a repeated-root example, and a negative
control that rejects a negated summand.

## 4. Statistics and acceptance

For arm `i`, report `split_i/trials_i` and the informational z-score against
`1/720`. The pooled preregistered statistic is

```
z = (S - T/720) / sqrt((T/720)*(1-1/720)),
```

where `T=140000` and `S` is total fully split trials. The p=521 A/A statistic is

```
aa_z = (split_11 - split_12) / sqrt(max(split_11 + split_12, 1)).
```

A/A compares the complete seeded arms, including their different seeded curves;
it is not a same-curve isolation estimate. The p=1031 arm may have fewer than 30
split trials on its own, as in the historical protocol.

The census **passes** only if all conditions hold:

- all 140,000 trials complete exactly once and deterministic replay is byte-equal;
- zero chart violations and zero Abel violations;
- `abs(z) < 4` and `abs(aa_z) < 4`;
- `S >= 30`;
- `100*negative_control_hits <= 2*S` (the frozen at-most-2% rule);
- every historical replay-consistency control in section 2 matches.

Any chart/Abel mismatch, abnormal split rate under these frozen limits, failed
control, incomplete arm, or replay mismatch kills the lead's current execution.
Do not widen limits or select another seed after observing output. Fewer than 30
total split trials is inconclusive and also blocks the cost stage.

## 5. Execution, evidence, and decision

Run locally as explicitly requested, single-threaded, in release mode. This is a
correctness/yield run, not a performance benchmark; wall time is incidental and
is not a comparison metric. The exact commands, source/manifest hashes, host
manifest, raw JSONL, summary JSON, replay comparison, and stderr are retained.
Large raw evidence is uploaded with `AWS_PROFILE=isogeny` and
`ARTIFACTS_REMOTE=s3://clyde-frog/store`; compact summaries and artifact manifests
are committed. A source-linked SVG and PDF report accompany the result.

Only a passing census justifies freezing the matched native `m=3` decomposition
cost control. That control must use identical targets and factor bases for
implicit and explicit membership, count all setup/recovery/verification work, and
cross-check every returned decomposition by group addition. No advantage over
explicit membership kills the cost lead. No cost or solver claim is made from this
census alone. No `PCC-*` identifier will be created.

## 6. Sources checked before freezing

- KB `kbserve 1.0.0`, revision `d47bbc4827ae4884b5df841f6110b2f2`, last refresh
  `2026-11-20T01:04:31Z`, ready, lexical current, hybrid not built. The index is
  stale for December, so current repository files below were read directly.
- KB queries: exact shared divisor-coefficient implicit membership; `A+By`,
  `L(6O)`, Abel/norm zeros; the negative implicit-membership form; and Semaev /
  Graeffe / `m=3` decomposition. Accepted pointers:
  `source:140d2c650058929f0717fa60d152b806`
  (`crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-shared-coefficient-membership.yaml`),
  `source:6252e084aabb079fa566115bd75e08bd`
  (`crypto-autoresearcher:ledger/hypotheses/H-PFDR-384bb7.yaml`), and
  `source:13c233fff93bab742d135ed6c12bb7b6`
  (`crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`). They
  require complete-work comparison, exact chart/root agreement, and explicit
  recovery costs; they do not supply evidence of an advantage.
- `PROTOCOL.md` and historical `run.py`/`RESULT.*` in this directory preserve the
  original seeds, trial counts, z/A/A limits, negative control, and interpretation.
- Petit, Kosters, and Messeng, *Algebraic Approaches for the Elliptic Curve
  Discrete Logarithm Problem over Prime Fields*, PKC 2016, LNCS 9615, pp. 3–18,
  DOI `10.1007/978-3-662-49387-8_1`, especially Algorithm 1 and §3.2. The primary
  text charges precomputation, relation solving, and linear algebra separately and
  states that practical/asymptotic advantage remains unresolved.
- `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`, §§2, 3.7, 4.3–4.6,
  and 5: explicit lift/recovery and exhaustive-membership cross-checks are
  required; `m=3` is a mechanism diagnostic, not exponent evidence.
