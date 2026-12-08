# Frozen protocol: E40 five-column ordinary-CNF B16 discriminator

Date: 2026-12-08 UTC. Status: prospective. No B16 formula has been generated
and no B16 solver call has occurred under this study. Every outcome remains
`[pcc:unverified]`.

## 1. Narrow question

The merged selector-SAT study completed all four ordinary-CNF G0 rows at
`p=8191, B=8`, while its required native-XOR absent row timed out. That mixed
study therefore stopped under its own rule. This successor asks only whether
the unchanged typed selector/elliptic-curve circuit, rendered as ordinary CNF,
can decide the frozen `p=8191, B=16` planted and absent controls with both
CaDiCaL and CryptoMiniSat under the original limits.

- **H-CNF16:** both ordinary-CNF backends complete both B16 controls, with
  checked positive models and a checked CaDiCaL negative certificate.
- **H-stop16:** at least one required row returns no checked verdict under the
  frozen cap, or the observed work growth is no better than the transparent
  signed-selector frontier.

This is a finite representation discriminator. Passing it does not establish
an M61 relation oracle, an index-calculus exponent, or a complete ECDLP
improvement. `[pcc:unverified]`

## 2. Immutable inherited boundary

The semantic predicate, circuit construction, generator, isolated grader and
external solver binaries are inherited by hash from
`research/m61_dickson_m5_sat_20261208/`. The candidate inputs remain only the
public curve, public ordered Dickson columns and public target:

```text
0 <= i0 < i1 < i2 < i3 < i4 < L
e0,...,e4 in {0,1}
sum_j (-1)^ej P_ij = R.
```

Expected labels, supplied witnesses, secret scalars, discrete logarithms,
pair tables, half tables, complete selector lists and post-solver grader data
must not enter formula generation or a solver process. Every corresponding
counter must remain zero.

The inherited G0 ordinary-CNF references are:

| target class | formula SHA-256 | bytes | semantic assignments |
| --- | --- | ---: | ---: |
| planted | `631694310ebe3023433c279e93b76be74db2a1e939e7572c5cfc81518e86a87f` | 6,468,594 | 32 |
| absent | `6d9f36c78a06f0d00139903c91a65ed8cc7cc2bed6f48c7f3b0b04c54872e276` | 6,440,121 | 32 |

The matching G0 work references, retained in their native units, are:

| backend | class | conflicts | decisions | propagations |
| --- | --- | ---: | ---: | ---: |
| CaDiCaL CNF | planted | 403,342 | 1,499,696 | 187,830,366 |
| CaDiCaL CNF | absent | 141,846 | 411,447 | 59,981,505 |
| CryptoMiniSat CNF | planted | 24,662 | 50,499 | 69,772,847 |
| CryptoMiniSat CNF | absent | 111,929 | 172,783 | 120,966,913 |

These rows are historical controls and are not rerun. The rejected CNF-XOR
row is neither retried nor used in this successor.

## 3. Sole registered cell

| cell | `p,B,L` | planted target | absent target | signed assignments |
| --- | --- | --- | --- | ---: |
| B16 | `8191,16,9` | `(1283,3333)` | `(1,1857)` | 4,032 |

The assignment count is `binom(9,5) * 2^5 = 4,032`, exactly 126 times the B8
space. It is truth-grader work, not candidate input.

Generate each public relation once and render ordinary DIMACS CNF once. The
dedicated runner must not invoke the CNF-XOR renderer. Before the first solver
child it writes a manifest binding relation bytes, formula bytes, manifests,
executable hashes, limits, solver order and zero forbidden counters.

## 4. Required arms and order

The four calls, each made at most once, are frozen in this order:

1. planted target, CaDiCaL 3.0.1 ordinary CNF;
2. absent target, CryptoMiniSat 5.8.0-rust1 ordinary CNF;
3. planted target, CryptoMiniSat 5.8.0-rust1 ordinary CNF;
4. absent target, CaDiCaL 3.0.1 ordinary CNF with DRAT output.

All four declared rows are attempted even if an earlier solver times out or
returns unknown; this avoids an order-censored backend comparison and is not
advancement. A malformed formula, status/exit disagreement, rejected positive
model or rejected negative certificate is an implementation failure and
aborts immediately. There are no retries, changed seeds, changed branching,
changed preprocessing, raised caps or post-outcome encoding changes.

Each solver and certificate-checker child receives:

- one thread;
- 120 seconds wall time;
- 2,147,483,648 bytes address space;
- a 2,147,483,648-byte formula/proof file limit;
- null stdin and fixed locale/thread environment variables.

Shared-host wall time is diagnostic only. Conflicts, decisions, propagations,
restarts, peak RSS and output sizes remain in their native units.

## 5. Result checking and truth isolation

Every SAT model is reevaluated gate by gate by the generator and then replayed
with independent affine E40 arithmetic. A CaDiCaL UNSAT result is admitted
only when the pinned `drat-trim` accepts the exact proof against the exact CNF
bytes. A CryptoMiniSat UNSAT status is admitted only when the matching
CaDiCaL absent row has that accepted certificate.

Only after all candidate solver processes exit does the isolated grader
enumerate all 4,032 signed assignments per target. It records the complete
assignment count, charged affine additions, positive/negative labels and the
first positive witness. The solver never reads this output.

Native pre-call tests must retain the merged generator's arithmetic,
exhaustive p8191 B16 circuit/direct-EC, deterministic rendering, mutation,
strict-parser and malformed-selector controls. The dedicated runner adds tests
for the single cell, exact four-row order, CNF-only manifests, no prerequisite
summary and fail-closed status parsing.

## 6. Decision rules

- **Implementation invalid:** any generated relation or formula fails its
  independent parser/check, any claimed model fails circuit or affine replay,
  any CaDiCaL negative certificate is rejected, or isolated truth disagrees.
  Preserve the artifacts and make no scientific classification.
- **Ordinary-CNF selector rejected at B16:** any required row times out, is
  killed for memory, returns unknown, or otherwise lacks its required checked
  verdict under the frozen limits.
- **Finite B16 completion:** all four rows return the registered labels with
  admitted checks and all forbidden counters remain zero.
- **Scaling candidate:** finite completion plus, for every matching
  backend/target pair, both conflict and decision growth from G0 are strictly
  below 126, the transparent semantic-space growth. Propagation growth is
  reported but is not substituted for conflicts or decisions.
- **Not competitive on this panel:** all rows complete but any required
  conflict or decision ratio is at least 126.

A scaling-candidate result permits only a separately committed held-field
protocol at `p=131071, B=16`. It does not permit an M61 run. One interval below
the finite frontier is not an asymptotic claim. `[pcc:unverified]`

## 7. Custody and launch boundary

All source, manifests, command records, formulas, models, compressed proof
members, grader output and reports stay in Git under the owner's Git-only
direction; no S3 operation is attempted.

The protocol, dedicated runner source, runner tests, source hashes and release
executable receipt must be committed before either B16 relation is generated.
The executable receipt must bind the inherited toolchain receipt, inherited
grader executable and the dedicated runner's exact bytes. Until that commit
exists, the registered solver-call count remains zero.

