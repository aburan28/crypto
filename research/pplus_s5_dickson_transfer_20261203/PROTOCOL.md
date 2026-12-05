# Protocol: implicit Dickson-depth S5 resultant transfer

Date: 2026-12-03. Branch:
`codex/pplus-s5-dickson-transfer-20261203`. Draft PR: #6721.
Standing: prospective deterministic local experiment; every eventual result is
`[pcc:unverified]` unless a later signed standing says otherwise.

## 1. Question and strict gate

Can the actual target-specialized Prime31 S5 query be decided by a nested
cyclic-resultant circuit that never emits an ordered or unordered pair state?
For `n -> 2n`, both retained ordinary-field state and charged ordinary-field
work must have one fixed all-`n` factor `rho < 4`. The circuit must also give:

1. exact zero decision, including empty inputs;
2. a recovered and directly replayed leaf witness on every positive;
3. a checkable complete miss on every negative; and
4. fresh-process, single-target accounting with no randomized seed, S3
   zero-query oracle, root grid, pair tensor, object-storage checkpoint, or
   cross-target reuse.

`m=7` is not run or inferred unless this S5 kernel passes every item.

## 2. Sources checked before design

The shared KB is unavailable: no research-KB MCP tool is exposed and
`scripts/research-kb status` exits 127 because no executable is configured.
No novelty or absence conclusion follows.

Repository evidence read first:

- `research/pplus_s5_invariant_norm_20261203/`: explicit symmetric coordinates
  have `n(n+1)/2` slots, but arbitrary straight-line circuits remain open;
- `research/pplus_s5_block_krylov_20261202/`: the tested multiplication
  operator and block projection saturate the pair dimension;
- `research/pplus_s5_special_resultant_20261202/`: scalar Hankel state grows at
  base four;
- `research/pplus_pair_divisor_transfer_20261127/`: the canonical sparse and
  quadratic-tower transfers grow faster than four at the measured depths
  `[pcc:unverified]`;
- `research/prime31_summation_compression_20261122/iteration10/`: exact S3
  pencil, pair-norm identity, and the counterexample to automatic inheritance
  of a uniform Dickson tower by the elliptic pair support; and
- `research/pplus_dickson_m7_elimination_20261127/`: `m=7` remains downstream
  of the missing pair/S5 kernel.

Primary papers read directly:

- Petit--Kosters--Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*, sections 3.1--3.4. The system
  solver is retained as the open term `T(E,m,L)`.
- Amadori--Pintore--Sala, *On the discrete logarithm problem for prime-field
  elliptic curves*, sections 3.1--3.4. The `m=7` comparison uses an unproved
  comparable-solver assumption; the experiments cover `m in {3,4,5}`.
- Bostan--Flajolet--Salvy--Schost, *Fast Computation of Special Resultants*,
  Theorem 1 and section 4.1. Its fast diamond product is charged in the full
  quotient/output degree; it does not itself supply this implicit zero query.
- Semaev, *New algorithm for the discrete logarithm problem on elliptic
  curves* (2015), section 2 for the exact S3 formula and resultant recursion.
  The 2004 ePrint endpoint returned HTTP 403 in this runtime.

## 3. Exact object

Use the same public field, curve, two target abscissae, fixed Dickson root, and
target-specialized fifth Semaev polynomial as the predecessor studies:

```text
p = 2^31 - 1
E: y^2 = x^3 - 3x + 21
D_n(T) = the monic Dickson polynomial at n in {1,2,4,...}
F_(n,r)(X,Y,Z) = S5(a_n,X,Y,Z,r).
```

All `D_n` in the frozen panel split and are squarefree. Define only scalar or
univariate resultants:

```text
Q_n(X,Y) = Res_Z(D_n(Z), F_(n,r)(X,Y,Z))
G_n(X)   = Res_Y(D_n(Y), Q_n(X,Y))
R_n      = Res_X(D_n(X), G_n(X)).
```

Because every `D_n` is monic and split, `R_n=0` exactly when some constrained
triple `(X,Y,Z)` zeros the actual S5 slice. This equivalence is checked again
by the independent verifier; it is not replaced by a sampled identity.

## 4. Candidate circuit

The candidate may not materialize `Q_n`, any `n by n` value table, or the
pair quotient. It uses:

1. the Dickson doubling identity to compute `D_n mod F` as a fixed-width
   straight-line program in the innermost resultant;
2. a subresultant/half-GCD program for the middle and outer resultants, retaining
   only scalar nodes, degree metadata, and the cofactors needed for descent;
3. hash-consing of identical additions, subtractions, multiplications, and
   negations before counting; and
4. an explicit lift ledger: every operation over `Fp[X]/D_n(X)` is expanded
   into ordinary-field polynomial arithmetic and charged there.

The strongest optimistic control also prices quotient multiplication as
exactly linear in `n`. If even this lower-cost control has doubling factor at
least four, a real multiplication implementation cannot pass this circuit
architecture merely by changing the polynomial multiplier. This is a scoped
architecture test, not a lower bound for arbitrary arithmetic circuits.

## 5. Exact witness and miss paths

For a zero, stored subresultant cofactors descend in reverse order to a nonunit
gcd with `D_n(X)`, then with `D_n(Y)`, then with `D_n(Z)`. A canonical least
base-field root is selected at each level and the resulting leaf triple is
checked directly in `F_(n,r)`.

For a miss, the candidate emits `R_n != 0` and the final Bezout/cofactor digest.
The verifier independently rebuilds the three nested products over the public
roots at the frozen small depths and checks that every S5 value is nonzero.
The verifier's root enumeration is a control only; it is not candidate work.

Positive controls replace the S5 slice by an independently specified planted
factor with one public Dickson-root triple. Negative controls use the unit
slice. Corrupting one cofactor or witness coordinate must be rejected.

## 6. Ledger and frozen outcomes

For each `n`, record:

- retained scalar circuit nodes by operation and peak live nodes;
- coefficient-ring operations before and after ordinary-field lifting;
- ordinary-field additions, multiplications, inversions, and coefficient
  traffic;
- candidate zero/miss, witness, and certificate sizes; and
- independent verifier agreement and corruption rejection.

Outcomes:

- `DICKSON_TRANSFER_PASS`: all exactness controls pass and there is a rational
  constant `rho < 4` bounding every adjacent state and work ratio in the
  derived all-`n` recurrences;
- `IMPLICIT_PRS_BASE4_STOP`: exactness passes, the circuit is genuinely
  non-enumerative, but its derived state or work recurrence has factor at least
  four; or
- `INDETERMINATE`: an exactness, resource, or derivation obligation remains.

Finite fitted ratios cannot produce `DICKSON_TRANSFER_PASS`; the recurrence
must be derived symbolically. No ECDLP or speedup claim is made by this protocol.
`[pcc:unverified]`

## 7. Execution and custody

Implementation and verifier are separate native Rust binaries with no shared
source module. Run locally as explicitly requested. The user excludes S3, so
Git commits and the draft PR are the only source/resume custody channel; do not
attempt a checkpoint upload. There is no random experiment and therefore no
seed manifest. Public replay is not a zero-knowledge proof.
