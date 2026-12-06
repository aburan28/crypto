# Prime31 balanced Kummer/S3 SAT campaign

Status: **bounded engineering exhaustion at B2**. All evidence is
`[pcc:unverified]`, Git-only, `registered=false`, and
`checkpoint_s3_admitted=false`.

## Outcome

The exact x-only quotient is correct on the frozen exhaustive and mutation
gates, and it substantially shrinks the Boolean graph. It nevertheless failed
the first solver advancement gate. CryptoMiniSat on XNF, CryptoMiniSat on CNF,
and CaDiCaL on CNF each timed out on both selected B2 controls under the frozen
180-second, 8-GiB, one-thread limits. There were six timeouts, no OOM, no SAT or
UNSAT result, no model, and no replay.

The two-timeout stop fired for all three arms. B3 was not run. Held-out B4 was
not opened. No conflict or propagation scaling ratio exists, so the hypothesis
cannot advance.

This rejects scaling this **exact generic bit-blasted formulation** under the
tested solvers and caps. It does not prove a SAT lower bound, disprove Kummer
relations, or establish anything about the asymptotic feasibility of index
calculus.

## Exact construction and correctness

The candidate uses the existing typed eight-slot relation but quotients every
point by sign. A state is finite x or identity. Seven local additions use the
five exact branches for identity, cancellation, and

```text
S3(u,v,w) = (u-v)^2 w^2
             - 2 ((u+v)(uv+a) + 2b) w
             + (uv-a)^2 - 4b(u+v).
```

All 429 ordered full binary parenthesizations were scored before solver data.
The frozen `(maximum depth, summed depth, canonical string)` rule selected
`(((0,1),(2,3)),((4,5),(6,7)))`: 15 vertices, 14 edges, seven relations, six
existential states, maximum depth 3, summed depth 24, Sethi-Ullman number 4,
128 frontier/cut-rank upper-bound bits, individual x-degree 2, total local
degree 4, and zero precision growth.

The final release passed 23 tests, including:

- every actual child-class pair over the toy `F_31` curve against identity and
  all 31 finite parent words, including rejection of non-liftable parents;
- all 256 toy B2 index words against all 256 affine sign vectors per word;
- cancellation-to-identity and identity propagation;
- selector, internal-x, infinity, target, omitted/contradictory model, and gate
  mutations;
- ordinate independence and deterministic strict CNF/XNF parsing;
- independent post-SAT sign recovery bounded by 256 masks.

No secret scalar, known indices/signs, pair table, half table, grader witness,
or grader multiplicity entered a candidate process. All formula forbidden
counters are zero.

## Input preflight and amendment

The original B2 `planted-00` word sums to identity, which the finite affine IR
correctly rejects. The first grader attempt stopped before emitting any panel
data; its empty record and error are preserved. Amendment 2 then fixed a
validity-only rule: scan frozen planted indices in order and select the first
finite sum, without consulting multiplicity or solver data.

The corrected isolated grader completed in 0.04 seconds at 1,076 KiB RSS.
Each generic four-slot half has 256 ordered words and 225 distinct group sums.
All 64 natural controls are negative. Planted indices 00, 02, 04, and 06 are
identity-valued; planted-01 is the first finite positive and was selected with
natural-00.

## Formula comparison

The matched planted B2 control shows the central tradeoff:

| Metric | Full-coordinate selector | Kummer/S3 | Kummer / full |
|---|---:|---:|---:|
| Boolean variables | 851,891 | 295,449 | 0.346815 |
| ordinary CNF clauses | 2,961,117 | 1,029,492 | 0.347670 |
| XNF ordinary clauses | 1,339,401 | 454,588 | 0.339396 |
| XOR rows | 405,429 | 143,726 | 0.354504 |
| field multiplications | 151 | 56 | 0.370861 |
| field additions | 670 | 224 | 0.334328 |
| semantic input bits | 16 | 200 | **12.5** |

The quotient removes signs, ordinates, and the seven complete Jacobian blocks,
but introduces six existential `(infinity,x)` states: 192 bits in addition to
the eight B2 selector bits. The full-coordinate circuit has only eight selector
bits plus eight signs; its point chain is otherwise functionally derived. The
12.5x semantic-witness expansion is the load-bearing failure mode that formula
size alone hid.

Kummer formula generation remained cheap: 0.20--0.79 seconds and
50,392--86,160 KiB RSS. Planted formulas had 295,449 variables; natural formulas
had 295,962. XNF files were about 11.9 MB raw/3.1 MB gzip; CNF files about 21.8
MB raw/4.37 MB gzip.

## Solver rows

| Arm | Case | Status | wall s | peak RSS KiB | model/replay |
|---|---|---|---:|---:|---:|
| CryptoMiniSat XNF | planted-01 | timeout | 180.03 | 493,740 | 0 / 0 |
| CryptoMiniSat XNF | natural-00 | timeout | 180.04 | 494,660 | 0 / 0 |
| CryptoMiniSat CNF | planted-01 | timeout | 180.02 | 491,476 | 0 / 0 |
| CryptoMiniSat CNF | natural-00 | timeout | 180.03 | 508,284 | 0 / 0 |
| CaDiCaL CNF | planted-01 | timeout | 180.02 | 439,664 | 0 / 0 |
| CaDiCaL CNF | natural-00 | timeout | 180.02 | 447,664 | 0 / 0 |

The external wrappers emit work counters only when they return. Because the
process-level cap terminated every row, conflicts, decisions, and propagations
are null rather than inferred as zero.

## Decision and remaining obligation

Do not scale this bit-blast to B3, B4, B31, or the full relation collector. A
successor must first avoid or eliminate the six existential 31-bit internal
states and complete a smaller exact instance with a preregistered trend. A
precomputed local-support or pair-table encoding is not automatically a
breakthrough: its construction and storage must be charged and compared with
the generic `(2B)^4` meet-in-the-middle control.

The broader SAT hypothesis remains open only for a materially different solver
representation—such as native finite-field reasoning or a proved elimination
that does not recreate generic enumeration. Any future oracle still must be
inserted into relation probability, witness extraction, duplicate handling,
relation collection, sparse linear algebra, memory, preprocessing, and
cold/64/1024-target costs before an index-calculus claim.

## Artifact map

- Protocol: `../../PROTOCOL_KUMMER_SAT_20261129.md` and amendments 1--2.
- Correctness/source receipt: `../../toolchain/kummer-git-custody-receipt-20261129.json`.
- Topology scores: `topology-scores.json`; decision: `TOPOLOGY_DECISION.json`.
- Failed initial input preflight: `B2_GRADER_PREFLIGHT_FAILURE.*`.
- Corrected grader and public inputs: `b2-grader-amendment2/`, `b2-inputs/`.
- Matched formula controls: `controls/`.
- Per-row formulas, resources, solver records, and summaries: the six `b2-*`
  solver directories.
- Machine closeout: `KUMMER_SAT_CAMPAIGN_DECISION.json`.
