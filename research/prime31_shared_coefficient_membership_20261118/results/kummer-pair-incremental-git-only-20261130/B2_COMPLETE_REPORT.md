# Prime31 pair-compressed incremental Kummer SAT: complete B2 result

All findings in this producer report remain `[pcc:unverified]`.

## Outcome

The direct pair-compressed three-relation field-bit-blast is exhausted at B2
under both preregistered XOR engines and the frozen resources. The source-linked
native DPLL(XOR) solver and CryptoMiniSat 5.8.0-rust1 each returned `unknown` on
the first independently known-SAT planted target in all four control arms:
forward incremental, reverse incremental, fresh assumptions, and fresh target
units. The protocol therefore closes B3/B4/B6/B8 and held-out B12/B16/B31.

This is a bounded engineering rejection, not a SAT lower bound. The exact pair
quotient remains valid: it cut the old seven-relation B2 Boolean graph to about
47--48% on variables, gates, and constraints while storing no four-slot support.
What failed is the monolithic bit-level realization of the remaining three
Kummer/Semaev relations.

![B2 pair-compressed SAT disposition](B2_COMPLETE_SUMMARY.pdf)

## Identical frozen formula

Both engines consumed the same target-parametric XNF:

| Measure | Pair-compressed B2 | Frozen seven-relation B2 | Ratio |
|---|---:|---:|---:|
| Boolean variables | 141,460 | 295,962 | 47.80% |
| AND gates | 73,151 | 151,748 | 48.21% |
| XOR gates / XOR rows | 68,202 | 144,014 | 47.36% |
| Ordinary XNF clauses | 219,464 | 455,263 | 48.21% |

The base formula is 5,430,535 bytes with SHA-256
`804186d5a94d0456307c128bac2d96170de37197082bc88b4fc7ec1907246070`.
The fresh-unit variant adds 31 target clauses and has SHA-256
`055ddd691158febc4cbb0941e37f67880c5fcd942ff91032c86d1551fcaab7af`.
Pair setup made 64 signed probes, retained 32 quotient classes and 5,629
serialized witness bytes, and recorded zero four-slot or half-table entries.

## Solver outcomes

### Source-linked native DPLL(XOR)

| Arm | Planted | Status | Solve s | Decisions | Conflicts | Charged word ops | Peak RSS |
|---|---:|---|---:|---:|---:|---:|---:|
| Incremental forward | 1 | unknown | 183.003 | 120 | 23 | 370,516,262,869 | 2,459,525,120 B |
| Incremental reverse | 7 | unknown | 184.290 | 122 | 25 | 399,941,261,361 | 2,459,541,504 B |
| Fresh assumptions | 1 | unknown | 180.056 | 122 | 24 | 386,845,781,758 | 2,464,841,728 B |
| Fresh target units | 1 | unknown | 180.557 | 92 | 25 | 400,833,770,461 | 2,464,866,304 B |

The native engine spent 85.1--93.7 million XOR-row scans for only 23--25
conflicts. It retained only 23--25 learned clauses and reached about 3.573 GB
of owned vector capacity. Direct dense XOR maintenance is the observed native
bottleneck.

### CryptoMiniSat 5.8.0-rust1, one thread

| Arm | Planted | Status | Solve s | Decisions | Conflicts | Propagations | Peak RSS |
|---|---:|---|---:|---:|---:|---:|---:|
| Incremental forward | 1 | unknown | 182.607 | 436,052 | 218,695 | 567,217,549 | 309,628,928 B |
| Incremental reverse | 7 | unknown | 182.411 | 433,777 | 217,547 | 562,857,731 | 309,833,728 B |
| Fresh assumptions | 1 | unknown | 182.466 | 417,674 | 207,431 | 525,373,322 | 315,256,832 B |
| Fresh target units | 1 | unknown | 182.112 | 412,895 | 204,867 | 480,567,895 | 267,235,328 B |

CryptoMiniSat traversed far more conflicts at roughly one eighth of the native
RSS, so the native matrix-cost diagnosis is engine-specific. It still produced
no terminal B2 answer. Its Rust API does not expose matched charged-word or
learned-storage counters; those fields are explicitly missing, not zero.

Solver wall values are descriptive on this local host. Both solvers check
limits at safe internal boundaries, hence 180-second requests returned after
about 180--184 seconds. No row was retried or retuned.

## Exactness and negative controls

- Unit tests exhaust every signed output of toy-F31 B2 and Prime31 B2 and match
  the pair-compressed output set exactly.
- A separate verifier with independent field and affine arithmetic regenerated
  the panel and enumerated all 65,536 Prime31 B2 index/sign assignments for
  every arm. It found 5,624 finite outputs plus infinity and classified every
  queried planted target as satisfiable.
- No solver returned SAT, so no model or affine witness exists to replay. Any
  `all_sat_witnesses_replay=true` aggregate in verifier JSON is vacuous for
  these zero-SAT files and is not evidence of witness recovery.
- Forward/reverse and fresh/incremental cold outcomes agree. Fresh unit clauses
  also agree with assumptions in both engines. Thus query order, retained state,
  and assumption semantics do not explain the observed first-query caps.
- All forbidden counters are zero. No secret scalar, planted witness, complete
  assignment enumeration, four-slot support, half table, or grader record
  entered either solver.

## Hypothesis disposition

The hypothesis required all four planted targets to return SAT and replay at
each development size before advancement. Every solver arm failed on its first
planted B2 target. Cross-target learned reuse could not bootstrap and was never
measured beyond the cold query. This itself rejects reusable incremental
learning as a lead for this exact encoding and resource envelope.

The evidence closes:

- direct bit-blasting of the three Kummer relations into this gate graph;
- native incremental XOR/CDCL on the graph;
- CryptoMiniSat incremental assumptions on the graph;
- fresh assumptions and ordinary target units as immediate alternatives; and
- order tuning, seed tuning, cap increases, and larger-B runs under this
  protocol.

It does not close lazy finite-field theory propagation, a different algebraic
IR, SMT/finite-field solvers, unrestricted SAT engineering, or implicit tensor
methods that avoid this 141,460-variable graph. Any successor must change the
remaining relation representation, not merely halve the leaf layer again.

## Artifacts and custody

Native raw files are in `b2/`; CryptoMiniSat raw files are in `b2-cms/`.
Each has runner JSON, independent verification JSON, and GNU Time output. The
source graph is `B2_COMPLETE_SUMMARY.svg`, with rendered graph and report PDFs.
Native source commit: `1189938e5d8b2879dc1caac54d11da6b53f5103e`.
CryptoMiniSat source/receipt commit:
`e2274953e65cff3a9f1183ddc792821a9aaf6d71`. All custody is Git-only; no S3
checkpoint, token, object, or result was used.

