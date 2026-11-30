# Prime31 pair-compressed incremental Kummer SAT: B2 native result

All findings in this producer report remain `[pcc:unverified]`.

## Outcome

The source-linked native DPLL(XOR) arm is rejected at the first development
rung under the frozen protocol. Forward incremental, reverse incremental,
fresh-assumption, and fresh-unit controls all returned `unknown` on their first
independently known-SAT planted target under the 180-second query cap. The stop
rule blocks B3 and all later sizes for this arm.

Pair compression itself is exact and materially reduces the Boolean graph. The
B2 parametric formula has 141,460 variables, 73,151 AND gates, 68,202 XOR gates,
219,464 ordinary XNF clauses, and 68,202 XOR rows. Relative to the frozen
natural-target seven-relation B2 circuit, those counts are 47.80%, 48.21%,
47.36%, 48.21%, and 47.36%, respectively. This structural reduction did not
produce a terminal solver answer.

![B2 formula reduction and native-arm disposition](B2_NATIVE_SUMMARY.pdf)

## Frozen B2 observations

| Arm | First planted index | Status | Solve seconds | Decisions | Conflicts | Charged word operations | Peak RSS |
|---|---:|---|---:|---:|---:|---:|---:|
| Incremental forward | 1 | unknown | 183.003 | 120 | 23 | 370,516,262,869 | 2,459,525,120 B |
| Incremental reverse | 7 | unknown | 184.290 | 122 | 25 | 399,941,261,361 | 2,459,541,504 B |
| Fresh assumptions | 1 | unknown | 180.056 | 122 | 24 | 386,845,781,758 | 2,464,841,728 B |
| Fresh target units | 1 | unknown | 180.557 | 92 | 25 | 400,833,770,461 | 2,464,866,304 B |

Wall values are descriptive on this local host. The deterministic counts are
the primary evidence. The solver checked deadlines only at safe boundaries, so
the first two rows finished a few seconds beyond 180; no cap was raised and no
row was retried.

The base target-parametric XNF is 5,430,535 bytes with SHA-256
`804186d5a94d0456307c128bac2d96170de37197082bc88b4fc7ec1907246070`.
The fresh-unit query adds 31 clauses and has SHA-256
`055ddd691158febc4cbb0941e37f67880c5fcd942ff91032c86d1551fcaab7af`.

## Exactness and controls

- Pair construction made exactly 64 signed probes, retained 32 classes,
  discarded 32 duplicate `+/-` outputs, retained 5,629 serialized witness bytes,
  and recorded zero four-slot or half-table entries.
- Unit tests exhaust all toy-F31 and Prime31 B2 signed outputs and establish
  equality with the compressed output set. The full library, runner/SAT, and
  independent-verifier suites passed before the run.
- The separate verifier regenerated the panel with its own field and affine
  implementation, enumerated all 65,536 B2 index/sign assignments, found 5,624
  finite outputs plus infinity, and classified every queried planted target as
  satisfiable.
- Because all solver rows are `unknown`, no SAT model or affine witness was
  produced. The verifier's `all_sat_witnesses_replay=true` field is vacuous for
  these files; it must not be reported as witnessed recovery.
- Forward/reverse order did not alter the cold outcome. Fresh assumptions and
  ordinary target unit clauses also agree, so assumption handling is not the
  observed source of the failure.
- Every forbidden solver counter is zero. No secret scalar, planted witness,
  four-slot support, half table, complete assignment enumeration, or grader
  record entered the solver.

## Mechanism diagnosis

The circuit reduction succeeded, but native XOR maintenance dominates before
CDCL learns much. Across the four rows, only 23--25 conflicts incurred
85.1--93.7 million XOR row scans and 370.5--400.8 billion charged word
operations. Owned solver vector capacity reached about 3.573 billion bytes,
while process peak RSS was about 2.46 billion bytes. Only 23--25 learned clauses
were retained and none were detached. There was therefore no reusable learned
representation to amortize across targets.

This is evidence against the tested direct field-bit-blast/native-XOR
implementation, not against pair quotienting, unrestricted SAT, or implicit
Boolean/tensor methods. In particular, no complexity lower bound follows from
a capped B2 run.

## Disposition and next control

The native arm fails the frozen requirement that all four planted B2 queries
terminate SAT and replay, so B3/B4/B6/B8 and held-out sizes remain unopened.
No solver seed, target, cap, encoding, or branch order will be tuned on this
arm.

The preregistered CryptoMiniSat assumption control is still owed before making
an engine-independent performance interpretation. It must use this exact
formula, targets, query orders, source commit, and resource caps. A
CryptoMiniSat terminal result would isolate an engine deficiency; another cold
B2 cap would exhaust this direct pair-compressed bit-blast under both tested
XOR engines.

## Artifacts

Raw runner, independent verification, and GNU Time files are in `b2/`. The
source-linked visualization is `B2_NATIVE_SUMMARY.svg` with rendered
`B2_NATIVE_SUMMARY.pdf`; the rendered report is `B2_NATIVE_REPORT.pdf`. Source commit:
`1189938e5d8b2879dc1caac54d11da6b53f5103e`.

