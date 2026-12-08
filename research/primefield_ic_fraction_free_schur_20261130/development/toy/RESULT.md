# Protocol 018 exhaustive toy-control result

Protocol: `PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018`

Source commit: `da7463f910009e7d6ca39641bc182a0d6ad78ff9`

Run completed: 2026-11-30T20:49:54Z

Status: `TOY_CONTROLS_PASS` (`[pcc:unverified]` outside this frozen toy scope)

## Exact result

Two fresh invocations produced byte-identical canonical scientific JSON with
SHA-256
`6ff2fdbf6a3f53ed0d1dfc71a8d8c4d1a6c7d627add4fc30673b14974d3df2c9`.
Two fresh invocations of the independent standard-library verifier also
produced byte-identical JSON with SHA-256
`0ea8849f0a8aa393d0342d765df2b1698ba4d4de3dccec86dcdc6241fc17be4d`.

| Toy | Exhaustive triples | Exact rank-r points | Chart-union points | Charts covering the point |
|---|---:|---:|---:|---:|
| p=7, d=6, r=2 | 343 | 1 | 1 | 12/16 |
| p=11, d=8, r=4 | 1,331 | 1 | 1 | 13/16 |

The planted triples were `(6,0,3)` and `(3,7,2)`, respectively. There were no
false positives and no missed exact-rank points. Each producer and each
independent verifier evaluated all 1,674 triples and all 26,784 chart/triple
predicates; no chart stopped early.

The canonical `diag(I_r,0_4)` chart accepted with determinant one and all
sixteen numerators zero. The forced singular chart refused with determinant
zero even though all sixteen numerators also vanished. This demonstrates why
the inverse/determinant gate is necessary.

Each verifier invocation rejected all ten frozen toy-scope mutations:
protocol ID, chart count, affine-coefficient digest, planted coordinate,
recovered triple, chart hit, rank count, forced-singular determinant,
forced-singular acceptance, and decision.

## Runtime diagnostics

The source-frozen producer itself was unchanged. Because GNU `/usr/bin/time`
is absent from this container, an external shell wrapper polled the direct
producer's `/proc/<pid>/status` at 20 ms intervals. The producer spawns no
children. Invocation A recorded 6 integer wall seconds and 49,924 KiB peak
sampled RSS; invocation B recorded 10 integer wall seconds and 49,916 KiB.
These are diagnostics only and are not exact kernel high-water marks.

The first attempted wrapper failed before Python started with exit 127. Its
zero-byte redirected output and exact missing-tool receipt are retained as
nonqualifying evidence and have no mathematical interpretation.

## Claim boundary and next gate

This result validates the frozen finite-field chart predicate against exhaustive
rank ground truth on two curve-free planted pencils. It does not validate a
curve-derived pencil, symbolic Groebner recovery, scalar recovery, an ECDLP
algorithm, or any asymptotic/runtime improvement.

The next prospective step is to freeze an independent curve-structure
verifier and its mutations, then measure the registered `p=31,n=5,fresh`
development cell before attempting one bounded symbolic chart and its matched
random-support control. No output from that next step is admitted by this
result.
