# `Report_T` two-selector SAT discriminator

Status: bounded negative, `KILL_REPORT_T_TWO_SELECTOR_REPRESENTATION`. Native
finite-field arms stop at F8191 `n=4`; both exact Mersenne QF_BV arms pass the
four development rungs but fail complete-work scaling and time out on the
untouched `24 x 24` holdout. See `REPORT.md`. All measurements remain
`[pcc:unverified]`.

The experiment targets the highest-ranked open prime-field relation-oracle
primitive in `research/prime_field_lead_assessment_20261208/REPORT.md`:

```text
Report_T(A, B) = {(i,j) : A[i] + B[j] is finite and D_K(x(A[i]+B[j])) = 0}.
```

It does not rerun the failed eight-slot selector formula. The candidate has
two binary indices, two public coordinate muxes, one exact homogeneous
secant/tangent step and a homogenized power-of-two Dickson recurrence. The
direct `n^2` scan exists only behind the independent truth/verifier boundary.

The frozen protocol, arms, controls, stop rules and promotion boundary are in
[`PROTOCOL.md`](PROTOCOL.md) and [`protocol.json`](protocol.json).
[`PRE_SOURCE_AMENDMENT.md`](PRE_SOURCE_AMENDMENT.md) replaces the original RCB
addition before source execution because the F8191 fixture has rational
2-torsion.

The Rust crate now supplies the typed IR, immutable F8191 seed-0 fixture,
independent affine truth scan, homogeneous candidate replay, exact Mersenne
word arithmetic, shared arithmetic DAG, native `QF_FF` emitter and exact
`QF_BV` emitter. An incremental cvc5 runner enumerates models, independently
replays every decoded pair, blocks only the two public indices and requires a
final `unsat` before declaring the output complete. Nine source tests pass,
including exhaustive F31/F127 pair semantics, exhaustive 3/5/7-bit Mersenne
arithmetic and all 576 frozen F8191 cells with the expected 50 hits. Both
native `QF_FF` modes exactly enumerated the F31/4 control. The first `QF_BV`
invocation exposed a pre-solve parenthesis error; the corrected emitter now
has an explicit balance regression. All three backends subsequently produced
complete exact output on F31/4 and F127/8. A deterministic scorer covers all
24 frozen rewrite combinations and consumes no solver feedback. Because toy
solver output preceded structural scoring, `DEVIATIONS.md` marks later
performance evidence exploratory. Full-list scoring retains exactly the six
balanced/shared combinations: inline and SSA for each of the three backends.
All six frozen mutations are rejected by executable controls with committed
witnesses. The retained-arm runner records the full rewrite, query statistics,
solver hash, blocking and replay counts, truth work, and phase timings while
cleaning up cvc5 on an interaction error. Linux `getrusage` charges separate
runner and solver-child CPU/RSS plus a conservative combined RSS bound. All
four native finite-field rewrites stopped at F8191 `n=4`; both QF_BV arms
passed and advanced.
`RUNNER_TIMEOUT_AMENDMENT.md` freezes SIGTERM forwarding/reaping without
changing the cap. Both QF_BV arms subsequently passed 8, 12 and 16 exactly.
Their conflict slope is 1.888, but charged-CPU slopes are 2.468 (SSA) and
2.422 (inline), already failing the subquadratic promotion threshold. They
were eligible only for the preregistered held-out correctness row under the
frozen four-development-rung slope evaluation. Both then timed out at the
300-second holdout cap, so the representation is closed without promotion.
`[pcc:unverified]`

Compact artifacts are committed under `evidence/`. S3 is intentionally unused.

