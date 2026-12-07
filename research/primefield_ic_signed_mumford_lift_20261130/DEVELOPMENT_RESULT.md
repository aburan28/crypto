# Protocol 017 first development arm

Protocol: `PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017`

Source freeze: `c959f6d2876b86782c2b87cb081314d0e282d89d`

Source PR: #6128, merged as
`db48bc054a83df749501ca36fdbb98eeb93fc671`

Evidence status: local, nonqualifying development evidence
`[pcc:unverified]`.

## Frozen arm and outcome

The first declared arm was run without changing its cell, chart, control,
timeout, or memory bound:

```text
p=31, n=5, arm=fresh, chart=main, kind=candidate
wall limit: 900 seconds
virtual-memory limit: 4 GiB
exit: 124
partial JSON: 0 bytes
stderr: 0 bytes
```

The process remained CPU-bound on one core and was last observed at about
940 MiB RSS before the wrapper reached the frozen timeout. The wrapper emitted
no scientific JSON, staged eliminant, solution count, or witness set. The
timeout is therefore retained as `INCOMPLETE`; it is not interpreted as zero
solutions or zero relations.

## Controls and comparison

This arm used exactly the frozen candidate system. No failed or slow cell was
replaced, no timeout was extended, and no coefficient, seed, chart, or target
was refit. Because the first candidate arm emitted no scientific record, the
independent result verifier and mutations had no JSON to accept or reject.
The support-matched random arm and the remaining charts/cells were not started
after this first feasibility result.

The direct group, Protocol 006 remainder, Protocol 016 quotient, planted
Mumford, random-support, and chart-coverage controls remain frozen in the
source package. The source-only crosscheck had already reconstructed all
twelve planted cells and their random coefficients before this measured arm,
but it is not solver-output evidence. Protocol 016 completed its retained
`p=31,n=5` development cells, whereas this signed system did not complete the
first `n=5` candidate arm within the same wall bound. No symbolic-work ratio
can be computed because Protocol 017 emitted no basis.

## Evidence receipts

```text
ca2ebdf97d7469496b1f4b78958f9dc8447efdcb623953fee7b6996b762f6fff  development/first/p31-n5-fresh-main-candidate.exit
e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855  development/first/p31-n5-fresh-main-candidate.partial
e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855  development/first/p31-n5-fresh-main-candidate.stderr
a550a1771cb97a2c7323e1cd18e6ce8159357a8ec58ba680ed2152bdbcbc031e  SOURCE.json
```

The historical Protocol 006 process, PID `134022`, was not restarted,
duplicated, signalled, or otherwise touched. At this checkpoint it remained
CPU-bound after more than five hours.

## Scope of the result

This is not the qualified twelve-cell decision required by Protocol 017 and
does not establish `SIGNED_MUMFORD_LIFT_INCOMPLETE` for a qualified backend.
It is a retained local feasibility result for the first frozen arm. It makes
no claim about mathematical nonexistence, novelty, scalar recovery,
subquadratic or subexponential complexity, or a complete ECDLP algorithm.

The next distinct experiment should avoid another large quotient ideal. The
prospective lane is a fraction-free Schur-complement chart of the already
defined multiplication pencil: freeze several preconditioned rank charts and
replace a large determinantal ideal by the sixteen equations
`det(A)D-C*adj(A)*B=0`, with exhaustive toy witness coverage and matched random
linear-pencil controls. That successor requires its own literature review,
preregistration, source freeze, and result PR before measurement.
