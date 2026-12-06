# Guarded signed extension-point jets

The existing extension-jet formula is now qualified on complete signed Fp2
points at the frozen scope. All three original modes, three fresh O2 modes and
three strict comparisons passed; all ten corrupted artifacts were rejected.
The two derivative controls show that a wrong signed output can remain on the
codomain and must fail exact comparison.

P-192 nonrational-x calls recorded 646M/632A/1I in the extension core, including
full-y multiplication, plus separately recorded guards. The guarded sum is
654M/636A/1I versus the reference's 947M/938A/1I. Candidate conversions are
instrumented; reference conversions are explicitly source-derived. The guarded
toy regressed from 23M/14A/1I to 38M/20A/1I. The rational-x arm is unchanged.

[RESULTS.md](RESULTS.md) gives complete scopes, costs, controls and limitations;
[RUN.md](RUN.md) records the completed schedule and reproduction boundaries;
[assessment.json](assessment.json) retains the open obligations. The fixed
[protocol](PROTOCOL.md) and source were published in
[PR6109](https://github.com/isogeny-labs/crypto/pull/6109), following tracking
[PR6100](https://github.com/isogeny-labs/crypto/pull/6100) and guarded-jet results
[PR6098](https://github.com/isogeny-labs/crypto/pull/6098).

Nonrational-x poles remain unexercised. Shared arithmetic, setup and opaque
internals limit the evidence. No timing advantage, novelty, cheap same-curve
CM action or full-order scalar extraction is established.
