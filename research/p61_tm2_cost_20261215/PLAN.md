# Before checking the machine costs

[PR #8409](https://github.com/isogeny-labs/crypto/pull/8409) · Conductor T-54 · 15 December 2026

The question left by [the source audit](../p61_interval_cost_20261215/REPORT.md) is whether any work can be charged to actual transitions of the particular published counting machine. A transfer of the earlier step total fails on a single skip. Follow the concrete construction and count a subset of the executed stack instructions. Keep compiler constants, description size, input length, total transitions and elapsed time separate. [pcc:unverified]

1. Trace the outer test and the length selector in the pinned program. Verify the register layout, unary representation and the exact simulation of a move. Reject the bound if either guard can bypass these assignments on a valid input, if the simulator compresses the unary operation or if the final time expression is only an upper estimate. [pcc:unverified]
2. In Lean, check a projected execution with arbitrary charges for omitted operations. Prove the lower bound for increments and the path ending at equality. Check the first halt argument and the unshared label count separately. Use the previously recorded threshold and call floors.
3. Independently enumerate small guarded paths and force incorrect models to fail. Include a zero counter, equality on the first inner test, a long descent and a zero leaf. Never expand the P-61 table.
4. Draw the cost decomposition and link the mapping from pinned sources to the model. Publish the proof boundary, replay and checked totals. No S3, production code or timing experiment.

The original seven-sum question, a verified curve implementation and a matched one-target comparison remain open. This audit can rule out a specific literal representation for a finite benchmark. [pcc:unverified]
