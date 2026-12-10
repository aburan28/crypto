# Tracking the post-pencil lead batch

Replacement proposal PR: https://github.com/isogeny-labs/crypto/pull/7618

PR #7616 was automation-merged at its tracking head before the proposal commit
was represented on that head.  This replacement carries the actual proposal and
its independent-review corrections.  No merged-history rewrite is attempted.

All leads are `proposed_unrun`, novelty-unverified and `[pcc:unverified]`.  No
PCC identifier is minted by this proposal.

| Lead | Mathematical contract | Closure protocol | Execution PR | State |
|---|---|---|---|---|
| `LEAD-POST-contact-restriction-gcd` | `MATHEMATICS.md` §2 | `CLOSURE_EXPERIMENTS.md` row 1 | pending | designed, not run |
| `LEAD-POST-dual-tangent-incidence` | `MATHEMATICS.md` §3 | `CLOSURE_EXPERIMENTS.md` row 2 | pending | designed, not run |
| `LEAD-POST-osculating-conic-residual` | `MATHEMATICS.md` §4 | `CLOSURE_EXPERIMENTS.md` row 3 | pending | designed, not run |
| `LEAD-POST-third-order-contact-cubic` | `MATHEMATICS.md` §5 | `CLOSURE_EXPERIMENTS.md` row 4 | pending | designed, not run |

The withdrawn Semaev discriminant formulation is retained only as a correction
in `MATHEMATICS.md` §6; it has no execution row.

Each execution PR must freeze its implementation and raw inputs before outcomes,
publish raw records and a visual report, and update this table without changing
the frozen closure thresholds.  A proposal merge is not an execution result.
