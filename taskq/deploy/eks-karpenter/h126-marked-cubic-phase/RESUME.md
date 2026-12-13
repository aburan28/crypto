# Resume: H126 normalized marked-fiber cubic phase

## Goal

Run the frozen coordinate-only derivation screen on every nonidentity point of
the H125 first curve, including trace-orientation, normalization, scaling,
negation and mutation controls. This is not a timing or ECDLP speed claim.

## Lead / hypothesis

Symmetric cubic-twist traces are even under target negation. The cubic class of
the moving Miller function at fixed public multiples of `G`, divided by its
leading unit at `Q`, is coordinate-scale invariant and may retain chirality.

## Spec

`research/h126_chiral_cubic_twist_20261213/DERIVATION_PROTOCOL.md` freezes all
150 targets, eight markers, scale controls, admission rule and stop condition.
`SEEDS.json` records that the experiment is deterministic.

## State

The source, protocol, verifier, mutator and EKS request must be committed and
published before dispatch. The workflow build is source qualification only;
the full panel first runs inside the zero-retry Spot command.

## Next steps

1. Build three static Rust binaries from the exact source revision.
2. Verify GitHub publication, checkpoint, budgets and `cpu-spot` headroom.
3. Publish one digest-pinned image and submit one zero-retry command Job.
4. Download hashes and rerun the independent verifier off-worker.
5. Commit the complete outcome or failure receipts in the result PR.

## Runs in flight

None in this template. Retain the GitHub run ID, CodeBuild request, Job and Pod
UIDs immediately after dispatch; reconcile those exact identities on timeout.

## Stop and success conditions

At most one attempt, two requested vCPUs, 4 GiB RAM, a 900-second Job deadline,
zero retries and USD 0.25 including build, queue, storage and transfer. Stop
before spending if live budget or pool headroom is unknown. Fresh-panel work is
admitted only if all normalized scale checks pass, at least two vectors occur,
and at least one negation pair differs at a marker regular for both points.

## Open questions

If admitted, does the unchanged observable survive a separately selected fresh
multi-curve panel before labels, and what exact negation law explains it?
