# Resume: H116 affine Frobenius torsor census

## Goal

Execute the frozen exhaustive `AGL(2,Z/4)` conjugacy census once and determine
whether quotient-decorated cycle signatures merge distinct affine conjugacy
classes.  This is a finite structural screen, not an ECDLP speed claim.

## Lead / hypothesis

The full sixteen-point `[4]` torsor may retain affine return-phase information
lost by the quotient-decorated cycle census.  The source-linked derivation and
decision rule are in `CHIRAL_FROBENIUS_RETURN_PHASE_PROTOCOL.md` at frozen
source revision `84a34d439f752977d376a0f5bade906f7254b552`.

## Spec

The protocol, launch manifest, Rust producer and source-gate hashes are under
`research/h116_truncated_fiber_traces_20261118/`.  The only permitted source
bytes have SHA-256 values enforced by `h116-affine-torsor/build-bundle`.
Control: `AGL(2,2)` has 24 elements, five classes and five cycle types.

## State

The source and protocol were merged by PR #5807 before the modulus-four entry
point ran.  The modulus-two self-test passed.  The Lean endpoint proving cycle
type complete for finite permutations and its surjective-action bridge are on
the result branch.  No modulus-four result exists when this checkpoint starts.

## Next steps

1. Verify exact source publication with `check-experiment-git`.
2. Build the pinned static binary with `h116-affine-torsor/build-bundle`.
3. Read live budget and pool receipts; stop if either is unknown or exhausted.
4. Publish one digest-pinned layer, launch one zero-retry Spot command, collect
   S3 hashes, and replay the JSON off-cluster.
5. Commit the complete result or failure receipts and update the study PR.

## Runs in flight

None when this template was committed.  The workflow appends its run ID,
attempt, exact tested source and request identity before checkpointing.

## Stop and success conditions

At most one attempt, one CPU, 1 GiB RAM, 300 seconds, and USD 0.10 including
build, queue, storage and transfer.  Stop before spending if live daily,
monthly or lane headroom is unknown or below that ceiling.  Successor survives
iff `collided_signatures > 0`; otherwise preserve the null and freeze modulus 8.

## Open questions

If a collision survives, can its smallest canonical class pair be realized by
Frobenius on the unchanged H116 finite-field panel, and can any resulting bit
observable be decoded without scalar labels during feature construction?
