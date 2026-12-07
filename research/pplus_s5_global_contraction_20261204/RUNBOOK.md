# Replay runbook

From the repository root at source commit
`fbf790cd20713302ed07e15ce5ed4e992c7b6ccd`:

```bash
cd research/pplus_s5_global_contraction_20261204/native
cargo build --release --bins
target/release/global-orbit-candidate > /tmp/pplus-s5-global-orbit-candidate.txt
target/release/global-orbit-verify /tmp/pplus-s5-global-orbit-candidate.txt
sha256sum /tmp/pplus-s5-global-orbit-candidate.txt
```

Expected candidate digest:

```text
7cc4b389a6b08457dd858f0b9d77bb4683c24d63979e1e7cd9e91effd4e8256a
```

The verifier must report 14 matching cases, all coefficient/rank/digest/minor
flags equal to one, `corruption_rejected=1`, and
`GLOBAL_LINEAR_ORBIT_BASE4_STOP`.

Run the scoped theorem gate with:

```bash
cd ../lean
lake build
```

For an external corruption canary, copy the transcript, replace the first
nonzero `coefficient_product` with zero, and rerun the verifier.  The frozen
run exited nonzero (134) at the coefficient equality assertion.

