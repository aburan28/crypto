# Binary μ4 paired benchmark protocol

Compare checked μ4 two-point decomposition with the existing native binary
subtraction oracle on the same single public target for each of K0 and K1 over
GF(2^11). These are toy curves; results do not characterize NIST-sized curves. Both use the same factor base, walk, trial limit and seeds; include
Pollard rho as a reference and a second native-subtraction arm as an A/A control.
The immutable ecbench request is `taskq/deploy/eks-karpenter/mu4-benchmark.json`.

Run five measured rounds after one warmup, with alternate arm order. Require
matching recovered public points, complete replay, native L2 isolation and A/A
admission. Retain all records, including failures. Compare elapsed times for the
whole pipeline and the relation phase only as diagnostics; report setup, affine
conversions and point validation. μ4 group-operation counts omit field work and
cannot support a complete cost or rho speedup claim.

Use EKS Spot c8a.2xlarge, four CPUs, 8 GiB of memory and a 1,800-second original deadline. Set a
total ceiling of USD 2 including builds, provisioning, failures and idle time;
zero automatic retries. Stop if the remaining balance or capacity is unknown.
The run is a bounded fresh L2 experiment; an interrupted timing epoch is invalid.
Commit the spec, protocol and source together before dispatch, retain the
publication check, and bind the workflow to their exact 40-character source SHA.
The GitHub route uses `gh workflow run isolab-experiment.yml --repo
isogeny-labs/crypto --ref main -f source_revision=<committed-sha> -f
spec_path=taskq/deploy/eks-karpenter/mu4-benchmark.json -f
instance_type=c8a.2xlarge -f seconds=1800` after the budget and pool checks.
