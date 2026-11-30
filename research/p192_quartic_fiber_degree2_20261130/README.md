# P-192 complete-fiber degree-two census

This directory freezes the next changed-universe lead after the fixed-base
line family closed. It inventories nonrational degree-two closed places in the
complete quartic fibers over the original 225 P-192 columns, independently
checks `Tr(B(Z))=[2]Q`, and records full costs.

`fiber_census_producer.cpp` constructs and factors the fibers.
`fiber_census_checker.cpp` independently checks them with separate polynomial,
pair-field and OpenSSL arithmetic. `run.sh` builds, controls, executes, checks
and deterministically replays a new output directory. The digest-pinned EKS
bundle, worker and off-worker replay live in
`taskq/deploy/eks-karpenter/p192-fiber-degree2-census`; the workflow is
dispatch-only for scientific work.

The checked-in state is an implemented, unrun scientific protocol. It does not
contain a census result, a quartic relation or a transported relation. A mixed
nonlinear relation schedule is intentionally deferred until the census result
exists.
