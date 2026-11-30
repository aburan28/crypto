# P-192 stagewise tangent/large-prime expansion

This study changes the residual universe after the accepted conic run.  Its
frozen input is the ordered set of 1,536 conic-promoted quartic points.  The
new collector uses each point's tangent section, whose residual degree is two,
then performs exact coefficient-aware large-prime elimination.

The protocol and deterministic seed/input manifest are frozen before native
implementation or execution:

- `PROTOCOL.md`
- `seed-manifest.json`
- `assessment.json`
- `CAPACITY.md` (existing-evidence resource preflight; no tangent outcomes)
- `NEXT_LEADS.md` (separate degree-2-place, contact-conic, base-expansion and
  large-prime successors; none is enabled in this run)

The bounded gate is at least 512 independently replayed tangent relations and
at most two promoted P-192 columns per unit of rank gain, compared with three
for the predecessor conic stage.  Nullity and closure are measured, not
assumed.  This directory does not claim a complete DLP solve or scaling result.

Tracking PR #5806 and continuation PR #5809 auto-merged their planning
commits.  PR #5812 merged the frozen protocol and native implementation, and
PR #5816 merged the exceptional-control audit, PR #5820 merged the ledger
fallback note, PR #5823 merged the post-evidence acceptance gate, and PR #5830
merged the capacity preflight.  Fixed EKS/OIDC continuation PR #5837 merged the
official checkpoint, single zero-retry run, durable negative-result transport,
and off-worker checker replay.

The first official `scripts/checkpoint.sh gate` attempt on 30 November 2026
stopped before execution because this runtime has no AWS profile, checkpoint
upload token, or token file.  That configured-access condition is tracked by
the canonical
[checkpoint-gate problem](../../problems/quotient-target-calibration-checkpoint-gate.md).
The first exact-source workflow dispatch is retained in
[`evidence/github-oidc-blocked-20261130/receipt.json`](evidence/github-oidc-blocked-20261130/receipt.json).
Contracts passed in 8 seconds and the static build passed in 47 seconds.  The
experiment job stopped after 134 seconds at its first AWS credential step:
GitHub run [46354839927](https://github.com/isogeny-labs/crypto/actions/runs/46354839927)
could not assume the shared role.  Checkpoint, budget, pool, image, request,
EKS worker, producer, checker and replay were therefore never executed; AWS
scientific cost was zero.  No tangent candidate has been evaluated.
This infrastructure statement is recorded as `PCC-20261130-e491ec` with
unverified standing. [pcc:unverified]

GitHub's repository OIDC settings report the immutable prefix
`repo:isogeny-labs@347052081/crypto@1221029056`.  The exact main-branch subject
is therefore
`repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`, not the
pre-transfer mutable repository name.  An authorized AWS deployment operator
must first read back the role trust and redeploy `isolab-remote-launcher` with
that exact subject.  Do not widen it with a wildcard and do not redispatch the
unchanged workflow before that readback.

The scientific run remains frozen until the fixed workflow passes the official
gate.  It reserves two Kubernetes CPUs because the standard command pool
rejects a one-CPU pod, but its native resource wrapper pins every scientific
process to one allowed CPU and records wall, user, system and peak-RSS costs.
