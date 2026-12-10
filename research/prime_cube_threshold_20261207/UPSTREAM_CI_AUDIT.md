# Upstream exact-commit proof-check evidence

On 2026-12-09, the upstream `main` reference still pointed to the locally
pinned commit `d1deb5abe008e981206ed58cbd83012b6afc3740`. GitHub reports
[run 41396680438](https://github.com/kaarelkaarelson/fast-ecdlp/actions/runs/41396680438)
for that exact commit as successful. Its `verify` job, ID `125119476792`,
reports success for the Mathlib-cache, build, axiom and comparator steps.

The job log was available through the GitHub connector when checked. It
reports the axioms of `ECDLP.subexponentialRate` as `propext`,
`Classical.choice`, and `Quot.sound`; it then reports that Nanoda accepted
the exported solution at 06:36:02 UTC on 2026-11-02, followed by comparator
acceptance. A [selected log excerpt](upstream_ci_41396680438_excerpt.log)
preserves these lines; it is not a complete job log. The pinned workflow forces Nanoda on and checks the comparator's
acceptance marker. Its `lean/comparator.json` targets the version-1
`Challenge` and `Solution` modules and that single theorem.

This is external CI evidence for the fixed-m **decomposition statement**,
with an independent kernel implementation, in addition to the local Lean
reproduction. It is not our own completed second-kernel replay. The workflow
downloads the Mathlib cache and runs from `lean/`; it does not run the later
`v2/lean` project or certify the paper-only coverage, index-calculus
reduction, singular-case cost, or a finite crossover. GitHub's artifact list
was empty when checked, though the job log itself was retrievable. A prior
run cited in `VERIFICATION.md` used an earlier commit; the run above is the
one observed on the exact pinned revision.

The [pinned workflow](upstream_fast_ecdlp/.github/workflows/lean.yml) specifies Nanoda source revision `68d5ca9db226849b41a6fff59d796ff19d0a8840`, and the [job-log excerpt](upstream_ci_nanoda_provenance_excerpt.log) reports that configured pin and a restored tool cache. The log line is not an executable digest or independent attestation of the binary's source. GitHub's [commit comparison](https://github.com/robsimmons/nanoda_lib/compare/68d5ca9db226849b41a6fff59d796ff19d0a8840...d0a02cc5defadd683f62f9d078f41688314fa31f) places that revision before a later [checker-fix merge](https://github.com/ammkrn/nanoda_lib/pull/75). Ancestry establishes that the later merge commit is absent from the pinned source history; it does not rule out an equivalent earlier change, bind the executed binary's bytes, or show that this honest proof export is affected. The Lean-kernel acceptance and local source/axiom check are separate evidence. This caveat concerns the upstream CI pin; the local version-2 counting comparator used a separately identified bundled binary whose exact source revision remains unverified.
