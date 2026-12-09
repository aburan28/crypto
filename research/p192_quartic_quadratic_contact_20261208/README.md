# P-192 quadratic-contact conic relations

This draft study changes the residual universe after the completed fixed-base
line and five-anchor conic schedules. It builds conic pencils with first-order
contact at a Frobenius-stable degree-two place and compares them with conic
pencils through two degree-two places without contact.

The current checkpoint contains complete producer paths for both 4,096-member
arms and a separate GMP/pair-field/OpenSSL checker. It reconstructs the full
candidate census, conic intersections, residual factors, transported rows,
ranks, nullities, 2-cores, retained exceptional maps, and the four public
`B F=[6]` companions. The producer's Khuri--Makdisi outcomes are bound into the
checker rather than recomputed by a second KM implementation.

`ACCEPTANCE.md` binds the retained 512-relation nonlinear-conic run, its
independent transfer replay and complete costs to this next-stage source
checkpoint. It also states the exact result boundary: the quadratic-contact
schedule itself has not run.

Run the non-scientific qualification from the repository root:

```bash
bash research/p192_quartic_quadratic_contact_20261208/build-controls.sh \
  /tmp/p192-quadratic-contact-controls
```

This command does not read target evidence, dispatch compute, generate a
scientific relation, or authorize a relation-yield claim.

The scientific wrapper is source-closed but requires an admitted, separately
replayable census with more than one degree-two place and GNU `time` resource
accounting:

```bash
bash research/p192_quartic_quadratic_contact_20261208/run.sh \
  /path/to/accepted-result.json /path/to/census-result.json /new/output/path
```

Do not invoke that wrapper as a scientific run until the repository admission,
checkpoint, budget, and OIDC gates pass.
