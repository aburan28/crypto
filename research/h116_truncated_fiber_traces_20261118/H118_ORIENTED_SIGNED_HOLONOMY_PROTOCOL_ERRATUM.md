# H118 oriented signed-holonomy protocol erratum

Erratum ID: `H118-ORIENTED-SIGNED-HOLONOMY-PROTOCOL-ERRATUM-001`

Status: frozen before producer/verifier implementation, source gate or any
scored entry point. No oriented candidate bit or scalar score has been read.
[pcc:unverified]

## Defect

The original protocol carried H117's coefficient-major selector unchanged and
also required the oriented bit to complement on every `Q,-Q` pair. H117's
retained evidence shows that its selector can choose the unique rational half.
For such a selection the relative holonomy is `O`; the original totalization
assigns zero to both members and cannot satisfy complementarity.

This is a protocol-level logical inconsistency detectable without evaluating
H118 data or labels. It would turn any rational selection into an automatic
invalid run rather than test the proposed sign mechanism. [pcc:unverified]

## Repair

Select the coefficient-major least point from the explicit non-rational part
`X_Q minus {R}`. Keep `R` as the unchanged rational-section control. The four
frozen anti-fixed subgroup orders are odd and greater than one, so every
non-rational selection has nonzero anti-fixed displacement. A zero pure-`u`
y coefficient would be nonzero rational two-torsion, impossible in an odd-order
anti-fixed subgroup.

No field, curve, target, tuple order, candidate character, control, seed,
calibration, acceptance rule or claim boundary changes. [pcc:unverified]

## Qualification consequence

The protocol and this erratum must both be hashed by the source gate. The
producer and verifier must require zero rational primary selections and still
rebuild the complete fiber, including `R`. Any later formula repair after
scoring remains forbidden.
