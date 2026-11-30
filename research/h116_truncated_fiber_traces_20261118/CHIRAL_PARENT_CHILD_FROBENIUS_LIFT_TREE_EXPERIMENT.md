# H116 chiral parent-child Frobenius lift-tree experiment

Protocol: `H116-CHIRAL-PARENT-CHILD-FROBENIUS-LIFT-TREE-001`

Source gate: commit `2c5362828e114b5b355a38fe6db57782c5bd0acf`

Disposition: calibrated null for the frozen parent-profile bits and their
complements. [pcc:unverified]

## Question

The preceding second-lift panel retained the complete Frobenius point-cycle
census on each 16-point fiber `[4]^-1(T)` but discarded which first-lift parent
x orbit receives each cycle.  This experiment preserved that incidence under

```text
[2] : [4]^-1(T) -> [2]^-1(T)
```

and asked whether any single frozen bit of the resulting canonical two-slot
parent profile predicts canonical scalar parity.

## Frozen representation

For every irreducible child x orbit, the implementation evaluated the
duplication map in its residue field, identified the degree-one or degree-two
parent factor of `U^2-B`, computed the parent y-character in the minimal
parent field, and assigned the child point cycle to that parent x orbit.

Each of at most two canonically sorted parent profiles stores a presence bit,
a parent-degree bit, a parent-y-square bit and the five child-cycle counts in
widths `(5,4,3,2,1)`.  This gives 36 bits per marked fiber, 288 features over
eight ordered source/dual fibers and 576 bit/complement rules.  The earlier
120-feature, 240-rule flat census was rerun as a control on identical labels
and within-curve shuffles.

## Measured result

The selected candidate was feature 56:

```text
fiber                   1 (model0 dual)
bit within fiber        20
canonical parent slot   1 (second slot)
bit within profile      2 (parent_y_is_square; zero when the slot is absent)
polarity                0
coverage                1497 / 1520
matches                 781 / 1497
binary excess           65
statistic               4225 / 1497
total exact rules       0
covered exact rules     0
shuffle exceedances     3678 / 4096
family-wise p           0.897974127410
```

Per-curve candidate scores were:

```text
h116-fp107-a1-b25-r127-d3    59 / 122
h116-fp211-a1-b148-r197-d4   97 / 190
h116-fp241-a1-b57-r257-d4   131 / 254
h116-fp431-a1-b111-r397-d3  213 / 388
h116-fp587-a1-b204-r547-d3  281 / 543
```

The parent-decorated tuple distinguished 1,496/1,520 target signs, compared
with 1,408/1,520 for the flat tuple.  That increased descriptive separation
did not yield an exact bit or a calibrated association in the frozen family.

## Flat-control reproduction

The internal control reproduced the committed second-lift panel exactly:

```text
selected feature        8
fiber / bit             0 / 8
polarity                0
coverage                1497
matches                 773
binary excess           49
statistic               2401 / 1497
exact rules             0 total, 0 covered
shuffle exceedances     3870 / 4096
family-wise p           0.944837686112
```

Any mismatch in those values was a hard run failure.

## Control census

All frozen checks completed:

```text
targets                                      1520
branch reconstructions                       12160
branch discriminants                         24320
branch resultants                            42560
branch-pair traces                            5992
second-lift admitted models                  11984
polynomial / squarefree / denominator checks 11984 each
factorization checks                         11984
independent irreducible-factor checks        42252
fixed-root checks                            47936
parent-profile checks                        18054
child-to-parent incidence checks             42252
candidate nonabstaining feature values       431424
flat-control nonabstaining feature values    179760
planted scorer                               1520 / 1520
```

The child-factor histogram by degrees `1..8` was
`[12080,18448,0,11724,0,0,0,0]`.  The point-cycle histogram for lengths
`1,2,4,8,16` was `[12080,41048,24392,0,0]`, exactly matching the flat run.
An independent second execution produced a byte-identical JSON artifact with
SHA-256
`f066f40a89efbfb6195ddb5ba8f71f0a0bcb50331157a0133356c8c541c3e85c`.

## Formal audit

Three additional Lean theorems prove the parent-factor reconstruction
identity, the frozen count-width bounds for a parent profile, and recovery of
the 16-point census from the two parent-profile censuses.  The full project
build passed 3,164 jobs.  The proof gate audited 251 theorems with zero
failures and zero trusted `native_decide` declarations.  This formal layer
does not prove the finite-field implementation, a scalar decoder or a generic
runtime improvement.

## Evidence boundary and next lead

This result closes the 288 frozen individual bits and complements on this
five-curve panel.  It does not establish a generic ECDLP algorithm or a
subexponential speedup.

The retained profile still forgets point-level return phase: how Frobenius
acts inside the four-child fiber after one circuit around a parent point
cycle.  The next distinct observable is the full two-level point-tree
automorphism conjugacy signature, including this kernel-valued return
displacement (wreath/holonomy data), with the present profile as its control.
[pcc:unverified]
