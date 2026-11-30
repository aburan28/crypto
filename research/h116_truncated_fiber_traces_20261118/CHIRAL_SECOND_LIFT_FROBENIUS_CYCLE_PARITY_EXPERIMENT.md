# H116 chiral second-lift Frobenius-cycle parity experiment

Protocol: `H116-CHIRAL-SECOND-LIFT-FROBENIUS-CYCLE-PARITY-001`

Source/launch gate commit: `4a08659bbe`

Disposition: **the lossless second-lift point-cycle census remains strongly
sign-sensitive, but its selected single-bit rule has no calibrated association
with scalar parity and no rule is exact**. [pcc:unverified]

All 12,160 inherited cubic reconstructions, 24,320 inherited discriminant
controls, 42,560 inherited resultant controls and 5,992 branch-pair trace
controls pass.  All 11,984 admitted source/dual `[4]`-division fibers pass the
degree-eight polynomial, squarefree, denominator, factor-reconstruction and
16-point census controls.  The factorizer returns 42,252 independently tested
irreducible factors, and 47,936 Frobenius fixed-root gcd checks agree with the
factor degrees.

The irreducible x-factor degree histogram for degrees one through eight is
`(12,080, 18,448, 0, 11,724, 0, 0, 0, 0)`.  The point-cycle histogram for
lengths `(1,2,4,8,16)` is `(12,080, 41,048, 24,392, 0, 0)`, whose weighted
sum is exactly `11,984*16`.  Thus this cohort realizes no length-eight or
length-sixteen point cycles, while the lossless 120-bit tuple still
distinguishes 1,408/1,520 targets from their negations.  The planted scorer is
1,520/1,520.  An independent deterministic replay is byte-identical.

The selected rule is feature 8 with polarity zero: the most significant
frozen bit of the length-two cycle count for model 0's source fiber.  Under
the proved count bound this is equivalent to `c2=8`.  It covers 1,497 targets
and matches 773, for binary excess 49 and statistic `2,401/1,497`.  No total
or covered rule is exact.  In 3,870/4,096 deterministic within-curve
shuffles, the reselected family maximum is at least as large, giving plus-one
`p=0.944837686112`.

| subgroup order | correct / covered |
| ---: | ---: |
| 127 | 62 / 122 |
| 197 | 93 / 190 |
| 257 | 130 / 254 |
| 397 | 206 / 388 |
| 547 | 282 / 543 |

Lean proves exact denominator clearing for the second-lift equation, the
sufficiency of the `(5,4,3,2,1)` count widths, and injective recovery of the
complete power-of-two cycle census from fixed-point counts.  The 248-theorem
audit has zero failures and zero trusted `native_decide` declarations.  This
formalizes the algebra and encoding, not the finite-field factorization
implementation or a scalar decoder.

This closes only the frozen 120 single-bit/complement rules.  The next lead
retains the depth-two parent-child incidence discarded by the flat cycle
census: the decorated Frobenius action on `[4]^{-1}(T) -> [2]^{-1}(T)`, i.e.
the marked wreath-product/lift-tree conjugacy signature, under the same
held-out and family-wise controls. [pcc:unverified]
