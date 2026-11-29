# H116 chiral marked-halving Frobenius-orbit parity experiment

Protocol: `H116-CHIRAL-MARKED-HALVING-FROBENIUS-ORBIT-PARITY-002`

Corrected source/launch gate commit: `0e78e2fa77`

Disposition: **the complete marked source/dual halving-fiber Frobenius-cycle
tuple is strongly sign-sensitive, but its selected single/pair-xor rule has
no calibrated association with scalar parity and no rule is exact**.
[pcc:unverified]

The first `-001` execution remained inside extension-field controls and was
stopped before rule construction or label scoring.  The scored `-002` gate
caches one deterministic degree-four-field quadratic nonresidue per curve;
the observable, rule family, controls and statistic are unchanged.

All 12,160 inherited cubic reconstructions, 24,320 inherited discriminant
controls, 42,560 inherited resultant controls and 5,992 branch-pair trace
controls pass.  The native and independent character classifications agree
on all 11,984 admitted marked source/dual halving fibers.  The native path
checks 47,936 Frobenius images of explicit degree-four points.  Its cycle-type
histogram in the frozen order `(1^4, 1^2 2, 2^2, 4)` is
`(1,578, 2,942, 4,492, 2,972)`.  The 24-predicate tuple distinguishes
1,458/1,520 targets from their negations, and the planted scorer is
1,520/1,520.  An independent deterministic replay is byte-identical.

The selected rule is the xor of predicate 3 and predicate 19 with polarity
zero.  Predicate 3 is `has_fixed_point` for model 0's dual fiber; predicate
19 is `all_rational` for model 3's source fiber.  It covers 1,479 targets and
matches 777, for binary excess 75 and statistic `5,625/1,479`.  No total or
covered rule is exact.  In 4,030/4,096 deterministic within-curve shuffles,
the reselected family maximum is at least as large, giving plus-one
`p=0.983890651696`.

| subgroup order | correct / covered |
| ---: | ---: |
| 127 | 59 / 120 |
| 197 | 89 / 186 |
| 257 | 135 / 252 |
| 397 | 212 / 379 |
| 547 | 282 / 542 |

Lean proves the exact product identity for the two marked-halving branch
radicands and that the three frozen orbit predicates injectively encode the
four cycle types.  The 245-theorem audit has zero failures and zero trusted
`native_decide` declarations.  This formalizes the algebra and encoding used
by the native controls, not the finite-field census or a scalar decoder.

This closes only the frozen 600-rule family over the first halving layer.
The next lead retains the second level of the 2-adic lift tree,
`[4]^{-1}(T)`, and measures its 16-point Frobenius permutation/wreath-product
cycle spectrum under the same held-out and family-wise controls.
[pcc:unverified]
