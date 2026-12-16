# Proof map for the signed interval count

Start at [P61Bound](P61Bound.lean). The final declarations are **SignedExtension.P61.projectedBound**, **occurrenceBound**, **totalBound** and **meanBound**. The first two are universal in the ordered tuple of labels. The last two are closed propositions about the instance. The group order from the benchmark is not a hypothesis. [pcc:unverified]

## Which count is certified?

The [interval model](../p61_interval_targets_20261215/TargetFamily.lean) uses nonzero labels and all nonzero scales. Its [word rule](../p61_word_energy_20261215/Rule.lean) excludes previously encountered opposites, repeats of the first letter at the second position and an additional table-dependent block later in the word. Two words collide if their output points agree. A [residual pair](../p61_word_energy_20261215/Words.lean) admits no perfect matching into opposite letters after the second word is negated. The proof counts these ordered pairs in the restricted language. [pcc:unverified]

| Statement in [ProjectedCount](ProjectedCount.lean) | What is bounded | Upper bound |
|---|---|---:|
| projected | Distinct normalized signed events at all projected parameters, for one fixed label tuple | $114{,}688$ |
| occurrenceBound | Occurrences for that tuple after restoring scales | $229{,}376$ |
| residualTotal | Total over the full ordered grid of labels and all nonzero scales | $229{,}376h^{14}$ |
| residualMean | Total with a factor $p-1$ pulled out for averaging | $229{,}376h^7(p-1)$ |

The family assumptions are primality, ellipticity and [Inputs](../p61_interval_targets_20261215/TargetFamily.lean). They include an affine seed, $h\ge32$, $h^7\le p-1$, $p<(h+1)^7$, $B\ne0$ and absence of a rational root of the cubic. [P61Field](P61Field.lean), [P61Cubic](P61Cubic.lean) and [P61Bound](P61Bound.lean) supply all of them at the public instance. [pcc:unverified]

## How the factor identity is discharged

| Module | Declarations | Argument |
|---|---|---|
| [PointX](PointX.lean) | pointX, pointXNeg, opposite | Encode infinity separately from every finite abscissa. Negation preserves this encoding. The prescribed opposite ordinates give opposite points. |
| [PairAlgebra](PairAlgebra.lean) | secantPair, tangentPair, verticalPair | Recover the exact quadratic from the two affine slopes when the abscissae differ. Treat the diagonal by substitution, including zero ordinate. |
| [PairGeometry](PairGeometry.lean) | pointPair | Use the actual affine group law, including infinity as the old sum. There is a scalar multiplying the two factors for the signed extensions. |
| [DoubleProduct](DoubleProduct.lean) | doubleProduct | Apply [stepProduct](../p61_fixed_resultant_20261216/ProductStep.lean) and reindex the products by a Boolean and the earlier index. |
| [SignedChain](SignedChain.lean) | signedChain | Enumerate signs on a list of distinct positions. Each update preserves signs on the other positions. Repetition of labels or group outputs is allowed. |
| [SignOrbits](SignOrbits.lean) | reindex | Align the first sign by simultaneous reversal. The resulting map onto the relative sign classes is a bijection by cardinality. |
| [ShiftedLines](ShiftedLines.lean) | shiftedLines | Translate the output by the last abscissa. The point at infinity still gives one. The same coefficient pair works for every representative. |
| [RootIdentity](RootIdentity.lean) | prefixProduct, rootIdentity | Apply the chain to the twelve additional positions and the fixed first one, then commute the field map past the polynomial construction. This proves the exact [Matches predicate](../p61_fixed_resultant_20261216/MatchRoots.lean). |

The scalar need not be checked for nonvanishing at each sign extension. [stablePrefix](../p61_fixed_resultant_20261216/StablePrefix.lean) separately proves nonvanishing of the whole polynomial over every field map for the nonsingular curve. Together these facts give the exact [field identity](../p61_split_order_20261216/FieldCounts.lean). The [order comparison](../p61_split_order_20261216/IntervalOrder.lean) charges additional zero classes to the roots of a single nonzero coefficient. The [scale lemma](../p61_word_energy_20261215/Projection.lean) accounts for the second factor of two. [pcc:unverified]

## Arithmetic certificate for P-61

Use the [canonical record](https://github.com/isogeny-labs/crypto/blob/9d0a20851c505a849f9aa4d7b7fb0bd2ce7782d6/docs/curves/testbed/testbed.json) with slug **icv1-fp61-tm813574577-a3b71255**. Mathlib's [Lucas–Lehmer sufficiency theorem](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LucasLehmer.lean#L582) supplies the primality argument. For the cubic $f(X)=X^3-3X+B$, Lean checks the recurrence $q_{n+1}=Xq_n^2\bmod f$, with $q_0=1$. It gives [pcc:unverified]

$$q_{61}=2112438565903913434+1450404443466827302X+1249623726261737234X^2.$$

Let $a+bX+cX^2=q_{61}-X$. A rational root $x$ of the cubic would satisfy this quadratic by $x^p=x$. Subtracting $(cx-b)(a+bx+cx^2)$ from $c^2f(x)$ gives $kx-l$, where $k=b^2-ac-3c^2$ and $l=-(ab+Bc^2)$. Hence $l^3-3lk^2+Bk^3$ must vanish. The [certificate](P61Cubic.lean) verifies that it does not. This calculation uses no division by $k$. [pcc:unverified]

The seed is checked directly. The strict mean bound uses $229376\cdot420^7/(p-1)=229331.26796488\ldots$ and integer comparison after clearing the denominator. The rounding concerns the **upper bound**. It supplies no empirical estimate of the observed mean. [pcc:unverified]

## Replay and scope

Run the commands in [REPORT.md](REPORT.md) from this directory, preserving the sibling paths in [sources.sha256](sources.sha256). The [replay script](replay.sh) verifies local hashes and pinned packages, reproduces the [control table](controls.csv), builds the Lean modules and compares the [axiom audit](audit.log) and [kernel replay](kernel.log) with the saved outputs. The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) identifies an admission in the challenge statement. The transitive audit checks that it is absent from the proofs here. [pcc:unverified]

The [Rust checks](controls.rs) derive the two outputs from line intersections and compare their product to the direct quadratic. For a model with $n$ affine points, $t$ with ordinate zero, there are $(n+1)n$ ordered inputs. Repeating the same sign changes $(n-t)^2$ products. Controls include zero ordinates, repeated outputs, infinite sums and characteristic three. These are local polynomial comparisons. The symbolic chain and interval bound are checked in Lean. [pcc:unverified]

The mean over nonzero scales controls one source of collision mass. It does not supply the exact seven-sum query, a cost per query or a bound on the total runtime. There is no measured setup, failed-query, witness-checking, relation-collection, linear-algebra or verification time in this package. [pcc:unverified]
