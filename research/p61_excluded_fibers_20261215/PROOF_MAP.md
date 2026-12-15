# Degree accounting before geometric specialization

15 December 2026 · [PR #8402](https://github.com/isogeny-labs/crypto/pull/8402) · [Plan](PLAN.md) · [pcc:unverified]

## Instance review

| Field | Application |
|---|---|
| Structure above | A type of maps with two binary operations and a natural degree function obeying the parallelogram identity. Finite lists, natural order and arithmetic are in Std. The operations are parameters, so no new group structure is assumed. |
| Theorems used | Apply the parallelogram identity as a hypothesis. Use `List.mem_append`, `List.map_cons`, `List.sum_cons` and natural cancellation. The earlier rational degree-free cost theorem and the external counting theorem do not sum a signed degree. No matching lemma found in the reviewed v2 source or prior library inventory. |
| Instance | The maps on a disjoint union of normalized components have a common aggregate degree for every orientation of a list of weighted leaves. The geometric proof of this symmetry, the degree of each leaf and the specialization counts are external inputs. |
| Assembly probe | Check the cancellation step on arbitrary natural degrees, the split of a list into two signs and a numeric control at 32 units of degree with 6, 2 and 0 omitted units. Check the final accounting statement with P-61 integer inputs separately. |
| Missing components | Deduce total degree from sign invariance and the parallelogram law. Add local lower bounds and prove the doubled aggregate inequality with the required constant correction. Check the numerical instance and an invalid full subtraction. |
| Inheritance | The table below assigns one consumer to each operation. |

| Operation | Inherited law | Consumer |
|---|---|---|
| Enumerate two signs | List append, `List.mem_append`, singleton membership | Signed degree induction |
| Double a common degree | `Nat.mul_add`, natural cancellation and the parallelogram premise | Equality of the degree and the sum of leaf degrees |
| Add excluded orders | Natural order, addition and multiplication by two | Local and summed accounting |
| Aggregate over tuples | List map, sum, the cons law and distributivity | Global bound and arithmetic checks |

## Proof chain

For a starting map and list of leaves, the set of possible final maps is the concatenation of the two lists starting at the plus and minus images of the first leaf. If all final degrees equal $D$, both tails have that same degree. By induction each contributes the sum of its leaf degrees plus the degree at its start. Add the equations, apply the parallelogram law to the two starts and cancel two. At the identity, only the leaf degrees remain. This statement is a candidate for reuse over any degree function with this property. [pcc:unverified]

For a tuple write $U$ for the sign count, $C$ for constant orientations, $B$ for balanced signs at zero and $E$ for signed label ties among the balanced signs. If $I,Z,T$ bound orders at infinity, zero and the additional vanishing at zero, the lower requirements are $U\le2I+C$, $B\le Z+C$, $E\le T+C$. Add to twice the moving degree inequality. Sum over tuples before subtracting any natural numbers. The result bounds the number of surviving moving zeros. Keep the map interpretation outside the arithmetic theorem. [pcc:unverified]

Use the pinned Lean 4.35.0 standard library, without Mathlib or CryptoLean dependencies. The numeric control tests the implication without assuming anything about concrete curve arithmetic. The numerical certificate and the geometric proof must be checked separately. [pcc:unverified]

### Product of the half lists

Use a row sum and an outer sum of nonnegative integer charges on the original lists. The input for each pair is $2D_{ij}=s_i s_j(g_i+g_j)$, using the weighted degree theorem with the common sheet count and the combined square sum of both halves. For fixed $i$, distribute addition and use the sum-cons rule to get $s_i g_i F+s_i G$. Sum the rows by the same law to obtain $2FG$. The sign count sum is $F^2$. This uses `Nat.mul_add`, `Nat.add_mul` and `List.sum_cons` and is separate from identifying the sign counts on the actual normalization. The aggregate proof can pass those quantities through the local inequalities directly. [pcc:unverified]

## Fidelity and receipts

[Source](Fibers.lean) · [Printed dependencies](axioms.log) · [Transitive audit](audit.log) · [Replay](replay.sh) · [Pinned inputs](sources.sha256) · [pcc:unverified]

| Reported claim and theorem | Kind, hypotheses and exact strength |
|---|---|
| Signed sums, `SignedDegree.degree_sum` | General law with a natural degree, arbitrary plus and minus, a parallelogram identity and equal degrees on every final sign path. The starting degree is included. |
| Weighted degree, `SignedDegree.weighted` | Uses the preceding law at a degree-zero start with the doubled weighted leaf identity supplied. It does not construct multiplication maps on curves. |
| Excluded orders, `FiberBound.exterior` | Arithmetic implication from lower bounds on moving orders and the divisor budget. No local-field or normalization assertion is introduced as an axiom. |
| Linear sum, `sumPairs`, `productBound` | General natural inequalities summed over a list or two lists. |
| Product identities, `sheets`, `totalDegree` | Exact formulas for a finite square grid of sign counts and weighted degree contributions. |
| Conditional degree bound, `aggregate` | Per pair the map family must witness the signed hypotheses and the sum of squares. The proof invokes the weighted theorem and the excluded orders, then sums on the full grid. Identifying the totals with the combinatorial counts is a paper step. |
| Four-label check, `mixed` | Tests arithmetic for the repeated fixture, with its geometric facts checked separately by low-degree polynomial identities and the report. |
| P-61 instance, `ceiling`, `p61` | Given the aggregate inequality at the five stated counts, conclude the numerical bound. The replay specializes this signature to the CSV. The 16 finite ledgers and the moment estimates are external to Lean. |

The only new composites are the list of final orientations and a double list sum. The induction opens the former once to apply membership in the two appended lists. The product identities open the latter to distribute sums. The core list laws by themselves contain no assumption relating degrees on plus and minus branches. The sign argument and the grid bound are candidates for reuse. No resource overrides, additional axioms or native proof shortcuts. The pinned compiler is Lean 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. Eleven explicit dependency queries and fourteen transitive checks include three generated equations. [pcc:unverified]
