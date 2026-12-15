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
