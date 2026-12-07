# Proof map: symmetric-pair slot count

Status before the first Lean edit: design fixed, source not yet written.
Standing: `[pcc:unverified]`.

## Lean instance gate

1. **Structure above.** Lean core's natural-number commutative semiring and
   linear order. Operations used are natural recursion, addition,
   multiplication, and order.
2. **Theorems used as stated.** Core natural-number associativity,
   commutativity, distributivity, cancellation, and monotonicity laws from
   the public `Init` aggregate; no Mathlib theorem or tactic module is imported.
3. **Object as an instance.** `unorderedPairSlots` is the semantic natural
   sequence `U(0)=0`, `U(n+1)=U(n)+n+1`. The readable basis proof establishes
   that appending index `n` contributes exactly the `n+1` unordered pairs
   `(0,n),...,(n,n)`.
4. **Assembly probe.** Prove `2U(n)=n(n+1)` by induction on the definitional
   recurrence, then use inherited natural-number cancellation/order laws plus
   explicit semiring rewrites to derive the doubling identity and two
   quadratic bounds. The same statement is satisfiable at `n=1` and has the
   expected values at `n=1,2,4`.
5. **Missing components only.** None below the study floor. The invariant-
   tensor basis theorem is intentionally not encoded by this arithmetic
   module; its readable proof remains a separate obligation in `PROOF.md`.
6. **Inheritance table.** See below.

| Operation or law | Inherited from |
|---|---|
| append-one enumeration count | the `Nat` recursor in `unorderedPairSlots` |
| natural addition and multiplication | the existing `Nat` semiring instance |
| natural order and nonnegativity | the existing `Nat` order instance |
| append-one recurrence | definitional reduction of `unorderedPairSlots` |
| triangular-sum closed form | induction on the append-one recurrence |
| polynomial rearrangement | explicit `Nat.mul_add`, `Nat.add_mul`, associativity, commutativity, and congruence rewrites |
| equality cancellation | `Nat.mul_left_cancel` |
| order transport | `Nat.mul_le_mul_left`, `Nat.add_le_add_left`, and `Nat.le_succ` |

No composite definition is unfolded, no heartbeat limit is raised, and there
is no crypto-lean dependency or upstream candidate.

## Statement and dependency table

| Declaration | Kind | Depends on | Exact role |
|---|---|---|---|
| `unorderedPairSlots` | study definition by recursion | Lean core `Nat` recursion | exact append-one count |
| `unorderedPairSlots_succ` | endpoint | definitional reduction | exact semantic recurrence |
| `unorderedPairSlots_mul_two` | endpoint | recurrence, natural-number induction | closed form without natural-number division |
| `unorderedPairSlots_double` | endpoint | closed form | `U(2n)+n=4U(n)` for every `n` |
| `unorderedPairSlots_quadratic_lower` | endpoint | closed form | `n^2 <= 2U(n)` |
| `unorderedPairSlots_quadratic_upper` | endpoint | closed form, `1<=n` | `2U(n) <= 2n^2` |

Dependency order is the table order. Each endpoint is expected to be a short
application of the definitional recurrence followed by cancellation, order
transport, and explicit semiring rewrites. No tactic module is imported.

## Proof chain

```text
2 U(n)
  = 2 * (0 + 1 + ... + n)                    recursive definition
U(n+1) = U(n) + n + 1                         definitional reduction
2 U(n) = n(n+1)                               induction on that recurrence

2 U(2n) = 2n(2n+1)                            same theorem at 2n
2 U(n)  = n(n+1)                              same theorem at n
therefore U(2n)+n = 4U(n)                     natural polynomial arithmetic

n^2 <= n(n+1) <= 2n^2 for n>=1               natural order arithmetic
therefore n^2 <= 2U(n) <= 2n^2.               substitution
```

## Statement fidelity

| Check | Record |
|---|---|
| quantifiers | every theorem is universal in `n : Nat`; only the upper bound assumes `1 <= n` |
| number type | counts are natural numbers; the doubling theorem avoids truncated subtraction and division |
| exceptional cases | the closed form and doubling identity include `n=0`; the upper quadratic bound states its `n>=1` premise |
| satisfiable | `n=1` satisfies the only premise |
| nontriviality | the recurrence specializes to `U(2)+1=4U(1)`, not a proposition closed by `trivial` |
| circularity | no theorem assumes a count formula or bound equivalent to its conclusion |
| small controls | `n=1,2,4` must reduce to `1,3,10` in kernel-checked examples |

## Fidelity to the report claim

| Claim as written | Lean declaration | Weaker or different in Lean | Required receipt |
|---|---|---|---|
| the unordered-pair slot formula has exact recurrence, doubling identity, and quadratic growth | `PPlusS5InvariantNorm.unorderedPairSlots_succ`, `.unorderedPairSlots_mul_two`, `.unorderedPairSlots_double`, `.unorderedPairSlots_quadratic_lower`, `.unorderedPairSlots_quadratic_upper` | Lean proves the arithmetic count once `U` is the triangular sum; it does **not** prove that the displayed tensors form a basis of the swap-invariant algebra | `tools/lean/proof-gate.sh --out evidence-local/lean-gate lean` plus `#print axioms` |

The report must not cite the Lean module as a formal proof of the invariant-
algebra basis statement. That bridge is the readable basis proof and remains
`[pcc:unverified]`.
