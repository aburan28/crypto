# Proof map for the counting machine

[PR #8409](https://github.com/isogeny-labs/crypto/pull/8409) · [Plan](PLAN.md) · [pcc:unverified]

## Instance review before the first Lean edit

| Field | Use |
|---|---|
| Structure above | Lean 4.35.0 Std. Lists of Booleans, natural numbers with order and multiplication, optional states and functions on them. The [library inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) pins CryptoLean at 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. No imported crypto or Mathlib code. |
| Theorems used as stated | List.length_replicate for the fetched register, Nat.add_le_add and Nat.mul_le_mul_left for independent costs, Nat.pow_le_pow_right for fixed-width codes and the rate envelope. Use induction on indexed path evidence for the compiler-specific equalities. |
| Objects | A length-indexed unary increment sequence with arbitrary other costs, a descending sequence of literal assignments ending at equality and the count of flat instruction positions for a probe tree of given depth. A deterministic run with a final state whose successor is absent. No field or subgroup hypotheses enter the compiler arithmetic. |
| Assembly probe | Type-check the register length, additive account, rate and width implications and the terminal-state law over variables. Instantiate at P-61 and the zero counter, before building the paths. |
| Missing components in order | Relate the published push and loop costs to the unary list. Sum the assignments starting from a reset, telescope the descending path, then substitute finite inputs. Prove first halt and the branch layout by independent inductions. These projections are specific to the published definitions. |
| Scope | The report maps the external compiler to the projected events by hand. A Lean connection to the entire upstream simulator, memory invariant and Mathlib machine remains open. The conditional mean uses earlier population assumptions. |

## Inheritance

| Operation | Inherited rule |
|---|---|
| Retrieve and push | List.length_replicate and List.length_cons |
| Move one element | List.rec, Nat.add_assoc and normalization of natural number polynomials in Std |
| Combine costs, compare thresholds | Nat.add_le_add, Nat.le_trans, Nat.mul_le_mul_left and induction on Nat.le |
| Encode a label or bound the rate factor | Nat.pow_succ and Nat.pow_le_pow_right |
| Step after an absent state | Option.bind_none or reduction by definition |
| Apply the finite estimates | Decidable natural number comparisons checked in the kernel |

The upstream [program](https://github.com/kaarelkaarelson/fast-ecdlp/tree/d1deb5abe008e981206ed58cbd83012b6afc3740) is the object under review. Its existence statement alone supplies no lower bound. [pcc:unverified]

## Checked statements and their limitations

Every name below is in namespace Unary in the [one standalone module](Unary.lean). The [printed axiom list](axioms.log) covers the 23 named theorems. The [module audit](audit.log) also inspects generated declarations. The foundations reported are propext, Classical.choice and Quot.sound, with no trusted native decisions. [pcc:unverified]

| Report step | Lean coverage and what must be supplied |
|---|---|
| Transfer the register | [moveCost, one](Unary.lean#L7-L20) use one read per symbol, one push per nonempty read and a final empty read. The written proof identifies distinct stacks and the unary input left by get. |
| Literal assignment | [increments, block](Unary.lean#L23-L45) allow arbitrary natural costs before and after the selected operations. An increment sequence has consecutive old values. The reset and surrounding costs appear as extra charges. |
| Descending path | [tick, increasing, path, call](Unary.lean#L49-L87) account for equality and the separate outer guard. The premise Call records that this path executes. The report proves that premise for the upstream definitions using the sequence and branch postconditions. |
| Sharpness of the projection | [exactIncrements, exactBlock, ordered, exactPath, exactCall](Unary.lean#L129-L164) construct witnesses for every allowed length when omitted costs are zero. This checks non-vacuity of the projection alone. |
| Transition count | [firstHalt](Unary.lean#L90-L103) rules out any earlier terminal state on a deterministic optional run with a later present state. Apply it to the exact iterate in run_all and the Mathlib step function in the written proof. |
| Flat code | [tree, bits](Unary.lean#L107-L127) require the syntactic costs of a leaf and two equal-depth children. [labelWidth](Unary.lean#L189-L190) assumes the largest such subtree can be addressed. Identifying the layout and the number of labels uses the external definitions. |
| P-61 specialization | [constants, p61, projectedMinimum, rate](Unary.lean#L166-L200) use the fixed threshold and length bounds. The last theorem assumes the rate bounds the run on a short frame. The height on the last guard increment follows from one at j equal to T minus one. |
| Weighted mean | [prices](Unary.lean#L202-L214) checks the exact rational comparisons and integer products. The 71-call row identity, prior expectation bounds and monotonicity of expectation are used outside Lean. |
| Small checks | [controls](Unary.lean#L216-L235) proves two valid charges and excludes three undercounts. The Rust control enumerates all admissible paths through threshold 32 separately. |

**Dependency boundary.** Lean 4.35.0 at eb6cafb7290e8bd5f2937522d8d804f58f02bafc supplies Std. The [program files](https://github.com/kaarelkaarelson/fast-ecdlp/tree/d1deb5abe008e981206ed58cbd83012b6afc3740) and [Mathlib](https://github.com/leanprover-community/mathlib4/tree/56a005855ea17e0b0958f73ec801ae140b0a1679) are inputs to the written proof only. No theorem is imported from the upstream question file. The report follows the separate construction that proves its type. [pcc:unverified]

**Reproduction.** Run [replay.sh](replay.sh) with the optional flag `--fresh` for a fresh kernel replay. The script checks every [ledger value](ledger.csv) against Lean, matches the inherited rational values, rejects a false charge and compares the Rust traces at two optimization levels. From the repository root run `bash tools/lean/proof-gate.sh research/p61_tm2_cost_20261215/Unary.lean` for the standalone audit. Use [render.sh](render.sh) with Inkscape, ImageMagick, Pandoc and pdfLaTeX to regenerate the diagram and PDF. [pcc:unverified]

The earlier source-cost pipeline, interval population diagram and projective controls represent different units. They remain unchanged. No experiment, curve inventory or benchmark graph changes. [pcc:unverified]
