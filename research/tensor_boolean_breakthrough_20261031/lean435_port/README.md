# Lean 4.35 port of the uniform decomposition engine

This directory contains a source-level compatibility patch for the two
uniform-engine theorems audited in [PR #5792](https://github.com/isogeny-labs/crypto/pull/5792).
It advances the pinned Anthropic `formal-math` project from Lean 4.33.1 to Lean
4.35.0 without changing either exported theorem statement.

## Frozen inputs

| Item | Frozen value |
| --- | --- |
| Upstream repository | `https://github.com/anthropics/formal-math` |
| Base commit | `16a5ce41304fcdaea4e0be7c132e1c361dc26da5` |
| Project | `eth/` |
| Original Lean | `leanprover/lean4:v4.33.1` |
| Ported Lean | `leanprover/lean4:v4.35.0` |
| Ported mathlib | `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2` |
| Patch | `formal-math-16a5ce-to-lean435.patch` |
| Patch SHA-256 | `a38c01d859efea9b766332b2840d6a1c8de2103a48726f3ab582bc1e32579182` |

The zero-context patch changes 54 files: 267 insertions and 172 deletions. Use
`git apply --unidiff-zero` as the verifier does. The source files that declare
`ExplicitCost.groupingExplicit` and
`ExplicitCost.recursionSolves` are unchanged. The changes are in their build
and proof dependency closure.

## What changed

The port is compatibility work, not a new mathematical assumption:

- update Lean and mathlib pins;
- adapt `MvPowerSeries.pderiv` and `MvPolynomial.coeff` calls to the current
  APIs;
- replace renamed ordered-product lemmas with their current forms;
- make equality, integer-order and nested sum-case polynomial-time
  certificates explicit where Lean 4.35 no longer elaborates the old
  `fun_prop` proof term;
- add narrowly scoped heartbeat limits to the two proofs that exceed the new
  default;
- remove tactics made redundant or rejected by the newer elaborator.

The largest local repair is in `PiecesCounted.Trimmed`: three Boolean helper
predicates expose the same integer comparisons and list equality as the old
nested `if` expressions, with explicit `PolyT` certificates. Downstream
correctness proofs unfold their exact Boolean equations. The resulting
`afterFirst` function is propositionally the same branch computation.

## Verification

Run:

```text
./verify.sh
```

The verifier clones the exact base, checks the patch without fuzz, applies it,
builds both exported targets together, and prints their axioms. The direct
development run completed:

```text
lake --fail-fast build ExplicitCost.GroupingLemma CountedRecursion.Main
Build completed successfully (4534 jobs).
```

The kernel dependency print was:

```text
'ExplicitCost.groupingExplicit' depends on axioms: [propext, Classical.choice, Quot.sound]
'ExplicitCost.recursionSolves' depends on axioms: [propext, Classical.choice, Quot.sound]
```

See `BUILD_RECEIPT.txt` for the complete status, including the retained initial
ENOSPC attempt and the succeeding independent 4,534-job replay.

## Sources checked

- The pinned upstream Lean tree and manifests at the base commit above.
- `research/tensor_boolean_breakthrough_20261031/UNIFORM_ENGINE_SOURCE_AUDIT.md`,
  which records theorem locations, introduction history and the original
  Lean 4.33.1 source build.
- Lean/mathlib source at the exact revisions in the table.

The repository-mandated research-KB wrapper was unavailable in this runtime:
`scripts/research-kb: No such file or directory`. This receipt records that
gap rather than treating a failed search as evidence.

## Scope boundary

This establishes a current-toolchain source proof for the abstract grouping
and counted-recursion engine. It does not construct the prime-field ECDLP
network adapter or discharge its semantic, size, node-cost, coverage, recovery
or total expected-time obligations.
