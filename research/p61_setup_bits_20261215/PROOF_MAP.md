# Proof map for the setup sampler

The [preceding proof](../p61_setup_cost_20261215/Preparation.lean) supplies the retained list, including separate occurrences of a repeated record. It leaves its acceptance probabilities as rational numbers. This study derives those probabilities and random input costs from a binary tree with fresh equiprobable children. The [report](REPORT.md) describes the rules and the [source list](sources.sha256) identifies the files used. [pcc:unverified]

The shared knowledge base executable was unavailable. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean review. Relevant existing tools include Mathlib's finite function equivalence, finite cardinality by fibers, sums over indexed lists and convergence of geometric powers. The rational retry proof reuses [Retry.Law.exceed](../p61_interval_tails_20261215/Tails.lean). [pcc:unverified]

| Module | Statement | Evidence |
|---|---|---|
| [BitRange](BitRange.lean) | oneWord, accepted_card, widthBounds | A word is a function from bit positions to Bool. Its value in base two gives a bijection. The accepted set has one word per in-range index. |
| [BinaryCoin](BinaryCoin.lean) | exactCut, total, exactBits, limits | Recurse on a terminal and a continuing branch. The acceptance error and the unresolved mass vanish uniformly, including at both endpoints. |
| [RetryBits](RetryBits.lean) | gap, tailBound, mean | A finite block budget has a geometric remainder. A rational inequality bounds it by the reciprocal of a linear function. |
| [Lottery](Lottery.lean) | innerGap, lottery | Truncating all comparisons at the same depth gives an aggregate error bound. The full comparison limits give block rewards for the outer retry recurrence. |
| [Sampling](Sampling.lean) | total, budget, sharp, sample | Index the original list with repetitions. Combine the prepared law and the family mass bound. Specialize only the field size to obtain the numerical ceiling. |
| [BitChecks](BitChecks.lean) | unequalResults, biased, endpoints | Kernel checks on three positions and depth six. |
| [Rust](controls.rs) | check, solve | Solve per-bit first-step systems, substitute into every equation and compare with the expected counts and retained probabilities. |

## Scope of the result

A fresh block restarts the entire procedure. The event that a block fails may depend on how many bits it consumed. Only future draws must be independent of that history. Limits first resolve the individual coin and then the number of fresh blocks. This uses conditional expectation at block boundaries. The proof constructs no infinite bit stream and gives no cutoff for every run. [pcc:unverified]

The chosen comparison continues on one child even at probability zero or one. The width includes a spare bit for powers of two. These are explicit design choices. The result is an upper bound for this procedure, with no optimality claim. The Rust checks order word bits from the root of a binary heap, while the Lean equivalence puts the low bit at index zero. Reversal permutes the equiprobable words. The comparison concerns distributions. [pcc:unverified]

The [family data](../p61_word_energy_20261215/Assemble.lean) include nonzero labels, a nonzero constant coefficient, characteristic different from two, no rational cubic root and size conditions. The two supplied Hasse estimates enter the mass bound. The prepared law carries the supplied online rates unchanged. The calculation prices neither field operations nor the simulation of a counter. No wall-clock or end-to-end claim follows. [pcc:unverified]

Run [replay.sh](replay.sh) after preparing the pinned public Mathlib packages. It checks the two manifests, Rust CSV, compilation, the [audit](audit.log) and the [kernel replay](kernel.log). The option `--build` stops after compilation. The [render script](render.sh) uses Pandoc, pdfLaTeX with txfonts, Inkscape and ImageMagick. [pcc:unverified]
