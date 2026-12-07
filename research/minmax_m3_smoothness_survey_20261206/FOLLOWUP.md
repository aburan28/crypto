# Follow-up index for the cynthia-invariant smoothness probe (PR #7031)

This file indexes the next-step items named in PROPOSAL.md §8 in a way
the next session can pick up. It is text-only and does not start a new
branch of work in this session; it just sets the queue.

## Status

PR #7031 ("research(ic,novelty,m3): propose cynthia-invariant
smoothness probe (§4)") was MERGED on 2026-12-06. The proposal is
`research/minmax_m3_smoothness_survey_20261206/PROPOSAL.md`. The
session deliberately produced no executable evidence, no PCC-* claim,
and no solver-or-speedup claim.

## Items, in the order they should land

### 1. The §2 executable evaluator (highest priority)

Until an executable coordinate-input evaluator `f(E, G, x(Q), y(Q))`
exists, NO PCC-* claim is admissible (AGENTS.md §1-2). The proposal
named a Rust harness as the natural target. Concretely:

- `src/bin/cy_smooth.rs` exposing `CySmooth::evaluate_f(E, G, Q, B0)`
  with the public surface: prime-field E(F_p)[r], point triple
  (P, Q, G), bound B0, a frozen seed manifest sourced from
  `examples/cy_smooth_manifest.toml`.
- `examples/cy_smoke.rs` runs the evaluator over the full nonzero
  scalar range on `E(F_p)` for a small toy p (p_17 = 2^17 - 1 by
  default; p_19, p_23 as the held-out pair).
- The verifier does the Kelda-style coordinate-only check: every
  result `(cynthia_smooth_p, e)` is verified by `e·G == cynthia_smooth_p`
  in native Rust.
- A native unit-test module asserts the predicate at every scalar
  in {1, …, r-1} on the toy p (this is the §2 ring-check).

Until this Rust evaluator exists, the proposal's calibration claim is
unverifiable, so the [pcc:unverified] tag stays.

### 2. The frozen seed manifest

A small TOML or JSON in `research/minmax_m3_smoothness_survey_20261206/`
naming eight frozen public seeds per call site, two of them held
out as the validation pair, with one A/A-validated seed each.
Tools to use:

- `tools/experiment-seeds.md` (policy `isogeny-labs/experiment-seeds/v1`)
  for the manifest shape; seeds preserved across sessions.
- `research/factor_base_designs_20261015/NOVELTY_AUDIT.md` for the
  prior-art overlap.

### 3. A README and REPRODUCE.md

`research/minmax_m3_smoothness_survey_20261206/README.md` (this
follow-up file is a sibling) and `REPRODUCE.md` covering rebuild
commands, expected output hashes for each step, and an exact-mirror
check between host-class runs.

### 4. A comparative note against PR #6960

A separate `research/novel_smoothness_k3_vs_section_20261206/` note
showing where the cynthia-invariant differs from the prior
section-criterion (PR #6960) in shape, false-positive risk and
falsifiable boundary. Both are labelled null or pre-experimental;
the comparison disambiguates for a later reading session.

### 5. The native Rust harness builds against `cargo check`

Run `cargo check --release --bin cy_smooth` after step 1; verify
the build is clean against the current rustc pin; capture the
host class used (the lab's §10 isolation tier).

## Honest read

The proposal's predicted null is the modal outcome (PR #6960 closed
the section criterion at p >= 4093 to chance-or-lower; the cynthia
predicate operates in a comparable regime and is not more
algebraically entangled than the section). A run on the toy p_17,
p_19, p_23 at B = 2^17 sized default is expected to falsify the
hypothesis at the calibration step (§4 of PROPOSAL.md). The next
session should record that falsification as the central outcome
under §4 and not extend to a larger size.

## Out of scope

- PCC-* claim until step 1 lands.
- A speedup or solver claim, full stop.
- A larger-prime run before the calibration falsification step
  (`research/p31_frontier_revalidation_20261204` did this on the
  section-criterion variant; the cynthia-variant should not).
