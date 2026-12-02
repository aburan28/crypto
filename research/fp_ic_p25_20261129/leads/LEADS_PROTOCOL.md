# Open leads of fp_ic_p25: frozen protocol (2026-11-29, written before any lead run)

Development checks on the shared 4 vCPU / 15 GiB container; every number `[pcc:unverified]`; seeds follow `../PROTOCOLS_TONIGHT.md` (stream seed = first 64 bits of SHA-256("fp_ic_p25:" + X + ":" + k + ":" + cell)).

## (a) F4 solving degree at N = 16 (amendment of X2)
- Same binary as X2 (`target/release/examples/pkm_tower_pilot`, SHA-256 prefix `3fd954f332c18670`, built 07:19Z from the X2 base), same flags and seeds as the X2 N = 16 cells (`../x2_f4_degree/raw/*-m4-t4-main.meta.json`), so the cells are directly comparable to X2's N = 8 and 12 rows.
- Amended limits (the reason X2 was inconclusive): address-space cap 14.5 GiB (from 12), wall cap and pilot budget 3 h (from 1.5 h); Kummer first, then isogeny, never concurrently; the isogeny cell starts only when no compiler process is running on the host.
- Metrics and decision wording as X2: "isogeny D at N = 16 is below / equal to / above Kummer's by k" and "D(N) over N = 8, 12, 16 is flat / rising" per tower; INCONCLUSIVE if either cell is killed again, and the row then states the memory reached.

## (b) FLINT arm of the root-finder inner step (amendment of X6)
- Install FLINT from the system package registry (apt `libflint-dev` or the `python-flint` wheel); if neither installs, the lead stays blocked and says so.
- Arms: the X6 baseline harness unchanged (`../x6_rootfinder`), and the FLINT arm computing the roots of the same polynomials (same seeds); positive control equality of root sets with the planted roots; negative control the same irreducible-quadratic products; A/A FLINT twice.
- Metric: wall per all-roots call (FLINT exposes no multiplication counter); decision wording "FLINT/baseline wall ratio = x at d = 256" per prime, constant only.

## (c) Prime31 graph crate pinned closure
- Question: did the source ranges that `research/prime31_four_summand_20261122/native/f4-source/build.rs` extracts from `src/cryptanalysis/glv_invariant_base.rs` and `src/cryptanalysis/prime_fast.rs` change, or only text outside them?
- Method: reconstruct the pinned versions from history (the commits before #5274 and before the `prime_fast.rs` change), extract the selected ranges with the build script's own selectors from both versions, and diff. If the selected ranges are byte-identical, propose the pin update with that diff as evidence and build the crate on a scratch copy; if they differ, report the semantic change and leave the pins alone.
- No pin moves in this lead without the diff in the PR; the original seed-panel results stay untouched.

## (d) Idea round on the missing decomposition engine
- Target: an algorithm that, for a factor base V of size B = r^(1/5) on an ordinary prime-field curve, returns the decompositions of a residual faster than generic k-SUM by a factor r^(1/5) (m = 4: polylog sumset membership with refusals; m = 5: time B; m = 6: time B^2), with every cost charged (LEDGER.md, LEDGER_REVIEW.md, X1).
- Process: three independent proposers on distinct angles, each proposal attacked by two refuters (counting and algorithmic lenses, refute by default); a proposal survives only with no refutation; a survivor gets a desk computation or a toy-size measurement before any statement.
- Decision wording: "no surviving proposal" or "proposal P survives both refuters; its toy check gives …"; no exponent claim from a proposal.
