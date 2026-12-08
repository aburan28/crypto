# f4_fp memory-traffic fixes: implementation, identity, paired timing (2026-11-30)

**Status:** development measurement on the shared 4-vCPU container, one thread, `[pcc:unverified]`.
This is not a benchmark row. Motivation: [`../f4_vs_msolve/README.md`](../f4_vs_msolve/README.md).
On the Semaev systems `f4_fp` runs the same F4 trace as msolve, with about the same instruction count
but 3× the L1 data misses. The owner approved the ranked fixes, plus a fix for the per-term `Poly`
allocation.

## What changed (`src/cryptanalysis/f4_fp.rs`; reproducible with [`apply_patch.py`](apply_patch.py))

| fix | change | opt-out |
|:--|:--|:--|
| 1+2 accumulator pool | `reduce_pairs_fl` takes each reducer's dense accumulator from a per-thread pool of all-zero buffers instead of `vec![0u64; n_free]` (a `calloc` plus a full `memset` per reducer). When the B′ row is stored, only the touched range `[bstart[k]..]` is cleared. Every write into reducer k's accumulator lies at or right of `bstart[k]`: direct entries are right of k's lead, a dependency j has `bstart[j] ≥ bstart[k]`, and any SIMD lane further left adds zero. A debug assertion checks this. | `F4_FP_ACC_POOL=0` |
| 3 interning hint | `Packed::symbolic`'s monomial table starts at the previous step's column count instead of 256, so it no longer grows and rehashes several times per step. Ids follow insertion order, so the matrix is unchanged. | `F4_FP_MONO_HINT=0` |
| 4 lazy packed basis polynomials | In a plain packed run (no accounting, resource limits, checkpoints or trace record/replay), a new basis element is kept as a one-term stub (its leading term) in `basis`. Its packed terms go straight into `Packed`, skipping the unpack-then-repack round trip, and its coefficients into a side map. Only the leading term is read during the run; matrix rows take coefficients from the map. Alive elements are expanded at every exit: `report` and the final interreduction. Elements that die are never expanded, which removes the one heap `Vec<u32>` per term. | `F4_FP_LAZY_POLY=0` |

The crate-wide `Poly` type is unchanged.

## Correctness

- **Bug found and fixed.** The first identity run caught a bug in fix 4: the normal exit moved `basis`
  into the final interreduction without going through `report`. Unexpanded stubs reached the output,
  and every system with solutions came out wrong (for example m = 3, b = 13, i = 2 returned
  "inconsistent" instead of 6 solutions). Turning off only fix 4 reproduced the baseline, which
  isolated it. The exit path now expands alive stubs too (`apply_patch.py`, "fix 4, part 2").
- **Identity after the fix** ([`identity.py`](identity.py), [`identity_final.json`](identity_final.json)). The
  baseline binaries were built from the unmodified source at the base commit (hashes in `bin/`, not
  committed).
  - **28 / 28** Semaev systems give identical verdicts and solution sets. They cover m = 3 FULL and
    CHAIN, m = 4 TREE, FULL and CHAIN, and planted m = 4 instances with 6–12 solutions.
  - **13 / 13** `f4_fp_bench` cases (standard and large) give identical basis fingerprints, solve
    fingerprints, field-operation counts, step counts and matrix shapes.
- **Unit tests.** `cargo test --release --lib f4_fp`; the result is recorded under "Tests" below.

## Timing (paired; [`ab.py`](ab.py), [`ab_out.json`](ab_out.json))

Order per instance is base, cand, cand, base. A/A is the spread between the two base runs.

| system | k | instances | cand / base (median) | cand quicker | per-instance ratios | max A/A |
|:--|--:|--:|--:|--:|:--|--:|
| m = 3 FULL, b = 13 | 20 | 4 | **0.82** | 4/4 | 0.77, 0.83, 0.81, 0.84 | 0.04 |
| m = 3 FULL, b = 14 | 25 | 4 | **0.80** | 4/4 | 0.80, 0.76, 0.86, 0.80 | 0.05 |
| m = 3 FULL, b = 15 | 32 | 4 | **0.88** | 4/4 | 0.88, 0.87, 0.91, 0.88 | 0.01 |
| m = 4 FULL, b = 12 | 8 | 2 | 0.95 | 2/2 | 0.94, 0.97 | 0.07 |
| m = 4 TREE, b = 12 | 8 | 2 | 0.86 | 2/2 | 0.92, 0.80 | 0.08 |
| m = 4 FULL, b = 13 | 10 | 2 | **0.87** | 2/2 | 0.86, 0.87 | 0.02 |
| m = 4 TREE, b = 13 | 10 | 2 | 0.96 | 2/2 | 0.97, 0.95 | 0.06 |

The candidate is quicker on **20 / 20** paired instances: 9–24 % on the m = 3 systems, 3–20 % on m = 4.

**Per-fix contribution** ([`ablate.py`](ablate.py)): the same candidate binary with one fix switched
off; m = 3 FULL, b = 14–15, 2 instances each; median time relative to all fixes off.

| configuration | time / all-off |
|:--|--:|
| all on | 0.79 |
| without fix 4 (lazy polys) | 0.89 |
| without fixes 1+2 (pool) | 0.83 |
| without fix 3 (hint) | 0.79 |

Fix 4 gives about 11 % and the accumulator pool about 4 %. The interning hint has no measurable effect
here: the table's growth was not a material cost once the other fixes landed. It is kept because it is
neutral and output-identical; `F4_FP_MONO_HINT=0` removes it.

## What it does not do

The like-for-like gap to msolve was 1.8–2.9× ([`../f4_vs_msolve/`](../f4_vs_msolve/README.md)).
These fixes recover 12–20 % on those systems, so most of the gap remains. The rest of the profile is
monomial-interning probes (about 25 %), the sparse pair reduction (about 17 %) and per-step allocation
of B′ rows. The next candidates are B′ rows stored from `bstart` (a layout change touching about 30
read sites) and an msolve-style divisor-mask hash for interning.

## Tests

See the PR for the `cargo test --release --lib f4_fp` result. The first attempt was OOM-killed while
compiling, alongside other jobs; it was re-run on its own with `CARGO_BUILD_JOBS=2`.

## Reproduce

```
git checkout <base commit in bin/base_commit.txt>   # build bin/base_* from the unmodified source
cargo build --release --example f4_profile_semaev --example f4_fp_bench --example split_semaev_f4
python3 research/unconditional_ic_fp_20261129/f4_memfix/apply_patch.py   # the fixes (already in this commit)
# rebuild as bin/cand_*, then:
python3 identity.py && python3 ab.py && python3 ablate.py
```
