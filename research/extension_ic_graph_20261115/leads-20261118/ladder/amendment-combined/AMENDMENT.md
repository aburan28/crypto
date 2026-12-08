# ladder amendment (combined recipe): the exponent ladder on C1+C2+C3

Frozen 2026-12-08, before any combined-recipe ladder measurement exists
(conductor T-65, cube-root goal 3). It extends `../PROTOCOL.md` (frozen
2026-12-03) and `../amendment-1/AMENDMENT.md` (rho priced at each size's
width; the `<phase>~norm` sensitivity exponent) to the combined recipe.
Every number here is `[pcc:unverified]`. This is a measurement, not an
improvement: it changes no algorithm and no output.

## 1. Question

PROTOCOL.md §1: the cube-root target is "an algorithm in which no phase
grows more steeply than `l^(1/3)`." The frozen ladder measured the phase
exponents of the pipeline **through quadtab**: relations 0.258, linear
algebra 0.367 (0.323 width-normalized), descent flat (PROTOCOL.md and
`lineage-map/README.md`). The combined recipe — C1 (Stickelberger screen)
+ C2 (W8 AddChain scalar Wiedemann) + C3 (SharedBFast), the governing
verdict of PR #7333 — has had its *constants* measured on the 128 frozen
p1009 targets (R_relations 0.918377 REDUCES, R_linear_algebra 0.436414
MATERIAL-REDUCTION), never its *exponents*.

**The core question: did C2 (W8) bring the LA phase's exponent under
1/3?** C2 is the only cut that can change an exponent: C1 and C3 are
constant-factor cuts on the relations phase, whose exponent (0.258) is
already under 1/3. LA is the exponent-binding phase in the primary
(bitop) reading (0.367 > 1/3 = 0.333); C2 reduced the LA constant by
0.436x but measured no exponent.

Both readings of amendment 1 are reported, as the frozen protocol
requires:

- **bitop exponent (primary)**: the counted bitops vs l. LA's was 0.367
  (> 1/3). Did W8 bring it under 1/3?
- **`~norm` exponent (sensitivity)**: the width-normalized reading
  (amendment 1 §2), which removes the bitop/v1 width term (~+0.04 to
  +0.05). LA's was 0.323 (< 1/3) — in this reading LA was never binding,
  and the 0.367 primary reading's excess is the width artifact. The round
  reports whether W8 changes this.

The cube-root status is stated in both readings: is there a phase whose
primary (bitop) exponent exceeds 1/3, and what does the sensitivity
reading say? The distance to matched rho (amendment 1's per-size pricing)
is reported as the lower bound it is (§5a gaps open; no ranking).

## 2. Instrument

The combined recipe's tree and the frozen ladder instrument:

- Tree: the frozen chainB tree + `lineage-map/build/patch_w8.py` +
  `lineage-map/build/patch_sharedbfast.py` (the combined tree of
  `lineage-map/build/build_combined.sh`; C1/STICK is already in chainB).
- Ladder driver: `../build/patch_ladder.py`'s two exact substitutions
  (the `p != 1009` guard -> `p > 2039`; `b_count = Some(1018081)` ->
  `None`) applied to the combined tree's w8 bin copy
  (`l1c1_cost_w8.rs`, which patch_w8.py produces from the frozen
  `l1c1_cost.rs` + the one-line `w8` summary extension). Both substitution
  anchors are outside patch_w8.py's edited region, so they survive; the
  patched copy is repointed as the package `[[bin]]`.
- Flags: `STICK=1 W8=1 SHAREDBFAST=1` (the combined recipe) on every arm.
- Build: `--offline --locked --release --bins`, the lane-pinned toolchain
  (rustc 1.98.0), the FROZEN build (no `--features counted`) — matching
  `lineage-map/build/build_combined.sh` and `ladder/build/build.sh`, and
  the build the combined verdict (PR #7333) and C2 (PR #7242/#7261) were
  measured on. The counted linear stage (`--features counted`, the
  complete-accounting variant M15) is a separate build the l1c1 lane also
  produces; the exponent ladder uses the frozen build for consistency
  with the verdicts. The counted phase metrics come from the jv_bitops
  hooks (enabled by the prepare driver), independent of that feature.

## 3. Design

The frozen ladder's design (PROTOCOL.md §3): fresh public targets at the
four rank-ready sizes — p = 383, 661, 1009, 1511 (b = 9, 10, 10, 11;
p = 127/223 are not rank-ready per PROTOCOL.md §1) — one target per size,
the prepare driver, the counted phases (relations, linear algebra,
descent). The seeds and nonce follow PROTOCOL.md §4 (the ladder nonce;
the dev-only beacon convention for any exploratory run). The controls of
PROTOCOL.md §5 apply unchanged (any failure means STOP; no analysis).

The fit is the frozen `analyze.py` and amendment 1's `analyze_a1.py` (both
reported, as amendment 1 §2 requires): the exponent in l of each counted
phase, the `<phase>~norm` sensitivity exponent, and the distance to the
per-size rho price.

## 4. Prediction made before the data

From the quadtab ladder and the combined recipe's constant ratios:

- relations: ~0.258 (unchanged — C1/C3 are constant-factor cuts; the
  exponent is the same asymptotic structure).
- linear algebra: the open question. If W8's scalar certification scales
  with the same exponent as the lanczos checkpoint it replaces, the LA
  bitop exponent stays ~0.367 (still binding in the primary reading); if
  W8's O(N^2) Berlekamp-Massey on the sparse rows scales more gently, it
  falls. The `~norm` reading (0.323) is reported alongside.
- descent: flat (unchanged — no cut touches the descent phase; the
  descent round (PR #7383) measured the F4 replay's reduction as already
  optimized).

The verdict comes from the fit, not from these predictions.

## 5. Standing

`[pcc:unverified]` throughout; no pcc claim is registered. No rho/BSGS
solver arm (rho stays the matched reference for the distance-to-rho
comparison). No j=0/j=1728 automorphism shortcuts (the family j-filter,
recorded in lineage-map). The goal-3 line continues: the combined verdict
stands (E2E 0.912887 vs the pre-cut baseline); this round measures the
distance to the cube-root target in the exponent.