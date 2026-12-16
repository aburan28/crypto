# Pre-run record: Amadori leads L1–L6, frozen protocols executed as written

Written before any run. Source of truth for every row: the protocol files in
`research/prime_field_amadori_leads_20261214/experiments/` at `origin/main`
`d6a538c35e` (unchanged here), `EXPERIMENTS.md` §0 and `SEED_MANIFEST.json`
(sha256 `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e`,
equal to the committed `SEED_MANIFEST.sha256`). No protocol is edited. Every
prediction below is quoted or paraphrased from its protocol and is
`[pcc:unverified]`.

## Instrument

One native crate, `native/` (package `amo-native`), with a path dependency on
the root `crypto` crate, so every lead calls the modules its protocol names:

| native module (path under `src/cryptanalysis/`) | used for |
|:--|:--|
| `prime_fast.rs` (`Fp64`, `FastCurve`, `rho_parallel`, `RhoConfig::tuned`) | field reduction, curve/instance validation, matched negation-folded rho |
| `aps_single_relation.rs` (`LabeledBase`, `validate_base`, `build_system`, `solve_system`, `find_relation`, `recover`, `Encoding::{Partitioned3,Split4,Expanded4}`) | standard APS `m=3`, Split4 and Expanded4 arms |
| `f4_fp.rs` (`f4`, `normalise`, `eval`) | L2 divisor/remainder system |
| `crates/hashed-ecdl-tensor` (gadget and admission definitions) | L6 comparison encoding and D.1 admission |

Base points come from the frozen SplitMix64 streams of `SEED_MANIFEST.json`
(the native `sample_base` draws with `StdRng`, so it is not used for inputs);
each constructed base is checked by native `validate_base` where the lead
uses the native arms.

## Instrument limits found before running (not protocol changes)

1. `aps_single_relation::MAX_FIELD = 65_521`: the native APS / Split4 /
   Expanded4 solver refuses `p > 65_521`. Rungs `T20` (`p = 550813`) and
   `P24a` (`p = 16777199`) are above it. Leads that name the native solver on
   those rungs (L1 standard-APS comparator, L4 Split4/Expanded4) can run it
   only at the toy cells and `T16`.
2. `aps_single_relation::sample_base` caps a base at 32 points; the frozen L1
   standard size at `T16` is `s_std = 75`. Bases built from the frozen streams
   and checked with `validate_base` are not subject to that cap.
3. `SEED_MANIFEST.json` lists `anchored-base` and `standard-aps-base` streams
   only for `T16,T20,P24a`, while the L1 toy stage names them for
   `T101,T211,T1009`. The manifest's child-stream derivation is generic in
   `fixture_id`, so the toy streams are derived with the same frozen formula
   and recorded as derived streams; this is flagged, not hidden.
4. The matched rho of L1/L4 has no frozen walk seed in the manifest. The
   native default of `RhoConfig::tuned(r)` (`seed = 1`, one thread, negation
   map) is used and recorded.
5. No L1 `m=4` stage-2 protocol exists (the protocol says it is frozen
   separately after stage 1); it is not run.

## Per-lead record

### L1 — anchored-target APS (`EXP-AMO-L1-PROTOCOL.md`)

- **Prediction.** Anchored `m=3` complete charged cost scales at least
  `Ω(p^{1/2})` and is `>= 1.0x` matched negation-folded rho on all three
  ladder rungs `T16,T20,P24a`; it loses to standard APS `m=3` at the same
  `p`. No sub-`p^{1/2}` slope.
- **Instrument.** Anchored `m=3` solver (for each `X1 ∈ V1` solve the
  quadratic `S_3(X1,X2,x(Q)) = 0`, keep roots in `V2`, verify signs by affine
  addition) with native `Fp64` arithmetic; standard APS `m=3` =
  `build_system` + `solve_system` with `Encoding::Partitioned3`; exhaustive
  affine `V1×V2` oracle; matched rho = `rho_parallel` with
  `RhoConfig::tuned(r)`.
- **Frozen inputs.** Toys `T101,T211,T1009`, seeds 0,1,2, `d1=d2=ceil(sqrt(r)/2)`
  = 6, 8, 16; standard sizes 9, 12, 21 from stream `standard-aps-base`.
  Ladder `T16,T20,P24a`, seeds 0,1,2, target from stream `target-selection`
  (`d = 1 + be_u64(digest[0..8]) mod (r-1)`), base attempts 0..63 from
  `anchored-base` / `standard-aps-base`, cap 64.
- **Success / stop.** Toy parity: complete anchored and standard root sets
  equal the affine oracle (all sign pairs, `B+1=0` retained); five controls
  pass. Ladder: record complete charged work, informative relations,
  attempts, caps, recovery, `C_anchored/C_rho`, `C_anchored/C_aps3` and the
  slope of `C_anchored` in `p`. Negative for optimization if the charged ratio
  is `>= 1.0x` rho on all rungs and it loses to standard APS `m=3`; positive
  gate only if `< 1.0x` rho on three fresh sizes; timeout/cap/unmeasured
  component = inconclusive.

### L2 — Riemann–Roch divisor APS (`EXP-AMO-L2-PROTOCOL.md`)

- **Prediction.** On all nine toy cells the complete L2 coordinate and
  informative-recovery sets equal the affine oracle and the cross-part
  Split4/Expanded4 sets, with zero omitted/extra roots and all boundary cases
  classified. Complete charged cost `<= 1.05x` the better of Split4/Expanded4
  at every cell and `< 0.90x` at at least one cell; `>= 1.10x` on three
  consecutive cells is a clean negative.
- **Instrument.** Divisor/remainder system in `(α,s,t)` built with
  `f4_fp::Poly`, solved by `f4_fp::f4`; arms `find_relation(System(Split4))`
  and `find_relation(System(Expanded4))`; exhaustive affine oracle over the
  `C(16,4) = 1820` subsets and eight sign patterns.
- **Frozen inputs.** `T101,T211,T1009` × seeds 0,1,2; 16 labeled points from
  stream `base-selection`; four ordered parts of four.
- **Success / stop.** Parity expectation above; kill on any root mismatch,
  omitted root or silent chart omission; timeout/cap = incomplete, not
  negative.

### L3 — additive-closure base with alias quotient (`EXP-AMO-L3-PROTOCOL.md`)

- **Prediction.** Raw zero-sum counts rise with closure depth, but after the
  exact alias quotient and `B != 0`, `R_cell = median(Y_closure)/median(Y_null)
  <= 1.05x` at all three cells with no larger slope in `s`; expected outcome
  alias-only / no excess. A ratio below `0.95` with construction overhead is
  also negative/obstructed.
- **Instrument.** Exact closure `A ∪ (A+A) ∪ (A+A+A)`, alias row space over
  `Z_r` by elimination with a second independent rank route, exhaustive signed
  triple census with an independent affine oracle, 30 size-matched null bases
  per replicate.
- **Frozen inputs.** `a = 3, 4, 6` on `T101, T211, T1009`; seeds 0,1,2 from
  `closure-seed`; null bases from `null-base-size-<s>`, indices 0..29.
  `W_work = field_adds + field_muls + field_invs + group_adds + hash_probes +
  rank_elimination_ops`, frozen here before the run (the earlier run
  `run_20261214/L3` changed its ledger after a first pass; this run does not).
- **Success / stop.** Both planted controls pass and upper 95% bound of
  `R_cell <= 1.05` at all three cells = negative/obstructed; lower 95% bound
  `> 1.0` at three consecutive sizes plus a fresh cell = positive; failed
  control or capped census = invalid/inconclusive.

### L4 — split-`S_3` pair-root hash join (`EXP-AMO-L4-PROTOCOL.md`)

- **Prediction.** Toy: complete root and informative-recovery sets equal
  Split4 and the affine oracle on all toy cells/seeds. Ladder: complete cold
  cost slope in `p` on `T16,T20,P24a` is `>= 0.50` within its uncertainty and
  cost is not below matched rho on any rung (`ratio >= 1.0x`), both profiles.
- **Instrument.** Pair-root join over `F_p`/`F_{p²}` using the frozen `S_3`
  formula (checked against the native `S_3` before the first run), native
  Split4/Expanded4 arms on the toys, matched rho as in L1.
- **Frozen inputs.** Toys: 16 points, four parts of four, as in L2. Ladder:
  `s = ceil((3r)^{1/4})` rounded up to a multiple of 4 (balanced; unequal
  `4:2:1:1`), base attempts 0..63, cap 64, target from `target-selection`.
- **Success / stop.** Any root mismatch or missing `F_{p²}`/sign case is an
  implementation defect; a charged ratio `< 1.0x` without replay is not
  accepted; slope `< 0.50` needs replay before belief.

### L5 — affine-interval coverage audit (`EXP-AMO-L5-PROTOCOL.md`)

- **Prediction.** The extracted coverage relation holds in its stated finite
  toy regime, but at 12–20-bit groups the interval/base size and construction
  work needed for full coverage exceed the bound compatible with the paper's
  contraction parameter; Saroha's corrected range keeps the first admissible
  size beyond deployed curves; no charged coverage advantage below 32 bits.
- **Instrument.** Source-extraction gate first: read the workspace audit
  (`docs/notes/eprint-2026-3020-audit/`) and verify its copy hash; freeze
  `experiments/EXP-AMO-L5-PARAMS.json` before running. Then a Rust port of the
  Stage-I deterministic block construction and exact integer sumset coverage.
- **Frozen inputs.** `C12,C16,C20`; null stream `coverage-null`, indices 0..29.
- **Success / stop.** Source gap (full 2026/3145 text or exact Stage-I
  definition unobtainable) = stop before implementing, not a negative.
  Negative/obstructed if controls pass, coverage is complete and construction
  cost exceeds the declared budget on all rungs, or a constant-size base
  fails to cover.

### L6 — explicit-index Boolean tensor network (`EXP-AMO-L6-PROTOCOL.md`)

- **Prediction.** Explicit index/mux selection already has `Ω(m s log s)`
  vertices/edges with `s = ceil(p^{1/m})`; total explicit graph edges exceed
  the matched hashed-base encoding; no D.1 admission below astronomical `b`
  for `m >= 3`; tiny forced parity is exact but direct contraction costs more
  than direct join/enumeration.
- **Instrument.** Rust graph builder reusing the `crates/hashed-ecdl-tensor`
  gadget and admission definitions (pinned to this commit); truth-table
  parity on `T101,T211` for `m=3,s=4` and `m=4,s=3`; size/admission panel on
  `T16,P24a,P32a` for `m ∈ {3,4}`.
- **Frozen inputs.** Fixtures as in the protocol table; no randomness.
- **Success / stop.** Expected negative: no D.1 admission or edge count above
  the hashed encoding; stop after the desk graph-size/admission result.
  Truth-table mismatch or a hidden free lookup invalidates the encoding.
