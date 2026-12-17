# Amadori leads L1–L6: frozen protocols executed, prediction against outcome

Date 2026-12-14/15. Branch `opencode/amadori-six-leads-run-20261214`, PR
isogeny-labs/crypto#8328. Protocols: `research/prime_field_amadori_leads_20261214/experiments/`
at `origin/main` `d6a538c35e`, unchanged (hashes in `INPUT_SHA256`). Pre-run record: `PRERUN.md`. Instrument: the native
crate `native/` (path dependency on the root `crypto` crate and on
`crates/hashed-ecdl-tensor`). Every number below is toy-scale and
`[pcc:unverified]`. Raw records and hashes: `L1/ … L6/`, `SHA256SUMS`.

An earlier run of L1–L4 in standalone std-only crates exists in
`research/prime_field_amadori_leads_20261214/experiments/run_20261214/`
(PR #8319). Its own record says the native Split4/Expanded4 arms and the
native F4 were not called and that the L1 ladder, L5 and L6 were not run.
This run uses the native instruments each protocol names and covers all six
leads.

## Result table

| Lead | Prediction in the protocol | What was run | Outcome | Verdict | Evidence |
|:--|:--|:--|:--|:--|:--|
| **L1** anchored-target APS | Anchored `m=3` cost is `>= 1.0x` matched negation-folded rho on all three ladder rungs and loses to standard APS `m=3`; no sub-`p^{1/2}` slope. | Toy parity on `T101,T211,T1009` × seeds 0–2 (anchored solver, exhaustive affine oracle, native `Partitioned3` solver); five controls; ladder `T16,T20,P24a` × seeds 0–2 with 64-attempt cap, native `rho_parallel` (`RhoConfig::tuned`), cost slope. | Toy: anchored sets equal the oracle in 9/9 cells (informative and `B+1=0` sets equal); native standard APS sets equal the oracle in 9/9; all 5 controls pass on all 3 toys. Ladder: 9/9 recoveries (1–6 attempts, no cap hit). Charged cost / rho (group operations): `T16` 20.8, 21.0, 17.0; `T20` 170, 33.4, 42.5; `P24a` 53.7, 28.4, 41.0 — every rung `>= 1.0x`. Anchored / standard APS `m=3`: 1.68–1.71 at `T16` (native solver), 2.48–14.9 at `T20`, 2.93–8.78 at `P24a` (labelled substitute, see limits). Slope of ln cost in ln `p` over the three rungs: 0.53 ± 0.37, 0.46 ± 0.08, 0.58 ± 0.01. | **Confirms** the prediction at the scope run. | `L1/summary.json`, `L1/toy-*.json`, `L1/ladder-*.json`, `L1/controls-*.json`, `logs/run-l1.log` |
| **L2** Riemann–Roch `L(4O)` divisor APS | Complete L2 root and informative sets equal the affine oracle and the cross-part Split4/Expanded4 sets on all 9 cells; cost `<= 1.05x` the better native arm everywhere and `< 0.90x` at one cell. | Divisor/remainder system in `(g,s,t)` (`g = 1/alpha`), built as polynomials and solved with native `f4_fp::solve`; exhaustive `C(16,4)` oracle; native Split4 and Expanded4 arms. | Native arms and oracle agree (Split4 and Expanded4 sets equal the oracle's zero-sum subsets in 9/9 cells). The L2 solver did **not** reach parity: `f4_fp` returned 0–30 `(g,s,t)` roots per cell against 11–159 oracle zero-sum tuples. An independent check shows every oracle tuple is a parabola whose quartic norm vanishes at its four roots, yet the remainder equations evaluated at that `(g,s,t)` are not zero — an unresolved defect in this instrument's remainder system (a unit test of the same code passes on a constructed instance). No cost ratio is reported: the 17x figure recorded in the files compares a solver that did not solve the problem. | **Not established** (instrument defect; the protocol's kill rule "any root mismatch stops the lead" applies to this implementation, not to the formulation). | `L2/summary.json`, `L2/T*-rep*.json`, `logs/run-l2.log`, unit test `symbolic_remainder_matches_numeric_division` |
| **L3** additive-closure base with alias quotient | `R_cell = median(Y_closure)/median(Y_null) <= 1.05` at all three cells; alias-only expected. | Full census: closure `A ∪ (A+A) ∪ (A+A+A)` (`a = 3,4,6`), alias row space over `Z_r` by two independent elimination routes, exhaustive signed-triple census with an independent affine oracle, 30 size-matched null bases per replicate (90 per cell). | Controls pass on all 3 fixtures (planted alias, planted non-alias, `B=0`, sign dedup, label permutation, oracle agreement on every decision). `R_cell`: `T101` 0.907 (bound 0 to 0.913), `T211` 0.315 (bound 0 to 1.53), `T1009` 0.883 (bound 0.588 to 0.995). Upper bound `<= 1.05` holds at 2 of 3 cells; `T211` is inconclusive. Positive gate not met anywhere. Replay: a second run reproduces every record byte for byte (`SHA256SUMS` note). | **Weakens** the lead (expected alias-only; obstructed at two cells, inconclusive at the third). Not the protocol's "negative at all three cells". | `L3/summary.json`, `L3/T*-rep*-closure.json`, `L3/T*-rep*-null.json`, `logs/run-l3.log` |
| **L4** split-`S_3` pair-root hash join | Toy sets equal Split4 and the oracle; ladder slope `>= 0.50` within uncertainty and cost `>= 1.0x` rho on every rung, both profiles. | Pair-root join over `F_p`/`F_{p²}` on the toys with the exact `F_{p²}` common-root test and native Split4/Expanded4; ladder `T16,T20,P24a` × seeds 0–2, balanced (`s = 24,36,88`) and `4:2:1:1` profiles, cap 64, matched native rho. | Toy: join = oracle = Split4 = Expanded4 = exact common-root test in 9/9 cells; all five controls pass on all 3 toys (the repeated-root control is recorded as "cannot occur for distinct abscissae on a prime-order curve", verified on the tested pairs). Ladder: 18/18 recoveries, no cap hit. Cost / rho: balanced 27.1, 1.03, 1.65, 11.0, 8.07, 39.0, 25.3, 3.06, 8.82; unequal 7.3–79.5. Slopes: balanced 0.41 ± 0.16, 0.57 ± 0.18, 0.67 ± 0.40; unequal 0.63 ± 0.26, 0.34 ± 0.16, 0.27 ± 0.15 (each `>= 0.50` within two standard errors). | **Confirms** the prediction at the scope run. | `L4/summary.json`, `L4/toy-*.json`, `L4/ladder-*.json`, `L4/controls.json`, `logs/run-l4.log` |
| **L5** affine-interval coverage audit | Source gate first; then coverage at 12/16/20 bits. | Source-extraction gate only. | Gate not passed: both ePrint PDFs return HTTP 403 (Cloudflare) from this host and the audited 2026/3020 copy named by hash in the protocol is not on this machine or in the workspace repository, so page/line citations and Saroha's parameter inequality have no source. No parameter manifest was written and nothing was implemented. | **Not runnable as specified** (source gap; prediction neither confirmed, weakened nor refuted). | `L5/SOURCE_GATE.md`, `L5/summary.json`, `logs/run-l5.log` |
| **L6** explicit-index Boolean tensor network | Selector part has `Omega(m s log s)` edges, total edges exceed the hashed encoding, no D.1 admission, tiny parity exact. | Explicit-index network built with the pinned `hashed-ecdl-tensor` encoder (mux tree per coordinate bit, sign as the top selector, crate `point_add`); truth table on `T101,T211`; size/admission panel on `T16,P24a,P32a`, `m = 3,4`. | Truth table exact: 0 mismatches in 256 + 648 + 256 + 648 inputs. Selector mux vertices: 10,144 to 655,168, consistent with the `Omega(m s log s)` lower bound (738 to 53,658). D.1 numeric admission inactive at all six `(m,b)` (`u = 0`), so the direct-summation cost is `2^edges` with 19,724–621,551 edges. Total explicit edges exceed the hashed size only at `P32a, m=3` (4.06x); at the other five they are 0.19–0.75 of the hashed lower bound. Treewidth was not computed (graphs exceed the vertex cap). | **Mixed**: no admission and exact parity **confirm**; "edges exceed the hashed encoding" holds at 1 of 6 sizes, so that clause is **weakened**. | `L6/summary.json`, `L6/truth-*.json`, `L6/panel-*.json`, `logs/run-l6.log` |

No overall verdict on the discrete logarithm problem is drawn, and no rho
comparison is made beyond the two ladders whose protocols require it.

## Commands

All builds and runs went through `exp`; nothing ran on CPUs 0–3 or 32–35.

```sh
# in the worktree root
export PATH=/home/adamburan/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH
export AMO_REPO_ROOT=$PWD AMO_SOURCE_COMMIT=$(git rev-parse HEAD)
cd research/prime_field_amadori_leads_run_20261214/native
exp build -- cargo build --release --lib -j 4            # logs/build-lib.log (first attempt, 2 runs)
exp build -- cargo test --release --lib -j 4             # logs/test-lib.log (10 passed)
exp build -- cargo build --release --bins -j 4
exp compute -- ./target/release/amo_l3 ..   # -> L3/
exp compute -- ./target/release/amo_l1 ..   # -> L1/
exp compute -- ./target/release/amo_l4 ..   # -> L4/
exp compute -- ./target/release/amo_l2 ..   # -> L2/
exp compute -- ./target/release/amo_l6 ..   # -> L6/   (a first attempt that also built the crate's hashed network was stopped by the 1700 s timeout inside `decomposition_network` at `T16, m=3`; its log was overwritten by the final run, so the timeout is recorded here and in the session log only)
exp compute -- ./target/release/amo_l5 ..   # -> L5/   (exit status 3: gate not passed)
```

## Limits of this run (recorded, not worked around)

1. **Native APS solver field bound.** `aps_single_relation::MAX_FIELD = 65_521`.
   The native standard-APS comparator and the native Split4/Expanded4 arms
   run at the toys and `T16` only. At `T20` and `P24a` the L1 standard-APS
   comparator is a labelled non-native substitute (split-`S_3` join over
   `V1×V2 → V3`); its ratios are marked `standard_native: false` in the
   records.
2. **Charged unit.** Ladder costs are group additions and doublings, with
   scalar products charged by the documented double-and-add formula of
   `prime_fast` (`combine_ops`); field operations and the native rho
   operation vectors are recorded separately and never converted.
3. **Rho seed.** The matched rho has no frozen walk seed in
   `SEED_MANIFEST.json`; the native default of `RhoConfig::tuned` was used.
4. **Derived toy streams for L1.** The manifest lists the `anchored-base`
   and `standard-aps-base` streams only for the ladder fixtures; the toy
   streams were derived with the manifest's generic child-stream formula and
   are marked as derived in every record.
5. **L6 hashed comparison.** The crate's `decomposition_network` did not
   finish within the budget, so the hashed size is the exact formula of the
   pinned desk audit (`s = a·m·b`, `a >= 5.3e3` manuscript, `5971`
   implementation), not an emitted graph.
6. **L3 charging** is the one frozen in `PRERUN.md` before the run and was
   not changed afterwards.

## Check log

- Library tests: 10 passed (`logs/test-lib.log`), including the frozen
  `S_3` formula against the native `Partitioned3` polynomial and the
  fixture checks (`p`, `r` prime, `G` of order `r`, `#E(F_p) = r` by scan
  up to `P24a`).
- `amo_l2` unit test `symbolic_remainder_matches_numeric_division`: passed
  after fixing an index-order defect in the remainder recurrence; the
  full-size solver still fails parity (row L2).

## Independent verification (follow-up: iteration-2 measurement layer)

`measurement/` (`amo_replay` + `amo_metrics`, Rust, no code shared with
`native/`) replays the accepted scalars, tuples, sets and oracles of this run
with an independent implementation of the arithmetic and the protocol
semantics: **1177 checks, 0 mismatches, coverage 1.000** (8111/8111 accepted
cases; `measurement/replay-summary.json`), including:

- all 27 ladder `recovered_scalar` values verified as `[d]G = Q` — the ladder
  records carry no such check of their own;
- the L2 exhaustive oracle recomputed from scratch per cell (C(16,4) subsets ×
  8 sign patterns, global negation fixed), matching every recorded count; the
  native Split4/Expanded4 cross-part sets equal the independent cross-part
  oracle in all 9 cells;
- the L3 closure/tree/census replay: construction-tree identities against the
  recorded rejected alternatives, the alias row-space rank over `Z_r`, the
  full signed-triple census over the closure and all 270 null bases including
  the rank count behind `independent_non_alias_informative_rows`, the ledger
  identity (`total = components − field_mul_sq`; `W_work` = the seven protocol
  components of the `sum` (census) phase) and the `R_cell` point estimates;
- the L6 deterministic base tables rebuilt from the protocol construction,
  every accepted tuple (signed sum, `A/B`, `d = −A/B` recovery) and the full
  affine truth-table recomputation (`s^m · 2^(m−1)` inputs per file), plus the
  panel formulas;
- every file in `SHA256SUMS`, every input in `INPUT_SHA256`, and the
  `PRERUN.md` pre-registration hash (`measurement/integrity-receipt.json`).

Receipts: `L*/replay-receipt.json`, `measurement/replay-summary.json`.
Per-run iteration-2 metrics: `L*/metrics.json`, `measurement/summary.json`.
Frozen L2/L4 toy-parity matrices with independent re-verification tests:
`measurement/fixtures/`, `measurement/tests/` (6 tests, all passing). Native
L4 unit tests added (`amo_l4.rs` tests module: planted zero-sum join, oracle
vs exact `F_p²` common-root test, fixture public-log roundtrip); the earlier
run's 13 unit tests were re-run here and pass (L1 6, L2 5, L3 2, L4 0).

Disclosed gaps carried in the receipts: record-level integrity fields
(`protocol_sha256`, `seed_manifest_sha256`, `source_commit`, `source_sha256`)
are null/empty in every lane summary — the true hashes live in the
`INPUT_SHA256`/`SHA256SUMS` sidecars, verified here; the L1 standard-arm
oracle *completeness* (the toy standard base is not recorded with labels) and
the L6 circuit indicator bytes are not re-derived; reasons and the exact
scope in `measurement/README.md`. All numbers `[pcc:unverified]`.
