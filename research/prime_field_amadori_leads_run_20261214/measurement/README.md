# Iteration-2 measurement layer for the Amadori L1–L6 run

Follow-up to PR #8328 (`research/prime_field_amadori_leads_run_20261214/`,
frozen protocols at `research/prime_field_amadori_leads_20261214/experiments/`,
`origin/main` `d6a538c35e`). Two Rust tools plus the frozen regression
fixtures; no Python, no code shared with the `../native` instruments.

## `amo_replay` — independent replay

```sh
export PATH=/home/adamburan/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH
cargo build --release --offline          # in this directory
cd ..                                    # the run directory
exp compute -- ./measurement/target/release/amo_replay . <repo_root>
```

Replays **100% of the accepted scalars, tuples, sets and oracles** in the run's
raw records with this crate's own modular arithmetic and affine addition, and
re-derives every quantity from the protocol semantics:

- fixture certification: `p`, `r` prime, `G` on curve, `[r]G = O`,
  `#E(F_p) = r` by scan (cap `2^28`; `P32a`'s scan is skipped and disclosed —
  its parameters come from the protocol fixture table because the record
  carries none);
- L1: every anchored informative tuple (`ε1P1 + ε2P2 + Q = O` from the recorded
  labels), `A/B/B+1` label sums, `d = public log`, `[d]G = Q`, solver-vs-oracle
  parity, standard-arm x-only zero-sum checks, ladder `recovered_scalar`
  (`[d]G = Q` — the records carry no such check), planted controls;
- L2: the exhaustive oracle recomputed from scratch (C(16,4) subsets × 8 sign
  patterns per cell), native Split4/Expanded4 cross-part sets vs the
  independent cross-part oracle. The defective L2 solver output is disclosed
  as not-replayable (the record's own parity flags say the solver is below
  parity);
- L3: construction trees (identities vs the recorded rejected alternatives),
  the alias row space rank over `Z_r`, the full signed-triple census over the
  closure and all 270 null bases (including the *rank* count behind
  `independent_non_alias_informative_rows`), the ledger identity
  (`total = components − field_mul_sq`; `W_work` = the seven protocol
  components of the `sum` (census) phase), `Y = rank/W_work`, and `R_cell`;
- L4: every toy zero-sum tuple and informative tuple (duplicate abscissae
  resolved against the recorded points), `[d]G = Q` for all 18 ladder
  recoveries, native cross-part sets, planted control quadruples;
- L6: the deterministic base tables rebuilt from the protocol construction,
  every accepted tuple (signed sum, `A/B`, `d = −A/B` recovery), the full
  affine truth-table recomputation (`s^m · 2^(m−1)` inputs), and the panel
  formulas (selector lower bound, hashed `a·m·b`);
- integrity: every file in `SHA256SUMS`, every input in `INPUT_SHA256`, and
  the `PRERUN.md` pre-registration hash.

Outputs: `L*/replay-receipt.json`, `measurement/integrity-receipt.json`,
`measurement/replay-summary.json`. Exit code 1 on any mismatch.

Known limits (carried in every receipt): the L1 standard-arm oracle
*completeness* is not re-derived from the frozen streams (the toy standard base
is not recorded with labels); the L6 Boolean circuit's indicator bytes are not
re-evaluated (the affine ground truth is); the L3 `R_cell` confidence bounds
are taken from the record (the point estimates are recomputed).

## `amo_metrics` — iteration-2 metrics.json

```sh
cargo build --release --offline
cd .. && ./measurement/target/release/amo_metrics . <repo_root>
```

Writes `L*/metrics.json` and `measurement/summary.json` with the six
iteration-2 field groups (protocol integrity, correctness, independent
verification, cost evidence, process, knowledge yield). Every field is read
from a record, receipt, sidecar or git fact; missing fields stay `null` with a
note — deterministic counters are kept separate from wall/CPU/RSS, which this
run did not record per run.

## Regression fixtures

`fixtures/L2-toy-parity.json` and `fixtures/L4-toy-parity.json` freeze the
recorded toy parity matrices (inputs, oracle counts, native cross-part sets,
L4 zero-sum tuples). `tests/fixtures.rs` re-derives every quantity with the
independent arithmetic: a record edit or an instrument change that breaks
parity fails the tests. `tests/arithmetic.rs` carries the known-answer tests
for the field/curve implementation (scalar multiples, labeled points,
zero-sum predicate, doubling law) taken from the scratch implementation that
verified the recorded points before this crate was written.

Run everything:

```sh
cargo test --release --offline
```

## Findings carried into the metrics (not defects in the run)

- Record-level integrity fields (`protocol_sha256`, `seed_manifest_sha256`,
  `source_commit`, `source_sha256`) are null/empty in every lane summary; the
  true hashes live in the `INPUT_SHA256`/`SHA256SUMS` sidecars, verified here.
- Ladder records carry `recovered_scalar` without a recorded `[d]G = Q` check;
  the replay supplies it.
- L3 `W_work` is the seven-component sum of the ledger's `sum` (census)
  phase, and the L3 `construction_trees` list includes rejected alternative
  expressions (counted by
  `alternative_trees_with_nonzero_label_sum`); both conventions are verified
  here, not assumed.