# Protocol: triple-sum (3-decomposition) relation regime vs pair-sum graph (2-sum), graph IC engine

Study ID: `crypto-prime-3sum-graph-20261208`
Protocol version: v1 (frozen 2026-12-08, before any run; hash recorded in `seed-manifest.json`)
Branch: `research/prime-3sum-graph-20261208`, PR #7385. Conductor task T-55.
Policy: `isogeny-labs/experiment-seeds/v1` (`docs/experiment-seeds.md`).

## 1. Question and lead source

Boundary ledger regime C (prime fields), `end_to_end_dlp` next_target
(`docs/ic/BOUNDARY_TARGETS.md`, record 2026-11-23, `research/prime_ic_graph_20261123/`):

> "…the 31-bit B sweep shows the O(B^2) pair-graph build, not the p/B trial
> count, is the dominant cost, so re-tune B for the larger p rather than
> scaling it blindly, and try 3-decomposition with a pair-sum hash
> (triple-sum lookup) as the next decomposition regime."

Question: in the `ec_ic_graph` engine, does replacing the 2-sum relation
regime (pair-sum graph, B(B+1)/2 entries, hit density ~B^2/2p) with a 3-sum
regime (triple-sum lookup table, C(B+2,3) = B(B+1)(B+2)/6 entries, hit density
~B^3/6p) lower the cold end-to-end cost on identical instances at matched B?
Where is the B-crossover at fixed p? This is the generic-decomposition track;
the applicable generic-group bounds (Shoup uniform, Corrigan-Gibbs-Kogan
preprocessing) are unchanged by this study and are not claimed against.

Distinct from prior work (checked): `examples/ic_3sum_lowmem.rs` studies m=3
oracles (table/nested/stream) on the `prime_fast` Semaev engine, not the graph
engine; `research/fp_ic_lanes_20261130/` L1/L2 cover sub-linear 4-sum queries
and B re-tuning of the Prime31 pipeline; PR #4924 recorded dense Theta(B^4)
symmetric-generator materialization. This study is the graph engine's own
triple-lookup probe at the ledger's ladder rungs, paired A/B against the
incumbent 2-sum arm on identical curves/targets/seeds.

## 2. Arms (paired A/B)

- `2sum` (incumbent baseline): `graph_ic_dlp` — factor base, pair-sum graph,
  Jacobian-walk sampling, one hash probe per trial, dense incremental
  echelon, in-process verification. Unmodified engine code.
- `3sum` (candidate): same pipeline with a triple-sum lookup table replacing
  the pair-sum graph; a sampled point R is a relation iff x(R) is a table key,
  witness (i,j,k) verified to sum to +/-R in the group; relation row
  s*(u_i+u_j+u_k) - b*d = a. Same walk sampler, same seeds, same echelon,
  same verification.

Both arms see only (curve, G, Q). The scalar d is a validation-only sidecar
used to build Q = [d]G, never a solver input.

## 3. Frozen instances (deterministic, no RNG)

Rungs b in {16, 20, 24}:

- p = largest prime < 2^b with p = 3 (mod 4)  (p16 = 65519, the ledger's
  16-bit prime; p20, p24 computed by the same rule).
- a = p - 3 ("a=-3", P-256 shape); if no prime-order curve exists for that a
  within 64 coefficient steps (ladder fallback rule: a_try = a_try + 1 mod p,
  skipping 0), the used a is recorded in the artifact.
- b-coefficient: `find_prime_order_curve(p, a, 1, 4096)` (deterministic scan).
- G: first x >= 1 that lifts, canonical +/-y (smaller representative), exactly
  as `examples/prime_graph_ic_ladder.rs --p` does.
- Factor-base sizes B: 16 bit -> 64, 20 bit -> 160, 24 bit -> 400 (the frozen
  ladder defaults of `examples/prime_graph_ic_ladder.rs`). Matched across arms.

Primary matrix: 3 rungs x 3 replicates x 2 arms = 18 cells, one target per
cell (cold single-target solve; setup charged in full — the IC measurement
rules' primary comparison).

Secondary (exploratory, labelled): 24-bit rung, B in {128, 256}, replicate 1
only, both arms: probes the pre-registered crossover (section 6).

## 4. Seeds (frozen before outcomes)

- Master seed (exact-width 256-bit hex):
  `a2b985171b8b0458dba0dfbd4e4ccef5582e55d736911fd096ab8f03aa953152`
  = SHA-256 of UTF-8 `isogeny-labs/crypto/prime-3sum-graph/2026-12-08/v1`.
- Fixture seed per (rung b, replicate r in {1,2,3}): unsigned big-endian
  first eight bytes of SHA-256 of ASCII `prime-3sum/fixture/v1`, one 0x00
  byte, the 32 raw master bytes, p as u64 big-endian, rung b as u8, replicate
  r as u8. Implemented once in
  `crypto_lib::cryptanalysis::ec_ic_graph::prime3sum_fixture_seed` and emitted
  by `examples/prime_graph_ic_3sum.rs --manifest-only` into
  `seed-manifest.json` (committed before any solve run).
- Target sidecar: d_true = splitmix64(fixture_seed) mod (n-1) + 1, the
  source-defined u64 SplitMix64 of `examples/prime_graph_ic_ladder.rs`
  (wrapping state increment, little-endian output chunks); Q = [d_true]G.
- Engine/walk seed: both arms get GraphIcOptions.seed = fixture_seed ^
  0x1c1c1c1c (the ladder's derivation). The walk sampler (restart alpha/beta
  draws via the engine xorshift, WALKS=2 interleaved Jacobian chains,
  restart_every = 1<<14, BLOCK = 1024) is table-independent, so both arms
  consume the identical walk sequence: streams are PAIRED (shared public
  inputs), declared as such. The 3-sum arm's relation production consumes a
  different table but the same input stream; its produced stream (hits) is
  retained per run.
- Rho control: 9 independent Brent r-adding walk samples per (rung, replicate)
  on the identical public point, walk seeds
  0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..9 (the ladder's
  derivation); median/p10/p90 reported. The rho arm is arm-independent (one
  control per instance).
- No wall-clock, PID, host-identity or entropy-derived randomness anywhere.

## 5. Measurements per cell

Stage timers (factor_base, table_build, relations, linear_algebra, verify,
total; ms), table entries + collapsed count, trials, hits, independent_rows,
dependent_rows, trials_per_relation, rank, unknowns, sign_mismatches,
fb_logs_checked/verified, recovered_d, verified_dg_eq_q, peak RSS (VmHWM),
load average before/after, arm order, host manifest (CPU model, cores, rustc,
commit). Witness verification: every hit re-added in the group (engine's
group-level self-check) and every recovered d checked [d]G = Q in-process;
rho agreement recorded (same d). Failures/timeouts/caps retained.

Accounting interval: cold end-to-end (instance -> verified scalar), all
target-independent setup charged in full to the one target. Wall times are
practicality notes on a shared, non-isolated host; counted quantities
(trials, hits, entries, rows, rank) are the primary comparison. No vs_rho or
crossover claim: rho is reported beside as a control only.

## 6. Pre-registered predictions and falsification target

Cost model at matched B (one batched group addition per table entry, c ~
per-trial cost):

- trials/relation: 2sum ~ 2p/B^2 * ln-factor; 3sum ~ 6p/B^3 * ln-factor
  => expect tpr(3sum) / tpr(2sum) ~ 3/B (measured 2sum tpr: 31.5 at 16 bit
  B=64, 89 at 20 bit B=160, 314 at 24 bit B=400 — `docs/ic/BOUNDARY_TARGETS.md`
  relation_yield row).
- table build: 3sum/2sum ~ B/3 additions.
- Crossover: 3sum cold total < 2sum cold total iff roughly
  B^4 <~ 12 * p * ln B, i.e. B* ~ (12 p ln B)^(1/4). At p ~ 2^24, B* ~ 200.

Falsification target (declared before running): the regime question is decided
per rung by the paired cold totals at matched B. Expected outcome given the
model at the frozen ladder B values: 3sum loses at 24 bit B=400 (400 > B*)
and is close at 16 bit B=64; the secondary 24-bit B in {128, 256} probe tests
the predicted crossover. A "3-decomposition wins" statement is made only where
a paired cold total actually wins with every verification passing (ledger
gate: "no '3-decomp wins' claim unless the wall shows it"). A negative result
is a valid outcome and is recorded as such.

Inadmissible: changing B or the decomposition arity per arm; changing seeds
per arm; skipping or softening verification; counting dependent rows as
relations; selecting seeds after outcomes; quoting a stage ratio as an
end-to-end gain.

## 7. Stop conditions

- max_trials = 50,000,000 per arm run (recorded if reached; the 2sum rungs
  need <= ~1.3e5 trials at the frozen B, so this is a safety cap).
- Per-cell wall cap 15 minutes (recorded if hit).
- Memory: peak RSS recorded per cell; the 24-bit B=400 triple table is
  ~1.07e7 entries (~0.6 GB with std HashMap) — within this host's budget.
- Host is shared and non-isolated: load average recorded before/after each
  cell; numbers quoted from one batch only (ledger caveat).

## 8. Artifacts and replay

`research/prime_3sum_graph_ic_20261208/`:
- `PROTOCOL.md` (this file), `seed-manifest.json` (frozen, hash-pinned),
- `artifacts/rung<b>_rep<r>_<arm>.json` (per-cell records),
  `artifacts/rung<b>_rep<r>_rho.json` (control),
- `SUMMARY.md` (table, ratios, verification status, decision, next step).

Replay: `cargo run --release --example prime_graph_ic_3sum -- --manifest-only`
re-emits the seed manifest; the full matrix re-runs from the committed
commands in `SUMMARY.md`. Development evidence on a shared host: no EKS
submission, no VALIDATION.json, no leaderboard row; every number labelled
`[pcc:unverified]` until an independent verifier checks it.

## Sources checked (KB)

- research-kb revision `d47bbc4827ae4884b5df841f6110b2f2` (last_refresh
  2026-11-20T01:04:31Z; ready=true). Queries: "prime field index calculus
  triple sum 3-decomposition"; "prime field ECDLP lead next target";
  "LEAD-ICP prime open lead disposition".
- `source:02ec742803942b6a2cd8502ada9ba99e` — crypto:docs/ic/BOUNDARY_TARGETS.md
  (Regime C): lead and acceptance gates used above.
- `source:c97e2d91739eca2b6849d9d1d8730bfb` —
  crypto-autoresearcher:ledger/questions/RQ-ECDLP-361f3a.yaml: the open
  prime-field oracle question this probe feeds.
- ecdb `dlp_transfer` (field_kind=prime): 3258 routes, all verdict=boundary;
  no formula-advantage transfer lead over prime fields (cost notes: the
  Jacobian's best solver is at or above rho on E). Transfer leads therefore
  did not seed this experiment; the boundary ledger did.
- Prior art read: `examples/ic_3sum_lowmem.rs`, `research/fp_ic_lanes_20261130/REPORT.md`,
  `research/prime_ic_graph_20261123/`, `docs/experiment-seeds.md`.