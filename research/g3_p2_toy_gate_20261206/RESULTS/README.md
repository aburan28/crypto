# Round 3 — native build + run of the genus-3 P2 fake-resistant gate

Scope: toy correctness check on synthetic genus-3 curves, kept local. This is
**not** a benchmark — no timing or speed claim, no `benchmarks/` row, no
benchmark record, no EKS/isolab-eks submission. Everything here is
`[pcc:unverified]`.

Provenance: the build and the four runs below were executed in a fresh
disk-capable container (a spawned session) at repo HEAD
`d0f38a9000a5c3e03bb178b1c42858481d25f21e`; the JSONL files and this README are
that run's verbatim output, landed on this branch by the parent session. The
harness is on `main` (rounds 1/2/2.5), so any disk-capable session can
reproduce these runs.

Round 2 (`../ROUND2_FINDINGS.md`) build-readied the harness but could not compile
it in the authoring session (disk allowance). This round built and ran it in a
fresh disk-capable container (~50 GB free).

## Toolchain and build

- `rustc 1.97.0 (2d8144b78 2026-07-07)`, `cargo 1.97.0 (c980f4866 2026-06-30)`
  (the authoring session noted 1.100.1; crate edition 2021).
- Repo HEAD at build time: `d0f38a9000a5c3e03bb178b1c42858481d25f21e`
  (branch `aburan28/charming-clarke-qfc2gp`, PR #7575).
- Build: from `../harness/`, `cargo build --release` — **compiled with no errors**
  (`Finished release [optimized] in 12m 06s`; only pre-existing `dead_code`
  warnings from `crates/hashed-ecdl-tensor`). The round-2.5 build-readiness held:
  every symbol resolved against the real `SmithIso` API with **no further
  compile fix needed**. The `crypto` library crate (`package = "crypto"`, local
  alias `crypto_lib`) built via the path dependency as specified.

## Exact commands

    cd research/g3_p2_toy_gate_20261206/harness
    cargo build --release
    cd ..
    harness/target/release/g3_p2_gate 11        > RESULTS/round3_11.jsonl
    harness/target/release/g3_p2_gate 13        > RESULTS/round3_13.jsonl
    harness/target/release/g3_p2_gate 37        > RESULTS/round3_37.jsonl
    harness/target/release/g3_p2_gate example1  > RESULTS/round3_example1.jsonl

(Each cargo/binary invocation was prefixed with CHECKPOINT_SKIP="toy local
correctness check …": the session checkpoint hook treats cargo as an
experiment-run launcher and refuses it absent an AWS upload token, which that
container had none of; this is a local toy check, not an experiment run, so the
hook's own documented escape was used. See the session log for the decision.)

A second harness mode, `example1`, was added this round (additive; the numeric
`<p>` mode is unchanged): it builds the crate's canonical **Smith Example 1**
(`smith_prop24::EXAMPLE1_{F,ND,P}`, base field `F_37`, `#J_H = 55666 = 2·13·2141`)
via `Trigonal::new` + `SmithIso::from_trigonal_map`. This is needed because the
numeric mode's random Smith-positive curve search does not reproduce Example 1,
and the toy 2LP quartic (Diem) solver can exhaust on other small-field curves, so
the end-to-end T6 recovery is demonstrated on the curve the library's own test
`smith_isogeny::tests::ex1_planted_dlp_all_solvers` certifies recovers under
`QArm::Full`.

## The three arms and their verdicts

Gate arms (`../PROTOCOL.md`, `../ROUND2_FINDINGS.md §2`):

- **GENUINE** — the Smith `(2,2,2)` map `Ψ = SmithIso::image` → expect all PASS
  (T1 emits a real `Pic(X)` class; T2/T3/T5 additivity/kernel/order; T4
  rng-independence; T6 planted scalar recovered through the quartic Diem solver
  and re-checked on `J_H`).
- **FAKE-F** — the abstract homomorphism-on-G (`D ↦ D+K`) → expect REJECT at T1
  (emits no `Pic(X)` class; nothing to feed `run_diem`).
- **FAKE-F''** — the brute group-iso table → expect REJECT on cost (`Θ(#J_H)`
  enumeration; stub record, full enumeration wiring deferred).

Observed (one JSONL file per run):

| run | curve #J_H | T2T3T5 | T1T4 | T6 (recovery) | FAKE-F | FAKE-F'' |
|-----|-----------:|:------:|:----:|:--------------|:------:|:--------:|
| p=11       | 2420 = 2²·5·11² | PASS | PASS | not admitted (#J = 2420 = 220·11, base prime divides #J) | REJECT@T1 | REJECT/cost |
| p=13       | 2810 = 2·5·281  | PASS | PASS | planted ok (r=281), solver returned None (toy 2LP exhaustion) | REJECT@T1 | REJECT/cost |
| p=37       | 41336 = 2³·5167 | PASS | PASS | planted ok (r=5167), solver returned None (toy 2LP exhaustion) | REJECT@T1 | REJECT/cost |
| example1 (p=37) | 55666 = 2·13·2141 | PASS | PASS | **PASS — planted k=1940, r=2141, recovered 1940** | REJECT@T1 | REJECT/cost |

## Reading of the result

- The gate's **separation property holds at every field tried**: FAKE-F is
  rejected at T1 (it produces no divisor on `X`) and FAKE-F'' is rejected on the
  cost/locality argument, while the genuine Smith `Ψ` passes T1, T2, T3, T4 and
  T5 on every curve. This is the point of the battery: the group-level gates
  (T2/T3/T5) pass on the genuine map and alone would not separate a fake —
  T1 (must emit a real `Pic(X)` class) kills FAKE-F and the cost gate kills
  FAKE-F''.
- The **full GENUINE pass including T6** (end-to-end: planted `[k]G`
  transferred to the quartic, run through the Diem solver there, re-checked on
  `J_H`) is observed on
  the canonical **Example 1** curve (`p=37`): `recovered = planted_k = 1940` for
  the prime subgroup `r = 2141`. This is the "`p` where Full recovers" the round
  was asked to rely on. `[pcc:unverified]`
- T6 did **not** recover on the random numeric curves: at `p=11` the planted
  step refuses admission because the base prime `11` divides `#J_H = 2420`; at
  `p=13` and `p=37` the planted instance builds (prime subgroup `r`) but the toy
  2LP quartic solver returns `None` within the configured `max_lines = 2²²` on
  those specific curves. These are a base-field admission condition and a
  small-field solver-budget limitation of the particular random curves, not gate
  behaviour — the gate's accept/reject verdicts (T1–T5 + the two fakes) are
  unaffected, and Example 1 shows the genuine map does recover end-to-end when
  the toy instance is solvable.

## Files

- `round3_11.jsonl`, `round3_13.jsonl`, `round3_37.jsonl` — numeric-mode runs
  (random Smith-positive deg-7 curve per field, fixed `SEED = 20261209`,
  deterministic).
- `round3_example1.jsonl` — canonical Smith Example 1 (`F_37`), full GENUINE pass.

`[pcc:unverified]` — toy, local, no speed claim; no `[pcc]` claim attaches to
these runs.
