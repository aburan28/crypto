# Binary-factor panel repair 1 protocol

Status: frozen after the attempt-1 implementation guard and before source
repair. No candidate strict score has been computed.

## Admitted defect

Attempt 1 stopped at the configuration-0 byte guard. The normalized baseline
selects the better shared order from MinFill and MinDegree, each with 64
deterministic restarts. `build_panel_candidate` selected MinFill alone. Candidate
semantics and graph topology were not implicated.

## Sole authorized source change

Introduce one shared-order helper that:

1. runs `eliminate_best_of(..., MinFill, 64)`;
2. runs `eliminate_best_of(..., MinDegree, 64)`;
3. chooses the smaller `(width, log2_cost)` pair, with MinFill on an exact tie;
4. returns that explicit order.

Use the helper in both semantic normalization and panel candidate rebuilding.
Changing templates, enumeration, slot budget, semantic checks, mutations,
strict lowering, exact-operation accounting, score order or verdict logic is
forbidden.

## Required pre-call controls

- Add a regression test asserting configuration 0 is byte-identical to the
  normalized baseline, including `shared_order`.
- Retain all 29 existing scoped tests and require the expanded suite to pass.
- Run scoped rustfmt and Clippy; only previously named inherited warnings are
  admissible.
- Publish the exact repair source commit before building a new release runner.
- Bind new source, runner and receipt hashes in `REPAIR1_PRECALL.json` on a
  remotely visible PR before invocation.
- The attempt-1 runner SHA-256
  `3b3d71c348d4164a41fb940c171a78dcb115848b01e4c2566a1bb6aa3ce5722b`
  is retired and must not execute again.

## Frozen rerun

The new runner may execute exactly once at `results/repair1-first`, followed
only by the byte-determinism repeat at `results/repair1-repeat`. The preserved
pre-panel runner independently replays baseline and best afterward. All
original `PROTOCOL.md` controls and decisions remain binding.

If configuration 0 is not byte-identical, any mutation fails, a repeat differs
or independent replay disagrees, the repair is `INVALID`. Otherwise the only
allowed scientific verdicts remain `BETTER_DISCOVERY` and `PANEL_STOP`.

No width-four cell, timing claim, SAT call, proof-checker call, scaling claim
or complete index-calculus claim is authorized. `[pcc:unverified]`
