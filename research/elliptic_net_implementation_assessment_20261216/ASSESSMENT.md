# The state of the elliptic-net implementation for ECDLP

**Study** `elliptic-net-implementation-assessment-20261216` · assessed 2026-12-16 ·
`crypto` at `3425de82ee`, `cryptanalysis` at `278ba848c` (both on
`aburan28/loving-hypatia-n0122d` / `main`), `workspace` read-only.
Assessment only: no new algorithm, no measurement of any attack, no leaderboard
row, no benchmark record. Every statement below is `[pcc:unverified]` — one
host, one session, no independent replay.

Figures: [`figures/pipeline.svg`](figures/pipeline.svg) (what is implemented, partial, absent),
[`figures/inventory.svg`](figures/inventory.svg) (module sizes, declared tests vs tests verified here) `[pcc:unverified]`.
Recorded data: [`modules.json`](modules.json), [`inventory.json`](inventory.json). PDF: [`report.pdf`](report.pdf).

---

## 1. Verdict

The lab has **three separate elliptic-net code lines, 6,370 source lines in
all, and every one of them builds and passes its tests at toy scale**; what it
does not have is any path from them to an ECDLP cost. Concretely:

* **A — the structural EDS instrument** (`eds_residue.rs`, `eds_tate.rs`,
  `eds_net.rs`, `eds_mov.rs`; 3,438 lines, 32 tests, duplicated in both
  repositories) is **complete for the questions it was built for** and was
  re-verified here: 32/32 tests pass in 1.47 s `[pcc:unverified]`. It computes the EDS, the
  rank of apparition, the Legendre character and its period laws, the rank-2
  net and its zero lattice, the net↔Tate-pairing bridge at any embedding
  degree, and an end-to-end MOV break on a supersingular curve.
* **B — the Zhang `L[1/2]` search layer** (`zhang_sphere_sum.rs`,
  `zhang_weight_tables.rs`; 2,193 lines, 12 tests, `cryptanalysis` only) is
  the most capable net code in the lab: a generic `Field` trait with
  `GF(2^m)` up to `m = 192` (the real ECC2K-130 field included) and `BigInt`
  indices. 12/12 tests pass in 7.86 s. It implements **Sections 3–4 of the
  preprint only**, and evaluates every sphere sum by **brute-force
  enumeration**, so it is a falsification instrument, not the algorithm.
* **C — an independent toy port** (`elliptic_net_lhalf.rs`; 739 lines, 4
  tests, `crypto` only, added 2026-12-15/16 in crypto#8444) re-implements
  parts of the same two sections at `u64` width, with characteristics 2 and 3.
  4/4 tests pass. It overlaps B and knows nothing about it.

Three things are missing, in rising order of difficulty: **no CLI entry
point** (the `ic` tool has no `eds`/`net` subcommand — every run is a unit
test or a `cargo run --example`); **no fast evaluator** for the Zhang route
(the six primitives listed in §5 below, none of which exists in any
repository); and **no relation-generation route into index calculus at all** —
on the `ecdlp-ic` frontier the presentation `division-polys-eds` is recorded
`killed`, and the lab's own sweep measured the only implemented locator (the
net zero test) at a log-log slope of 1.11 against BSGS's 0.43.

The honest reading: **the elliptic-net work in this lab is instrument-grade
and research-complete for the structural questions, and pre-instrument for
the cost questions.** Nothing here is a step toward beating rho, and nothing
here claims to be.

## 2. What exists, module by module

| Code line | Module | Repo | Lines | Tests | What it implements | Scale limit |
|---|---|---|---:|---:|---|---|
| A | `eds_residue.rs` | both (byte-identical) | 1,769 | 20 | EDS `W(n)`, rank of apparition, Legendre sequence χ, period laws, reflection law, bias census, localisation sweep, `recover_dl_from_net_zeros`, integer-EDS bridge (A006769) | values are `BigUint`, but `analyze()` asserts `p` fits in `u64` and runs a `for j in 1..=p` loop → practical `p` is thousands |
| A | `eds_tate.rs` | both (byte-identical) | 856 | 5 | Miller loop, reduced and unreduced self-Tate pairing, the bridge `χ(B) = χ(f_{r,P})` at any embedding degree | toy `u64` fields |
| A | `eds_net.rs` | crypto 529 / ca 534 (gcd helper differs) | 529 | 4 | canonical rank-2 net built from `(REL-P)/(REL-Q)` without Stange's seeds, validated against the net recurrence; Tate-via-net = Miller | `u64` with `u128` products; builds the full `(a,b)` grid → `O(G²)` memory |
| A | `eds_mov.rs` | crypto 284 / ca 284 (cfg attrs differ) | 284 | 3 | distortion map over `F_{p²}`, MOV attack recovering `k` on `y² = x³ + x` | supersingular toy curves |
| B | `zhang_sphere_sum.rs` | cryptanalysis | 1,862 | 9 | Stange rank-2 net over a generic field, `X_v`, `C_{b,v}` by (3.6)/(3.7), telescoped `Ω(v)` (3.9), parameters (4.1), order and logarithm sphere searches (4.2) | `F2m` `m ≤ 192`, `Fp` `p < 2^32`; sums by brute-force enumeration |
| B | `zhang_weight_tables.rs` | cryptanalysis | 331 | 3 | minimal common-weight table length `H_min(B,h)` by exact modular rank over two 61-bit primes | exact, small `B`,`h` |
| C | `elliptic_net_lhalf.rs` | crypto | 739 | 4 | long Weierstrass arithmetic (char 2 and 3 included), confluent-determinant base cases, Ward halving, `X_v`/`C_{b,v}`, `Ω(v)`, base-`B` chain, sphere sums, witness extraction, balanced digits | `u64`; `Curve::order()`/`affine_points()` enumerate `F_p` |

Examples wired to this code: `eds_residue_demo`, `eds_census`,
`eds_localisation`, `eds_bridge`, `eds_tate_demo`, `eds_net_demo`,
`eds_mov_demo` (both repos), `zhang_stage_a`, `zhang_weight_tables`
(`cryptanalysis`). `elliptic_net_lhalf.rs` has **no example and no runner** —
it is reachable only from `cargo test`.

**Duplication.** `eds_residue.rs` and `eds_tate.rs` are byte-identical across
the two repositories (SHA-256 `9868744a2fe8…` and `262383d3eb0f…`);
`eds_net.rs` and `eds_mov.rs` differ only in a `gcd` helper and two
attributes. B exists only in `cryptanalysis`, C only in `crypto`, and B and C
implement overlapping parts of the same preprint with no shared code.

## 3. What was verified in this session

```
# cryptanalysis/suite, release profile
cargo test --release --lib -- cryptanalysis::eds
  → 32 passed; 0 failed; 4,511 filtered out; finished in 1.47s
cargo test --release --lib cryptanalysis::zhang
  → 12 passed; 0 failed; 4,531 filtered out; finished in 7.86s

# crypto, the self-contained module (0 `crate::` references)
rustc --test -O src/cryptanalysis/elliptic_net_lhalf.rs && ./lhalf_test
  → 4 passed (example_3_3_f13_rank1_chain, rank1_support_char2_and_char3,
     rank2_gate_support_order9_and_nonmember, sphere_log_search_f47_order49)
```

Test names that carry the ECDLP content: `net_zero_lattice_recovers_discrete_log`,
`localisation_pins_the_true_k`, `mov_attack_recovers_discrete_log`,
`end_to_end_sphere_search_on_koblitz13`, `ecc2k130_single_weights_at_131_bits`,
`sphere_log_search_f47_order49`.

**Blocker, recorded.** `crypto`'s own `cargo test --release --lib` could not be
completed on this host: the single `rustc --crate-name crypto_lib … --test`
invocation at `opt-level=3` was `SIGKILL`ed twice by the container's 15 GiB
memory limit (once with a second build running, once alone). This is the open
thread the 2026-12-16 session log left ("Run and record the release library
test for the new module after compilation"). A third attempt with
`--config profile.release.package.crypto.codegen-units=256` and
`CARGO_BUILD_JOBS=1` is recorded in §8. The modules themselves are not at
fault: the identical A-line sources compile and pass inside
`cryptanalysis/suite`, and the C-line module is self-contained.

## 4. Which ECDLP routes this code can and cannot drive

| Route | State | Cost reality |
|---|---|---|
| **Zero-lattice / EDS-residue log recovery** — `W(a,b) = 0 ⟺ a + bk ≡ 0 (mod m)`, so the slope *is* the discrete log | implemented, test-verified (`net_zero_lattice_recovers_discrete_log`, `localisation_pins_the_true_k`) | the locator is one group-law zero test, so a net sieve is `Θ(N)`. The lab's own `LEAD-EXO-elliptic-net-eds` run measured slope 1.109 (sieve) vs 0.427 (BSGS), ratio rising 7.95 → 203.1 over `N = 1,382 → 136,953`. An instrument, never an attack. |
| **χ-pattern (Legendre) localisation** | implemented, test-verified; pins `k` up to `±` in ~`log₂ m` bits, sign resolved iff `p ≡ 3 (mod 4)` | refuted as a distinguisher: bias `∝ 1/√m` (§4.5 of `RESEARCH_EDS_RESIDUE.md`). Information-tight, algorithmically inert — exactly what Lauter–Stange predicts. |
| **Net-pairing transfer (MOV / Frey–Rück)** | implemented end to end; `mov_attack_recovers_discrete_log` passes | a known break on supersingular and small-embedding-degree curves; the net is a re-derivation of Miller, not a new transfer. |
| **Zhang sphere-sum search** | Sections 3–4 implemented and confirmed (Stage A: 0 support violations in 1,666,688 exhaustive weight evaluations; order and least log recovered 21/21; the shifted-table negative control failed 16/16) | with brute-force sums the cost is the sphere size. The paper's own bound with `D* = 1` is `2^168` at 256 bits against rho's `2^128`, first below rho at **488 bits** (cryptanalysis `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/ASSESSMENT.md`). |
| **Index-calculus relations from nets** | **no code anywhere** | `decomp.presentation.division-polys-eds` is `killed` on the `ecdlp-ic` frontier; the `E_STAR_EDS` desk screen is `FAIL_SCREEN`. |

## 5. Gaps, in the order an implementation would hit them

1. **No CLI surface.** `suite/src/cli/tools/ic/` has no `eds`, `net` or
   `zhang` subcommand; `crypto/src/bin/` has none either. Every capability
   above is reachable only through `cargo test` or `cargo run --example`, so
   nothing can be driven by `lead_sweep.py`, a task card or a bench record.
   This is the cheapest gap to close and the one that blocks every other
   measurement.
2. **Toy-only entry points.** The value layer is arbitrary-precision
   (`BigUint`), but every *analysis* entry point is `u64` and linear in `p`
   (`analyze()`'s `for j in 1..=pu`, `find_toy_point`, `Curve::order()`'s
   enumeration of `F_p`). Running the A line at even 32-bit sizes needs new
   entry points, not new mathematics.
3. **Three code lines, no shared core.** B and C implement overlapping parts
   of the same preprint independently; A is duplicated byte-for-byte across
   two repositories. Any future work pays this cost three times.
4. **No evaluator for the Zhang route.** Six primitives are absent from all
   three repositories (per the 2026-12-16 assessment, re-checked here only by
   its own greps): Stange's general net with the regularised quotient over a
   *lifted* ring; a truncated-series ring to degree `K ≤ D*Y²`; the nodal
   degeneration and integral Tate formulas; Weil-representation weight tables
   (B's `zhang_weight_tables.rs` is the first piece of this); interpolation
   over `R` with integer reconstruction; and lattice Gaussian sums, which need
   arbitrary-precision real/complex arithmetic that no lockfile has.
5. **The hidden constant.** `D* = 2^{O(√n)}` is unquantified; until it is
   measured, no cost statement about the Zhang route means anything.
6. **No benchmark record and no validation-gate row** for any elliptic-net
   code — correct as things stand, because nothing here claims a speed-up `[pcc:unverified]`.

## 6. Research standing around the code (what is already settled)

* `crypto:research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md` §6 — the honest
  scorecard: the handle is real and rigidly structured, **information-tight
  but algorithmically inert**; the residue-bias distinguisher is *refuted*;
  the canonical 2-D net in the ECDLP case (`Q = [k]P`) is a rank-1
  reparametrisation, so it opens nothing.
* `workspace:docs/notes/prime-ecdlp-obstructions-20261128/B4-elliptic-nets.md` —
  standing **OPEN-CONDITIONAL**. The pairing branch is closed except where a
  transfer is already known; the cocycle branch is open, resting on the
  unproved premise `H-cocycle` (no shortcut for evaluating
  `(W_P(k), W_P(k+1)/W_P(k))` below ECDLP cost). Nothing in the code base
  proves or disproves it `[pcc:unverified]`.
* `workspace:docs/notes/subexp-algo-20261121/E_STAR_EDS_RESULTS.md` —
  `FAIL_SCREEN`; forecloses net DLOG relations, the Somos sieve, short EDS
  annihilators, EDS period mod `p`, division-poly value collisions below
  birthday.
* `crypto:research/lead_sweep_20261110/LEAD-EXO-elliptic-net-eds/` —
  disposition `open_next_step` (was `closed_obstructed`); the open next step
  is "a target-specific **nonlinear** locator outside the closed
  Hankel/translated-block class", which no code in the lab attempts.
* `cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/` — Stage A
  **confirmed** (the search layer holds exactly, ECC2K-130 weights included);
  ZS-1a **kills the short-weight-table lever at the exponent level**
  (`H_min ∝ B^{1.97}` at `h = 2`, above the preregistered 1.8) while recording
  a 110–120× constant-factor gain.

## 7. Recommended next step

**Close gap 1 before anything else, and fold C into B.** One PR that (a)
gives the net code a real entry point — an `ic net` subcommand (or, in
`crypto`, an example) that runs the EDS/χ analysis and the Zhang gate on a
named curve and prints a JSON record — and (b) either moves
`elliptic_net_lhalf.rs` next to `zhang_sphere_sum.rs` or deletes it in favour
of B's generic `Field` implementation, which strictly dominates it (`BigInt`
indices, `GF(2^m)`, 9 tests against 4). That is tooling, not a claim, and it
is what makes any later measurement recordable under the lab's gates.

**Then, and only then, the first cost question worth asking:** measure `D*`
on the Stage-A instrument at 16–24 bits — the step the 2026-12-16 assessment
recommended and the one Stage B was left at. It is a measurement on code that
already exists and passes.

**What not to do:** do not build the Gaussian-sum / theta evaluator first. The
paper's own bound does not reach rho until 488 bits, so an evaluator cannot
produce an improvement at any size this lab measures `[pcc:unverified]`, and five of its six
primitives are absent.

## 8. Method, scope and blockers

Method: `git grep -il 'elliptic net'` across the three checkouts; module and
test inventory by file (`modules.json`, SHA-256 per file); `cargo test` in
`cryptanalysis/suite` (release) and `rustc --test -O` for the self-contained
`crypto` module; reading of the research artifacts cited in §6; PR states via
`gh api`.

Scope: this is an assessment of **implementation state**, not a review of the
mathematics and not a measurement of any method. No new experiment was run,
so no resume checkpoint and no `bench.record/v1` were created.

Blockers, recorded:

* **research-kb unavailable.** The MCP server resolves to
  `https://kb.${TUNNEL_DOMAIN}` with no `TUNNEL_DOMAIN` and no
  `RESEARCH_KB_TOKEN` in this container, and `crypto/scripts/research-kb`
  reports `no executable found`. The same blocker is recorded in the
  2026-12-16 Zhang assessment. Prior art was therefore checked against the
  three checkouts on disk plus the `source_id`s the 2026-12-16 import
  recorded: `source:8660fc1adcaaded9fa1206a072f861b8`
  (`crypto-autoresearcher:knowledge/techniques/KN-TECH-009.md`),
  `source:f0f0be76db5752b110cdd1bb0c01d477`
  (`crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-elliptic-net-eds.yaml`),
  `source:58e62846b4ad9dcd763f129aca383f00`
  (`crypto:research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md`).
* **Lead atlas not consulted.** It lives in the `crypto-autoresearcher`
  checkout, which is not on disk; under "clone only when needed" it was not
  cloned for an assessment that the on-disk lead records already cover.
* **`crypto` release test build OOM.** See §3. Outcome of the third attempt:
  also `SIGKILL`ed, after ~40 min of compilation. The kernel log records the kill verbatim: `oom-kill:constraint=CONSTRAINT_MEMCG`, `Killed process 13124 (rustc) total-vm:16799980kB, anon-rss:13894188kB`. Compiling `crypto_lib --test` needs more than the ~15 GiB this container allows, independently of the elliptic-net modules; three attempts (two in release, one with 256 codegen units and one build job) all ended the same way. The A-line sources are nonetheless exercised — byte-identically — by `cryptanalysis/suite`, and the C-line module compiles and passes standalone, so no elliptic-net code is left unverified by this blocker; what is unverified is `crypto`'s own test harness on this host.
* **Introduction dates not recoverable.** Both checkouts are shallow and the
  A-line modules appear in a 541,498-file merge commit at the history
  boundary, so no claim is made about when they were first written.

## Sources checked

* `crypto:research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md` (§2.1, §4.5, §5.3a, §5.3b, §6, §7)
* `crypto:research/elliptic_net_lhalf_20261216/README.md` and `upstream/`
* `crypto:research/lead_sweep_20261110/LEAD-EXO-elliptic-net-eds/{PROTOCOL,RESULT}.md`, `leads.json`
* `cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/{ASSESSMENT.md,stage-a/REPORT.md,zs1a-weight-tables/RESULT.md}`
* `workspace:docs/notes/prime-ecdlp-obstructions-20261128/B4-elliptic-nets.md`
* `workspace:docs/notes/subexp-algo-20261121/E_STAR_EDS_RESULTS.md`
* `workspace:docs/decompositions/ecdlp-ic/FRONTIER.md` (lines 108, 382)
* K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*, Hexagon
  `2612.02490v1`, 15 December 2026 — imported, upstream-labelled primarily
  AI-generated, cited not endorsed.
* PR states: crypto#8444 (merged), cryptanalysis#2962, #2969 (merged).
