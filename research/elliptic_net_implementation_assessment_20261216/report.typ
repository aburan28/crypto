#set page(paper: "a4", margin: (x: 1.9cm, y: 2.0cm), numbering: "1 / 1")
#set text(font: ("DejaVu Sans",), size: 9.4pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.6pt, weight: "bold", it.body))
#show raw: set text(font: ("DejaVu Sans Mono",), size: 8.2pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[The state of the elliptic-net implementation for ECDLP]
  #v(0.25em)
  #text(size: 9.4pt)[Study `elliptic-net-implementation-assessment-20261216` · assessed 2026-12-16]
  #v(0.1em)
  #text(size: 9.4pt)[`crypto` @ `3425de82ee` · `cryptanalysis` @ `278ba848c` · `workspace` read-only]
  #v(0.1em)
  #text(size: 8.6pt, style: "italic")[Assessment only: no new algorithm, no measurement of an attack, no leaderboard row, no benchmark record. Everything below is `[pcc:unverified]` — one host, one session, no independent replay.]
]

= 1. Verdict

The lab has *three separate elliptic-net code lines, 6,370 source lines in all, and every one
of them builds and passes its tests at toy scale*; what it does not have is any path from them
to an ECDLP cost.

- *A — the structural EDS instrument* (`eds_residue.rs`, `eds_tate.rs`, `eds_net.rs`,
  `eds_mov.rs`; 3,438 lines, 32 tests, duplicated in both repositories) is complete for the
  questions it was built for and was re-verified here: 32/32 tests pass in 1.47 s. EDS, rank of
  apparition, Legendre character and its period laws, the rank-2 net and its zero lattice, the
  net#sym.arrow.l.r Tate-pairing bridge at any embedding degree, and an end-to-end MOV break on a
  supersingular curve.
- *B — the Zhang $L[1\/2]$ search layer* (`zhang_sphere_sum.rs`, `zhang_weight_tables.rs`;
  2,193 lines, 12 tests, `cryptanalysis` only) is the most capable net code in the lab: a generic
  `Field` trait with $"GF"(2^m)$ up to $m = 192$ (the real ECC2K-130 field included) and `BigInt`
  indices. 12/12 tests pass in 7.86 s. It implements *Sections 3–4 of the preprint only*, and
  evaluates every sphere sum by *brute-force enumeration*: a falsification instrument, not the
  algorithm.
- *C — an independent toy port* (`elliptic_net_lhalf.rs`; 739 lines, 4 tests, `crypto` only,
  added 2026-12-15/16 in crypto\#8444) re-implements parts of the same two sections at `u64`
  width, characteristics 2 and 3 included. 4/4 tests pass. It overlaps B and knows nothing
  about it.

Three things are missing, in rising order of difficulty: *no CLI entry point* (the `ic` tool has
no `eds`/`net` subcommand — every run is a unit test or an example); *no fast evaluator* for the
Zhang route (six primitives, none present in any repository); and *no relation-generation route
into index calculus at all* — on the `ecdlp-ic` frontier the presentation
`division-polys-eds` is recorded `killed`, and the lab's own sweep measured the only implemented
locator (the net zero test) at a log-log slope of 1.11 against BSGS's 0.43.

The honest reading: *the elliptic-net work in this lab is instrument-grade and
research-complete for the structural questions, and pre-instrument for the cost questions.*
Nothing here is a step toward beating rho, and nothing here claims to be.

#figure(
  image("figures/pipeline.svg", width: 100%),
  caption: [What is implemented (solid), partial (orange) and absent (dashed), by code line.
  Test counts are tests that ran and passed on this host on 2026-12-16.],
)

= 2. What exists, module by module

#table(
  columns: (auto, auto, auto, auto, auto, 1fr),
  align: (center, left, left, right, right, left),
  stroke: 0.4pt + luma(140),
  inset: 4.5pt,
  table.header([*Line*], [*Module*], [*Repo*], [*Lines*], [*Tests*], [*Scale limit*]),
  [A], [`eds_residue.rs`], [both (identical)], [1,769], [20],
    [values are `BigUint`, but `analyze()` asserts $p$ fits in `u64` and runs `for j in 1..=p` → practical $p$ is thousands],
  [A], [`eds_tate.rs`], [both (identical)], [856], [5], [toy `u64` fields],
  [A], [`eds_net.rs`], [crypto 529 / ca 534], [529], [4], [`u64` with `u128` products; full $(a,b)$ grid → $O(G^2)$ memory],
  [A], [`eds_mov.rs`], [crypto / ca], [284], [3], [supersingular toy curves],
  [B], [`zhang_sphere_sum.rs`], [cryptanalysis], [1,862], [9], [`F2m` $m <= 192$, `Fp` $p < 2^32$; sums by brute force],
  [B], [`zhang_weight_tables.rs`], [cryptanalysis], [331], [3], [exact modular rank; small $B$, $h$],
  [C], [`elliptic_net_lhalf.rs`], [crypto], [739], [4], [`u64`; `Curve::order()` enumerates $F_p$],
)

*Duplication.* `eds_residue.rs` and `eds_tate.rs` are byte-identical across the two
repositories (SHA-256 `9868744a2fe8…`, `262383d3eb0f…`); `eds_net.rs` and `eds_mov.rs` differ
only in a `gcd` helper and two attributes. B exists only in `cryptanalysis`, C only in
`crypto`, and B and C implement overlapping parts of the same preprint with no shared code.
`elliptic_net_lhalf.rs` has no example and no runner: it is reachable only from `cargo test`.

#figure(
  image("figures/inventory.svg", width: 100%),
  caption: [Module sizes (left) and declared `#[test]` count against tests that passed in this
  session (right). Duplicate copies are shown separately; "not run here" marks the `crypto`
  copies, whose in-crate test build is blocked (§4).],
)

= 3. Which ECDLP routes this code can and cannot drive

#table(
  columns: (auto, auto, 1fr),
  align: (left, left, left),
  stroke: 0.4pt + luma(140),
  inset: 4.5pt,
  table.header([*Route*], [*State*], [*Cost reality*]),
  [Zero-lattice / EDS-residue log recovery], [implemented, test-verified],
    [the locator is one group-law zero test, so a net sieve is $Theta(N)$. `LEAD-EXO-elliptic-net-eds` measured slope 1.109 (sieve) vs 0.427 (BSGS), ratio 7.95 → 203.1 over $N = 1\,382 → 136\,953$. An instrument, never an attack.],
  [$chi$-pattern (Legendre) localisation], [implemented, test-verified],
    [pins $k$ up to $plus.minus$ in $~log_2 m$ bits, sign resolved iff $p equiv 3 (mod 4)$; refuted as a distinguisher, bias $prop 1\/sqrt(m)$. Information-tight, algorithmically inert.],
  [Net-pairing transfer (MOV / Frey–Rück)], [implemented end to end],
    [a known break on supersingular and small-embedding-degree curves; the net re-derives Miller, it does not add a transfer.],
  [Zhang sphere-sum search], [Sections 3–4 confirmed],
    [Stage A: 0 support violations in 1,666,688 exhaustive weight evaluations; order and least log recovered 21/21; shifted-table control failed 16/16. With brute-force sums the cost is the sphere size; the paper's own bound with $D^* = 1$ is $2^168$ at 256 bits against rho's $2^128$, first below rho at *488 bits*.],
  [Index-calculus relations from nets], [*no code anywhere*],
    [`decomp.presentation.division-polys-eds` is `killed` on the `ecdlp-ic` frontier; the `E_STAR_EDS` desk screen is `FAIL_SCREEN`.],
)

= 4. What was verified here, and the one blocker

```
# cryptanalysis/suite, release profile
cargo test --release --lib -- cryptanalysis::eds
  -> 32 passed; 0 failed; 4,511 filtered out; finished in 1.47s
cargo test --release --lib cryptanalysis::zhang
  -> 12 passed; 0 failed; 4,531 filtered out; finished in 7.86s
# crypto, the self-contained module (0 `crate::` references)
rustc --test -O src/cryptanalysis/elliptic_net_lhalf.rs && ./lhalf_test
  -> 4 passed
```

*Blocker.* `crypto`'s own `cargo test --release --lib` could not be completed on this host: the
single `rustc --crate-name crypto_lib … --test` invocation at `opt-level=3` was `SIGKILL`ed by
the container's 15 GiB memory limit (twice; once alone). This is the open thread the 2026-12-16
session log left. The modules are not at fault — the identical A-line sources compile and pass
inside `cryptanalysis/suite`, and the C-line module is self-contained. Third attempt, with
`--config profile.release.package.crypto.codegen-units=256` and `CARGO_BUILD_JOBS=1`:
also `SIGKILL`ed. The kernel log records `oom-kill:constraint=CONSTRAINT_MEMCG`, `Killed process 13124 (rustc) total-vm:16799980kB, anon-rss:13894188kB`: compiling `crypto_lib --test` needs more than the ~15 GiB this container allows, independently of the elliptic-net modules. No elliptic-net code is left unverified by this — the A-line sources are exercised byte-identically in `cryptanalysis/suite` and the C-line module passes standalone; what is unverified is `crypto`'s own test harness on this host.

= 5. Gaps, in the order an implementation would hit them

+ *No CLI surface.* `suite/src/cli/tools/ic/` has no `eds`, `net` or `zhang` subcommand;
  `crypto/src/bin/` has none either. Nothing can be driven by `lead_sweep.py`, a task card or a
  bench record. Cheapest gap to close, and it blocks every measurement.
+ *Toy-only entry points.* The value layer is arbitrary-precision; every analysis entry point is
  `u64` and linear in $p$. Running the A line at 32-bit sizes needs new entry points, not new
  mathematics.
+ *Three code lines, no shared core.* Any future work pays the cost three times.
+ *No evaluator for the Zhang route.* Absent from all three repositories: Stange's general net
  over a lifted ring; a truncated-series ring to degree $K <= D^* Y^2$; the nodal degeneration
  and integral Tate formulas; Weil-representation weight tables (B's `zhang_weight_tables.rs` is
  the first piece); interpolation over $R$ with integer reconstruction; lattice Gaussian sums,
  which need arbitrary-precision real/complex arithmetic that no lockfile has.
+ *The hidden constant.* $D^* = 2^(O(sqrt(n)))$ is unquantified; until it is measured no cost
  statement about the Zhang route means anything.
+ *No benchmark record and no validation-gate row* — correct, because nothing here claims a
  speed-up.

= 6. Research standing around the code

- `RESEARCH_EDS_RESIDUE.md` §6 — the handle is real and rigidly structured, *information-tight
  but algorithmically inert*; the residue-bias distinguisher is refuted; for $Q = [k]P$ the 2-D
  net is a rank-1 reparametrisation, so it opens nothing.
- `B4-elliptic-nets.md` — *OPEN-CONDITIONAL*. The cocycle branch rests on the unproved premise
  `H-cocycle`: no shortcut for evaluating $(W_P (k), W_P (k+1)\/W_P (k))$ below ECDLP cost.
  Nothing in the code base proves or disproves it.
- `E_STAR_EDS_RESULTS.md` — `FAIL_SCREEN`: forecloses net DLOG relations, the Somos sieve, short
  EDS annihilators, EDS period mod $p$, division-poly value collisions below birthday.
- `LEAD-EXO-elliptic-net-eds` — `open_next_step`: "a target-specific *nonlinear* locator outside
  the closed Hankel/translated-block class", which no code in the lab attempts.
- `zhang-l-half-sphere-sums-20261216` — Stage A *confirmed*; ZS-1a *kills the short-weight-table
  lever at the exponent level* ($H_min prop B^1.97$ at $h = 2$) while recording a 110–120#sym.times
  constant-factor gain.

= 7. Recommended next step

*Close the CLI gap first, and fold C into B.* One PR that (a) gives the net code a real entry
point — an `ic net` subcommand (or, in `crypto`, an example) that runs the EDS/#sym.chi analysis and
the Zhang gate on a named curve and prints a JSON record — and (b) either moves
`elliptic_net_lhalf.rs` next to `zhang_sphere_sum.rs` or drops it in favour of B's generic
`Field` implementation, which strictly dominates it. That is tooling, not a claim, and it is
what makes any later measurement recordable under the lab's gates.

*Then the first cost question worth asking:* measure $D^*$ on the Stage-A instrument at 16–24
bits — a measurement on code that already exists and passes.

*What not to do:* do not build the Gaussian-sum / theta evaluator first. The paper's own bound
does not reach rho until 488 bits, so it cannot produce an improvement at any size this lab
measures, and five of its six primitives are absent.

= 8. Scope, method and blockers

Method: `git grep -il 'elliptic net'` across the three checkouts; module and test inventory per
file with SHA-256 (`modules.json`); `cargo test` in `cryptanalysis/suite` and `rustc --test -O`
for the self-contained `crypto` module; reading of the research artifacts in §6; PR states via
`gh api`. No experiment was run, so no resume checkpoint and no `bench.record/v1` were created.

Blockers: *research-kb unavailable* (the MCP URL resolves to `kb.$TUNNEL_DOMAIN` with no
`TUNNEL_DOMAIN` or `RESEARCH_KB_TOKEN`; `scripts/research-kb` reports `no executable found`) —
prior art was checked against the three checkouts plus the `source_id`s recorded by the
2026-12-16 import (`source:8660fc1a…`, `source:f0f0be76…`, `source:58e62846…`); the *lead atlas*
lives in `crypto-autoresearcher`, not cloned, and the on-disk lead records cover the question;
the *`crypto` release test build OOM* of §4; and *introduction dates are not recoverable* —
both checkouts are shallow and the A-line modules appear in a 541,498-file merge at the history
boundary, so no claim is made about when they were first written.

#v(0.6em)
#text(size: 8.4pt)[Full report with every citation: `ASSESSMENT.md` in this directory. Paper:
K. Zhang, _Elliptic Curve Discrete Logarithms in $L[1\/2]$ Time_, Hexagon `2612.02490v1`,
15 December 2026 (upstream-labelled primarily AI-generated; cited, not endorsed). Equivalence
background: Lauter–Stange, EDS-Residue / EDS-DL equivalent to ECDLP up to sub-exponential time —
cited, not re-proved here.]
