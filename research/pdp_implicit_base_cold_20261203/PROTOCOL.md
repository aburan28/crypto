# Implicit Kummer factor base in the cold pkm-semaev PDP path: frozen protocol

Frozen 2026-12-03, before the implementation was run on any cell. Producer
protocol, Claude Code, branch `aburan28/gallant-ptolemy-3yd9uu`, tracking PR
#6719. Workspace goal: "PDP admission gate" (workspace#333), item PDP-gate 1,
`ecdlp-ic` subproblem `fb.materialization.implicit-kummer-labels`.
[pcc:unverified]

## Question

`research/pdp_signed_pairlift_20261129/RESULTS.md` found that a cold
no-preprocessing attempt rebuilds the factor base and its indices, Ω(B) =
Ω(p^(1/4)) work at m = 4, so no change to the pair equation can reach a
p^(o(1)) cold per-attempt cost. `research/pdp_implicit_kummer_20261129` gave
an implicit exponent-label decoder for the Kummer coset `g·μ_n`, `n = 2^t`, as
a standalone check. Question: can the cold pkm-semaev Kummer path run with no
base list at all (membership through the tower equations, columns through the
decoder), and what Θ(B) steps remain?

## Θ(B) audit of the explicit cold path (code reading, before any run)

Source `main` at `4e6ef39a21`, file `src/cryptanalysis/ic_framework/`:

| step | where | per-attempt work | implicit replacement |
|---|---|---|---|
| E1 base build | `prime_tower.rs` `PrimeKummerBase::build`, `lift_abscissae` | 2^t products, sort, 2^t Legendre symbols, up to 2^t square roots, point and abscissa maps | none needed: the oracle never reads the list in implicit mode |
| E2 base check | `pkm_semaev.rs` `prepare`, Kummer branch | (1 + t)·#abscissae products over `fb.abscissa_list` | skipped: the base is defined by `(t, g)` |
| E3 V list | `pkm_semaev.rs` `build_system_with_sym`, `Prepared.v` | 2^t products | empty list |
| E4 V rank map | `Prepared.v_rank` (`HashMap<u64, u32>`) | 2^t inserts | decoder: `rank(g·ζ^j) = j`, O(t²) products per query |
| E5 leaf membership | `decompose` (`fb.x_index.contains_key`), descent DFS (`root_v_rank.contains_key`) | O(1) per query against the Θ(B) maps | decoder membership `(x/g)^n = 1` and an on-curve Legendre symbol |
| E6 sign lift | `ic_boundary.rs` `lift_abscissae` (`fb.x_index`, `fb.points`) | ≤ 2·2^m additions against base points | square roots of the m leaves, the same sign search on a witness-local base |
| E7 grid / scan fallback | `pkm_semaev.rs` `grid`, `scan`, `resgcd*` | Θ(\|V\|^2) or more | refused: counted as a refusal, the attempt stays censored |

The relation matrix outside the oracle (columns, `col_of`) is a per-run, not a
per-attempt, cost: B rows need Θ(B) total output. It is out of scope here.

## Arms

- **E (explicit):** `PrimeKummerBase::build` then `prepare` and `decompose`,
  as in `research/projective_balanced_f4_20261129`.
- **I (implicit):** an empty stub base and `base=implicit`. Allowed only with
  `membership` Kummer, `engine=f4`, `descent=1`, `grid_crossover=0`, no
  `crosscheck`, `lifts=0`, `guess=0`; anything else fails closed. The decoder
  uses the same `ζ` as E (the deterministic `primitive_two_power_root`, with
  its trials counted), so labels equal E's `v_rank` indices.

Both arms: `pkm-semaev:m=M,mode=MODE,engine=f4,descent=1,grid_crossover=0,`
`degree=D,max_nnz=1000000`, 250 ms solver budget, one fresh process per cell
and target, one CPU, 4 GiB address-space cap, 30 s wall deadline.

## Public toy fixtures

`(p, a, b, r)`: `(769, 2, 5, 751)`, `(12289, 2, 28, 12373)` (as in the balanced
study) and `(65537, 2, 25, 65371)` (first `b` with prime order for `a = 2`;
the harness recounts the order). Generator: first point with `y ≠ 0` in `x`
order. Scalar targets `[k]G`; the fixed scalar is `(20261129 mod (r − 1)) + 1`.

## Panels

- **S (cold setup ladder, no solve):** m = 4 projective balanced; `p = 769, t =
  2..8`; `p = 12289, t = 2..12`; `p = 65537, t = 2..16`. Both arms build the
  base (E) or nothing (I), then `prepare` (system build included). Observables:
  counted field products of base build, base check, V list and decoder set-up;
  Legendre symbols, square roots, map entries, list lengths; wall and peak RSS
  as diagnostics only.
- **P1/P2 (parity, m = 4 balanced projective):** `p ∈ {769, 12289}`, `t ∈ {2,
  3}`, degree cap 8 (t = 2) or 12 (t = 3), targets `k = 1..32` and the fixed
  scalar.
- **P3 (parity, m = 2 chain):** `p = 12289`, `t = 2..8`, `k = 1..16`.
- **P4 (parity, m = 3 chain):** `p = 769`, `t = 2..4`, `k = 1..16`.

No random streams. Seed manifest (`isogeny-labs/experiment-seeds/v1`): none
used; every target is fixed above. No rerolls; failures and timeouts kept.

## Outcome classes and acceptance

Each attempt is classified `relation`, `none` (F4 decided, no relation) or
`censored` (solver budget or guard stop, or a refused grid). E attempts that
returned through the grid fallback are `grid_assisted`.

- **A1 parity:** on every P cell and target, I's class equals E's, except that
  an E `grid_assisted` or `censored` attempt maps to I `censored`. Where both
  give a relation: the same leaf abscissas and signed points, E's points
  decoded give I's labels, and I's witness re-adds to the target under the
  independent group law. Zero exceptions.
- **A2 truth:** no I relation where the exhaustive reachable set
  (`decomposable_points` on E's base) says none; on I-decided attempts, I's
  class agrees with that set.
- **A3 cold setup:** I's set-up counters contain no term that grows as 2^t:
  every list length and map size is 0 and the counted set-up products match
  the decoder formula (trials · (log2 p + t) order, plus a t-entry table). On
  S, the least-squares slope of log2(set-up products) against t is reported per
  arm; E is expected near 1, I near 0.

**Kill:** I cannot run a cell because some step other than E7 needs the base
list, or any A1/A2 exception that is not censoring.

Non-claims: no relation rate, rank, solver or p^(o(1)) claim. The m = 4, t = 3
solver censoring stays (PDP-gate 2). Wall and RSS are local diagnostics, not a
performance claim, and this deterministic count check runs locally (a local
development check, not an isolab benchmark).

Sources checked: the two studies above; `research/projective_balanced_f4_20261129`;
Petit–Kosters–Messeng PKC 2016 §§3.2–3.3. research-kb: unavailable (no MCP tool
in this session; `scripts/research-kb` exits with "no executable found").

## Post-data amendment A1' (2026-12-04, after run-20261204T0013Z)

Added after the data were taken and labelled as such; the frozen text above is
unchanged and the frozen checker's output (`summary.json`) is kept beside the
amended one (`summary_amended_a1.json`).

The frozen checker marked an E attempt `grid_assisted` when
`pkm_grid_fp_mults_uncharged > 0`. That counter also carries the basis-descent
extraction products (`m_ext`), so attempts that never entered the grid were
classed `grid_assisted` in both arms (61 pairs, I's grid refusal counter 0 in
all 325 I attempts). A1' reads grid use only from I's grid refusal counter:
both arms follow the same code path up to the grid call, where I refuses and
counts, so a zero count in I means E did not enter the grid on that target
either. It adds the class `censored_relation` (a relation returned by descent
from a censored F4 run) and allows E `censored_relation` → I `censored`. Everything else in A1 is unchanged. The
checker flag is `--amended`.
