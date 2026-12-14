# Protocol: general-purpose SAT solvers on the frozen prime-field decomposition systems

Written 2026-12-14, before any timed SAT run of this study. Branch
`opencode/prime-field-sat-crosscheck-20261214`, PR #8312. Encoder:
`examples/prime_field_sat_cnf.rs` (Rust). Runner: `run.sh` in this directory.

## Question

The repository's notes name SAT/SMT as the one arm never measured on
prime-field decomposition systems
(`research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md`,
section 5; `problems/primo-prime-field-theory-gap.md`). Does a
general-purpose CDCL SAT solver, on a plain bit-level encoding, reach the
verdict the repository's engine reaches on the same toy systems, and at what
conflict count? This is a solver comparison. It ranks no solver against another and it
draws no algorithmic conclusion; the counted units are not comparable across
solvers.

## Systems (frozen public fixtures; nothing is generated at random here)

| family | systems | source of the fixture | reference verdict |
|---|---|---|---|
| T | `toy_p17_sat`, `toy_p17_unsat` | `research/prime_field_smt_20261005/instances/` (`p = 17`, `a = b = 2`, target `x = 13` with `x < 4`, resp. `x = 3` with `x < 1`); `S₃(x_R; X, Y)` plus the membership polynomial of `{0, …, x_bound − 1}` | repository record (planted SAT; complete UNSAT) and exhaustive enumeration |
| A | `s3_fb6_b{16,20,24}_k{01..40}`, 120 systems | `examples/semaev_root_vs_groebner_bench.rs`: `a = −3` curves, factor base of 6 points, targets `[k]G`, `k = 1..40`; `S₃(x_R; X, Y)` plus two degree-6 membership polynomials | repository record (per size: 1 decomposable, 39 refuted by `groebner_f4`) and exhaustive enumeration over the 36 pairs |
| B | `s4_interval_p{1021,4093,16381,65521}_cs*_ts*`, 24 systems | `research/prime_field_leads_20261031/L2b_dreg_trajectory` (real arm), instance seeds `(curve_seed, target_seed)` reproduced from the frozen generator: `p = 1021, 4093` with `cs = 1, 2`, `p = 16381, 65521` with `cs = 1`, `ts = 1..4`; `S₄(x₁, x₂, x₃; x_R)` plus three membership polynomials of the interval base (`N = round(p^{1/3})`) | repository record (msolve F4 rows in `rerun_20261101/L2b/results/cells.csv`), the repository's own engine `f4_fp::solve` run here with a 1800 s budget, and exhaustive enumeration over the `N³` triples |

Not attempted in this run: the PKM Kummer-tower cells of
`research/notes/index-calculus/PRIME_FIELD_IC_CLOSURE_20261112.md` section 4.
Their systems are not committed as files (`finish/pkm-msolve/runs/` is absent
from the tree; only the Python generator and an index of hashes are), so
loading them needs that generator plus a parser for its msolve output.

## Encoding

Every unknown is `k = bitlength(p)` bits with the unit constraint `x < p`.
Addition and multiplication modulo `p` are bit-level circuits (ripple-carry
addition; shift-and-add multiplication with one conditional subtraction per
step); every gate output is a Tseitin variable, shared by structural hashing.
Each equation of the system is evaluated with those circuits and its value is
asserted to be zero. The polynomials come from the library
(`semaev_prime_poly::Curve::summation_poly`, membership polynomials formed as
`∏(X − v)`), not from new algebra.

Encoder checks (`cargo test --release --example prime_field_sat_cnf`): the
circuits against integer arithmetic for all `a, b < p` on three primes; the
Tseitin clauses against an exhaustive enumeration of the auxiliary variables;
the L2b instance parameters against the committed `instances.jsonl` line; the
toy controls against the group law and the recorded verdicts; family A against
the recorded one-decomposable-per-cell count; the dense `S₄` against the
library's recursive definition.

## Solvers and limits

`cadical` 2.1.3, `kissat` 4.0.3-2, `cryptominisat5` 5.11.21, `minisat`
(Debian build), `picosat` 965; all at their default options and default seeds,
one thread each, one run per (system, solver). Time limit: 1800 s of wall time
per run (`timeout -k 10 1800`). Runs go through `exp compute`, at most 40 at
once. The repository's engine on family B: `f4_fp::solve`, grevlex, degree
bound `4N + 8`, budget 1800 s, one process.

Seeds: none are drawn. Every input is a frozen public fixture and the encoder
and the solvers are run at their defaults, so no seed manifest is needed under
`isogeny-labs/experiment-seeds/v1`.

## What each outcome means

- **SAT** — the solver printed a witness. It counts as *agree* only if
  `prime_field_sat_cnf verify` checks that the witness satisfies every
  original equation and lies in the factor base; otherwise *disagree (bad
  model)*.
- **UNSAT** — the solver reported unsatisfiability. It counts as *agree* iff the
  reference verdict is `unsat`; against a `sat` reference it is *disagree*.
- **no finish (limit)** — the solver was killed at 1800 s. No verdict; the
  correctness column reads *no verdict*. Its partial statistics are kept in
  the raw log. A timeout is not evidence of either answer.
- **engine undetermined** — `f4_fp::solve` reached its degree bound or budget.

Recorded per row: status, conflicts and decisions as the solver's own final
statistics give them (`NA` when the solver prints none), wall time as a
practicality note, model verification. Wall time is not the metric (AGENTS.md
§6); conflicts and decisions are the counted units, and they are not
comparable across solvers, only within one solver's column.

## Stop rules

Stop a cell on a model mismatch (a witness the checker rejects) and report the
encoder as defective before reading any timing. Keep every log, including
timeouts. No run is repeated to replace its recorded number.

## Amendment 1 (2026-12-14, before the timed runs)

- Family A is reduced from 120 to 12 systems: targets `k = 1..4` of each
  size. The decomposable target of each cell is among them (the encoder test
  asserts it). Reason: in a 120 s smoke run on `s3_fb6_b16_k01` none of the
  five solvers finished, so 600 runs could not fit the session; the cell's
  recorded aggregate (40 targets, 1 decomposable, 39 refuted) is still the
  reference for the 12 systems run.
- The encoder's XOR gate sharing had a sign error found by the smoke run (the
  toy SAT control came out UNSAT); it is fixed and covered by a test
  (`xor_cache_normalization_keeps_the_value`). The toy control is now SAT with
  a model the checker accepts (`[3, 0]`).
- Families are run in the order B, T, A so that the systems most likely to
  finish are not queued behind the 1800 s limits.
