# Protocol: SAT-guided guess for the frozen prime-field decomposition systems

Frozen 2026-12-15 (UTC) before any measurement of this study. Branch
`opencode/sat-guided-guess-20261215`, PR #8437, Conductor task T-873. Seed
manifest: `seed-manifest.json` in this directory. Results are the author's own
and are labelled `[pcc:unverified]`.

## Question

One way to lower a Gröbner solver's cost on a point-decomposition system is
to guess: fix one variable before running it. The companion study (#8345,
`research/learned_guess_control_20261214/`) asks whether a learned model picks
the variable better than a hand-made rule or a random pick, on binary systems.
This study is a different predictor for the same question on prime-field
systems: **does the SAT solver's own search, on the SAT encoding of the same
system, pick a variable whose guess costs the engine less than a random
variable's guess?** The learned-model arm is not run here.

## Systems

The frozen public fixtures of PR #8312, unchanged, with the encoder's
exhaustive enumeration as the reference answer:

| family | systems | unknowns | factor base per unknown |
|---|---|---|---|
| T | `toy_p17_sat`, `toy_p17_unsat` (`p = 17`) | 2 | see `examples/prime_field_sat_cnf.rs` |
| A | `s3_fb6_b{16,20,24}_k{01..04}` (12) | 2 | 6 values |
| B | `s4_interval_p{1021,4093}_cs{1,2}_ts{1..4}`, `s4_interval_p{16381,65521}_cs1_ts{1..4}` (24) | 3 | `N = 10, 16, 25, 40` values |

Nothing is generated; the SAT encoding is the one of #8312 (`encode`).

## What a guess is, and how it reaches the engine

A guess is `x_i := v` for one unknown `i` of the system and one value `v`. It is
passed to the engine by substituting into the system: every polynomial is
evaluated at `x_i = v` (each term multiplied by `v^{e_i}`), variable `i` is
dropped, and `f4_fp::solve` runs on the specialised system with `n_vars − 1`.
The engine itself is not changed; it already specialises internally in its
substitution tree, but its public entry point takes no fixed variable, so the
substitution is done by the caller (`specialise_guess` in the example, tested
against the exhaustive answer).

**Values guessed.** `v` runs over the factor base of unknown `i` (`domain[i]`).
A value outside the base contradicts the membership polynomial alone and needs
no Gröbner run; the report checks this on one system by also running all
`p` values once and comparing the totals.

**Cost of a guess** of unknown `i` on a system: the sum over `v` in the base
of `field_ops` of the specialised solve. The counted unit is the engine's
`field_ops` (`F_p` multiplications in row reduction, summed over the F4 runs of
the substitution tree), the unit #8312 reports. This is the cost to decide the
system completely by guessing, not the cost of one lucky branch. Each solve
uses the options of #8312's `engine` subcommand: grevlex, degree bound
`4N + 8`, budget 1800 s.

## SAT probe and the rule for the variable (fixed before any run)

- Solver: `kissat` (the installed build, version recorded in the raw log),
  default options and default seed 0, one thread, on the DIMACS file of the
  system written by `prime_field_sat_cnf cnf`.
- Budget per system: `--conflicts=20000 --time=60`, whichever comes first
  (plus a hard `timeout` of 120 s); `--no-binary --flushproof=1` so the
  partial proof survives the limit.
- Statistic: every added line (`a`, or a line with no marker) of the partial
  DRAT proof is a clause the solver added. For unknown `j`, `hits[j]` is the
  number of those lines containing at least one literal of a bit of `j`
  (bits `bits[j]` from `encode`); `occ[j]` is the total number of such
  literals. A bit of `j` is DIMACS variable `bits[j][b]`.
- **Rule (SAT arm): guess the unknown with the largest `hits`; ties go to the
  larger `occ`, then to the smaller index.**
- Known limitation, stated in advance: the proof also lists clauses added
  during preprocessing, which are not separated from learned clauses in DRAT.
- The probe is run before any engine run of the system and does not see any
  engine cost.

## Arms (paired by system)

- **No guess:** `f4_fp::solve` on the system as #8312 ran it.
- **SAT-guided:** the unknown picked by the rule above; its cost as defined.
- **Random:** the exact expectation of a uniform pick among the unknowns, the
  mean of the candidates' costs (no sampling, as in #8345). The per-unknown
  costs are all measured, so the table also shows the **oracle** (the cheapest
  unknown) as a reference.

## Correctness column

For each arm, the set of solutions returned (for a guessed unknown `i`, the
union over the base values, with `v` reinserted at `i`), compared with the
exhaustive enumeration of #8312. The column reads `same` when the sets are
equal, and names the mismatch otherwise. An arm that hits its budget is
reported `undetermined` and never counted as a win or a loss.

## Statistics

Paired by system: a system is a SAT win when the SAT pick's cost is below the
random expectation, a loss when above; equal costs are ties. One-sided exact
sign test on the wins against losses. With 38 systems the test is descriptive;
no p-value is claimed as confirmation.

## What each outcome means (fixed in advance)

- **SAT-guided lowers the cost at these sizes:** the sign test is significant
  at p ≤ 0.05 with more wins than losses.
- **No detected effect:** otherwise. A statement about these systems and this
  rule only.

## Resources

One thread per engine run and per SAT run, through `exp compute`, at most 4
processes at once; never on CPUs 0-3 or 32-35. A run that is killed is
recorded as such and not replaced.

## Sources checked (KB)

`research-kb` revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed
2026-11-20. Queries: "guessing variable Gröbner point decomposition SAT solver
heuristic", "learned clause activity guide variable fixing Gröbner decomposition
system", "prime field summation polynomial S4 guess variable f4_fp", "SAT
encoding prime field decomposition cross-check". No indexed source addresses
SAT-search-guided guessing; the nearest are
`crypto:research/notes/index-calculus/RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY.md`
(`source:a6d2354c9c7af5dd926c26eea574a3e7`) and the leads note
`crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md`
(`source:b8a0363e69a4818c7367109a291154b3b`), which supply the systems and
the SAT/SMT context only. The index predates #8312 and #8345, which were read
in the repository. No novelty claim is made.
