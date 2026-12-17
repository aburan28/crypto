# Protocol: SAT encodings of multiplication mod p on the frozen prime-field decomposition systems

Written 2026-12-15, before any timed SAT run of this study. Branch
`opencode/prime-field-sat-encoding-variants-20261215`, PR #8436. Encoder:
`examples/prime_field_sat_encoding_variants.rs` (Rust). Runner: `run.sh` in
this directory. Everything here is the author's own `[pcc:unverified]`.

## Question

PR #8312 (`research/prime_field_sat_crosscheck_20261214/`) ran five SAT
solvers on 38 frozen prime-field point-decomposition systems with one
bit-level encoding of arithmetic modulo the system's prime; 69 of 190 runs
returned a verdict within 1800 s, all correct. Is that hardness a property
of the encoding of field multiplication? This is an encoding comparison on
fixed systems with fixed solvers. It ranks no solver and draws no
algorithmic conclusion about index calculus.

## Systems, references, checks (reused from #8312, unchanged)

The 38 systems of #8312 (`research/prime_field_sat_crosscheck_20261214/
manifest.jsonl`): family T (the two `p = 17` controls), family A (12
`S₃(x_R; X, Y)` systems, factor base 6, 16/20/24 bits, targets `k = 1..4`),
family B (24 `S₄` interval-base cells at `p = 1021, 4093, 16381, 65521`).
The polynomial construction, the exhaustive reference verdicts and the model
checker (`verify`: the decoded point lies in the factor base and zeroes every
original equation) are the #8312 code, imported unchanged into the new
example. The baseline arm must reproduce the #8312 toy CNF byte for byte (a
unit test).

Seeds: none are drawn; no new seed is needed. Every input is a frozen
public fixture and the solvers run at their default seeds.

## Arms: encodings of multiplication mod p

Everything except the multiplication circuit is identical in all arms:
`k = bitlength(p)` bits per unknown, the unit constraint `x < p`, addition
mod `p` by ripple-carry adder and two conditional subtractions, Tseitin
variables with structural hashing.

| arm | circuit | reason for choosing it |
|---|---|---|
| `baseline` | #8312: shift-and-add from the top bit of `b`; at each of the `k` steps the accumulator is reduced by two conditional subtractions, each a (`k+2`)-bit borrow chain feeding a mux | the arm whose hardness is in question; reference point |
| `fullprod` | the full `2k`-bit product is formed first by ripple addition of the `k` partial-product rows; then `k+1` conditional subtractions of `p·2^j`, `j = k..0` | separates the sum from the reduction: the accumulator no longer passes through a compare-and-select loop, so the circuit is feed-forward and the mux/borrow chains sit only at the end. Tests whether the per-step reduction loop is what hurts |
| `wallace` | as `fullprod`, but the partial-product rows are summed by a carry-save tree of full adders (XOR and majority gates) to two rows, then one ripple addition; same final reduction | the same reduction as `fullprod` with a different adder structure: fewer auxiliary variables, more XOR gates. Tests whether the addition structure matters once the reduction loop is gone |

Correctness of every arm before timing: the circuits against integer
arithmetic for all `a, b < p` on three primes; the Tseitin clauses of each
multiplier checked on symbolic inputs for every `a, b < p`; and at the SAT
level, both solvers must return SAT with a checked witness on `toy_p17_sat`
and UNSAT on `toy_p17_unsat`, as the repository records. A run on a timed
system starts only after all of these pass.

## Solvers and limits

`minisat` (Debian build; the solver that returned most verdicts in #8312,
no preprocessing) and `kissat` 4.0.3-2 (a modern CDCL solver with
preprocessing; 11 verdicts in #8312), default options and seeds, one thread
each, one run per (system, encoding, solver): 38 × 3 × 2 = 228 runs. Time
limit 1800 s of wall time per run (`timeout -k 10 1800`), as in #8312; not
changed. Runs go through `exp compute`, at most 24 at once, on CPUs 4-31 and
36-63 only. The baseline arm is rerun in the same session rather than taken
from #8312, so that all arms share the host load; the #8312 numbers are
quoted beside it.

## What is recorded and what each outcome means

Per run: status, conflicts, decisions (the solver's own final statistics;
the last printed values on a run killed at the limit), wall time (a
practicality note; the host is shared and no isolation is claimed), and the
model check. The deliverable table gives, per (encoding, solver), the number
of runs with a verdict, the number agreeing with the reference, and the
conflicts, decisions and wall time per system.

- **SAT** counts as agree only if `verify` accepts the witness.
- **UNSAT** counts as agree iff the reference is `unsat`.
- **no finish (limit)** is no verdict; its partial statistics are kept.

Reading fixed in advance: the encoding changes the picture only if an
alternative arm returns strictly more verdicts than the baseline arm under
the same solver, with every verdict agreeing, or returns the same verdicts
at a materially smaller conflict count. If no alternative returns more
verdicts than the baseline, the result is "the multiplication encoding
tested here does not change the picture", and that is reported as such.

## Not attempted

XOR-aware input formats, proof logging, solver tuning, other solvers,
isolated timing, `ecbench`, a `bench.record/v1` record, a `benchmarks/`
entry and a dashboard update (the earlier study recorded the same gap: no
AWS credentials on this host, and a loaded shared machine).
