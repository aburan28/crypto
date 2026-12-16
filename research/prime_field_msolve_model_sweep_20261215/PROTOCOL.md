# Protocol: msolve model sweep (prime and base-size ladder)

Written and committed before the first msolve run of this study. All
outcomes recorded under it are the session's own and unverified
`[pcc:unverified]`.

## Question

PR #8314 ran the nine coordinate-model systems of
`examples/gb_cas_export.rs` over `F_1019` with a two-element factor base and
read a largest msolve degree step of 5 or 6 for eight models and 16 for
`quotient-w-raw-norm`. Does any model keep a lower solving degree than the
others as the prime or the base size grows?

## Systems

The same nine models as `gb_cas_export coordinate` (eight with the planted
relation `[9]G + [27]G = [36]G`, one unsatisfiable control), exported by the
new `gb_cas_export coordinate-sweep` subcommand from this branch:

- curve `v^2 = u^3 + 5u^2 + u` over `F_p`;
- factor base `{[s]G : s in the base scalars}`, which always contains `9` and
  `27`; each factor-base constraint is the product over the base in the
  model's coordinate, so its degree is the base size `B`;
- `G` is the first lifted point of the curve for which all points used are
  affine and non-exceptional and the base points have distinct coordinates.
  No subgroup is selected. At `p = 1019`, `B = 2` this gives a different
  input from the qualification fixture of #8314 (whose `G` generates the
  order-251 subgroup); the fixture itself is exported by the unchanged
  `coordinate` subcommand and its input hashes are compared with #8314's.
- the control target is the first `[s]G`, `s >= 37`, that no sign-identified
  pair of base points sums to; inconsistency is checked by enumeration in
  the exporter's test.

## Ladder (fixed before the run)

Prime ladder, `B = 2` (base scalars `9,27`):

| step | p |
|:--|--:|
| P1 | 1019 |
| P2 | 2029 |
| P3 | 4099 |
| P4 | 8209 |
| P5 | 16427 |

Base-size ladder at `p = 1019`:

| step | B | base scalars |
|:--|--:|:--|
| B2 | 2 | 9, 27 |
| B3 | 3 | 9, 27, 1 |
| B4 | 4 | 9, 27, 1, 2 |
| B6 | 6 | 9, 27, 1, 2, 3, 4 |
| B8 | 8 | 9, 27, 1, 2, 3, 4, 5, 6 |

Steps P1 and B2 are the same instance and are run once. That is 9 distinct
instances, 81 systems. If the largest step of a ladder finishes well inside
the limit, no further step is added: the ladder is fixed here.

## Run

- `msolve -f <input.ms> -o <out> -v 2 -t 1`, one thread, run one at a time
  through `exp compute`, 30-minute limit per system (`run_one.sh`).
- msolve binary: the one first on `PATH` (`msolve --version` printed
  `0.11.0`), SHA-256 recorded in the run directory. This is a different
  binary from #8314's `/usr/bin/msolve` (Debian `0.9.4-2`); its numbers are
  compared with #8314's only on the fixture inputs, and a difference is
  reported as a difference between binaries, not read further.
- Input SHA-256 of every `.ms` file recorded before the first run.

## Read-outs

Per system: finished or not (exit status), largest degree step among the F4
rounds msolve reports, largest matrix dimensions (`max. matrix data`), number
of solutions or unit ideal.

## What each outcome means

- **Largest degree step identical across a ladder for every model:** the
  solving degree of these two-term systems does not depend on that size
  parameter at the sizes run; no model separates.
- **A model's largest degree step rises with the base size while another's
  does not:** the models separate with base size at these sizes; recorded as
  such, without a claim about larger sizes or about cost.
- **A system does not finish in 30 minutes:** recorded as unfinished with its
  last completed degree step and matrix; no solving degree is reported for
  it and the limit is not raised.
- **msolve's answer differs from the designed outcome** (a control that is
  satisfiable, or a planted system with no solution): recorded as a defect
  of the input or of this protocol's construction and investigated before
  any reading of degrees.

Wall time is a practicality note on a shared, unisolated host. No speed-up [pcc:unverified],
no cost ranking of models and no ECDLP statement is made.

## Seeds

No randomized step: the inputs are deterministic functions of the ladder
parameters, and msolve's output is its basis for the fixed input.

## Sources checked (KB)

`research-kb` revision `d47bbc4827ae4884b5df841f6110b2f2`, last refresh
2026-11-20. Queries: "msolve solving degree coordinate model decomposition
system" (2 hits; `RESEARCH_PRIME_FIELD_LEADS_20261031` on solver charging),
"\"solving degree\" \"coordinate\" Semaev summation polynomial Weil descent"
(5 hits; `KR-IC-58213c`, last-fall degree of Weil descent systems, about
extension fields), "msolve cross-check gb_cas_export coordinate" (session
log 2026-10-29). No indexed source compares coordinate models by solving
degree at growing size; the repository's record for these nine systems is
PR #8314, one prime and one base size.
