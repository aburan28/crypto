# Reciprocal-quartic sector result

Protocol: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008`

Decision: `RECIPROCAL_SECTOR_COVERAGE`

Source freeze: `97b27a8eb5c9c64335325a7a0b8f9b4b6c51a80d`

## Construction

Let `mu_n` be the `n`th roots of unity in `F_p`. After removing the
self-inverse roots, the candidate partitions the remaining roots into orbits
`{u,u^-1}` and combines two orbits. Its quartic therefore has roots

`u, u^-1, v, v^-1`

and is reciprocal. The candidate evaluates `C(2,2)=1` quartic at `n=5` and
`C(4,2)=6` quartics at `n=10`, rather than the complete 5 and 210 quartics.
For each quartic it uses Protocol 005's normalized exact inversion of

`A(x)^2 - (x^3 + a*x + b) B(x)^2 = -(x-r) q(x)`

and replays any recovered four-point witness against the target.

The control deterministically shuffles the same non-self-inverse roots into a
perfect matching and sends all two-pair unions through the identical pipeline.
Every `n=10` shuffled matching differs from the inverse matching. At `n=5`,
all perfect matchings have the same four-root union, so that stratum is an
explicitly degenerate control.

## Exact results

The two 24,570-byte producer outputs are byte-identical at SHA-256
`ba223d7e3346bbe5c6b8aa9860890912e7ea0f7d31f8b7b60a3efcca9bbc9b42`.

| p | n | arm | complete witnesses | reciprocal | shuffled |
|---:|---:|:---|---:|---:|---:|
| 31 | 5 | fresh | 3 | 2 | 2 |
| 31 | 5 | planted | 4 | 0 | 0 |
| 31 | 10 | fresh | 41 | 0 | 3 |
| 31 | 10 | planted | 55 | 2 | 2 |
| 61 | 5 | fresh | 0 | 0 | 0 |
| 61 | 5 | planted | 3 | 1 | 1 |
| 61 | 10 | fresh | 45 | 0 | 0 |
| 61 | 10 | planted | 45 | 0 | 2 |
| 101 | 5 | fresh | 0 | 0 | 0 |
| 101 | 5 | planted | 1 | 0 | 0 |
| 101 | 10 | fresh | 26 | 1 | 1 |
| 101 | 10 | planted | 32 | 1 | 1 |
| **total** |  |  | **255** | **7** | **12** |

The reciprocal candidate recalls 7/255 witnesses and 5/12 targets. The
shuffled control recalls 12/255 witnesses and 7/12 targets. Both have zero
false positives. In the nondegenerate `n=10` stratum, exact paired witness
membership is: both 1, reciprocal-only 3, shuffled-only 8, neither 232. These
are descriptive counts; witnesses inside a cell are dependent, so this panel
does not assign an independence-based significance level.

Both arms evaluate 42 quartics and make 2,702 normalized inverse trials. The
complete Protocol-005 arm evaluates 1,290 quartics and makes 82,990 inverse
trials on the same cells, an exact factor of 30.714285714285715. The one
recalled planted witness is in the degenerate `n=5` stratum.

## Verification

The separately written verifier reconstructs the curve fixtures, targets,
root orbits, deterministic shuffle, quartics, norm equations, inverse
sections, point witnesses, complete generic witness sets, aggregates, and the
decision without invoking the producer. Its receipt has SHA-256
`a71ee1c5dbb5495e17d81e86b43c898cac7e2e40144af9637b2e48f45f1d5527`.
It rejects all seven frozen mutations: target, pair, quartic, section,
witness, control hash, and decision.

The measured result satisfies the preregistered coverage rule: exact nonzero
recall, zero false positives, and fewer quartics than the complete arm. The
`n=10` reciprocal recall is lower than the single frozen shuffled control, so
this panel supplies no measured special advantage for inverse pairing.

## Scope and next experiment

This is an incomplete relation sector. It does not establish complete target
descent, scalar recovery, or an asymptotic result for arbitrary prime-field
curves. The next distinct test is a character-neutral quartic sector:
preregister root sets with product one, compare them with a frozen nontrivial
product coset of matched size, and measure whether the broader
`sum of root exponents = 0` constraint increases exact coverage without
returning to complete quartic enumeration.

## Sources checked

- [`PROTOCOL.md`](PROTOCOL.md) and [`SEEDS.json`](SEEDS.json), frozen before
  implementation output.
- Protocol 005's exact triangular inversion in
  `../primefield_ic_elliptic_normal_coefficient_solver_20261130/`.
- Protocol 004's independent elliptic-curve and generic-witness routines in
  `../primefield_ic_elliptic_normal_secant_20261130/`.

The research KB and its repository wrapper were unavailable for this task, as
recorded in the session log. Repository fallback searches did not locate this
exact sector/control experiment; that search gap is not a novelty claim.
