# Control-curve amendment: exclude rational two-torsion

Status: prospective and outcome-free. This add-only amendment was frozen on
2026-12-09 before a candidate source dry run or any solver call. It changes only
the small Mersenne-field structural/correctness fixtures in the complete-RCB
selector protocol. All claims remain `[pcc:unverified]`.

## Why the original fixture is inadmissible

The original protocol chose `y^2 = x^3 + 2x + 3` over F31 and F127 and required
the parsed RCB program to agree with independent affine addition on every curve
point pair. Exact enumeration gives:

| field | curve order | rational two-torsion x-coordinates |
|---|---:|---|
| F31 | 32 | 10, 22, 30 |
| F127 | 106 | 126 |

For the F31 inputs `O=(0:1:0)` and `T=(10:0:1)`, the exact pinned
`add-2015-rcb` instruction stream emits `(0:0:0)`, not `T`. The all-zero triple
is not a projective point. This is the prime-order formula's rational
two-torsion exceptional domain, and the original every-point control therefore
could not pass by construction.

This finding is a fixture rejection, not evidence against the Prime31 target:
the target curve has the already pinned odd prime order 2,147,446,831. It also
does not weaken the control to a hand-selected subgroup. The replacement keeps
the every-point-pair requirement on whole prime-order toy curves.

## Deterministic replacement

For each frozen Mersenne field `p=2^q-1`, set `a=1`, scan positive `b` in
increasing order, skip a zero discriminant, count the curve exactly, and select
the first prime order. No circuit size, topology score, SAT result, target or
witness enters this rule.

| role | q | p | a | selected b | exact order |
|---|---:|---:|---:|---:|---:|
| development + exhaustive controls | 5 | 31 | 1 | 3 | 41 |
| development + exhaustive controls | 7 | 127 | 1 | 7 | 109 |
| development | 13 | 8,191 | 1 | 5 | 8,053 |
| structural holdout | 17 | 131,071 | 1 | 25 | 131,101 |
| structural holdout | 19 | 524,287 | 1 | 9 | 524,369 |

The point-count identity is:

```text
#E(F_p) = 1 + sum_{x in F_p} (1 + chi(x^3 + x + b)),  chi(0)=0.
```

`control-curve-audit.tsv` records every rejected `b`, discriminant, exact
order, complete factorization and rational two-torsion root before each selected
row. Selected-order primality is replayed by trial division through the square
root. This bounded certificate is independent of the future Boolean lowering.

## Exact protocol effect

This amendment supersedes only these phrases in `PROTOCOL.md` and fields in
`protocol.json`:

- the fixed `a=2,b=3` curve at structural widths 5, 7 and 13;
- the corresponding hidden structural curves at widths 17 and 19; and
- the F31/F127 every-point and B1/B2 topology-control curves.

The Prime31 curve and public panels, typed predicate, formula bytes, topology
corpus, seed schedule, holdout visibility, mutation corpus, static gate, solver
ladder, forbidden counters and execution boundaries are unchanged. Widths 17
and 19 remain hidden from topology selection. The historical F127 random stream
is reused unchanged; only the public curve and points it indexes change.

The source task must retain the original `(O,T)` case as a negative preflight,
verify every audit row and selected prime order, then run the existing controls
on the replacement curves. A mismatch is `INVALID_CONTROL`. This amendment
does not authorize candidate source execution or a solver call.
