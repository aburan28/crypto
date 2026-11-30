# Protocol 018 curve-structure result

Protocol: `PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018`

Source-refreeze commit: `ed35a66e101427b4cb4396be14843b119bce54b3`

Run completed: 2026-11-30T20:59:51Z

Status: `STRUCTURE_PASS` for the frozen `p=31,n=5,fresh` development cell.

## Exact result

Two fresh producer invocations emitted byte-identical canonical JSON with
SHA-256
`c6880d98eb3d14baffbaff43e41314b7dbb21d480ca304bec3fa75b78166a844`.
Two independent standard-library reconstructions, each including the thirteen
negative mutations, emitted byte-identical verification JSON with SHA-256
`553598ce62c7e4f58ca2ab3121a8b23b4ac28d2f67a6ef4e8e4bee01f466fc6c`.

The curve is `y^2=x^3+5x+10` over `F_31`, the fresh target is `(5,6)`, and
the rational factor base has ten signed points over five distinct abscissas.
The affine multiplication pencil has dimension 10 and declared rank 6.

| Direct witness IDs | Recovered `(a1,a2,b0)` | Rank/nullity | Covering charts |
|---|---|---|---:|
| `1,3,4,6` | `(20,13,28)` | `6/4` | 15/16 |
| `2,4,6,9` | `(21,29,0)` | `6/4` | 14/16 |
| `3,5,7,9` | `(13,18,5)` | `6/4` | 14/16 |

Every direct witness lies in at least one frozen target-independent chart, and
all has exact nullity four. The direct witness hash is
`5d092fc74805a47efb703725ce04c932d9bb095237f9ea5e261022588a6a27c3`.
The candidate pencil digest is
`56c7b15db7128152625d94824c192711f9d2a0c09623f36b8dbab1f11d0bcc51`;
the realized-support-matched random pencil digest is
`a7fffc8e6832367a0b5d0907204e09bb46936a5e9efd09d42d532ebc228ce974`.

Both independent verifier invocations rejected mutations to protocol, curve
cell, target, target seed, both pencil digests, witness ID, recovered parameter,
exact rank, pivot determinant, covered chart, witness hash, and decision.

## Runtime diagnostics

Both producer wrappers recorded one integer wall second. Sampled direct-process
RSS peaks were 49,916 and 49,928 KiB using the disclosed 20 ms `/proc` sampler.
These are diagnostics, not exact kernel high-water marks.

## Claim boundary and next gate

This establishes that, for one frozen curve-derived development cell, the
affine multiplication pencil represents all three inherited direct witnesses
at exact corank four and the fixed chart union covers them. It does not show
that the polynomial systems can recover those triples, does not compare
candidate and random solve work, and makes no scalar-recovery, ECDLP,
subexponential, or asymptotic-speedup claim.

The next prospective gate is an independent verifier for one bounded symbolic
chart and its matched random-support control. Solver output remains inadmissible
until that verifier, its full relevant mutation suite, commands, and source
hashes are separately frozen.
