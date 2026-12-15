# H124 cyclic cubic Miller-cover Prym result

Protocol: `H124-CYCLIC-CUBIC-MILLER-PRYM-001`

Qualified source: `2d1214ce5a7cfa8dbc82e1ccc517df90dbe8aead`

Status: bounded verified experiment; every research claim is
`[pcc:unverified]`.

## Observation

The run evaluated every nonidentity target on the five frozen prime-order toy
curves: 606 targets and 303 negation pairs. Two complete native producer,
independent-verifier and scorer passes produced byte-identical feature, label,
cost and result streams. All six rebound corruptions were refused.

The frozen 27-rule family selected the constant rule
`(alpha,beta,gamma)=(0,0,1)`. It matched `204/606`, exactly the number of
targets with label one. The ordered-`tau0` and rational-zero controls selected
the same constant-one prediction and also matched `204/606`. Every one of the
4,096 within-curve family-wise shuffles produced a selected maximum at least as
large, giving plus-one `p=4097/4097=1`. The planted control matched `606/606`.
No rule was refit or replaced.

The symmetric feature was constant within each curve and distinguished
`0/303` target-negation pairs:

| Curve | Targets | Frozen `(e2 mod 3,e3 mod 3)` |
| --- | ---: | ---: |
| `fp103-a1-b4-r103` | 102 | `(0,2)` |
| `fp109-a1-b32-r101` | 100 | `(0,0)` |
| `fp127-a1-b7-r109` | 108 | `(0,2)` |
| `fp139-a1-b3-r131` | 130 | `(0,0)` |
| `fp151-a1-b3-r167` | 166 | `(0,0)` |

The collapse has a direct arithmetic explanation. Each normalized twist has
two rational one-point ramified fibers, at `3Q` and `O`; every other rational
fiber contributes either zero or three points. Consequently
`#C_(Q,c)(F_p) = 2 (mod 3)`, all three Prym traces have the common residue
`#E(F_p)-2`, and the frozen feature is forced to
`(e2,e3)=(0,#E(F_p)-2)` in `F_3`. It therefore carries no target information
on a fixed curve. This is a proved conditional arithmetic obstruction
`[pcc:unverified]` for
this exact residue feature, not a universal statement about cyclic covers or
Pryms.

## Arithmetic and controls

For every target, both implementations checked the genus-one base census,
the normalized local unit at the triple zero, derivative limits at the three
cancelled finite `0/0` points, three cover counts and the exact identities

```text
sum_c #C_(Q,c)(F_p)=3*#E(F_p),
sum_c tau_c=0.
```

The producer rebuilt each target on the scale-2 and scale-3 isomorphic models;
the predicted cubic-twist permutation and symmetric feature both agreed.
The independent verifier reconstructed the entire target orbit, scalar residues
and both scaled models without importing producer code.

Mutations were rejected as follows:

| Mutation | Independent refusal |
| --- | --- |
| local unit | cover observation mismatch |
| twist class | cover observation mismatch |
| cover count | cover observation mismatch |
| symmetric feature | symmetric feature mismatch |
| scalar label | label mismatch |
| charged cost | semantic cost mismatch |

## Measured toy-oracle costs

The first producer pass took 27.758 ms wall and 23.478 ms user CPU; independent
verification took 526.193 ms wall and 524.674 ms user CPU; family-wise scoring
and 4,096 shuffles took 154.262 ms wall and 153.958 ms user CPU. The timing
wrapper reported peak child RSS 8,704 KiB. These are component timings on this
executor, not a matched ECDLP benchmark.

Across 606 targets, the producer charged:

| Counter | Total | Mean/target |
| --- | ---: | ---: |
| field add/sub | 626,706 | 1,034.168 |
| field multiply | 1,589,539 | 2,623.002 |
| field inversions | 81,367 | 134.269 |
| exponentiation multiplies | 959,773 | 1,583.784 |
| group additions | 1,202 | 1.983 |
| group doublings | 611 | 1.008 |
| base points visited | 76,524 | 126.277 |
| cube-table probes | 227,754 | 375.832 |

The native point-count oracle is linear in the toy field size per twist. Pila's
fixed-presentation result remains a modeled conditional boundary; uniform
moving-family construction, a generic digit identity, recursive recovery and
a matched rho comparison were not reached.

## Evidence identity and custody note

The compact retained streams have SHA-256:

```text
122cfe749522007edf1e195018665fbda11fdeae2c79e9aeea1047454aaab7a5  features.tsv
1c0322e9c673f6a99faf98099ca23299f13e5f85b574ccc7bd4146e9a8f2e5b4  labels.tsv
05af80282bff1875b909ffc0401dc73007c9bcefbb00e962ca18061002c582c8  costs.tsv
481086dbf273cbeeae1f54a62e9cb9737a3f244fb0789ae2eaf10f936e892c72  result.json
b9de08e662e78769eec3aabb063abef7d7f1b9e60ea282922ada9e6d531d1ab3  run manifest
```

Each per-run `SHA256SUMS` passes. The entry point's top-level
`ALL_SHA256SUMS` incorrectly included its own initially empty file; after the
file was populated, only that self-entry failed. Its final bytes are preserved
at SHA-256 `8ea3afba...`. This packaging defect occurred after both complete
runs and mutations, changes no scientific stream, and was not repaired by a
rerun. The committed compact evidence manifest excludes itself.

## Formal scope

Lean 4.34.1 checked twelve declarations at pinned mathlib revision
`d13f23b...` with no `sorryAx` or trusted native decision. They prove
`[pcc:unverified]`
conditional trace extraction, twist-symmetric invariance, the mod-three cover
count/trace identities, the resulting symmetric-feature collapse and
base-three reconstruction/descent. The two-branch fiber decomposition is a
premise: Lean does not formalize Kummer normalization, Riemann--Hurwitz, Prym
existence, the geometric fiber census or a scalar-digit identity.

## Sources

- Victor Miller, *Short Programs for Functions on Curves* (1986), Algorithm 1
  and genus-one line functions:
  <https://crypto.stanford.edu/miller/miller.pdf>.
- Ryunosuke Nakano, *Cyclic Triple Covers of Elliptic Curves and a Hermitian
  Modular Fourfold I: The Prym Map*, arXiv:2612.10122v2:
  <https://arxiv.org/abs/2612.10122>.
- J. Pila, *Frobenius maps of abelian varieties and finding roots of unity in
  finite fields*, DOI:
  <https://doi.org/10.1090/S0025-5718-1990-1035941-X>.
- Repository predecessor protocols linked in `PROTOCOL.md`.
