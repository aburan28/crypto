# Six-column Dickson sections: supply survives, cubic extraction remains

2026-12-04 · E40 toy `y²=x³−3x+40` over `Fp`, `p=131071` ·
draft PR #6748. This is a scoped relation-generation test under the
ongoing `p^(2/5)` ECDLP goal. It gives no `PCC-*` claim, complete
M61 solver, or matched-rho comparison.

![Exact toy relation supply and independently replayed rank](figures/m6-toy-status.png)

## Result

The [frozen native producer](census.rs) built an explicit signed
three-point sum table and queried 128 known-log coordinate residuals
for each Dickson base. A [separately compiled native verifier](verify.rs)
recomputed the full toy base by an x-scan, exhausted every signed
six-distinct-column tuple with its own affine group law, and accepted
all 256 coordinate decisions, exact relation sets, rank values, and
one held-out descent. A copy of the raw receipt with **only one target
x field changed** was rejected (exit 101). Pre/post source and binary
hash manifests agree. The [dated run report](reports/run-20261204T0423Z/RUN.md)
and [raw evidence](evidence/native_census_20261204T0423Z/) give exact
commands and hashes.

| Degree `B` | Rational x-columns `L` | All signed six-tuples | Uniform `λ₆` per residual | Expected rows in 128 | Observed rows / hit queries | Row rank mod 37 and 3541 | Signed triple entries `M` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 8 | 1,792 | 0.0136776 | 1.75073 | 2 / 2 | 2 / 8 | 448 |
| 32 | 11 | 29,568 | 0.225681 | 28.8871 | 29 / 27 | 11 / 11 | 1,320 |

The expected rows use the **heuristic** uniform group-sum model
`128·64·binom(L,6)/N`, where `N=#E(Fp)=131017`. Under a Poisson
approximation, B32 would have about 25.86 hit queries, compared with
27 observed; this is a finite consistency check, not an independent
distribution law. The B16 system is rank deficient. At B32, the two
full modular ranks allow CRT recovery of all eleven base logs; the
producer checked each by scalar multiplication of the independently
validated full-order generator `G=(0,81538)`. For a held-out
coordinate input `Q=[257]G`, deterministic shifts `Q+[t]G` took
two fresh six-sum query calls against the **same** 1,320-entry table:
`t=0` was an exact miss; `t=1` returned a witness and recovered 257.
Each call scanned the whole table. The hit was neither a direct-base
bypass nor reuse of a collection row. The
scalar 257 is used to construct and validate this toy control; the
relation-query routine receives only point coordinates.

These toy rows and the held-out success establish **supply and
finite-control rank** for this input. They do not establish rank at
M61, a complete arbitrary-target descent law, or a scalable fast
relation extractor. The direct six-tuple truth scan and the
`O(p)` curve/base scans are verifier work; using them as the attack
algorithm would be still more expensive.

## Exact section identity and its boundary

For affine target `R=(r,s)` outside the base, use the
`L(7O)` basis `1,x,x²,x³,y,xy,x²y`. A section through `−R`
with six distinct base points is uniquely normalized as

`F=A(x)+U(x)y,quad A=a x³+b x²+c x+d,quad U=x²+ux+v,`

with `d=sU(r)−a r³−b r²−c r`. Its norm gives the monic sextic
`Q₆=[f(x)U(x)²−A(x)²]/(x−r)`, `f=x³−3x+40`. The `x²y` coefficient
cannot vanish: a function in `L(6O)` cannot have the six base zeros
plus `−R` as seven distinct zeros. If `Q₆|D_B` and `D_B` is
split and squarefree, each root is a rational base x-column.
At such a root, `U=A=0` would make `Q₆` repeated, so `U≠0`
and `y=−A/U` is a rational ordinate. Divisor addition then gives
the six-point sum `R`. The native run rederived this sextic and
checked divisibility and point sum for a found witness.

This is an exact **supplied-section** test with five unknown
parameters `(a,b,c,u,v)`. It costs `O(log B)` fixed-degree
quotient work once parameters are supplied. No algorithm here finds
or rules out those parameters in `Õ(B²)` total. A faithful Lean
proof of the divisor and denominator steps was not checked: the Lean
toolchain and crypto-lean checkout were unavailable in this runtime.
The finite Rust replay is not a formal proof.

## Charged extraction ledger

The implemented 3+3 reference indexes
`M=8·binom(L,3)=Θ(B³)` signed distinct triples using a hash table.
For each coordinate residual it visits all `M` left triples,
performs one complement group addition and an expected-constant-time
lookup, then filters complementary candidates by the canonical
sorted 3+3 partition. The exact output count is independently checked
against `64·binom(L,6)` direct tuples. Hashing is expected-case;
sorting could make the same `Õ(B³)` bound deterministic. For
`N≈p≈B⁵`, candidate matches average `M²/N=Θ(B)` per residual,
so the table scan dominates.

At `B≈p^(1/5)`, the uniform model gives
`λ₆≈B⁶/(720N)=Θ(B)` rows per known-log residual.
Thus a constant number of residuals can *model* `Θ(B)` relation
rows after constant factors are paid, but this implementation costs
`Õ(B³)=Õ(p^(3/5))` in table setup and again per residual.
Its toy modular solve is dense elimination, `O(B³)` for
`Θ(B)` rows and columns. A sparse solve could be `Õ(B²)`
only if suitable rank and sparse-algebra conditions hold; it does
not remove the cubic extraction. Each recovered witness takes
constant point work; base setup is `Õ(B)` using the torus roots.
The held-out descent uses the same cubic query on each attempted
shift. Its finite two-call success is no worst-case or M61 expected
bound.

For the selected M61/B4096 base, the previously checked rational
column count is `L=2031`, and `N=2305843009662956113`.
The same uniform model gives `λ₆≈2.68576` rows per residual and
an optimistic `2031/λ₆≈756` residuals **before** rank loss.
The explicit table would contain
`8·binom(2031,3)=11,153,899,960` entries; even eight bytes of
group-sum key per entry alone would occupy about 89.2 GB, without
indices, hash overhead, or witnesses. These are model/implementation
extrapolations, not an M61 run or a lower bound against structured
extractors.

The native field counters are **partial stage diagnostics**:

| B | Torus setup mul | Triple-table mul / inv | 128 query mul / inv | Independent direct truth mul / inv | Rank/solve mul / inv | Held-out descent mul / inv |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 732 | 31,360 / 896 | 2,007,040 / 57,344 | 215,040 / 1,792 | 0 / 0 | 0 / 0 |
| 32 | 1,224 | 92,400 / 2,640 | 5,913,568 / 168,959 | 3,548,160 / 29,568 | 3,477 / 22 | 102,139 / 2,903 |

The measured local wall for the combined producer was 0.0992 s;
its B16/B32 internal elapsed values were 24/67 ms. The wall includes
whole-field order/root validation and direct truth work, while the
listed stage counters omit some validation, target preparation,
hash-table allocations/lookups, and modular-rank checking. These
different boundaries cannot be summed into a complete ECDLP cost or
compared as a speed ratio with rho. They are local diagnostics outside
EKS admission.
The producer's held-out descent counter includes both table searches,
base-log scalar verification, and target preparation; it is not an
isolated two-query cost. The 4.4/4.5 MB release binaries are retained
locally and pinned by pre/post hashes, but exceed the repository's
64 KiB raw-file limit. A fresh machine must rebuild them from the
frozen source and compare hashes before replay.

## Next discriminating step

The concrete open problem is a **multi-output**, coordinate-correct
method that extracts `Θ(B)` independently ranked six-column rows
from one or a constant number of honest known-log residuals in
`Õ(B²)` total, including a complete miss/witness interface and
arbitrary-target descent. A two-anchor enumeration visits
`Θ(B²)` signed pairs but leaves a four-point coordinate search for
each anchor; the present m4 study did not supply its needed
`B^o(1)` search/miss law. No lower-cost extractor was derived or
measured here. The cubic 3+3 table is a reproducible correctness and
rank reference, not the missing algorithm.
