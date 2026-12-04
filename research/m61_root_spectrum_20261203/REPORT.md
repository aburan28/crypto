# E40 root-base four-sum: exact spectrum census and two conditional coordinate routes

Date: 2026-12-03. Public curve `E40: y²=x³−3x+40` over Mersenne primes;
selected field `p=2^61−1`. Protocol: [`PROTOCOL.md`](PROTOCOL.md). This is a
scoped relation-generation study with no PCC ID, complete ECDLP solve, or
speedup claim.

## Result

The selected root base uses `n=4950` roots of unity in `F_p`; `B=2447`
abscissas lift to E40. Its `B(B−1)=5,985,362` signed distinct-index pair
attempts give **5,985,362 distinct pair abscissas**. This no-collision
count corroborates the [prior pair census](../m61_root_relation_20261126/pair_sum_census.md),
which already counted `B²=5,987,809` distinct pair x-classes **including**
the `B` tangent diagonals (also after cofactor projection). The new
selected-field measurements here are the Fourier and scaling-orbit
statistics. The lift mask has
`4950/4950` nonzero multiplicative Fourier coefficients. Every nonzero
pair abscissa has its **own** orbit key `x^4950`, so no nonidentity root
scaling maps one member of this spectrum to another. The independent Rust
verifier regenerated and matched all 24 fields in each of four cells; a
one-field mutation was rejected. The full-root positive control has one
complete orbit and overlap `n` at every nonidentity scaling.

These exact values stop two **specific** compression guesses: a sparse
Fourier representation of the lift mask and a short-orbit quotient of the
pair-x spectrum. They do not bound a non-enumerative circuit or a
target-specialized four-sum oracle. Two separate mathematical components
remain conditional: a rank-four displacement representation of pair
coordinate matrices, and a three-parameter Dickson quartic system. Neither
yet decides an empty target query in sublinear time.

## Sources and the actual cost gate

The earlier selected-curve [m=4 study](../m61_p25_ic_20261129/REPORT.md)
established the balance and generic oracle baseline, and its §4 M4 already
noted that checking a *given* root-base quartic is cheap while searching for
one is hard. The earlier [pair census](../m61_root_relation_20261126/pair_sum_census.md)
established selected E40 squarefree pair sums with diagonals, so the
off-diagonal distinctness in this report is a replay, not a discovery.
The [decomposition-engine search](../fp_ic_p25_20261129/leads/d_engine/RESULTS.md)
tested Lucas/root-base elimination, precomputation and small-coordinate
lattices; [round 2](../fp_ic_p25_20261129/goal_engine/RESULTS.md) tested
endomorphisms, covers and integer models. The [explicit invariant-norm
study](../pplus_s5_invariant_norm_20261203/REPORT.md) closes a quadratic-size
pair-quotient representation while leaving special transfer circuits open.
The relevant primary sources are [Semaev 2004](https://eprint.iacr.org/2004/031.pdf),
[Petit–Kosters–Messeng 2016](https://www.iacr.org/archive/pkc2016/96140156/96140156.pdf),
and [Joux–Vitse 2010/157](https://eprint.iacr.org/2010/157.pdf).
The repository research-KB tools were not exposed and its wrapper exited
127; this review makes no novelty or literature-absence claim.

For `B` distinct base x-columns with both signs **after projection to the
order-`r` subgroup**,
the uniform-model mean four-sum count per residual is
`λ₄=16 binom(B,4)/r`. About `T=B/λ₄=Θ(r/B³)` residuals are needed for `B`
rows. Sparse linear algebra costs `Õ(B²)`. At `B≈r^(1/5)`, both `T`
and linear algebra have exponent `2/5` **only if** an exact query, including
misses, costs `r^o(1)`; an `Õ(B)` query instead gives `r^(3/5)` relation
work, and an `Õ(B²)` query gives `r^(4/5)`. The arbitrary-coordinate
target descent uses about `1/λ₄=Θ(B)` further queries. All setup and
witness recovery must also be charged.

The selected [finite gate](../m61_p25_ic_20261129/out/gate.json) is for
the earlier cofactor-projected base, whereas this spectrum screen uses
unprojected root coordinates. Its figures are the requirement a future
projected or torsion-aware query must meet, not a benchmark of this screen.
If equality is instead sought to a uniform target in the full E40 group,
its order is `N=7r` and the four-sum mean is seven times smaller.
That gate has
`r=329406144237565159`, `λ₄=7.23848e−5`, modeled
`T=33,805,428`, and sparse-LA assumption `B²=5,987,809` group-addition
equivalents. Matched negation-map rho is `508,640,325` additions. After
that LA charge, the finite budget is **14.87 additions per attempted
residual**. Generic two-plus-two costs `11,970,724` additions per
residual, giving a modeled `4.05e14` relation additions and about
`1.65e11` additions for one target descent. The prior E40 report's
`2.7e14` full-phase value is a **short-run rate extrapolation** from 12
observed relations, not an executed full-rank phase; it is a different
estimate from the uniform model. This study's 1.74-second diagnostic is
not a per-target-query benchmark.

## Exact spectrum panel

The first three cells were explored in scratch before the protocol and are
replays, not preregistered evidence. The selected k=61 **Fourier and
orbit measures** were held out until protocol and both native sources
were committed; its off-diagonal pair distinctness was already implied
by the cited prior census under a slightly different convention.

| `k`, `n` | Lift-valid `B` | Signed pair attempts | Distinct pair x | DFT support | Nonzero orbit keys | Max nonidentity scaling overlap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 17, 102 | 54 | 2,862 | 2,802 | 102/102 | 1,146 | 76 |
| 19, 171 | 79 | 6,162 | 6,087 | 171/171 | 2,642 | 92 |
| 31, 231 | 98 | 9,506 | 9,506 | 231/231 | 9,503 | 1 |
| **61, 4950** | **2447** | **5,985,362** | **5,985,362** | **4950/4950** | **5,985,362** | **0** |

The exact lift-mask DFT is over `μ_n⊂F_p*`, not a Fourier transform of
the elliptic-curve group. For each nonzero pair x-value, `x^n` identifies
its orbit under multiplication by `μ_n`. The selected orbit groups are
all singletons; the count of complete orbits is zero in every cell.
The selected cell meets all three frozen 0.95 stop ratios at 1. The toy
k=17/19 orbit-key ratios are below 0.95 because their orbit quotients are
comparatively dense. The unprojected root coordinates are used here; the
earlier m=4 study handles cofactor-7 projection separately. This screen
does not assert that projection preserves the tested root scaling.

The producer checks the pair-coordinate identity on all signed off-diagonal
pairs. All 5,985,362 selected checks pass. Its setup census enumerates
`Θ(B²)` pairs, computes an `O(n²)` exact DFT, groups the `D` distinct
pair x-values by `x^n`, and sorts them. It used 1.743 seconds and
142,096 KiB peak RSS on this host. These costs are **diagnostic** and
cannot be substituted for the missing query cost. The frozen verifier
recomputed every cell with separate arithmetic and matched all 24 TSV
fields. It rejected a copy with only k=17 `D: 2802→2803` (exit 1).
The source and output identities are in
[`evidence/verifier_receipt.txt`](evidence/verifier_receipt.txt).

## A compact pair-coordinate representation, and its missing operation

For plus-pair points `P_i=(u_i,y_i)`, let
`M^x_ij=x(P_i+P_j)` and `M^y_ij=y(P_i+P_j)`, including tangent
doubling on the diagonal. Multiplying each entry by the indicated
denominator gives

```text
(u_j−u_i)² M^x_ij
  = (u_i²−3)u_j + u_i(u_j²−3) + 80 − 2y_i y_j.

(u_j−u_i)³ M^y_ij
  = y_i A(u_j) − A(u_i)y_j + u_i y_i C(u_j) − C(u_i)u_j y_j,
  A(t)=t³−9t+160, C(t)=3(t²−1).
```

Each right side is a sum of four outer products, so each
denominator-cleared plus matrix has ordinary rank at most four. The
identities follow directly from the chord formulas and curve equation;
they do not rely on root-of-unity structure. The [exact Rust
control](displacement/README.md) found rank `B` for the original x and y
matrices and rank four after clearing denominators at `B=54,79,98`, with
zero identity failures. Minus pairs obey the off-diagonal formulas with
`y_j→−y_j`; their diagonal is infinity and needs an exceptional mask.

This is an `O(B)`-size **entry generator**, a useful component. For a
residual `R` and each signed branch, a shifted pair matrix has row
points `R−εP_k` and column points `−δP_l`, so it has an analogous
implicit formula. The required operation is an exact **intersection of
the unions of signed pair-entry sets**, followed by ordinate,
distinct-index and group-law replay. A matrix-vector product or a rank
bound does not decide that intersection. Materializing either target-side
entry set costs `Θ(B²)` per residual; even generating all `B` shifted
rows would exceed the `r^o(1)` query requirement. A non-enumerative
entry-set intersection with an exact miss certificate is the specific
unfound primitive.

## Dickson-trace quartic: exact representation, uncharged search

The [quartic lead](QUARTIC_LEAD.md) uses `D_B(x)=0` on the selected
norm-one torus trace base (`B=2^t`, `B≈r^(1/5)`). A section of `L(5O)`
through `−R=(r,−s)` is
`F=A(x)+y(x+v)`, with `A(x)=a x²+b x+c` and
`c=s(r+v)−a r²−b r`. Its norm `A²−(x³−3x+40)(x+v)²` has the factor
`x−r`; the remaining monic quartic `Q_{R,a,b,v}` holds the four leaf
abscissas. The four equations

```text
                 D_B(x) mod Q_{R,a,b,v}(x) = 0
```

in three parameters are necessary and, under the distinct-root and
denominator contract in the lead note, sufficient for a four-sum
witness. Repeated Dickson squaring tests a **given** quartic with
`O(log B)` small-quotient operations. It does not find `a,b,v` or certify
that no solution exists. Expanded coefficient degree grows `O(B)`;
direct factor enumeration examines `Θ(B⁴)` candidate quartics, and a
two-leaf pencil search examines `Θ(B²)` candidate pencils **before**
charging its per-pencil decision. The first developmental SymPy Gröbner
solve did not finish
either a planted or a miss query at `B=8` in 40 seconds. Those timings
are not an asymptotic lower bound. A standalone Rust [toy
control](quartic/control.rs) enumerated all 80 distinct-column signed
four-tuples over `F_8191`, verified a planted target, an absent target,
the hyperplane, and the quartic remainder. No fast empty-inclusive
solver follows from this control.

## Complete cost status of the tested paths

| Route | Setup and state | Query, including a miss | Witness / miss | Cold m=4 relation cost at `B≈r^(1/5)` |
| --- | --- | --- | --- | --- |
| Generic 2+2 baseline | `Θ(B²)` pair sums and memory | `Θ(B²)` group additions and probes | exact in prior E40 instrument | `Θ(r/B)=r^(4/5)` |
| Explicit root-scaling orbit list | `Θ(B²)` census; selected `D=B(B−1)` singleton keys | scanning reps is `Θ(B²)` | no new query | same `r^(4/5)` scan |
| Sparse lift-mask Fourier guess | exact diagnostic DFT `Θ(n²)`; support is full | no exact target query supplied | absent | **unassigned**; even a hypothetical `Õ(B)` query yields `r^(3/5)` |
| Rank-four pair-coordinate generators | `O(B)` point coordinates and generator vectors | entry `O(1)`; intersection unknown, explicit scan `Θ(B²)` | witness only after intersection, miss absent | **unassigned**; explicit scan `r^(4/5)` |
| Dickson quartic system | `Õ(B)` roots; `O(log B)` check for one proposed `Q` | three-parameter solve unknown; two-leaf search has `Θ(B²)` pencils plus uncharged decisions | planted control only; no fast refusal | **unassigned**; candidate count alone does not bound query work |

The ledger does not include a new measured relation rank or arbitrary-target
solve, because none of these candidates supplied a query. With a future
exact query, one must charge its setup, all failed residuals, witness
recovery, the `Θ(B)` target-descent queries, and `Õ(B²)` sparse LA before
asserting a cold single-target exponent. The earlier E40 study supplies
independent yield/rank controls, not a substitute for this missing step.

## Reproduce and next test

The protocol was frozen at `d4eaae0d04`, producer source at
`4f886dfa9b`, verifier source at `3dd2454506`. All input curves and
root orders are public; there are no random seeds or target scalars.
[`SHA256SUMS`](SHA256SUMS) binds the protocol, native sources, producer
TSV and verifier output; `sha256sum -c SHA256SUMS` passes.
Using the repository's Rust toolchain:

```sh
export RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo
export PATH=/workspace/.cargo/bin:$PATH
cargo run --offline --release \
  --manifest-path research/m61_root_spectrum_20261203/producer/Cargo.toml \
  --target-dir /tmp/m61-root-spectrum-replay-target -- --all \
  > /tmp/m61-root-spectrum-replay.tsv
diff -u research/m61_root_spectrum_20261203/evidence/producer.tsv \
  /tmp/m61-root-spectrum-replay.tsv
rustc --edition=2021 -O -D warnings \
  research/m61_root_spectrum_20261203/verifier/verify.rs \
  -o /tmp/m61-root-spectrum-verify
/tmp/m61-root-spectrum-verify /tmp/m61-root-spectrum-replay.tsv
cargo test --offline --release \
  --manifest-path research/m61_root_spectrum_20261203/displacement/Cargo.toml
rustc -O -D warnings research/m61_root_spectrum_20261203/quartic/control.rs \
  -o /tmp/m61-quartic-control
/tmp/m61-quartic-control
```

The next algorithmic step is **not** another spectrum census. It is a
target-dependent, non-enumerative entry-set intersection or Dickson
transfer circuit with an explicit state/work recurrence, exact zero
decision, recovered planted witness, and checkable empty query. It must
clear the miss-inclusive per-residual cost gate before integration into
the E40 `Table::query` instrument.
