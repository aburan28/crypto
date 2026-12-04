# Dickson quartic search: exact expanded-input bound and bounded toy panel

This study tests the three-parameter quartic from the parent
[`QUARTIC_LEAD.md`](../m61_root_spectrum_20261203/QUARTIC_LEAD.md) on public
E40 toys. The question is the cost of finding a quartic, or certifying a
miss, from a target's **coordinates**. A fast check of a supplied quartic
does not answer that question. The frozen inputs, caps and censor rules are
in [`PROTOCOL.md`](PROTOCOL.md). The native producer uses the repository's
[`f4_fp`](../../src/cryptanalysis/f4_fp.rs); a separate Rust program
enumerates every signed four-distinct-column relation for exact replay.

## Exact expanded-input bound

Let `R=(r,s)` lie on `y²=f(x)=x³−3x+40`, and let
`Q_{R,a,b,v}(x)` be the monic quartic obtained by removing the known root
`x=r` from

`(x+v)²f(x) − (ax²+bx+c)²`, where `c=s(r+v)−ar²−br`.

Write `D_B(x) mod Q=Σ_{i=0}³ u_i(a,b,v)x^i`, with
`D_1=x`, `D_{2n}=D_n²−2`. For every even `B<p`, on **every** affine
target on this curve,

`Σ_{i=0}³ |supp(u_i)| ≥ B/2+1`, and `max_i deg(u_i) ≥ B−3`.

For the derivation, specialize `a=0,b=s` while leaving `v` indeterminate.
Then `c=sv` and direct monic division gives

`Q=(x+v)² (f(x)−f(r))/(x−r) = (x+v)²(x²+rx+r²−3)`.

Thus `x=−v` is a root of `Q` and the polynomial identity for the
remainder yields

`Σ_i (−v)^i u_i(0,s,v)=D_B(−v)=D_B(v)`.

The standard Dickson expansion is

`D_B(v)=Σ_{j=0}^{B/2} (−1)^j [B/(B−j)] binom(B−j,j) v^(B−2j)`.

Each of its `B/2+1` coefficients is nonzero in `Fp` when `p>B`:
the binomial arguments and denominators are below `p`, and the endpoint
coefficient is `2(−1)^(B/2)`. Specialization and multiplication by a
single power of `v` cannot increase monomial support. The leading
`v^B` term forces some `u_i` to have parameter degree at least `B−i`.
An independent algebra review checked the factorization, support and
degree arguments.

The specialized quartic has a repeated root and is inadmissible as a
relation. It remains a valid polynomial-identity specialization. This
is an **output-size** lower bound for materializing the four raw expanded
remainder polynomials, as the frozen producer does. It is not a field-
operation lower bound for a compact circuit, a shared precomputation,
another equivalent polynomial system, or a special resultant. The
measured symbolic-operation ledger below prices this particular
materialization.

For the admissible dyadic choice `B=4096` on `p=2^61−1`, this gives at
least 2,049 raw terms and degree at least 4,093 before F4; these are
representation floors, not measured F4 costs. The frozen producer
rebuilds and writes the four expanded polynomials on every coordinate
query. In the uniform-sum model at `B≈r^(1/5)`, its `Ω(B)` writes per
query over `T≈r^(2/5)` residuals require `Ω(r^(3/5))` word work in
relation collection alone. This closes the requested `r^(2/5+o(1))`
scale for this **unshared materialization path**. It does not close a
compact or shared decision circuit.

## Full one-target cost model

Let `L≈B/2` be the number of rational Dickson-root x-columns and `N` the
full curve-group order. Under the stated uniform-sum heuristic, allowing
both signs on each of four distinct columns gives

`λ₄≈16 binom(L,4)/N≈B⁴/(24N)` expected relation tuples per residual
query. Only when `λ₄≪1` is the hit probability approximately `λ₄`.

With full witness extraction, collecting `L` relations takes about
`T≈12N/B³` coordinate queries under the same uniform model, including
misses. The cold one-target cost must add fixed
root/base setup, `T` complete decision queries, witness recovery,
the sparse relation matrix and a modeled `Õ(L²)` linear solve, and
descent of an arbitrary coordinate target, which needs about `1/λ₄`
more queries when `λ₄≪1`. Rank and sparse-solver costs are unmeasured in
this toy panel.
For selected E40 over `p=2^61−1`, `N=7r` with
`r=329406144237565159`; full-group acceptance uses `N`. If a method
projects to the prime-order subgroup and accepts seven torsion offsets,
it must charge all offset decisions or establish a shared circuit. The toy
panel does not establish relation yield or a matched-rho ECDLP result.

If complete miss-inclusive query work scales as `C(B)=B^α`, the
fixed choice `B≈r^(1/5)` gives relation exponent `(2+α)/5`, below
rho's `1/2` only for `α<1/2`. If the same complete law holds for
admissible base sizes and `0≤α<3`, balancing `r/B^(3−α)` with `B²` gives
`B≈r^(1/(5−α))` and exponent `2/(5−α)`, below rho's `1/2` for `α<1`.
For nondecreasing query work (`α≥0`), the requested `2/5+o(1)` needs
`α=o(1)` in either model, with setup
and descent within the bound. A finite toy doubling ratio establishes no
such scaling law. Explicit raw-polynomial materialization already has
`Ω(B)` word output by the lemma; a compact decision representation
remains a separate question.

## Exact comparator and bounded solver panel

The standalone [`baseline.rs`](baseline/baseline.rs) builds all
`4 binom(L,2)` signed distinct-column pair sums, stores collisions,
probes every signed pair complement for each coordinate target,
filters disjoint columns and replays every distinct witness. Its
committed [`run_all.py`](baseline/run_all.py) applies the same 2 GiB and
120/180-second per-case envelope as the F4 panel. Pair-table setup is
reusable once per `(p,B)`; each recorded process recomputes it, and
phase receipts permit charging it once in a one-target model. Exact
curve-order scans are separated from comparable algorithm setup: the
baseline labels its scan `validation`, while the native producer records
it under `setup.group_order_*`; the raw receipts retain both full costs.

The 13-case baseline [raw panel](evidence/baseline_panel/baseline_summary.json)
completed under the caps. The two geometric B4 cells had fewer than four
rational columns. Non-geometric cases used 24, 40, 112 or 144 pair entries
and the same number of probes per target. Each of the six planted
targets returned one replayed witness; all seven absent targets returned
none. An independent scratch exact enumeration compared all 13 baseline
tuples and receipts; the frozen Rust verifier will check the same target
truth sets during the native panel. These are chosen finite controls,
not sampled relation frequencies.

The native producer and orchestrator remain under the frozen test plan.
The exact per-cell expansion, F4 completion/censor and independent replay
will be recorded here from their raw receipts.
