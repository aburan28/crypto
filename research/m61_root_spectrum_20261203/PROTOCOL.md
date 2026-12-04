# Root-base pair-spectrum structure: frozen scoped protocol

Date: 2026-12-03 UTC. Branch: `codex/m61-root-spectrum-selective-20261203`.
Draft PR: #6717. Public synthetic E40-family curves only. No PCC claim or
ECDLP speed claim is proposed.

## Question and prior boundary

Can the coordinate structure of the root-of-unity x-base produce a selective
representation of its signed pair-sum abscissas? Such a representation could be
one ingredient of an exact, empty-inclusive four-sum query. It is not itself a
four-sum query. The E40 m=4 study's M4 already shows that a *given* quartic can
be checked against a root base in logarithmic time, while searching all
quartics remains uncharged. This study tests two narrower compression guesses:
sparse multiplicative Fourier support of the lift mask, and short
root-scaling orbits of the pair-x spectrum. A separate note derives a compact
quartic system but must charge its parameter solver before advancing it.

The E40 study (`research/m61_p25_ic_20261129/REPORT.md`, §§2–4 and 6), the
decomposition-engine rounds in `research/fp_ic_p25_20261129/`, and the explicit
Dickson-pair invariant stop in
`research/pplus_s5_invariant_norm_20261203/REPORT.md` are the repository
baselines. Semaev (ePrint 2004/031), Petit–Kosters–Messeng (PKC 2016), and
Joux–Vitse (ePrint 2010/157) delimit the summation-polynomial and
extension-field cases. No research-KB tool is exposed here and the repository
wrapper exits 127; no novelty or absence claim follows from the search.

## Fixed inputs and transparency

For `k in {17,19,31,61}`, use `p=2^k-1` and
`E_k: y²=x³−3x+40` over `F_p`. Choose the least positive primitive root `g`
and `z=g^((p−1)/n)`. The cells are:

| k | n | least primitive g | role |
| ---: | ---: | ---: | --- |
| 17 | 102 | 3 | exploratory exact replay |
| 19 | 171 | 3 | exploratory exact replay |
| 31 | 231 | 7 | exploratory exact replay |
| 61 | 4950 | 37 | selected E40 confirmatory cell |

The first three cells and their main statistics were observed in a scratch
Python exploration **before** this protocol. They are not preregistered
evidence. The selected-field cell was not run when this file was frozen.
There is no randomized stream or hidden seed. Verify `g` has order `p−1`
from the distinct prime factors of `p−1`; verify `z` has order `n`.

In the order `x_i=z^i`, `0≤i<n`, retain a base point if
`f(x_i)=x_i³−3x_i+40` is a nonzero quadratic residue. Choose the root
`y_i≤(p−1)/2`. Let `B` be the retained base size. This is the unprojected
root base; cofactor projection is outside this screen.

For every `i<j`, form `P_i+P_j` and `P_i−P_j`; retain their affine
abscissas in a *set* `X`. Count infinity separately. Compute and record:

1. `B`, signed pair attempts `B(B−1)`, infinity outputs, and `D=|X|`;
2. the number of nonzero coefficients in the exact `F_p` DFT of the
   length-`n` lift indicator on `μ_n`;
3. for each nonzero `x∈X`, its orbit key `x^n`; number of distinct keys,
   maximum orbit occupancy, and number of complete size-`n` orbits;
4. `|X∩z^hX|` for every `1≤h<n`, its maximum and the number of nonempty
   shifts. Compute these from members of the same orbit key, never by an
   `nD` scan. Keep `x=0` outside multiplicative orbits;
5. the algebraic pair-x identity for every signed pair:
   `(u−v)² x(P_i±P_j) = uv(u+v)−3(u+v)+80∓2 y_i y_j`.

Positive control: replace `X` with `μ_n`. It has one complete orbit, `n`
members for every nonidentity scaling overlap, and DFT support one for its
all-one indicator. An intentionally changed recorded count must be rejected
by the independent checker. The native Rust producer and separately written
Rust verifier must regenerate curve arithmetic and all counts independently.
The verifier may compare a canonical summary row; both programs must reject
an invalid order, a mismatched input, or a mutated summary.

## Decision and cost gate

The narrow sparse-support/orbit compression guess stops for a cell if
`D≥0.95 B(B−1)`, DFT support `≥0.95n`, and distinct nonzero orbit keys
`≥0.95|X\{0}|`. A positive result requires an explicit data structure and
target-query algorithm with setup and memory `O~(B²)`, per-target cost
`p^o(1)` including misses, exact witness recovery, and a checkable miss.
Numerical support or orbit counts alone cannot establish that result.

For a complete cold m=4 ledger at `B≈p^(1/5)`, charge approximately
`p/B³` attempted residuals for `B` relations, setup, every failed query,
target descent and sparse linear algebra `O~(B²)`. A query that scans `X`
costs `Θ(B²)` and makes the relation phase `Θ(p/B)` = `p^(4/5)` at the
balance point. An `O~(B)` query would still cost `p^(3/5)` there. The
selected E40 `out/gate.json` gives the finite comparison: at `B=2447`,
about 33.8 million modeled trials, 14.87 group-addition equivalents per
trial left below matched rho, and 11.97 million for generic 2+2. Those
trials and the full-phase cost are model extrapolations from short runs,
not an executed complete solve.

## Execution order

1. Freeze this protocol and producer/checker source before running a native
   cell. Record exact source identity and tool versions.
2. Run the three exploratory toy replays and the selected E40 cell; preserve
   raw summary rows and deterministic replay commands.
3. Run an independent checker on every row and a mutation-rejection control.
4. Report both scoped failures and any structural feature that could feed a
   separate exact intersection operator. Do not label a fast entry generator
   or a cheap quartic verifier as a decomposition oracle.
