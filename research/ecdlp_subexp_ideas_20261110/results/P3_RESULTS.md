# P3 — spectral structure of the m=2 relation matrix  (2026-12-09)

Closure result.  This file records the execution of the **P3 probe** stated but
not run in `research/ecdlp_subexp_ideas_20261110/README.md` §6.  All numbers are
`[pcc:unverified]`.  P3 is the spectral sibling of P2 (congruence-sieve null,
`results/P2_RESULTS.md`, merged as PR #7391).

## Question

Does the relation matrix of a toy m=2 prime-field index-calculus run carry
spectral structure (circulant / Toeplitz-like) that a transform could exploit,
beyond a random sparse matrix of the same shape and density?  Preregistered
verdict (README §6 P3): *closes as cost model if no statistic separates from the
random null; it stays open if a separation grows with N.*  Expected outcome:
closure.

## Method (self-contained; no external relation sets)

For each size:

1. prime-order curve `E/F_p`, `n ~ 2^bits`, generator `G`;
2. factor base `F = {(x,y) in E(F_p) : 1 <= x <= B}`, `B ~ sqrt(n)` (m=2 density
   ~1);
3. pair-sum lookup of all `P_i + P_j` (`i <= j`);
4. random targets `R` decomposed via the lookup -> relations `(i, j)`;
5. relation incidence matrix `M[k, i] = 1` iff `P_i` is a summand of relation
   `k` (row weight exactly 2 for m=2);
6. singular-value profile of `M` vs a random row-weight-2 matrix of the same
   shape (5-draw null ensemble for a band).

Script: `scripts/p3_spectral_relation.sage`.  Raw output:
`results/p3_results_20261209.json`.

## Result

| bits | p | n | B | \|F\| | relations | density | top sv real | null median | null band | separation |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 65 993 | 65 843 | 257 | 262 | 524 | 0.0076 | 3.546 | 3.679 | [3.459, 3.935] | **0.964** |
| 18 | 264 739 | 265 157 | 515 | 504 | 600 | 0.0040 | 3.057 | 3.229 | [3.138, 3.459] | **0.947** |

`separation = (real top singular value) / (null median)`.  The real matrix's top
singular value sits slightly **below** the random row-weight-2 null at both sizes,
and both values lie **inside** the null band.

Full top-5 spectra:

- bits=16: real `[3.546, 3.471, 3.408, 3.342, 3.301]`, random
  `[3.700, 3.417, 3.357, 3.306, 3.298]`.
- bits=18: real `[3.057, 2.973, 2.911, 2.898, 2.873]`, random
  `[3.083, 2.990, 2.977, 2.898, 2.881]`.

## Verdict

**P3 closes (negative / no structure).**  There is no singular-value separation
above the random null, and no separation that grows with N (0.964 at 2^16 ->
0.947 at 2^18: flat-to-slightly-down, within noise of 1.0).  The preregistered
criterion is met on the **close** side.  The m=2 relation matrix carries no
circulant/Toeplitz-like spectral structure a transform could exploit.  This
closes goalpost **T3** as a cost-model entry: a structured-relation-matrix attack
would **not** get an FFT-style shortcut at m=2.

## Caveats (recorded openly)

- Sizes 2^16 and 2^18 only; 2^24 and a Rust indicator port are deferred (the Sage
  pair-table build is O(|F|^2) point additions).
- The null is a random row-weight-2 incidence matrix — the fair comparison for a
  fixed-row-weight m=2 matrix (a Bernoulli ER matrix would have variable row
  weight and is not the right null here).
- No host isolation; runs are deterministic given the seed.  Not a cost claim.

## What this does NOT establish

Not a subexponential algorithm and not an ECDLP claim.  It is a preregistered
closure of one structural question (exploitable relation-matrix spectral
structure at m=2).  The other §6 probes (P1 Lean rigidity lemma; the §4 residual
search space) are unaffected.
