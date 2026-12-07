# Lead #11: small-CM non-unit endomorphisms, eigenvalue order (2026-12-02)

Lead `LEAD-STR-small-cm-disc-nonunit-endo` (`workspace:docs/ic-thesaurus/structure-generic.md`,
"Small CM discriminant: non-unit endomorphisms of small norm"; open-leads table row 11).
Protocol frozen before data: [`PROTOCOL.md`](PROTOCOL.md) (`frozen.sha256`, re-verified OK after the run).
Every number below is `[pcc:unverified]`; none is signed by pcc.

**Verdict: KILLED** (as a fold beyond Aut). A non-unit endomorphism can have an eigenvalue of small
multiplicative order mod r, but only when r is tiny: order k forces r <= (n^{k/2} + 1)^2, so on a
256-bit r the order is at least 257 (n = 2) or 163 (n = 3). No orbit of bounded size exists beyond
Aut for any cryptographic r. The only sizes left (orbits of about log_n r points) cost more to
canonicalise than they save. The lab already measured that a layered base gives no small-D
advantage (`small_de_endo_fb_20261112`).

## Question

E/F_p ordinary, alpha in O_K of norm n in {2, 3} (D_K in {-3, -4, -7, -8, -11}). alpha acts on a
rational subgroup <P> of prime order r as lambda. Can ord_r(lambda) be small beyond {1, 2, 3, 4, 6}?
(D = -19 has no element of norm 2 or 3, because x^2 + xy + 5y^2 takes neither value. Its smallest
non-unit norm is 5, run as an extra row.)

## Derivation (derived; exhaustively checked below)

Let f(x) = x^2 - Tr(alpha) x + n = (x - alpha)(x - alpha-bar). lambda is a root of f mod r. If
lambda^k = 1, then lambda is a common root mod r of f and x^k - 1, so

  r | Res(f, x^k - 1) = (alpha^k - 1)(alpha-bar^k - 1) = N(alpha^k - 1) = n^k - Tr(alpha^k) + 1.

This integer is nonzero, because |alpha^k| = n^{k/2} != 1, so

  **r <= N(alpha^k - 1) <= (n^{k/2} + 1)^2**,   and for exact order k (r does not divide k): r | N(Phi_k(alpha)).

This statement needs no ideal theory and no assumption on End(E) beyond containing alpha. The
automorphism case is the same: lambda^k in mu_w(F_r) means lambda^{kw} = 1, so r <= (n^{kw/2}+1)^2.
In particular, ord(lambda) | 6 needs r <= (2^3+1)^2 = 81 (n = 2) or (3^3+1)^2 = 784 (n = 3).

The "small-order root of unity whose norm would be 1" heuristic in the task is false as stated,
because lambda in F_r has no norm. The correct obstruction is the resultant above. It does **not**
make small orders impossible. It makes them possible only for r below an explicit bound, and that
bound is tight. Equality families exist: r = N(alpha^k - 1) prime, for example the Gaussian-Mersenne
norms N((1-i)^k - 1) for D = -4 (k = 11 gives r = 2113, found by the enumeration) and their Eisenstein
analogues for D = -3 (k = 7 gives r = 2269; k = 11 gives r = 176419). On these, ord(lambda) = k ~ log_n r.
Any prime r | N(Phi_k(alpha)) that splits in K gives eigenvalue order k on every curve with a
rational r-part on which pi = 1 mod the matching prime above r. Such curves exist by the CM method.
lambda depends only on (r, alpha), not on the curve (see the D = -11, r = 2161 rows across 70+ primes p).

Minimum possible order k for an r of the given size (`bounds.tsv`; "trivial" uses (n^{k/2}+1)^2 >= r,
and "cyclotomic" uses max over all associates and conjugates of N(Phi_k(alpha)) >= r, computed numerically):

| r bits | n=2 (D=-4,-7,-8) trivial / cyclotomic | n=3 (D=-3,-8,-11) trivial / cyclotomic |
|---|---|---|
| 64  | 64 / 67   | 41 / 41-43 |
| 128 | 128 / 131 | 81 / 83 |
| 256 | 256 / 257-263 | 162 / 163 |
| 384 | 384 / 389 | 243 / 251 |
| 521 | 521 / 521-523 | 329 / 331 |

## Method

`enum_orders.rs` is native Rust with no dependencies (`rustc -O`, rustc 1.97.0). The protocol was
frozen before it ran.
1. Exhaustive run over every prime 5 <= p < 2^20 split in K, every (t, v) with t^2 + |D|v^2 = 4p,
   every prime r >= 5 (r != p) dividing p+1-t, and every alpha of norm n (all associates and
   conjugates). lambda = (a + b s)/2 with s = (2-t)/v mod r, the image of sqrt D under pi -> 1.
   When r | v, both roots are used. For k <= 60 the run makes an exact i128 check that
   r | N(alpha^k - 1) != 0.
2. Curve-level check, independent of the ring map. A seeded sample of 60 curves per (D, n) is built
   with j = j(D) and the twist with [N]Q = O. Every rational order-n kernel goes through Velu, and
   kernels whose codomain is isomorphic to E over F_p are kept. The test is x(psi(P)) = x([lambda']P)
   for a predicted lambda'.
3. Controls. Positive: units (n = 1) must give k | w. The prior study's D = -11, p = 2137, r = 2161,
   k = 27 and D = -7, r = 557, k = 556 must replicate. Null: a uniform lambda' in F_r^* per instance
   (SplitMix64, seed `0x5CA1AB1E20261202 ^ 1`). A/A: the full run twice, with byte-identical outputs required.
   No degree-of-regularity measurement is involved, so the MutantXL rule does not apply.

## Results (`run_a/summary.json`; `run_b` is the A/A replay; hashes in `run_a.sha256`)

| D | n | instances | bound violations | max log2 r - log2 bound | k in {1,2,3,4,6} with r > 784 | CM k < k_bound(r) | null k < k_bound(r) (expected) | curve check matched / kernels |
|---|---|---|---|---|---|---|---|---|
| -3 | 3 | 2,841,882 | 0 | -0.008 | 0 | 0 | 80,820 (81,560) | 180 / 180 |
| -4 | 2 | 1,364,232 | 0 | -0.018 | 0 | 0 | 62,741 (62,558) | 120 / 120 |
| -7 | 2 | 557,384 | 0 | -1.007 | 0 | 0 | 41,583 (41,161) | 120 / 120 |
| -8 | 2 | 261,842 | 0 | -1.593 | 0 | 0 | 18,144 (17,934) | 60 / 60 |
| -8 | 3 | 523,684 | 0 | -1.004 | 0 | 0 | 22,131 (22,341) | 120 / 120 |
| -11 | 3 | 642,620 | 0 | -0.578 | 0 | 0 | 13,829 (13,834) | 120 / 120 |
| -19 | 5 (extra) | 724,446 | 0 | -0.581 | 0 | 0 | 15,096 (15,223) | not run |
| -3 / -4 | 1 (positive control) | 2,841,882 / 1,364,232 | n/a | n/a | all k divide w | n/a | n/a | n/a |

- Exact norm checks: 1.42M / 0.76M / 0.28M / 0.12M / 0.23M / 0.36M / 0.42M instances (k <= 60), with 0 failures.
- The prior study replicates exactly. D = -11, p = 2137, t = -23, r = 2161: lambda = 2080, k = 27,
  with N(alpha^27 - 1) = 7625591969780, divisible by 2161. D = -7, r = 557: lambda = 423, k = 556.
- Small orders beyond Aut **do** occur at toy sizes. For r >= 1000, k <= 64: CM 11,759 / 5,499 / 2,025 /
  567 / 2,567 / 2,606 against null 15,160 / 6,508 / 2,740 / 1,382 / 2,800 / 2,556 (same row order). They
  are not enriched over the null, and every one obeys the bound. The smallest k by r bit-length is in
  `min_k_by_r_bits`. The near-equality rows (slack -0.008, D = -3) are r = N(alpha^k - 1) prime.
- The null arm meets its analytic expectation in every row (within about 1-2%). The order detector
  sees small orders when the algebra allows them, so the CM count of 0 below the bound is not a blind spot.
- All curve-check kernels gave a match, 720 of 720. The eigenvalue map used in step 1 is what the
  actual isogenies do on points.
- The A/A outputs were SHA-256 identical. Wall time was 15 s per run.

## Why this kills the fold

For a 256-bit r, an orbit under alpha has at least 257 (n = 2) or 163 (n = 3) points. A rho
equivalence class of size k needs k - 1 degree-n isogeny evaluations per step to canonicalise, and it
gains sqrt(k). `research/isogeny_loop_glv_20261011/REPORT.typ` section "Rho on Koblitz curves"
(derived) already gives the same bound r <= (N(alpha)^{k/2}+1)^2 and the cost argument. A factor base
closed under alpha needs at least log_n r layers, with x-degree growing as n^i per layer. The layered
(not closed) base is no better than a random-scalar fold (A3 control in
`research/small_de_endo_fb_20261112/RESULTS.md`). What remains is the automorphism quotient (w/2),
which is already standard.

## Next action

None on this lead. Close row 11 as KILLED in the thesaurus, citing this directory. Two optional
follow-ups: a Lean statement of `r | Res(f, x^k - 1)` and `|N(alpha^k-1)| <= (n^{k/2}+1)^2` (a gate
for the lab's Lean policy, not done here), and porting `enum_orders.rs` into `src/` as a tested binary
if it is reused.

## Files

`PROTOCOL.md`, `frozen.sha256`, `enum_orders.rs` (rebuild with `rustc -O -o enum_orders enum_orders.rs && ./enum_orders run_a`),
`run_a/` (`summary.json`, `smallorder.tsv` with all non-unit rows r >= 1000 and k mod Aut <= 64, `curvecheck.tsv`,
`bounds.tsv`, `stderr.log` with the replication lines), `run_b/` (A/A), `run_a.sha256`.

## Sources checked

- `workspace:docs/ic-thesaurus/structure-generic.md` lines 140-148 (lead entry) and 387 (open-leads row 11).
- `crypto:research/small_de_endo_fb_20261112/RESULTS.md` and `PROTOCOL.md`: recorded k = 27 (D = -11) and
  556 (D = -7) at 12 bits, and "none" for k <= 1000 above that. The bound was not derived there.
- `crypto:research/endo_degree_census_20261112/CENSUS.md`: concerns degree, not order.
- `crypto:research/isogeny_loop_glv_20261011/REPORT.typ`: **prior art**. It has the same resultant
  bound and the same rho cost argument (derived, Koblitz context). This study adds the exhaustive
  toy confirmation, the curve-level check, the controls and the tight equality families.
- `grep` over `research/`, `docs/` and `leads.log` for `alpha^k - 1`, `N(alpha^k`, `Res(Phi`,
  `small_de` and `nonunit`. The only substantive hit is the REPORT.typ above.
- research-kb MCP: not available in this subagent session (no `search_knowledge` tool exposed). Not queried.
