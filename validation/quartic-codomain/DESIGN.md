# Design (frozen before the first census kernel was built): quartic codomain order check at p = 53 to 97

Standing: every number and statement here is `[pcc:unverified]` (one session, one implementation, no second
reader). Role: Validator. Written and committed before any quartic was built from a census kernel at p >= 53.
Scope: public toy parameters only (p < 100, the census curves of `research/g3_affine_isogeny_points_20261202/`).

## 0. Hard scope limit

This is a codomain order check only. The crate builds an explicit plane quartic X over F_p from the branch
points of `y^2 = f(x)` and a Frobenius-stable affine kernel, counts its points over F_p, F_{p^2}, F_{p^3}, and
compares Frobenius characteristic polynomials. It does not evaluate any isogeny on points or divisors, builds
no map from J(C) to Jac(X), and transfers no discrete logarithm. Every step of the builder (theta-null values of
the codomain from branch points, Riemann's quartic, Galois descent) is a computation on the codomain side
only; none of them applies the isogeny to a point. If a step had required that, the task would have stopped
here with a report. [pcc:unverified]

## 1. Question

For a census kernel (curve `f` monic irreducible septic over F_p, `#J(F_p)` prime, model parameter `t`,
kernel index `L` in {0, 1}) the census records a label from `kappa_p chi_p(f(t)) chi_p(S_L)` with
`kappa_p = chi_p(-1)`: `jac` (+1: the codomain B = J/L is a Jacobian over F_p, so a plane quartic X exists with
Jac(X) = B) or `twist` (-1: the quartic X has Jac(X) = the quadratic twist of B). Only `p <= 47` was ever checked
against an explicit quartic (311 kernels). Question: do the labels at 53 <= p <= 97 agree with the point counts
of the explicit quartic? Prediction under the label: label `jac` gives `P_X = P_J`; label `twist` gives
`P_X = P_J(-T)`, where `P_J` is the Frobenius characteristic polynomial of C and `P_J(-T)` that of its twist.
[pcc:unverified]

## 2. Specification and the shared-specification caveat

The model builder is the lab's: this crate is a from-scratch Rust re-implementation (no dependencies, own
finite-field, polynomial, JSON, SHA-256 and PRNG code) of the algorithm in
`research/g3_affine_isogeny_20261123/fpquartic.py` and `build.py`, read as specification, with the lab's
formula tables read at run time from `research/g3_affine_isogeny_20261123/formulas/` (`prod_001000.json`,
`jacobi.json`, `riemann_rel.json`) and the lab's sigma table from `research/g3_affine_twist_20261121/formulas/
f_001000.json` (`report.L_subsets`) with the lab's relabelling rule (`fpeval.sigma_table`, `lag_key`,
Frobenius permutation `[1,2,3,4,5,6,0,7]`, kernel index = rank of the stable key in sorted order, first sigma in
lexicographic order). So the mathematical specification (the 2-torsion/theta dictionary, Thomae and Jacobi
formulas, the numerically identified tables, the choice of kernel S = 001000) is common-mode with the lab and
with the census. What is independent: the code, the language, the field arithmetic, the point counter, and the
fact that a point count is an outcome that does not read the census label. The test can fail in three ways that
a shared specification would not hide: the builder fails to produce an F_p quartic for a labelled kernel; the
quartic's charpoly is neither `P_J` nor `P_J(-T)`; or it is the opposite of the label. It cannot detect an
error that changes the codomain but keeps `P_X` in `{P_J, P_J(-T)}` (for example a different kernel with the
same isogeny class). `P_X = P_J` is also necessary, not sufficient, for `Jac(X)` to be the quotient by the
intended kernel (red-team R11). [pcc:unverified]

## 3. Inputs (hashed at run time, printed in the provenance file)

`census_main.jsonl` (sha256 `6724d34b...`, equal to the census manifest), the three formula tables (hashes equal
the lab's `frozen.sha256`), `f_001000.json`, and for the known-answer arms `validation.jsonl` (the 320 recorded
earlier rows: quartic G, N1..N3, P_X) and the twist study's `main.jsonl` (model parameter `t`, `L_subsets`).
`selftest` fails if a table hash differs from the lab's recorded one. [pcc:unverified]

## 4. Method per kernel (all native, no Python, no flint)

1. Field K = F_{p^56} as F_p[x]/g with g a random irreducible of degree 56 (Rabin test); a root z of f by
   Cantor-Zassenhaus in K; branch points `u_i = 1/(z^{p^i} - t)` for i < 7 and `u_7 = 0`; `es[i] = u[sig[i]]`.
2. The 106 theta products from the table; fourth roots `rho_ij` of `e_j - e_i` times a random power of `i`;
   a primitive 8th root of unity; one square root per top row; the 64 consistent row-sign patterns of the 128
   (the lab saw 64 on every row; recorded as `nsign`); the first is used.
3. Frobenius label action g (affine symplectic, found by matching fourth powers; must be unique), the unique
   g-stable Aronhold set (recorded as `nstab`; the lab saw 1), the Aronhold matrix by Jacobi's derivative
   formula, Riemann's quartic, the frame change H of the Frobenius-permuted Aronhold system, the proportionality
   check `sigma(F)(H X) = lambda F(X)`, and Hilbert-90 descent to `G` with coefficients in F_p (each of these is
   an assertion that fails the build with a named status, never a silent pass).
4. N1, N2, N3 of the projective quartic G = 0 by: for each x in F_q (one representative per Frobenius orbit,
   weighted by the orbit size) the number of distinct roots in F_q of the quartic in y (gcd with y^q - y), plus
   the line z = 0. `P_X` from Newton's identities, integrality, Weil-bound check, `#Jac(X)(F_p) = P_X(1)`.
5. `P_J` from this crate's own counts of `y^2 = f(x)` over F_p, F_{p^2}, F_{p^3}; the crate also asserts that
   they equal the census-recorded `N`, that `nJ = P_J(1)` equals the census `nJ` and is prime, that
   `c = f(t)`, and that the label recomputed from the recorded `val` as `chi(-1) chi(c) chi(val)` equals the
   recorded label.
6. Comparison: kernel is informative iff `P_J != P_J(-T)`. Pass iff label `jac` and `P_X = P_J`, or label `twist`
   and `P_X = P_J(-T)`. The builder never reads the label. [pcc:unverified]

## 5. Frozen sample

Seed `20261272`, SplitMix64 (the standard `0x9E3779B97F4A7C15` stream, `below(n)` by rejection). Stratum = (prime,
census label in {jac, twist}); degenerate kernels (label `degenerate`) are not sampled. Primes: all ten census
primes 53, 59, 61, 67, 71, 73, 79, 83, 89, 97. Per stratum: 30 kernels, drawn from the census kernels of that
stratum in census file order by a partial Fisher-Yates shuffle with the stream `stream(seed, [p, 1 for jac or 2
for twist])` (`util.rs::stream`), then sorted by census row. Total 600 kernels (300 per label; 30 per label per
prime), written by `quartic-codomain sample` to `sample_manifest.json` (sha256 recorded in the provenance file
and in the report). The dispatch asked for at least 30 kernels per label stratum at the smallest feasible
primes (53, 59, 61): those three primes are the primary result (180 kernels); the other seven census primes are
an extension of the same design chosen because the measured cost (about 0.7 s of counting at p = 53 and 5 s at
p = 97 per quartic) makes them affordable. Both are reported separately and pooled. p = 59, 67, 71, 79, 83 are
3 mod 4, so there the label's factor `chi_p(-1) = -1` is exercised; at p = 53, 61, 73, 89, 97 it is `+1` and
the test cannot see it (red-team R5). [pcc:unverified]

## 6. Controls and gates (all frozen)

- G0 self-tests (`selftest`, 68 checks at freeze): SHA-256 and SplitMix64 known answers, field identities in
  F_{p^N} for N = 1, 2, 3, 56, Tonelli-Shanks, Rabin test on reducible moduli, Cantor-Zassenhaus, the point counter
  (gcd with and without orbit weighting) against brute force and against direct integer evaluation, the hard-coded
  RESULTS.md quartic at p = 47 (N = 41, 2267, 103469 and its charpoly), Weil check accept and reject, the table
  hashes, and census-record consistency (`c = f(t)`, `nJ = P(1)`, `nJ` prime, label recomputed on 2000 kernels).
- KA1 builder known answer at p = 47 (`ka47`): the 40 kernels (curves 1..20, both L) of the earlier study with the
  recorded `t`: status, N1..N3 and `P_X` must equal the recorded flint-era values, and my stable keys must
  equal the recorded `L_subsets`.
- KA2 counter known answer (`kacount`): the crate's counter on the 311 recorded quartics (p = 17..47) must give the
  recorded N1..N3 and `P_X`.
- Dry run before the freeze (`dev/`): the full `sample` + `run` + `analyze` pipeline on a population rebuilt from
  the earlier study's rows at p = 31, 37, 41, 43 (64 kernels, seed 5, 8 per stratum), and `devsynth` on synthetic
  random septics at p = 53 and p = 97 (not census data). These touched no census kernel.
- Replay arm (every sampled kernel): a second build with fresh random streams, the second sigma in lexicographic
  order and the model parameter t' = t + 1 (t + 2 if f(t + 1) = 0); N1..N3 must equal the primary build.
- Negative control NC1, perturbed quartic (every sampled kernel): one random coefficient (stream seeded from
  `(seed, p, curve, L, 3)`) of G is changed by a random non-zero amount and the quartic recounted; the perturbed
  quartic must not reproduce `P_J` or `P_J(-T)` (hits are counted and reported).
- Negative control NC2, swapped labels: the label test is re-evaluated with the opposite label (`jac` <-> `twist`);
  the count of informative kernels that pass under the swapped label is reported and must be 0. At p = 3 mod 4
  this is also the result under the alternative convention `kappa = +1` (all labels flipped).
- Independent recheck (`check.py`, Python and numpy, no shared code): `P_J` from the census N, N1 and N2 of every G
  recounted by brute force over F_p and F_{p^2}, `P_X` from NX, the classification and the tallies.
- Byte-identical rerun: the whole `run` on the frozen sample is executed a second time into a separate directory;
  the sha256 of every `run_p*.jsonl`, `ka47_builder.jsonl`, `kacount.txt` and `summary.txt` must be equal.
  Timings are written to a separate file that is not compared.
- Gate summary for a kernel to count as measured: build status `ok`, X integral and inside the Weil bound, the
  C recount equal to the census `N`, `nJ` equal and prime, `c` and the recomputed label equal to the census. A
  gate failure is reported and the kernel counted as `invalid_measurement`, not as a pass or a mismatch.
  [pcc:unverified]

## 7. Decision rule and disposition

- A mismatch is a measured kernel with `P_X` different from the one the label predicts (informative kernels only).
  Every mismatch is reported verbatim with prime, curve, kernel index, `P_X`, `P_J`, `P_J(-T)`; none is dismissed
  or re-run to make it disappear (a rerun is reported next to it).
- A build failure (status other than `ok`) on a non-degenerate census label is reported as a failure of the
  builder or of the label (a vanishing even theta-null would mean the codomain is hyperelliptic, contradicting a
  non-degenerate label), by prime and kernel; it is not counted as a pass.
- Disposition `validated`: every gate and control behaves as stated, and the label test passes on every
  informative kernel of the sample; the statement is limited to the sampled kernels and to the order of the
  codomain Jacobian (the characteristic polynomial). `invalid_measurement`: a certificate (known answer,
  recount, replay, rerun) fails. `insufficient_evidence`: fewer than 30 informative kernels in a label stratum of
  the primary primes. Anything else: the mismatches are the result. No rate is extrapolated beyond the sample:
  a 95% Clopper-Pearson interval for a per-kernel label error rate is reported with the caveat that kernels of
  one curve are not independent. [pcc:unverified]

## 8. Reproduction

`run_all.sh` (build `--locked`, `selftest`, `ka47`, `kacount`, `sample` and byte comparison with the committed
manifest, `run`, `analyze`, `check.py`, then the rerun and the hash comparison). Environment, rustc and cargo
versions, binary sha256, git commit and tree state, and the input hashes are written to
`results/provenance.txt` by the script. Files larger than 64 KiB are not committed (the rerun directory is
not committed; its hashes are).

## 9. What this does not show

No isogeny on points, no map J -> Jac(X), no DLP transfer, nothing at cryptographic size, nothing about the
population outside the sample, and nothing about the 5-3 Frobenius type or curves with no rational kernel. The
census labels at p = 53..97 are the lab's `chi_18` evaluation; this check compares them with a point count of a
quartic built by an algorithm that has the same mathematical specification.
