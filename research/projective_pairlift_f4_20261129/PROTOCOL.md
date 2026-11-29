# Symmetric product lift of balanced projective S3 pairs

Frozen 2026-11-29, after the balanced-tree panel in draft PR #5503. This is
an adaptive candidate, not an independent holdout. [pcc:unverified]

## Question and source basis

The balanced `m=4` system has two leaf-pair `S3` equations of total input
degree six. For each finite leaf pair define one new free variable
`q_i = x_(2i-1) x_(2i)` and write `s_i = x_(2i-1)+x_(2i)` as an expression.
Semaev's explicit `S3` formula becomes, for the normalized projective
pair-sum abscissa `(u:z)`,

`(s²-4q)u² - 2(s(q+a)+2b)uz + ((q-a)²-4bs)z² = 0`.

The definition `q-x1*x2=0` is quadratic; the rewritten S3 link is quartic.
The terminal `S3((u:z),(v:w),xR)` and both identity-chart normalizations
remain as in the balanced candidate. This adds two free variables (four in
total), under the native F4 backend's `MAX_FREE=5`; introducing both `s` and
`q` as independent variables for each pair would exceed that bound. The
question is whether lower input degree outweighs the extra F4 variables
and equations at tower depth three. The same formula handles `z=0`: with
`u=1` it requires `s²-4q=(x1-x2)²=0`, the expected pair cancellation
condition. It does not by itself prove solver completion.

Sources checked: Semaev (2004) Theorem 1 and explicit S3,
https://eprint.iacr.org/2004/031.pdf; Petit–Kosters–Messeng (PKC 2016)
§§2–4 on prime-field low-degree map systems and unproved solver scaling,
https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf;
`src/cryptanalysis/ic_framework/pkm_semaev.rs`; and the checksummed balanced
panel `research/projective_balanced_f4_20261129/RESULTS.md`. No novelty,
first-fall-degree, or asymptotic smoothness claim is made.

## Controls and frozen panel

- Accept the pair lift only with `m=4,mode=projective,tree=balanced` and reject
  other sizes, trees and charts. Check the polynomial identity at finite
  pair sums, one identity pair, two identity pairs against a finite target,
  and invalid `(0:0)` coordinates before the panel. Keep the terminal and
  signed group-law witness check.
- Use the same public toy curves `(769,2,5,751)` and `(12289,2,28,12373)`,
  Kummer bases `t in {2,3}`, `g=1`, cancellation and fixed-scalar targets,
  and degree caps 8 (`t=2`) and 12 (`t=3`). Compare balanced projective
  without and with the pair lift: 16 paired arm attempts.
- Add 64 fresh rank targets `[k]G`, `k=1..64`, at `p=769,t=3,m=4` in the
  pair-lift arm. Replay target coordinates, signed witnesses and coefficient
  rows separately, and compute rank over `F_751`. Report F4-uncensored
  relations separately from solver-censored fallback rows.
- Each target and arm is one new process rebuilding factor base and oracle.
  Use F4, descent, zero grid crossover, `max_nnz=1000000`, solver budget
  250 ms, one CPU, 4 GiB address space and 30-second process deadline.
  Retain all exits, timeouts, stdout/stderr, source/binary hashes, per-phase
  timings, matrix and stopped-step counts, separate grid work and raw
  SHA-256 checksums. No rerolls or replacement cells. Local times are
  diagnostics; no EKS claim follows from this host.

The success screen is exact group-law agreement, uncensored `t=3` F4 work
within the same limits, and independent nonfallback rank. Even those finite
observations would require a separate asymptotic solver argument before a
`p^{o(1)}` per-attempt claim.
