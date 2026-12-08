# Adaptive dense-cap screen for q-only projective pair lift

Frozen 2026-11-29 after the q-only panel in draft result PR #5520 and before this screen's code or measurement. This is adaptive to that panel, not a new holdout. [pcc:unverified]

## Question and prior evidence

The symmetric `q=x1*x2` lift is an exact re-presentation of the balanced projective `m=4` S3 system, with quartic pair links and four F4 free variables. In the frozen 1,000,000-`max_nnz` panel, all 64 p769/t3 rank calls stopped at a degree-five dense reducer with 1,165,069 attempted entries. The 27 valid relation rows gave total rank 5/5 but uncensored F4 rank 0/5. The first question here is whether modestly raising that guard lets a positive F4 call *complete*; a lower partial operation count before the guard does not answer it.

Sources checked: Semaev 2004 Theorem 1 and explicit S3 (https://eprint.iacr.org/2004/031.pdf), Petit–Kosters–Messeng PKC 2016 §§2–4 on the unproved F4 scaling (https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf), `src/cryptanalysis/ic_framework/pkm_semaev.rs`, and `research/projective_pairlift_f4_20261129/RESULTS.md` from PR #5520. The prior source SHA is `014f64e3da69dbb3c900c9de2a28ac0cf1dca610` and prior panel manifest SHA-256 is `231224f2f5444d5a28ef6b48e4dbcd87d72ae6a3514cc672edb6bd0e6a3ceb32`.

## Fixed screen and conditional rank stage

- Run eight fresh-process screen cells: public curves `(769,2,5,751)` and `(12289,2,28,12373)` × cancellation and fixed-scalar target × `max_nnz` 2,000,000 and 4,000,000. Fix `t=3,m=4,g=1,mode=projective,tree=balanced,pair_lift=1`, Kummer base, F4, descent, `grid_crossover=0`, degree cap 12 and cooperative solver budget 250 ms. Preserve the original 1,000,000-cap panel as the comparator without rerunning or substituting it.
- Each cell gets one CPU, 4 GiB address space, 30-second process deadline, fresh base and oracle, exact group-law reference, signed witness check, separate F4 and extraction field work, matrix/stopped-step counts, stdout/stderr and source/binary SHA. No rerolls or replacement cells. A process termination or invalid output is an observed failure.
- A positive screen call *qualifies* only if the p769 cancellation target returns a correct witness with `budget_exceeded=0`, no timeout, no oversize and no pairs above the degree bound. If neither cap qualifies, do not run the rank stage. If one or both qualify, select the smaller qualifying cap and run 64 fresh p769/t3 rank targets `[k]G`, `k=1..64`, at that cap. Independently replay target coordinates, signed witnesses and coefficient rows, and report rank over `F_751` for all hits and separately for uncensored F4 hits. Preserve all failed/absent records.
- Report cold phase timings and resource use as local diagnostics. F4 elimination work and root extraction work remain separate. A finite completion and rank observation still would not establish `p^{o(1)}` per-attempt cost; that needs an asymptotic solver argument.
