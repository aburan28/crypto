# Red team: nagao-nof4 dev record (commit 40a277fdf5)

Reviewer: red-team agent (Opus 5.5), 2026-12-04. Every number in this file is [pcc:unverified]: the record
has no pcc claim id. This review challenges the record. It does not change a status, and it rules neither
"supported" nor "refuted". The Coordinator and the Validator decide. The reviewer did not commit this file.

## Scope

- **Frozen artifact reviewed:** commit 40a277fdf5. Files: `README.md`, `patches/*.py` (six), `build.sh`,
  `runarm.sh`, `summ.py`, `compare.json`, `progression.json`, `stepstat.txt`, `estimates.json`,
  `dev-sources.sha256`.
- **Read only, as a cross-check:** the session scratch named in the record:
  - `nagao-nof4/runs/` (det, time and log files);
  - `nagao-nof4/build/` (the patched tree);
  - `l1c1-cost-run/out/` (the frozen reference).

  The scratch files are not durable evidence (finding F2).
- **Not done:** nothing was rebuilt or rerun, and no arm was executed.
- **Claim under review:**
  - Pruning the 28 dead trace rows and skipping the back-substitution of the 61 discarded pivot rows
    (`F4_PRUNE=3`) is exact.
  - It gives R_nagao 0.806 and R_descent_window 0.848 on the 12 p1009 targets.
  - Every det field is identical.

## Verdict: holds-with-conditions

No concrete counterexample to exactness, identity or the counted ratios was found. The ratios reproduce from
the scratch det files: R_nagao 0.80625 and R_descent_window 0.84827, both as ratios of sums. The exactness
argument as written is incomplete: it is a probabilistic certificate with no bound (F1). The raw evidence is
not durable (F2). No time measurement can see the effect (F3). The conditions are listed at the end.

## What was checked, and how to repeat it

1. **Frozen reference integrity.** I checked 48 files against the committed hashes in
   `../../l1c1-cost/runs/RAW.sha256.part*` with `sha256 -c`, and all 48 passed. They are the 12 targets'
   `arm-l1c1.primary.counted.det.json.gz`, `dexact.jsonl.gz`, `quotient.json` and `pipeline.summary.json`.
2. **Identity over every det key.** `summ.py` compares 11 keys; I compared all 27.
   - P3 (`F4_PRUNE=3`) differs from the frozen `arm-l1c1.primary.counted` det only in `counted`.
   - B3 equals the frozen det in every key, `counted` included.
   - For the base arm, P3-base, B3-base and the frozen base det are equal in every key on t0000–t0002.
3. **What `chain_at_end` covers.** It is an FNV chain over `(i, |sols|, sorted sols)` for every processed
   residual (`l1c1_cost.rs` `chain_step`). The identity therefore covers the F_p solution sets of 7,056
   replays and 12 learning runs.
4. **No cost moved between components.** Between P3 and B3, only the `nagao` component's bitops change. The
   delta is 0 in every other component on all 12 targets, and the learning bound is unchanged.
5. **Patches reproduce the tree.** I applied the six committed patches, in the README's order, to the base
   `f4_fp.rs` (`70a19e…`). The result has hash `e1d8f76d…`, the value in `dev-sources.sha256` and in the
   scratch tree.
6. **Logs match the README.**
   - All 12 targets certify the same mask, 97 of 125 rows live, with ranks `[3, 17, 27, 23, 18, 9]`.
   - There are 52 redo events: 22, 10, 15 and 5 at steps 3, 4, 5 and 6.
   - t0006 re-certified twice.
   - The base-arm logs are empty.
7. **The 12 targets are representative.** I applied R_nagao = 0.806 to the frozen run's `nagao` share. It
   predicts R_window 0.848 for t0000–t0011 and 0.852 for t0012–t0127, so I found no target-selection effect.

## Findings, ranked

### F1 (high, unsupported): "exact" rests on a probabilistic certificate with no bound, and the stated argument is incomplete

- **Evidence.**
  - README §3, "Why it is exact".
  - `patches/prune.py`, `prune_redo.py` and `prune_done.py`.
  - `f4_fp.rs`, lines 4298–4356 of the patched tree.
- **What the code guarantees, and why it is sound.**
  - Each pruned step is redone when `pivots.len() != r`, which catches both a shortfall and an excess.
  - A subset of equal rank spans the same space.
  - `rref32_deferred` stores each forward row as the reduction of that row against the span of its
    predecessors. Removing rows that lie in that span therefore leaves every live row's forward row
    unchanged. The deferred chunking does not change this.
  - Reducer choice is a deterministic function of the monomial, and `prune_done` keeps the pruned rows'
    leading monomials `done`. The reduced live rows are therefore identical.
  - `backskip`'s `back(i)` reads only the forward rows `known[i+1..]`, so the kept rows are unchanged.
- **Gap 1: the certified ranks must be the generic ranks.** The proof needs full rank ≤ r_cert on every later
  residual. The README justifies this with "rank cannot rise under specialisation" and a
  "Schwartz–Zippel-type" certificate, and neither holds as stated.
  - Specialisation needs each step matrix to be a specialisation of one generic matrix. That fails on a
    residual where an earlier step's RREF has a non-generic pivot pattern on lcm columns. The new LMs are
    unchanged there, so the trace's LM check passes. The next step's rows are then built from basis
    elements normalised differently, and their rank is not bounded by the generic rank.
  - Schwartz–Zippel needs independent uniform points and a degree bound. The three certification residuals
    are consecutive stream residuals, and no degree is given for the minors. At p = 1009, any degree above
    p makes the bound vacuous.
  - So the case "pruned rank = r_cert < full rank" passes the rank check silently. The step's new
    polynomials then differ in their tails. If the extra pivot instead has a new LM, the trace LM check
    fires and the full-F4 fallback restores correctness.
- **Gap 2: a stronger backstop that the README does not state.**
  - The replay checks every step's new LMs against the trace and stops when the staircase is at most 64.
  - If G ⊂ I and G's staircase has 64 monomials, then G is a Gröbner basis of I whenever
    dim F_p[x]/I = 64, the Bézout number.
  - In that case the final interreduction returns the unique reduced basis, so both arms agree even when an
    intermediate step diverged.
  - The remaining risk is a residual with dim F_p[x]/I < 64 whose LMs still follow the trace. There, both
    arms produce non-bases that can differ.
- **What was observed.** The chain does not diverge on any of the 7,056 replays. But the chain hashes
  solution sets. On residuals with no F_p-rational solution (Poisson(1), so about 37%), a corrupted basis
  also gives the empty set. The chain therefore witnesses only about 63% of residuals (lesson L-54849f1ae03b).
- **Cheapest falsification test: shadow mode, same binary, on the 12 dev targets.**
  - For every pruned step, also reduce the full row set.
  - Assert equal rank and identical new polynomials, and hash the interreduced basis of every residual in
    both arms.
  - Add a K = 1 stress arm whose certification starts at the residuals that triggered t0006's
    re-certifications and at one redo residual.
  - One differing basis hash refutes "exact".
- **What the frozen protocol must add.**
  - State both arguments (equal span when r_cert is the generic rank; the reduced-basis backstop when the
    dimension is 64) and the residual assumption.
  - Pre-register the certified mask (97/125) and the ranks `[3, 17, 27, 23, 18, 9]`, and flag any target
    that certifies to something else.
  - Log the full-step rank after every redo.
  - Hash the reduced basis per residual in both arms.
  - Run a shadow arm over at least one whole target.

### F2 (high, unsupported): raw evidence is not durable and the B arm's provenance is not recorded

- **Evidence.**
  - README, "Files" ("The cargo target and binaries were deleted… remain in the session scratch").
  - `runarm.sh`.
  - `dev-sources.sha256`.
- **At fault.**
  - Only summaries are committed (`compare.json`, `progression.json`). The det, time and log files exist
    only in scratch.
  - `bin_prune3` (`7de541…`) has been deleted and cannot be re-hashed.
  - `runarm.sh` records neither the binary nor the `F4_PRUNE` value.
  - The det `build` field is identical in the frozen, B3 and P3 files, so it cannot attribute a binary.
  - Nothing shows that B3 came from `bin_prune3` with `F4_PRUNE` unset. That is the README's "same binary"
    statement.
  - The harness is a dev tree. Its `l1c1_cost.rs` (`eecca02…`) differs from the frozen `l1c1_cost.rs`
    (`2cac74…`), and its base `f4_fp.rs` comes from the scratch nagao-early-abort tree.
- **Mitigation.** The P3-versus-frozen identity does not depend on B3: the frozen files pass their
  committed hashes (check 1). At review time I hashed 42 scratch run files (P3 and B3 det files for l1c1 and
  base, and the P3 logs) into the session scratch, `rt-runs.sha256`, which has sha256 `b6c88957…`.
- **Cheapest test.** Rebuild from the committed patches on a pinned commit. Run t0000 with `F4_PRUNE`
  unset and with `F4_PRUNE=3`. Compare the det bytes with the hashed scratch files.
- **What the frozen protocol must add.**
  - A `bench.record/v1` record, with the raw data in S3 by SHA-256.
  - One binary for both arms, its sha256 and the `F4_PRUNE` value written into each `time.json` or log.
  - Sources taken from a commit, not a scratch tree.

### F3 (medium, unsupported): no time measurement resolves the effect, and the patch's native overhead is unmeasured

- **Evidence.** README §4, "Thread CPU P/B … 0.966"; the scratch `runs/t*/{B,B2,B3,P3}-l1c1.time.json`.
- **At fault: the CPU ratio cannot see a 15% effect.**
  - The same host and session already contain baseline A/A repeats. Per target, B/B3 is 0.78–1.02 and
    B2/B3 is 0.90–1.29. P3/B3 is 0.86–1.21.
  - These runs are counted builds (HOOKS=1), so they also carry the hook overhead.
  - The 0.966 therefore supports nothing in either direction.
- **At fault: native work the patches add but do not charge.**
  - Vec clones: the masks in `prune_masks` and `PRUNE_DONE`/`PRUNE_DONE_V`, once per symbolic pass.
  - One thread-local HashMap lookup per replay.
  - The pruned rows' leading-monomial products, computed twice.
  - `row.clone()` for each skipped back-substitution row.

  I estimate this at ≤ 1e-3 of `nagao`, but that is a reviewer estimate, not a measurement.
- **Prior evidence.** For the trace feature itself, the counted and wall results agreed: 3.5x counted
  against about 3.2x wall (`../SUMMARY.md`, rounds 6–7). That agreement does not cover this patch's overhead
  (lesson L-60d4cdb72eac).
- **Cheapest test.** Run the frozen wall procedure (`../l1c1-cost/run.sh`, wall branch, HOOKS=0) on the 12
  dev targets with A/A. Amendment 2's wall A/A was ±0.9%.
- **What the frozen protocol must add.** A pre-registered wall verdict with an A/A gate. Until then the
  result is labelled counted-only.

### F4 (medium, wrong): "the 28 rows always reduce to zero" and "on every certified residual"

- **Evidence.** README §1; `estimates.json` option `d` ("on every certified residual"); the P3 logs.
- **At fault.** The 28 rows are dead on the certification residuals, not on every residual.
  - 52 later replays out of 7,056 (0.74%) had a pruned step short of the certified rank.
  - t0006 re-certified twice because its certification residuals disagreed.

  The redo log does not record whether the full step then reached the certified rank. Whether a
  certified-dead row was live on those residuals is therefore unrecorded.
- **Fix.** Say "dead on all certification residuals; 52 of 7,056 later replays were redone". Log the
  full-step rank after each redo, as in F1.

### F5 (medium, unsupported): block Wiedemann (option c4) dismissed as "within ±5%" and "about neutral unless matrix BM < 5e4"

- **Evidence.** `estimates.json` option `c4`; README §6, item 4.
- **At fault: the record's own numbers contradict the verdict.**
  - c4 costs 9.4e4 + (5e4 to 8e4) = 1.44e5 to 1.74e5, against Krylov + BM at 1.68e5. That is a ratio of
    0.857 to 1.036, with break-even at a matrix BM of 7.4e4, not 5e4.
  - At the optimistic end, c4 saves 2.4e4 multiply-adds ≈ 3.3e7 bitops per residual. That is about 4.6% of
    the 7.137e8 `nagao` baseline.
  - c4 is therefore unresolved and may be positive, not a negative result.
- **Cheapest test.** A count-only prototype of matrix BM on t0000's six sequences.

### F6 (medium, unpriced): no external reference (§15) and no literature check

- **Evidence.** README §2 and its "Outcome" paragraph; `estimates.json`.
- **At fault.**
  - Every row of the "F4-free solvers lose" table is an operation-count model. None was measured.
  - The replay is compared only with the lab's own baseline.
  - The §15 references are msolve (F4 with tracer, then sparse FGLM) and Magma `GroebnerBasis`/`Variety`,
    run on the exported Nagao system on the same host.
  - research-kb was unreachable for the producer. It was also unreachable for this review
    (`scripts/research-kb: no executable found`). So "no prior F4-free or parametric attempt" covers this
    repository only.
- **Classification.** Both savings are standard F4 engineering:
  - Dropping rows that reduce to zero is the trace-replay principle: the `F4Trace` doc, and Joux–Vitse's F4
    variant (ePrint 2010/157).
  - Not back-reducing pivot rows that F4 then discards is what Faugère–Lachartre-style elimination already
    does.

  This makes the result an engineering improvement [pcc:unverified] over the internal baseline. That counts as a success
  under the success criterion, but it is not an advance.
- **Cheapest test.** Export one residual system (as `examples/gb_cas_export.rs` does for other workloads)
  and time msolve on it with its internal timer, on the same host.

### F7 (low, design): the dead rows come from the trace learner, and certification may be avoidable

- **Evidence.** `f4_fp.rs` `tracked_rref_contributors`, and the record mode's `needed` rows.
- **Mechanism.** The learner runs a column-first Gauss–Jordan with row swaps and OR-ed contributor sets. It
  marks as needed some rows that are linearly dependent in the replay's row order.
- **Cheaper variant.** Record a row-order independent subset at learning time and keep the same rank check
  and redo. The three unpruned certification replays per target would then be unnecessary. Their cost shows
  on small targets: t0006 (91 residuals) has R_nagao 0.817, against 0.804–0.810 elsewhere.
- **Effect on validity.** None.

### F8 (low, wrong or unsupported numbers in the prose)

- **Unpaired per-residual comparison.** `stepstat.txt` compares replay 1 from `bin_stat` with replay 5 from
  `bin_prune3` (303,393 → 198,230). These are different residuals: cascade operations vary by up to 0.5%
  between residuals in the S3 log. Label the comparison as unpaired, or pair it.
- **Uncited descent share.**
  - "The descent is about 31% of the p1009 total" has no citation.
  - `../SUMMARY.md:316` gives 31%, after later rounds.
  - `../e2e-l1c1/README.md` gives 15.9% for the L1+C1 composition.
  - With 15.9%, the "4.7% end to end" figure becomes 2.4%.

  Cite the composition used.
- **Patch count.** README §5 says "the five patches", but the list has six (`stepstat.py`).

### F9 (low, latent bug outside the measured regime)

- **Stale `BACK_KEEP` mask.**
  - `rref32_deferred` takes `BACK_KEEP` only after its deadline checks. On a deadline return, the mask stays
    set.
  - The next `rref32_deferred` on that thread consumes a mask sized for another matrix. That call could be
    `interreduce_linear`, or a step in Off mode, which does not set the mask. The result is an index panic
    or a skipped back-substitution.
  - The F4 deadline is absolute: it is set when the options are built before the window
    (`jv_options`, 600 s). A window longer than 600 s, as at larger ladder primes, reaches it. Windows at
    p1009 take about 1.5 s, so the bug is inert there.
- **`RREF_DEAD` under `rref_blocked`.** `RREF_DEAD` is cleared on every call, so under `rref_blocked`
  (weights set) the mask would be wrong. Nagao's weights are `None`, so this is inert.
- **Cheapest test.** A unit test that runs a solve with a deadline in the past, then a second solve. Taking
  `BACK_KEEP` at function entry fixes it.

### F10 (low, protocol and scope)

- **Developed on the test set.** v1 to v3 were developed on the same 12 targets; v1's first attempt lost 3
  pivots at step 3.
  - The other frozen targets, t0012–t0127, are a cheap held-out set, though not a cold one.
  - The frozen run still needs fresh cold targets, as the README proposes.
- **Arm coverage.** Only arm l1c1 was measured. Arm c1 also replays the trace.
- **Missing protocol elements.**
  - No pre-registered numeric falsification target.
  - No §3a cost chain.
  - No distance to rho.
  - Targets are not listed by `public_sha256` or ICV1 slug.
- **Scope.** Only p1009 was tested, not the ladder primes. The redo rate should change with p.
- **Execution route.** The frozen run must follow the model-tier relay and the isolab route.

## Answers to the four questions

1. **Exactness.**
   - No counterexample was found.
   - A wrong basis that still has full certified rank is possible in principle. It needs one of two things:
     certified ranks below the generic ranks, or a later residual whose step matrix is not a specialisation
     of the generic one.
   - The rank check always detects a pruned rank different from r_cert. It cannot detect a full rank above
     r_cert.
   - The final output is protected when dim F_p[x]/I = 64 (the backstop in F1). It is not protected when the
     dimension is below 64 and the LMs still follow the trace.
   - The README's "specialisation plus Schwartz–Zippel" argument is incomplete as written.
2. **Identity.**
   - The comparison is real. P3 equals the frozen det on all 27 keys except `counted`, and B3 equals it on
     all 27, `counted` included.
   - The frozen files pass their committed hashes.
   - The targets are a prefix of the 128, and the record shows no favourable selection.
   - Two caveats: B3's binary provenance is unrecorded (F2), and the chain is blind on residuals with no
     solution (F1).
3. **Counting.**
   - Charged in full: the certification replays, the redone attempts (no counter rollback on `continue`)
     and the mask, compare and done-set bookkeeping (as words).
   - Only `nagao` moves, so nothing left the window and nothing was relabelled.
   - Uncharged: allocation, clones and one hash lookup per replay. These are small (≤ 1e-3 of `nagao`, my
     estimate) but unmeasured (F3).
4. **F4-free alternatives.**
   - Block Wiedemann (c4) is mis-summarised and may be positive (F5).
   - No external solver (msolve or Magma) was run (F6).
   - Option (a)'s symbolic map was not attempted; the record says so.
   - Two cheaper variants of the pruning itself were not tried: pruning at record time (F7), and the
     existing Faugère–Lachartre path below its 256-column threshold for the cascade.
   - I found no other obvious F4-free formulation that the record omits. I checked one: re-parametrising
     µ₀ and λ₀ by the free top coefficients q₅ and q₄ removes variables but raises the degrees, and it is
     untested.

## What the frozen protocol must add

1. A shadow arm and per-residual reduced-basis hashes in both arms, plus the K = 1 stress test (F1).
2. Pre-registered masks and ranks, and a log of the full-step rank after each redo (F1, F4).
3. One binary for both arms, its sha256 and `F4_PRUNE` recorded per run, sources taken from a commit, and a
   bench record with the raw data in S3 (F2).
4. A HOOKS=0 wall A/A and A/B through the frozen wall procedure (F3).
5. A §15 external reference (msolve or Magma) on the exported system (F6).
6. Held-out targets: t0012–t0127, then fresh cold targets and the ladder primes. Also run arm c1, a
   pre-registered numeric target, the §3a chain, and the distance to rho through the end-to-end composition
   (F10).
7. The BACK_KEEP fix before any run whose window exceeds 600 s (F9).
