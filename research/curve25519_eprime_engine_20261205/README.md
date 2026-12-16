# Wave-7 follow-up: the E' engine check (2026-12-05)

**Class.** This is a component measurement on the algebraic (summation-polynomial) track for the
family miniatures k = 16, 18 and 20: exact coverage, counted F4 cost and engine hit rate for m = 2
bits bases on the 2-isogenous curve E' = E/<T0> against the same bases on E. It is not a leaderboard
row, not a solve, and it changes no order against the generic baseline or Pollard rho. The protocol
([PROTOCOL.md](PROTOCOL.md)) was frozen before any data (`FREEZE.md`, `FREEZE.sha256`, commit
dc7ebbfb49); the engine addition it needed (explicit short-Weierstrass input `w=<p>,<a>,<b>` and the
`twoisog` subcommand of `curve25519_family`) is commit 2de7c113d3, binary sha256
`a7d8ee6a3c83983f5d25a225447c756a6c538c792f87683aca174a11f66aead4`. The PDF is [REPORT.pdf](REPORT.pdf).

## Question

Wave 7's lead L3 left one positive: by exact census, plain x-frames on E' cover 1.21 to 1.24x the
order-r targets that x-frames on E cover at t = 4, fading toward 1 as t grows [pcc:unverified]. That was
coverage only. Does the gain survive at engine cost: is the F4 decomposition as cheap on E' as on E,
does the engine find the relations the census predicts, and what is the derived cost per relation
once the isogeny transport of each target is charged?

## Answer

**Instrument valid (P1, P5, P6, P7 held); the lead is not confirmed at engine level under the frozen rule, because P2 and P4 failed. The cost side is neutral to within 5e-5 and E' covers more than E in every cell, so the failures are of the preregistered magnitudes and of two confidence-interval clauses, not of the direction.** [pcc:unverified]

1. **The F4 cost per target barely depends on the curve.** The mean counted `field_ops` per
   target agree between E and E' to within 5e-5 in all 9 (k, t) cells, and to within 1e-5 in 8 of
   them; the largest gap is 4.2e-5 at (18, 6), consistent with the per-target spread there
   (z = 0.52). Descriptors
   `n_vars, sym_terms, input_terms, input_degree` identical), so P3 held [pcc:unverified]. The m = 2
   system's shape is fixed by (t, m, form); only the roots differ. The transport charge (one
   inversion and two multiplications per target, the inversion priced at 1.5 ceil(log2 p)
   multiplications) is below 3e-6 of the per-target cost [pcc:unverified].
2. **E' covers more than E in every cell, but not with the magnitudes the lead predicted.** The
   E'/E coverage ratio over 200 translation frames per arm is 1.17 to 1.28 at t = 4, 1.03 to 1.10 at
   t = 5 and 1.04 to 1.13 at t = 6; the bootstrap CI excludes 1 in 7 of 9 cells (not at (16, 5) and
   (16, 6)). P2 failed as frozen: (16, 5) is below its band [1.04, 1.18] with a CI that includes 1, and
   (18, 6) and (20, 6) are above the band [1.01, 1.11]. The L3 census (2000 Moebius frames) had given
   1.05 to 1.06 at t = 6; here the t = 6 ratio does not fade [pcc:unverified].
3. **The derived cost per relation favours E' at t = 4 and mostly at t = 5 and 6, but P4 failed.**
   Cost per relation E'/E (transport charged) is 0.78 to 0.86 at t = 4 with every upper bound below 1,
   0.91 to 0.97 at t = 5 and 0.89 to 0.96 at t = 6; the single failure of P4 is (16, 5), whose upper
   bound is 1.037 [pcc:unverified]. Because P3 held exactly, this ratio is the inverse of the coverage
   ratio up to the transport term, as the protocol's unit note anticipated.
4. **The engine finds what the census predicts.** In the 4 yield cells the engine's hit counts against the exact census of frame j = 0 are 50 against 58.5 expected (E, t = 4, 20,000 targets), 45 against 53.6 (E', t = 4), 51 against 43.9 (E, t = 5, 10,000 targets) and 102 against 117.0 (E', t = 5); |z| <= 1.38 in all four, so P5 held. The engine finds the census relations on E' as on E; nothing is lost in the Weierstrass-input path. [pcc:unverified]
5. **Controls.** P1 (this census reproduces L3's means within 3 SE) held in 18 of 18 cells, largest
   |z| = 2.51 at (20, 6, E'). P6 (A/A, two independent frame sets on E) held in 8 of 9 cells; the
   exception is (16, 5), 0.919 [0.856, 0.986]. P7 held: the binary sha256 is in every cell record and the
   target sequences of the three recorded flat-study cells are reproduced exactly [pcc:unverified].

![E' against E](eprime_engine.svg)

Left: the E'/E coverage ratio per (k, t) with 95 % bootstrap intervals; crosses are L3's census ratio;
shaded bands are the preregistered P2 ranges. Middle: the F4 cost ratio per target (1 to within 5e-5; the axis is offset by 1e-5).
Right: the derived cost per relation E'/E with transport charged. Every value shown is
[pcc:unverified].

## Reading (post hoc, hypotheses only)

- The direction of the L3 positive reproduces at the engine's base kind (translation frames, bits base)
  in 9 of 9 cells, and the cost side is neutral to within 5e-5, so at t = 4 the component effect of about
  0.8x cost per relation is real on these miniatures as far as this instrument can tell [pcc:unverified]. The failed
  predictions are mostly about magnitude: the t = 6 ratio at k = 18 and 20 (1.13) sits above the L3 band. In
  both cells the E arm's mean came in low against L3 (z = -2.31 and -1.00) while E' came in high (z = 1.12
  and 2.51); the ratio of two 200-frame means is noisier than the preregistered band allowed. A
  retest would need about 4x the frames per arm at t = 6 to resolve 1.06 from 1.13. At (16, 5) the
  failure is not only of magnitude: P2's CI-excludes-1 clause failed there too, and the interval at
  (16, 6) includes 1, so the direction rests on the 7 of 9 cells whose intervals exclude 1
  [pcc:unverified].
- (16, 5) is the odd cell on every count: a low E'/E ratio, the one A/A exclusion of 1, and the one P4
  failure. The A/A result says its E arm is itself about 8 % high against a second E frame set, which is
  enough to produce the other two. Nothing in the frame rule distinguishes k = 16, t = 5
  [pcc:unverified].
- None of this changes the distance to rho, imported from `curve25519_frame_search_20261103`: the best
  algebraic arm stands at 18x rho-neg at w = 0, 9.6e5x at w = 0.1 and 5.9e6x at w = 1
  [pcc:unverified]; a coverage factor of at most 1.28 at t = 4 cannot move those orders.

## Unit note

The F4 library on today's main counts `field_ops` differently from the binary of 2026-11-15: on
identical systems the recorded flat-study cells give per-target ratios new/old of 3.336 (k = 20
subflat D = 12 m = 3, and the k = 24 member) and 2.663 (D = 7 m = 4), with identical target sequences
(`control_check.json`). A binary built from main without this task's edit gives the same new values,
so the change is upstream and not bisected here (shallow clone) [pcc:unverified]. All ratios in this study are within
one binary and unaffected; the absolute `field_ops` must not be compared with wave-6 or flat-study
numbers [pcc:unverified]. Open thread: bisect the upstream counter change.

## Run

- Census: 5,400 `subcensus` calls (3 k x 3 t x 3 arms x 200 frames), 2026-12-05 22:59 to 23:01 UTC.
- Cost: 150 `f4sub` cells (2 arms x 3 k x (10 + 10 + 5) frames; 20, 20, 10 targets), 23:01 to 23:24 UTC.
- Yield: 4 `f4sub` cells, 20,000 targets at (16, 4) and 10,000 at (16, 5) per arm, 22:59 to 01:29 (2026-12-06) UTC.
- Frames, seeds, caps: PROTOCOL.md "Instrument". Everything is in `cells/` with `ext` metadata (lo, seed,
  wall, command, binary sha256); `run.log` is the launch log; `smoke/` holds the role-8 smoke runs
  (not data). Analysis: `python3 analyse.py cells` (frozen) writes `analysis.json` and `analysis.md`;
  `figure.py` draws the figure.
- Incident: the cost-phase runner crashed at launch on a tmp-file race with the two other processes
  writing `cells/twoisog_k16.json` (the runner used one tmp name); no cell had been written. It was
  relaunched alone after the twoisog files existed; the frozen runner was not edited (`run.log` NOTE).

## Disclosures

- No Conductor task (not installed in this container), no EKS run (the study is a counted-unit CPU
  study on a shared 4-core host; wall times recorded, not analysed), no S3 resume checkpoint push (the
  upload token expired on 2026-11-12 and the AWS CLI is absent; `.resume/RESUME.md` was filled locally),
  no benchrec record (no benchmark row), no VALIDATION.json (no leaderboard row), no pcc claim (no
  signing key here): every result sentence carries [pcc:unverified].
- The research knowledge base and the lead atlas were unreachable from this runtime; sources checked are
  the repository files named in PROTOCOL.md.
- The engine addition was first dispatched to a larger-model agent, which stopped on its own
  safeguards before starting; the work was redone by a smaller-model agent and reviewed here (tests:
  11 pass; rustfmt clean on the file; clippy `-D warnings` fails only on pre-existing unknown-lint
  names in the library on this toolchain).
- The owner marked PR #6956 ready for review while the yield phase was still running; the write-up,
  validation and the ACTIVE tick followed in the same PR.
- Validation: Validated by two independent agents (pass_with_errata, report: validator-report.md/json): freeze hashes and every cell start after commit dc7ebbfb49 hold, the exact m = 2 census was recounted on all 5,400 cells and every one of the 60,000 yield targets certified against an independent coverage set with no mismatch, 22 F4 cells replayed exactly, and the frozen verdict rule re-applied from the raw cells gives the same result as the README (instrument valid; not confirmed at engine level because P2 and P4 failed); the errata are wording (the 'within 1e-5 in all 9 cells' cost sentence is wrong at (18, 6), 4.2e-5), a run-window time, missing [pcc:unverified] tags on post hoc sentences, and analysis-script clause omissions, none of which changes any prediction or the verdict [pcc:unverified].
  The errata and what was done about them are in [ERRATA.md](ERRATA.md); the validator's own code is
  under `validation/`.
