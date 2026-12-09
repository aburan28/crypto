# NIST higher-genus evidence recovery and mechanism check

Follow-up to merged [PR #5305](https://github.com/isogeny-labs/crypto/pull/5305),
tracked in [PR #7488](https://github.com/isogeny-labs/crypto/pull/7488).
The historical skipped-curve criterion remains unresolved.

## Recreated result

All 168 unchanged-source reconstruction/check pairs completed with normal
zero exits. The Rust reducer matches all 168 original cover terms, all 21
score sums and all 152 available detailed genus-2 metrics. Source snapshots,
model copies, hashes, argv, raw outputs and per-process resource receipts are
retained in `evidence/cohort001/`; reduction is in
`evidence/reduction001/`. No native case failed, timed out or was omitted.
These are unsigned producer replay results, not a signed independent verdict.
[pcc:unverified]

| Stream | Largest published sum | Smallest omitted sum |
|---|---:|---:|
|192|160|208|
|224|82|120|
|239|128|144|
|256|138|150|
|384|192|No omitted control|
|521|136|No omitted control|

The new table includes all ten publications and eleven omissions. The old
score, models, historical sources and proof subjects remain unchanged.
[pcc:unverified]

For P-256, both elliptic degrees are 6, so the score difference uses the
genus-2 quotients. It is not pointwise dominance: at `d=0` the published
genus-2 degree is 10 and the omitted degree is 4, giving cover degrees 30
and 12, although the published eight-term sum is lower (138 versus 150).
This compares fixed replayed values, not a new fitted rule. [pcc:unverified]

| Requested requirement | Current status | Evidence or remaining gap |
|---|---|---|
|Equation-level arithmetic across all 21 controls / 168 terms|Recreated, unsigned|All cohort packets and zero statuses|
|Reproduce the fixed ranking without refitting|Recreated, unsigned|Rust reduction, every original term and sum|
|Compare relevant genus-2 / elliptic differences|Replayed, unsigned|Per-term and per-curve native tables|
|Compare historical base-point/b explanations|Partial|Primary draft procedure checked; omitted historical points/caller still unknown|
|Separate post-hoc fits from independent predictions|Maintained|Original search calibration retained; no holdout invented|
|Explain the historical omissions|Open|No authenticated extra acceptance rule, caller or decision record recovered|

## What is being recovered

The November 28 run was observed locally to reproduce all 168 fixed cover
terms and all 21 scores. Its complete packets and report were not among the
144 files merged by #5305. On December 9 the selected workspace had none of
the prior checkout directories. Those console observations are therefore
historical observations, not a recovered raw-data deliverable.

`RECOVERY.json` freezes the unchanged published native sources and all
original model/score bindings. The existing administrative `run.py` is
executed unchanged; all finite-field work remains in its published C++/GMP
workers. The new reducer is a std-only Rust crate, following the current
repository tooling rule. No prior claim, keyring, source, result or proof
subject is rewritten.

The rebuilt qualification reproduces the retained P-192 #139/d7 degrees
8/8/8 and rejects all seven altered inputs. Every native process has one
allowed CPU, a 1 GiB address-space limit and a 180-second deadline, with a
3600-second whole-wrapper deadline and no automatic retries. The original
21 models, `d=0,...,7` and score are fixed; no curves are added or removed.
These are unsigned producer development checks. [pcc:unverified]

The full cohort's execution state is recorded in
`evidence/cohort-launch.status` and `evidence/cohort001/COMPLETE.json`.
The Rust reducer requires all 168 normal zero-exit checks, every original
cover term and sum, all 152 available detailed genus-2 metrics, consistent
elliptic factors across `d`, and correct integer least common multiples.
The old detailed CSV has no P-384/P-521 rows; their 16 cover terms are still
compared with the original score rows. Missing prior details remain missing.

## Reproduction

```sh
# Existing published fixture path; directory must not exist.
python3 research/nist_genus_replay_20261127/run.py NEW_DIRECTORY --cohort

# New native reducer, no third-party Rust dependencies.
cargo test --offline --manifest-path research/nist_genus_recovery_20261209/Cargo.toml
cargo build --release --offline --manifest-path research/nist_genus_recovery_20261209/Cargo.toml
nist-genus-reduce ORIGINAL_scores.csv ORIGINAL_cover-metrics.csv COHORT_DIRECTORY NEW_OUTPUT_DIRECTORY
```

Source snapshots, binary hashes, exact argv, raw exits and outputs accompany
the retained native packets. The reducer refuses replacement and withholds
the headline table if any term, status, duplicate degree, sum or consistency
check fails. Tests include malformed CSV, duplicate/missing/zero/noninteger
degrees, altered terms and sums, incorrect lcm and elliptic-factor drift.
[pcc:unverified]

## Historical mechanism: what the actual draft says

The earlier archive search left the end of the archive-labelled November
17, 1997 draft unread and relied on unpinned summaries. This recovery read
H.5 and Appendix I within that tail, then checked the relevant algorithm
pages against the actual scan. `DOCUMENT.json` pins both public files and
gives exact section/page boundaries. Only paraphrases and source bindings
are published; the copyrighted standard is not copied here.

- **F.3.3.b, printed page 57 / PDF page 65:** the seed-derived relation
  constrains `a,b`, but their choice is not a mandated unique principal-root
  rule. The convention that matches published coefficients is implementation
  evidence, not a requirement established by this step.
- **F.3.2, printed page 55 / PDF page 63:** the listed acceptance steps are
  order/near-primality, MOV, anomalous-curve and point-order checks. No
  auxiliary higher-genus score is specified there. Inputs such as the order
  lower bound remain explicit; this is not a claim that every imaginable
  parameter setting accepts all 21 controls.
- **F.3.1, same page:** with a correctly counted prime-order curve and
  cofactor one, every nonidentity point passes the ordinary point-order
  test. An observed rejection would require another input, an implementation
  fault or an extra rule; the mathematical test alone cannot distinguish
  otherwise eligible curves. [pcc:unverified]

The inspected tail sections contain the published examples, including P-256's familiar base
point, and an ECDSA example. It supplies no rejected-candidate log or actual
caller. This closes a specific documentary reading gap; it does not prove
what the historical software executed or that no relevant records exist.
[pcc:unverified]

The predecessor tracking PR merged externally before these completed packets
were pushed. The result successor carries the complete evidence. The original
`MANIFEST.sha256` is the frozen prepublication snapshot at commit
`93938237c8324ed9900f307a1f0fa588bc428e37`; its README had an unverified-tag
lint omission. `CURRENT-MANIFEST.sha256` binds the corrected current delivery.
The earlier lint failure and the raw Rust-test final blank line are retained;
no blanket raw-output whitespace pass is claimed.

`DOCUMENT-CORRECTION.json` narrows the original receipt's overbroad whole-tail
wording: H.5, Appendix I and the named algorithms were read; the binary
example tables were not exhaustively audited. No absence claim about
uninspected sections is intended.

The newer December 6 P-256 census was also reviewed. Its actual result says
the ordinary single-root/prime-order rule would stop at valid candidate 876,
so its introductory first-candidate wording is not an explanation of 1842.
No point count, stream or completed old feature search was repeated.

## Interpretation boundary and next discriminating evidence

The eight-cover sum was selected after 28,560 tested rules. The retained
calibration, 684 of 4,480 count-preserving labelings, is about 15.27% for that
search family, excluding earlier unrelated searches. Replaying the same 21
controls supplies no holdout and does not identify historical intent.
[pcc:unverified]

The score uses the curve coefficient, not an authenticated omitted base
point. Original caller code, computed-order/decision records, or a genuinely
independent historically labelled prediction would distinguish an actual
filter from an implementation/visitation effect. An additional fitted score
or relabelled in-sample test would not. No claim is made that the full
historical goal is complete.

Conductor is explicitly waived by the user. No paid job, new random curve,
point count, DLP, scientific upload, credential change or forbidden auxiliary
archive retrieval is part of this recovery. The 60,000-accepted baseline
remains a separate unrun objective, not a substitute historical explanation.
