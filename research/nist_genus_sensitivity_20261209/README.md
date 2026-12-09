# NIST genus-score sensitivity and observation-window audit

All 32 already recorded opposite-sign P-224 cover terms now match an
unchanged-source equation-level reconstruction/check. Together with the
168 original-model cases merged in [PR #7500](https://github.com/isogeny-labs/crypto/pull/7500),
that covers all 200 recorded terms. This is unsigned producer replay, not an
independent signed verdict. The historical omission criterion remains open.
[pcc:unverified]

| P-224 candidate | Original model | Opposite b |
|---|---:|---:|
|777 omitted|144|162|
|1485 omitted|120|156|
|5736 omitted|162|108|
|7026 published|82|104|

The score is representation-dependent, even between isomorphic elliptic
models. Its P-224 classification survives every combination of those signs:
maximum published 104 < minimum omitted 108. This is a replay of an existing
sensitivity control, not a new fitted criterion or historical prediction.
See [sign replay](sign-replay/RESULTS-PUBLICATION.md). [pcc:unverified]

The Rust table audit separately reproduces all 28,560 rules in the recorded
35-metric/window/aggregation/direction family. Two different algorithms
agree on the complete set of 22 conditional label masks. [pcc:unverified]

| Relabeling constraint | Some rule separates | Total labelings |
|---|---:|---:|
|Same count per stream|684|4480|
|Same count and final candidate published|22|126|

The second fraction is exactly 11/63, about 17.46%. It accounts for a stated
observation-window condition, not all exploratory choices. It does not
replace the first null or import another researcher's set-cover result.
Neither fraction is a historical-cause probability. The table audit checks
recorded integers, not the upstream arithmetic of all 35 metrics or
the d=8..15 observations. See [cross-check](null-audit/RESULTS-v2.md). [pcc:unverified]

## Reproduce

No new curve, point count, RNG or statistical sampling is needed. New tools
are std-only Rust 1.85.1; existing native C++/GMP sources remain unchanged.

    cargo test --offline --manifest-path research/nist_genus_sensitivity_20261209/Cargo.toml
    cargo run --offline --release --manifest-path research/nist_genus_sensitivity_20261209/Cargo.toml --bin nist-endpoint-null -- research/nist_genus_sensitivity_20261209/null-audit/cover-metrics.csv

The optional 32-case existing-control replay instructions and hard resource
bounds are in [REPRODUCE](sign-replay/REPRODUCE.md). Do not rerun scientific
work to obtain CI success. Every case retains its model-bound witness,
stdout/stderr/status and resource receipt. First launcher syntax/import
build failures and pre-publication prose findings remain in the evidence.
No native case failed, timed out or was omitted. [pcc:unverified]

Compiled binaries are deliberately not shipped. Their historical identity
receipts remain; rebuilding source elsewhere is not claimed to reproduce
a binary hash across machines. Historical local manifests keep their
original scope and names. The new DELIVERY-MANIFEST.sha256 binds delivered
files from the repository root and does not imply that every referent of
a historical pre-run receipt is shipped.

The current list is `DELIVERY-MANIFEST-v2.sha256`; the first delivery
manifest remains an immutable record of the unpublished initial payload.
The 144 KB uncompacted document render was rejected by artifact policy and
is excluded from this Git delivery. Its exact source, log and hash are
retained; the public report is the visually checked 35 KB compact PDF.
See `review-evidence/render001/OMISSION.json`. All 32 native witness packets
and their raw checker outputs are delivered.

The source-reading pass [records](source-reading/README.md) specific public
1997 minutes, slides, a 1999 discussion and primary reconstruction metadata.
Those inspected portions supply no caller/rejection log. Complete
copyrighted reading copies are excluded, as is the denied auxiliary
archive. Source bodies with unresolved CDX digest mismatches are qualified.
No contact, account change, upload, paid job or scientific launch occurred.
[pcc:unverified]

The next discriminating evidence is an independently specified historical
caller/decision rule or genuinely independent labelled control. The score's
arithmetic and sensitivity alone do not meet that obligation. The 60,000-curve
baseline remains unrun and the old 5869345/20037600 tail is unchanged.

`CUSTODY-MAP.tsv` explicitly maps four unpublished raw failure/manuscript
snapshots to `.txt` evidence names. Their bytes are unchanged; they remain
visible as failure inputs, rather than live Rust targets or current report
prose. This mapping does not rename or rewrite any committed historical
study or proof subject. Initial local manifests retain their original path
scope; use the delivered manifest for current file readback.
