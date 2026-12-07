# Supplemental postrun metadata audit

This native Rust command audits the frozen `p=8191,B=32` m8 census receipt
after the original qualified verifier ran. It does not replace that verifier.
Run `m61-dickson-m8-postrun-audit audit CENSUS_JSON` and compare the emitted
`receipt_sha256` with the frozen panel summary before using its result.

The audit recomputes all 32 Dickson roots by direct field scanning, the 18
canonical rational lifts, the signed four-column entry count, the row count,
coverage and rank over `F_59`, the histogram from each saved section's `u`
coefficient, the histogram's distinct count and largest bin, and the 70
ordered 4+4 partitions per saved row. It checks that raw matches split into
overlap rejections and disjoint matches. The payload-byte check verifies the
receipt's `48,960 × 32` integer identity: 32 bytes is the recorded frozen
producer `Four` layout on x86_64, not a measured heap allocation.

The original qualified verifier is still needed for elliptic point replay,
complete row-set matching, normalized section interpolation, octic/Dickson
division, and subgroup log relations. This audit deliberately does not prove
those statements; a changed label or section can keep all audited metadata
unchanged. Producer field-operation counters, Cayley candidate count, wall
time, and peak RSS are not independently recomputed by this command. The
panel runner separately records process timing, RSS, binary hashes and call
outputs.

`audit-archive ARCHIVE_DIR` verifies the compact evidence package. It checks
the manifest and every recorded copy or gzip chunk, concatenates gzip chunks,
decompresses each stream, and recomputes original byte lengths and SHA256
values. Four core files (`analysis.json`, `census.json`, `census.stdout`, and
`panel_summary.json`) must be present as gzip records and match SHA256 pins
recorded from the frozen original panel. It then reruns the supplemental
metadata audit on the recovered census bytes and checks that the recovered
summary names the same frozen receipt. The qualifier binary is intentionally
omitted from the package; its original SHA256 is checked against the pinned
custody value, but no binary bytes can be reconstructed from the archive.
