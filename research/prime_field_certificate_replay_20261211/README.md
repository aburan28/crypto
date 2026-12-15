# Prime-Field Certificate Replay Follow-ups (Relocated from `isogeny-labs/isogeny-labs` #133–#187)

This directory relocates the 55 prime-field certificate replay and streaming-verification
benchmark PRs (`#133`–`#187`) out of the `isogeny-labs/isogeny-labs` website repository into
`isogeny-labs/crypto`, where cryptanalysis research and micro-benchmarks belong. [pcc:unverified]

## Provenance

| Source PRs | Source branch | Source commit SHA |
| --- | --- | --- |
| `isogeny-labs/isogeny-labs` #133 | `codex/certificate-batch-replay` | `abf16428cbb6922e29ef84e8df16ab7230d40b7b` |
| `isogeny-labs/isogeny-labs` #134 | `codex/compact-certificate-indices` | `a230e5b1bf73877b87aeee62b2d448fde84a7c66` |
| `isogeny-labs/isogeny-labs` #135 | `codex/reusable-certificate-tables` | `7b383f03e7c18296a47d72f83b36473744cf15ad` |
| `isogeny-labs/isogeny-labs` #136 | `codex/packed-validated-point-tables` | `7c526e806a07aca568b7edfe7f59bf0dfb2e93d5` |
| `isogeny-labs/isogeny-labs` #137–#187 | `codex/recover-empty-eight-row-extension` | `58de875acf3556047854c26896e34e9b8fc980d3` |

## Standing and Language Policy

- Every file here is preserved verbatim from the source PRs as historical Python/C
  micro-benchmark evidence; no numbers were recomputed or promoted during relocation. [pcc:unverified]
- Per `AGENTS.md` ("Implementation language: no Python"), any further execution or extension
  of these certificate-replay benchmarks in `isogeny-labs/crypto` should move the driver to
  native Rust rather than extending the historical Python scripts. [pcc:unverified]
