# Evidence custody

## Artifact-store location

The authoritative raw-evidence manifest is [`evidence/.artifacts.json`](evidence/.artifacts.json). All 11 raw files are stored content-addressed under:

```text
s3://clyde-frog/store/sha256/<first-two-hex-digits>/<full-SHA-256>
```

Remote verification completed with **11 entries, 11 hydrated, 0 not pulled, 0 problems** using the repository's `AWS_PROFILE=isogeny` artifact workflow. No credentials are included in this document or the PR.

The four original pursuit reports (`lead-B11.md`, `lead-B12.md`, `lead-B13.md`, and `LEADS_BATCH3.md`) are separately preserved byte-for-byte through [`historical/.artifacts.json`](historical/.artifacts.json), with **4 hydrated, 0 not pulled, 0 problems**. This avoids rewriting their pre-PCC prose while keeping the exact historical bytes available. Across both manifests there are 15 raw/historical files.

The manifest covers:

- `b12_cnf_run.log`, `ladder_run.log`, `ladder_run2.log`, `wall_run.log`;
- `receipt.json`, `receipt_b12_cnf.json`, `receipt_multiscalar.json`, `receipt_wall.json`;
- fresh packaging logs `pr_b11_word.log` and `pr_b12_word.log`;
- `b13_postcall_transcription.txt`, explicitly labeled post-call evidence rather than a raw process capture.

A redundant human-readable copy is available as [crypto#7792 evidence comment](https://github.com/isogeny-labs/crypto/pull/7792#issuecomment-7611602591). The clyde-frog manifest is authoritative; the comment is only a browsing convenience.

## Upload and verification history

The first upload attempt without an AWS profile failed with `NoCredentials`, and an unsigned request was denied. The user then directed use of the clyde-frog bucket. Retrying with the configured `isogeny` profile succeeded. A batch invocation initially included the generated dotfiles in its own manifest; that generated manifest was discarded and regenerated from only the 11 raw evidence files. The final remote verification above covers the corrected manifest.

## Source integrity

`SHA256SUMS` pins the committed frozen Python sources, benchmark manifest, consolidated report, visual, and PDF. Historical pursuit-report hashes are pinned by `historical/.artifacts.json`. The source snapshots were copied byte-for-byte from the historical workspace after the packaging checks described in `REPORT.md`.

## Verification boundary

The evidence contains producer coordinate checks and historical solver output, not an independent signed verdict. No `PCC-*` claim is minted. The B13 transcription is later reconstruction and cannot substitute for an independent replay. Full CNF wall campaigns were not rerun for this migration.
