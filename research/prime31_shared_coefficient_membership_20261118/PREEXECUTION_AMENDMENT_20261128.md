# Selector-SAT local rebuild amendment

Frozen 2026-11-28 before any registered selector candidate or grader row was
read. This amendment changes no curve, panel, seed, label, Boolean encoding,
solver source, arm, rung order, cap, work measure, stopping rule, or decision
rule in `PROTOCOL_SELECTOR_SAT_20261120.md`.

The original release binaries are not Git artifacts. Rebuilding their exact
unchanged sources with the pinned Rust 1.99.1 compiler on the current local
host produced deterministic new ELF bytes because the link environment is not
fully bound by the 2026-11-20 receipt. The source and lockfile hashes still
match that receipt exactly. The rebuilt candidate, isolated selector grader,
and source-linked native CNF/XOR solver are bound by
`toolchain/selector-build-receipt-20261128.json`; a clean rebuild reproduced
the same three hashes.

Only `run_registered_case.sh` and `run_registered_grader.sh` use the new
selector-only receipt. The RR9/F4 launchers retain their original receipt and
predicate boundary. External CryptoMiniSat/CaDiCaL arms are not enabled by
this amendment because no replacement external-solver binary is bound here.

Development qualification completed before the amendment was published:

- selector candidate: 16 passed, 0 failed;
- source-linked native SAT solver: 75 passed, 0 failed; and
- no registered B4/B6/B8 relation or isolated grader panel was generated,
  read, or solved.

The checkpoint gate remains the first action in both registered launchers.
Failure to upload a current resume checkpoint blocks every scientific row.
Compact summaries, hashes, resource records, and witness replays may be
committed only after that gate succeeds; generated formulas and full models
remain checkpoint artifacts. All standing remains `[pcc:unverified]`.
