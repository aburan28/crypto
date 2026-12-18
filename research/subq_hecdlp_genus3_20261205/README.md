# Sub-q HECDLP genus-3/4 breakthrough checkpoint (relocated from `isogeny-labs/isogeny-labs` #110)

This lane preserves the research content of website-repo PR #110, "Find and validate a genuinely
sub-q HECDLP algorithm in genus three or higher" (the breakthrough-4 checkpoint), out of the
`isogeny-labs/isogeny-labs` website repository and into `isogeny-labs/crypto`, following the
relocation precedent of #8029 and #8330. [pcc:unverified]

## Provenance

- Source: `isogeny-labs/isogeny-labs` PR #110, branch `codex/subq-hecdlp-breakthrough-4`,
  head commit `75b13664a953e48844ceb939a58d67462497bdc6` (opened 2026-12-05; +15,978/-210 across
  23 files).
- The 21 changed files under `crates/hyperelliptic/` are extracted verbatim from that head and
  were hash-verified at relocation time. They mirror the source repository paths under
  `crates/hyperelliptic/`. [pcc:unverified]
- The PR's `docs/ACTIVE.md` change (+15/-5) records the website repo's task-line state for the
  breakthrough-4 checkpoint; queue metadata is not duplicated here.

## Scope

This lane is the PR delta, not the whole crate: the crate base (`Cargo.toml`, the remaining
`src/` modules, the ~41 MB `results/` history, `fixtures/`, `oracle/`, `examples/`) stays in the
website repository's `crates/hyperelliptic/`, the home of that repo's pinned HECDLP genus-3/4
goal. The lane is therefore not independently compilable; to build the checkpoint, apply the
delta to the website crate (or await the owner's decision on relocating the whole crate).
[pcc:unverified]

## Standing

- Verbatim historical evidence; the source documents carry the PR's own claims, including that
  this checkpoint "does not claim an accepted novel breakthrough". [pcc:unverified]
- Website-repo PR #110 is closed in favour of this lane.