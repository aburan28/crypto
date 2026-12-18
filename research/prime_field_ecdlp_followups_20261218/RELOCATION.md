# Prime-field ECDLP follow-ups (relocated from `isogeny-labs/isogeny-labs`)

This lane relocates the prime-field ECDLP follow-up research out of the
`isogeny-labs/isogeny-labs` website repository into `isogeny-labs/crypto`, where cryptanalysis
research belongs, following the precedent of #8029 (sat-pdp import) and #8330 (certificate-replay
relocation, which moved the `#133`–`#187` stack the `#188`–`#268` chain continues). [pcc:unverified]

The website repository's `research/prime-field-ecdlp-followups/` directory is deleted as the
cutover once this lane lands, so the research has exactly one home.

## Contents and provenance

1. **The `#188`–`#268` chain delta** (the misplaced stack): base `58de875acf3556047854c26896e34e9b8fc980d3`
   (`codex/recover-empty-eight-row-extension`, tip of the #137–#187 stack already relocated in #8330;
   the first relocation PR #188 branched from it) to tip `e233905df078a04c703c1bf72322aced18cfe3e9`
   (`codex/resolve-three-retained-phases-with-interior-witnesses`, PR #268): 136 files added,
   2 modified (`native-packed-batches.c`, `wide-certificate-streaming.py`), 0 deleted. Every file
   was verified byte-identical to the chain tip by git blob hash at relocation time.
   [pcc:unverified]
2. **The original 100-lead first-pass content** (the website repository's default branch state at
   `ab46329494a10922ae95d6fb9e47585f5d65ace8`, identical to the chain base for these files):
   `001-014.md`/`.py` through `086-100.md`/`.py`, `relation-verification.md`, and the original
   `README.md` (preserved verbatim below this note). The chain never modified these files, so the
   three trees (website default branch, chain base, chain tip) agree blob-for-blob here.
   [pcc:unverified]
3. **The 55 baseline files shared with `research/prime_field_certificate_replay_20261211/`** (the
   #8330 lane) are not duplicated in this lane.

## Runtime-required baseline copies and vendored website dependencies

The probe harness (`compile_probe` in `compact-earlier-anchor-probes.py`) and the first-pass
replays need these files next to themselves; they are preserved verbatim:

| File | Provenance | Blob |
| --- | --- | --- |
| `native-packed-batches.py` | website repo, unmodified across base/tip | `7ddd0d4290a2ec521f6f9cba69580f729a0e7fc3` |
| `relation-verification.py` | website repo, unmodified across base/tip | `4a038f70452ebaa71f76b44ed40c588e675f272e` |
| `tools/sitegen/__init__.py` | website repo tip (vendored import closure) | `c9100c4a8dcfa7e92dcfc099291eb2ca38e8ca6d` |
| `tools/sitegen/worked/__init__.py` | website repo tip (vendored import closure) | `13339892e197dcc151dfb49adee7e887806d2cb1` |
| `tools/sitegen/worked/arith.py` | website repo tip (vendored import closure) | `f76c2e5443b0f8b75ee2cf8ea9bdc922113e1051` |
| `tools/sitegen/worked/splitting.py` | website repo tip (vendored import closure) | `1f33dd4f89280448fa3ced3a652d7324a203581c` |

`relation-verification.py`, `029-042.py` and `057-070.py` import `tools.sitegen.worked` arithmetic
from the repository root. This lane vendors that minimal import closure (stdlib-only) under `tools/`
so the replays run here without patching any script; both repositories' `tools/` are namespace
packages, so set `PYTHONPATH` to this lane's directory. `001-014.py` additionally imports
`pdpsat.ecc` from `experiments/sat-pdp`; crypto's equivalent lives in
`research/sat_pdp_prime_field_20261108/pdpsat/`, so that one replay needs a path shim or the
website repository layout — it is preserved as evidence and was not rerun here. [pcc:unverified]

## Per-PR provenance (the `#188`–`#268` chain)

The chain is linear: each PR is based on the head branch of the previous PR.

| PR | Branch | Head commit | Title |
| --- | --- | --- | --- |
| [#188](https://github.com/isogeny-labs/isogeny-labs/pull/188) | `codex/recover-empty-ten-row-continuation` | `d05514aaf929` | Recover exact retention when both votes disappear at ten rows |
| [#199](https://github.com/isogeny-labs/isogeny-labs/pull/199) | `codex/recover-sole-rival-ten-row-vote` | `dff1d6f8bf2c` | Recover exact retention when the rival is the sole ten-row vote |
| [#200](https://github.com/isogeny-labs/isogeny-labs/pull/200) | `codex/recover-rival-eight-row-majority` | `e33144a67a94` | Recover exact retention when the rival wins the eight-row vote |
| [#201](https://github.com/isogeny-labs/isogeny-labs/pull/201) | `codex/recover-two-vote-eight-row-deficit` | `6d9e3b02d463` | Recover exact retention when the rival wins both eight-row votes |
| [#202](https://github.com/isogeny-labs/isogeny-labs/pull/202) | `codex/recover-rival-four-row-sweep` | `1e10ad34efde` | Recover exact retention when the rival wins all three four-row votes |
| [#203](https://github.com/isogeny-labs/isogeny-labs/pull/203) | `codex/recover-two-vote-four-row-deficit` | `9ed4de389d73` | Recover exact retention with two exclusive rival votes at four rows |
| [#204](https://github.com/isogeny-labs/isogeny-labs/pull/204) | `codex/recover-single-rival-four-row-vote` | `d9ddf961a99f` | Recover exact retention with one exclusive rival vote at four rows |
| [#205](https://github.com/isogeny-labs/isogeny-labs/pull/205) | `codex/recover-split-four-row-vote` | `a2eb3310b341` | Recover exact retention when the four-row scan splits one vote each |
| [#206](https://github.com/isogeny-labs/isogeny-labs/pull/206) | `codex/recover-neutral-four-row-votes` | `7bc8529934c6` | Recover exact retention when all three four-row windows are neutral |
| [#207](https://github.com/isogeny-labs/isogeny-labs/pull/207) | `codex/recover-earlier-four-row-win` | `8ff45b9aa1b9` | Recover exact retention when the earlier nominee wins the four-row scan |
| [#208](https://github.com/isogeny-labs/isogeny-labs/pull/208) | `codex/recover-shared-later-witness` | `0d0722e4a852` | Recover exact retention after shared matches or misses at the later witness |
| [#209](https://github.com/isogeny-labs/isogeny-labs/pull/209) | `codex/recover-misleading-intervening-witness` | `763c66abc239` | Recover exact retention when an intervening witness favors the earlier rival |
| [#210](https://github.com/isogeny-labs/isogeny-labs/pull/210) | `codex/recover-shared-earlier-and-later-witnesses` | `e634b4909647` | Recover exact retention when both period witnesses are shared |
| [#211](https://github.com/isogeny-labs/isogeny-labs/pull/211) | `codex/recover-misleading-sole-later-witness` | `f2e31eb5dcdd` | Recover exact retention after a misleading sole later witness |
| [#212](https://github.com/isogeny-labs/isogeny-labs/pull/212) | `codex/recover-overlooked-fitting-later-witness` | `7c8827f111c9` | Recover exact retention when a fitting later witness is overlooked |
| [#213](https://github.com/isogeny-labs/isogeny-labs/pull/213) | `codex/recover-intervening-window-later-rival` | `4369e0f2c864` | Recover exact retention when an intervening window favors the later rival |
| [#214](https://github.com/isogeny-labs/isogeny-labs/pull/214) | `codex/recover-agreeing-rival-witnesses` | `8285c9372811` | Recover exact retention when both period witnesses agree on a rival |
| [#215](https://github.com/isogeny-labs/isogeny-labs/pull/215) | `codex/recover-short-overlap-period` | `a587089eab37` | Recover exact retention when a short overlap leaves no later witness |
| [#216](https://github.com/isogeny-labs/isogeny-labs/pull/216) | `codex/recover-short-deciding-window` | `192d295fe445` | Recover exact retention when the deciding window does not fit |
| [#217](https://github.com/isogeny-labs/isogeny-labs/pull/217) | `codex/recover-short-fallback-scan` | `f8655353dddd` | Recover exact retention when the fallback scan does not fit |
| [#218](https://github.com/isogeny-labs/isogeny-labs/pull/218) | `codex/recover-short-scan-extension` | `6edc3cfd407e` | Recover exact retention when the scan extension does not fit |
| [#219](https://github.com/isogeny-labs/isogeny-labs/pull/219) | `codex/recover-short-scan-continuation` | `6f19748cdeb1` | Recover exact retention when the scan continuation does not fit |
| [#220](https://github.com/isogeny-labs/isogeny-labs/pull/220) | `codex/recover-ambiguous-later-witness` | `7a10971a6328` | Recover the sole fitting period after an ambiguous later witness |
| [#221](https://github.com/isogeny-labs/isogeny-labs/pull/221) | `codex/recover-long-period-behind-short-stride` | `1a795e90acab` | Recover the fitting long period behind a corroborated short stride |
| [#222](https://github.com/isogeny-labs/isogeny-labs/pull/222) | `codex/recover-long-period-after-seed-mismatch` | `87bc334d2a53` | Recover a fitting long period when a short stride fails its proof seed |
| [#223](https://github.com/isogeny-labs/isogeny-labs/pull/223) | `codex/recover-long-period-incomplete-aligned-seed` | `5abaf015f865` | Recover a fitting long period when the short aligned seed is incomplete |
| [#224](https://github.com/isogeny-labs/isogeny-labs/pull/224) | `codex/recover-long-period-over-budget-aligned-seed` | `6b7532d477a6` | Recover a fitting long period when the complete aligned seed exceeds its proof budget |
| [#225](https://github.com/isogeny-labs/isogeny-labs/pull/225) | `codex/recover-short-period-after-held-long-budget-miss` | `2a354967b112` | Recover a fitting short proof when the sole held long stride exceeds its proof budget |
| [#226](https://github.com/isogeny-labs/isogeny-labs/pull/226) | `codex/recover-short-proof-below-corroboration-cutoff` | `2919cddca438` | Recover a fitting short proof below the long-overlap corroboration cutoff |
| [#227](https://github.com/isogeny-labs/isogeny-labs/pull/227) | `codex/recover-compact-short-proof-behind-long-rivals` | `7abd80160514` | Recover a fitting short proof behind two over-budget long strides below the corroboration cutoff |
| [#228](https://github.com/isogeny-labs/isogeny-labs/pull/228) | `codex/recover-compact-rival-after-held-anchor-miss` | `c9515ff14b7c` | Recover a fitting rival long proof after a compact held stride loses its second anchor |
| [#229](https://github.com/isogeny-labs/isogeny-labs/pull/229) | `codex/recover-compact-rival-after-both-anchor-misses` | `eedcc8780c9e` | Recover a fitting compact rival when both second anchors miss |
| [#230](https://github.com/isogeny-labs/isogeny-labs/pull/230) | `codex/recover-compact-held-after-both-anchor-misses` | `37615680bb45` | Recover a distinct compact held proof when both second anchors miss |
| [#231](https://github.com/isogeny-labs/isogeny-labs/pull/231) | `codex/resolve-compact-proof-tie-with-third-anchor` | `b12cdf02920d` | Resolve two fitting compact long proofs with a third anchor |
| [#232](https://github.com/isogeny-labs/isogeny-labs/pull/232) | `codex/recover-tied-compact-held-with-third-anchor` | `000661f445eb` | Recover a distinct tied held proof with a third anchor |
| [#233](https://github.com/isogeny-labs/isogeny-labs/pull/233) | `codex/resolve-compact-tie-earlier-complete-anchor` | `82bc86471892` | Resolve a compact tie with an earlier complete anchor |
| [#234](https://github.com/isogeny-labs/isogeny-labs/pull/234) | `codex/resolve-latest-complete-compact-anchor` | `d3fe8ece8ecf` | Resolve compact ties at the latest complete earlier anchor |
| [#235](https://github.com/isogeny-labs/isogeny-labs/pull/235) | `codex/resolve-compact-tie-length-279` | `2f2d24a20039` | Resolve compact ties at the length-279 boundary |
| [#236](https://github.com/isogeny-labs/isogeny-labs/pull/236) | `codex/resolve-compact-ties-with-visible-partial-second-misses` | `80d484a4848d` | Resolve compact ties with visible partial second misses |
| [#237](https://github.com/isogeny-labs/isogeny-labs/pull/237) | `codex/resolve-compact-ties-with-disjoint-earlier-windows` | `88e202fcad49` | Resolve compact ties with two disjoint earlier windows |
| [#238](https://github.com/isogeny-labs/isogeny-labs/pull/238) | `codex/resolve-length-272-partial-shorter-second-miss` | `d0a4d8719374` | Resolve compact ties at length 272 with a visible shorter second miss |
| [#239](https://github.com/isogeny-labs/isogeny-labs/pull/239) | `codex/resolve-length-271-overlapping-earlier-windows` | `082244942f33` | Resolve compact ties at length 271 with overlapping earlier windows |
| [#241](https://github.com/isogeny-labs/isogeny-labs/pull/241) | `codex/resolve-length-270-two-partial-windows` | `2e2ee73ff409` | Resolve compact ties at length 270 with two partial windows |
| [#242](https://github.com/isogeny-labs/isogeny-labs/pull/242) | `codex/resolve-length-269-without-second-rows` | `f788db7afdc4` | Resolve compact ties at length 269 without visible second rows |
| [#243](https://github.com/isogeny-labs/isogeny-labs/pull/243) | `codex/resolve-length-268-asymmetric-change-budgets` | `a2144ce98968` | Resolve compact ties at length 268 with asymmetric change budgets |
| [#244](https://github.com/isogeny-labs/isogeny-labs/pull/244) | `codex/resolve-length-267-one-complete-window` | `5962d54f3e65` | Resolve compact ties at length 267 with one complete common window |
| [#245](https://github.com/isogeny-labs/isogeny-labs/pull/245) | `codex/resolve-length-266-three-row-overlap` | `d045c7bd030e` | Resolve compact ties at length 266 with a three-row rival overlap |
| [#246](https://github.com/isogeny-labs/isogeny-labs/pull/246) | `codex/resolve-length-265-zero-stride-257-changes` | `322e17a9bc87` | Resolve compact ties at length 265 with zero stride-257 changes |
| [#247](https://github.com/isogeny-labs/isogeny-labs/pull/247) | `codex/resolve-length-264-one-row-overlap` | `11f43039ca6d` | Resolve compact ties at length 264 with a one-row rival overlap |
| [#248](https://github.com/isogeny-labs/isogeny-labs/pull/248) | `codex/resolve-length-263-warm-no-rival-overlap` | `fc3b239a038e` | Resolve warm compact ties at length 263 without rival overlap |
| [#249](https://github.com/isogeny-labs/isogeny-labs/pull/249) | `codex/resolve-length-262-final-visible-row` | `4a4085df0fcd` | Resolve warm compact ties at length 262 with one visible first-prefix row |
| [#250](https://github.com/isogeny-labs/isogeny-labs/pull/250) | `codex/resolve-length-261-one-complete-window` | `c10f1e01b242` | Resolve warm compact ties at length 261 with one complete overlap window |
| [#251](https://github.com/isogeny-labs/isogeny-labs/pull/251) | `codex/resolve-length-260-three-row-overlap` | `846e38dc8e15` | Resolve warm compact ties at length 260 with three visible overlap rows |
| [#252](https://github.com/isogeny-labs/isogeny-labs/pull/252) | `codex/resolve-length-259-shifted-short-seed` | `3db8f8f4abc1` | Resolve warm compact ties at length 259 with a one-row earlier short seed |
| [#253](https://github.com/isogeny-labs/isogeny-labs/pull/253) | `codex/resolve-length-258-single-visible-row` | `6f809d52c4ce` | Resolve warm compact ties at length 258 with one visible overlap row |
| [#254](https://github.com/isogeny-labs/isogeny-labs/pull/254) | `codex/replay-length-257-from-retained-263` | `4f8a0360f69a` | Replay warm length-257 records from a verified stride-263 seed |
| [#255](https://github.com/isogeny-labs/isogeny-labs/pull/255) | `codex/replay-length-257-after-phase-tie` | `fbcc76584cd5` | Resolve a repeated-pair phase tie in warm length-257 replay |
| [#256](https://github.com/isogeny-labs/isogeny-labs/pull/256) | `codex/replay-length-257-after-later-pair-tie` | `7c2dd68877b2` | Resolve a later-pair phase tie in warm length-257 replay |
| [#258](https://github.com/isogeny-labs/isogeny-labs/pull/258) | `codex/replay-length-257-after-three-row-tie` | `b784c51c98e5` | Resolve a three-row phase tie in warm length-257 replay |
| [#259](https://github.com/isogeny-labs/isogeny-labs/pull/259) | `codex/intersect-warm-length-257-phase-windows` | `00d44ece4886` | Intersect disjoint phase windows in warm length-257 replay |
| [#260](https://github.com/isogeny-labs/isogeny-labs/pull/260) | `codex/intersect-three-warm-phase-windows` | `0d0f58306795` | Intersect three phase windows in warm length-257 replay |
| [#261](https://github.com/isogeny-labs/isogeny-labs/pull/261) | `codex/intersect-four-warm-phase-windows` | `65b0de8a2798` | Intersect four phase windows in warm length-257 replay |
| [#262](https://github.com/isogeny-labs/isogeny-labs/pull/262) | `codex/intersect-five-warm-phase-windows` | `7572b4e92d70` | Intersect five phase windows in warm length-257 replay |
| [#263](https://github.com/isogeny-labs/isogeny-labs/pull/263) | `codex/intersect-six-warm-phase-windows` | `4d24034930ce` | Intersect six phase windows in warm length-257 replay |
| [#264](https://github.com/isogeny-labs/isogeny-labs/pull/264) | `codex/resolve-six-window-ties-with-tail-row` | `9d76efab1f49` | Resolve six-window phase ties with one tail row |
| [#265](https://github.com/isogeny-labs/isogeny-labs/pull/265) | `codex/resolve-tail-row-ties-at-final-row` | `a9ed837cbf76` | Resolve tail-row phase ties at the final present row |
| [#266](https://github.com/isogeny-labs/isogeny-labs/pull/266) | `codex/resolve-two-retained-phases-with-interior-witnesses` | `fa581870f49a` | Resolve two retained phases with bounded interior witnesses |
| [#268](https://github.com/isogeny-labs/isogeny-labs/pull/268) | `codex/resolve-three-retained-phases-with-interior-witnesses` | `e233905df078` | Resolve three retained phases with bounded interior witnesses |

## Standing and language policy

- Every file is preserved verbatim as historical Python/C micro-benchmark evidence; no numbers
  were recomputed or promoted during relocation. [pcc:unverified]
- Per AGENTS.md ("Implementation language: no Python"), any further execution or extension of
  these benchmarks in `isogeny-labs/crypto` should move the driver to native Rust rather than
  extending the historical Python scripts. [pcc:unverified]
- Relocation verification (2026-12-18): `compact-retained-three-phase-probes.py` was run once in
  the relocation worktree against the frozen PR #266 baseline
  (`fa581870f49a29b3ddd8e42f8109d6677e9bdf1d`); every assertion passed (nomination, length-257
  replay and decision checks across the phase-set streams). This is a relocation-integrity check,
  not a new measurement. [pcc:unverified]

## How to run

The chain probes are self-contained: they compile `native-packed-batches.c` with and without
counter instrumentation and compare behaviour against a frozen baseline directory containing the
previous step's `native-packed-batches.c`, `native-packed-batches.py` and
`relation-verification.py`.

```sh
LANE=research/prime_field_ecdlp_followups_20261218
BASE=<frozen previous-PR source directory>
PYTHONPATH="$LANE" python3 "$LANE/compact-retained-three-phase-probes.py" "$BASE"
```

The first-pass replays (`001-014.py` … `086-100.py`, `relation-verification.py`) run from this
lane with `PYTHONPATH` set, subject to the `pdpsat` note above; the original `README.md`
immediately below describes their content and was written for the website repository layout.

## Carried-over open task

Website-repo PR #268 (draft, "Resolve three retained phases with bounded interior witnesses",
goal-task `e0c0fe624852a887b63e4511`) is closed in favour of this lane; the task is re-queued in
`docs/ACTIVE.md` so the work continues here.
