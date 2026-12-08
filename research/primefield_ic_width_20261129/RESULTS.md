# Native replay and rank-aware witness-width screen

Frozen protocol: `PROTOCOL.md`. Every successful call used the coordinate-only B677 fixture from `../primefield_ic_e2e_20261129/b677.json` and passed the separately copied native Rust verifier (`../../examples/primefield_ic_verify.rs`, source SHA256 `b80925470ae742f3bb6846a1670e2e0338bb2792ab092020bef856934ad213be`, binary SHA256 `91ca8d592dbe753338422effc9f3884fefafd86770f0ed136c9b01485bb0361e`). The verifier implements its own affine curve arithmetic, SplitMix64 query reconstruction, signed relation replay and sparse modular elimination; it imports no producer curve or rank code. It also rejected a changed query coefficient after the transcript hash was recomputed. Historical Python records are retained but were not used for this screen. [pcc:unverified]

## Frozen B677 baseline

| Arm | Queries | Admitted rows | Useful rows | First target pivot row | Root entries scanned | Cold local diagnostic (ms) |
|---|---:|---:|---:|---:|---:|---:|
| `first` | 674 | 631 | 631 | 631 | 2,034,977 | 2,548 |
| `multi:4` | 333 | 630 | 630 | 629 | 2,311,678 | 2,866 |
| `multi:16` | 114 | 635 | 633 | 632 | 2,120,009 | 2,707 |
| `all` | 11 | 680 | 668 | 668 | 5,040,574 | 5,651 |

All four recovered 987654321, passed `dG=Q`, and were independently replayed by the native qualifier. These are one-run development diagnostics on a shared host, with no A/A spread, native graph comparison, or matched rho control. They do not establish a speed ordering or exponent. The `first` arm had the smallest observed cold time in this screen while using the most queries. The earlier same-workload [Semaev fast-path report](../semaev_fast_path_rank_20261125/REPORT.md) already identified the first-versus-all rank-rate tradeoff; this screen resolves it for the merged coordinate-input CLI and explicitly includes intermediate widths. [pcc:unverified]

The first attempted `first` launch never invoked the solver because `/usr/bin/time` was absent. Its empty output and error are retained under `evidence/*-first.txt` and `result-first.json`; `first_retry1` is the valid frozen retry. No result was overwritten.

## Rank-aware candidate

Source commit `1f2ab2fcbf`, source SHA256 `d69a837d9b23dae266d04cef44c54e0143514dd2dccce67f4dcc4a44a0c24a59`; copied immutable binary SHA256 `13748cf95dda57265689fa319e9d34411a08f5b2fc59ecf0087be707a14363d9`. It ranks each signed witness in the projection callback and stops immediately when the target pivot appears. The candidate B677 `all` transcript is byte-for-byte identical to the first 668 rows of the frozen baseline, then ends. It recovered 987654321 and passed native independent replay. The toy `first`, `multi:4`, and `all` candidate transcripts also match their respective historical baseline prefixes through first target pivot, with scalars 37 verified. [pcc:unverified]

| B677 `all` | Baseline | Rank-aware candidate | Saved |
|---|---:|---:|---:|
| Queries | 11 | 11 | 0 |
| Admitted rows | 680 | 668 | 12 |
| Root entries scanned | 5,040,574 | 4,860,192 | 180,382 (3.58%) |
| Compatible roots visited | 4,286 | 4,126 | 160 |
| Recovered scalar | 987654321 | 987654321 | exact |

Toy `all` stops at row 28 rather than 51 and scans 41 rather than 82 root entries. The B677 candidate's local cold diagnostic was 5,550 ms. These single-run wall readings are not a matched performance claim. The measurable result is the exact saved work with the same replayed relation prefix and scalar; the pair-root table still has quadratic support size and this change gives no new asymptotic decomposition source. A matched EKS Spot comparison against the latest signed-couple graph control and rho remains separate. [pcc:unverified]

Raw results, transcripts, native replay outputs, stderr, and distinct pre/post-call manifests are under `evidence/`, with hashes in `evidence/SHA256SUMS`. The original no-preprocessing graph source and the active p^(2/5) exponent lane were not modified.
