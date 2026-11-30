# Q3 m = 5 structure panel: censored analysis

Date: 2026-11-30. Frozen protocol: `PROTOCOL.md`. Source identity:
`cb234198a5f2b831b906ab06992334808f489683`. Every retained number is
`[pcc:unverified]`.

## Outcome

The native producer completed all eight model/base cells and retained the full
raw panel. The frozen 128-permutation analysis then exceeded 1,200 seconds and
was interrupted under the preregistered cap. It produced no `report.json` and
therefore no primary filter, height-filter, or secondary diagnostic decision.

This is a censored result. It does not establish a positive or negative m = 5
integer-structure conclusion. The unchanged analysis is not rerun with a larger
budget.

## What completed

- The eight native cells took 0.278 to 7.356 seconds each. Their summed cell
  time was 20.464 seconds.
- The retained raw TSV has 54,843 lines and 5,495,812 bytes before compression.
  Its SHA-256 is `42563c903aa5186f746f55961583e6346e670968b8b58913edcb8a8854222d4a`.
- The separately written native checker regenerated all cells with reverse
  triple enumeration and Fermat inversion. It matched 50,066 unique relations,
  1,032,192 histogram bins, every cost count, and zero replay rejects.
- A mutation of the first retained relation was rejected with
  `relation set mismatch` and exit 1.

The first checker attempt exposed two fail-closed checker defects. The retained
producer orders packed five-tuples by their packed integer, while the checker
initially compared lexicographic arrays. It also assumed every query had at
least one relation. Sorting the retained side and accepting a missing relation
record as an empty set repaired only the checker. The producer, raw evidence,
protocol, and analysis were unchanged.

## Requirement status

| Frozen requirement | Status | Evidence |
|---|---|---|
| Deterministic public fixture and streams | pass | `seed-manifest.json`, `evidence/config.tsv` |
| Exact complete native enumeration | pass | `evidence/raw.tsv.gz`, independent checker receipt |
| Separate producer and checker arithmetic | pass | `produce.cpp`, `check.cpp` |
| Positive controls | censored | analysis did not complete |
| Held-out primary filter gate | censored | no report was produced |
| Secondary m = 5 residue recheck | censored | permutation stage exceeded the cap |
| Fail-closed mutation control | pass | `CENSORED.json` |
| Scientific m = 5 decision | not available | censored by protocol |

## Replay

From this directory:

```bash
sha256sum -c evidence/EVIDENCE_SHA256SUMS
gzip -dc evidence/raw.tsv.gz > /tmp/q3-m5-raw.tsv
g++ -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Werror check.cpp -o /tmp/q3-m5-check
/tmp/q3-m5-check /tmp/q3-m5-raw.tsv
```

The expected final line is:

```text
CHECK_OK relations=50066 histogram_bins=1032192
```

## Next discriminating step

A successor may freeze a new residual namespace and a streaming permutation
implementation before generating its data. It must retain the same scientific
gates, use a fresh raw panel, and keep this censored attempt unchanged. Reusing
this raw panel for a newly optimized confirmatory analysis would be post-data
and cannot replace the missing frozen decision.
