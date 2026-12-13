# Minimum section lengths across all rational K3 fibres

[Report and proof](REPORT.pdf) · [Source](REPORT.tex) · [Transcript](run.txt) · [Native census](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres.rs)

**Four factors are sometimes necessary and always sufficient for the minima certified through height 18 here.** Three fail on 5,473 points across 735 fibres. The [eight fibres at zero](../smoothness_k3_covering_20261211/) all pass. This is a complete census for the given cap on the [eight models](../smoothness_k3_20261206/fixtures.tsv). No inference about other surfaces, unrestricted heights or speed follows. [pcc:unverified]

## What fails

A pure factor is a signed section of Shioda height four. The augmented dictionary also allows ±S on IDs 2 and 7. A word must specialize to the target **and attain its least height**. For every label in the first shell mapping to the target, minimize word length. On these data three fail exactly when every such label requires one signed S on ID 2 or 7 and none of the residuals is a sum of at most two pure factors. A single long label cannot prove failure. There are even 56 signed labels requiring five factors on ID 2, but no point needs five at its minimum. [pcc:unverified]

| Fixture and codes | Smooth fibres | Fibres needing four | Points needing four | Points with no pure minimum |
|---|---:|---:|---:|---:|
| [1](records/codes-1.txt) | 1,022 | 0 | 0 | 0 |
| [2](records/codes-2.txt) | 2,040 | 46 | 291 | 152,892 |
| [3](records/codes-3.txt) | 4,094 | 0 | 0 | 0 |
| [4](records/codes-4.txt) | 8,188 | 0 | 0 | 0 |
| [5](records/codes-5.txt) | 1,020 | 0 | 0 | 0 |
| [6](records/codes-6.txt) | 2,040 | 0 | 0 | 0 |
| [7](records/codes-7.txt) | 4,094 | 689 | 5,182 | 375,400 |
| [8](records/codes-8.txt) | 8,190 | 0 | 0 | 0 |

At s = 1, the first examples in coordinate order are [ID 2, (124, 988)](records/first-2.tsv) at height 12 and [ID 7, (305, 1383)](records/first-7.tsv) at height 14. Each linked file also gives the first examples of shorter augmented words where pure factors fail. For the four-factor failures, the expanded tables give 2,745 primitive polynomial witnesses up to negation. Seventeen points have ordinate zero. [pcc:unverified]

## How to reproduce and inspect a point

From the repository root, use Bash, GNU coreutils and recent stable Rust. Allow about 4 GB free for regenerated data. [pcc:unverified]

```sh
cd research/smoothness_k3_fibres_20261211
EXPORT_DIR=/tmp/k3-fibres bash replay.sh
rustc --edition=2021 -O read.rs -o /tmp/k3-read
/tmp/k3-read /tmp/k3-fibres 2 1 | awk '$1 == 124'
/tmp/k3-read /tmp/k3-fibres 7 4093 | sed -n '1,5p'
```

The last two arguments are fixture ID and base parameter, with p denoting infinity. The reader seeks to the selected fibre. It returns signed labels, both minimum lengths and the IDs for reconstructing words. Pure length −1 means unattainable at the minimum. The replay regenerates #7838 as a control, checks all heights and both lengths at zero and matches the [export digests](EXPORTS.sha256). Omit `EXPORT_DIR` to remove generated files on exit. To recompute the pinned rank inputs use the [earlier FLINT instructions](../smoothness_k3_panel_20261211/). Build the PDF with two runs of `pdflatex -halt-on-error REPORT.tex`. [pcc:unverified]

## How to read the records

- Each compact file has one seven-character base-36 code per parameter from 0 through p, wrapping after 32 codes. Seven dashes denote a singular fibre. Characters 1–3 give fibre order. Character 4 is the known image index plus 10 for a branch parameter. Character 5 is half the largest covered minimum plus 10 if any known image point needs greater height. Character 6 is maximum augmented length. Character 7 is maximum pure length or 6 for a pure miss. Lengths refer only to covered points.
- Expanded `fibres-ID.tsv` gives the same census with counts for every parameter. Histogram slots start at zero, in steps of two for height and one for length. The last pure slot counts impossible pure minima. `labels-ID.tsv` stores the lexicographically nonnegative sign, original label, integral basis coordinates, extra count and word. `atoms-ID.tsv` has one atom per line in lexicographic order. IDs start at one, ±1000 means ±S. Negate the sum for a negative label ID.
- Little-endian `points-ID.bin` holds 16 bytes per point. Three unsigned 16-bit fields give s, x and y (65535 twice for the origin). Two unsigned bytes give height and augmented length. Two signed 32-bit IDs give augmented and pure witnesses, zero if absent. Within a smooth fibre the origin comes first, then finite points by x and y. `sections-ID.tsv` uses ascending coefficients for X/Z² and Y/Z³. Negate Y for the opposite target.
- Height 254 means inside the known specialization image with minimum above 18 (393,348 points). Height 255 means outside that image (121,558 points). Full-rank certificates prove 102,466 impossible on IDs 4, 7 and 8. The remaining 19,092 on IDs 2, 3 and 6 are unresolved. Neither miss has an assigned factor count. [pcc:unverified]

The [session log](../../docs/session-logs/2026-12-11.md) records checks and limitations. The earlier zero-fibre chart retains its original scope. Operation counts in the report use the shared Linux host and exclude timing. The research-kb MCP was unavailable. The unrelated root library registry mismatch reported in #7838 remains outside this native replay. [pcc:unverified]
