# Reducing the height-16 K3 triple pool

[Four-page report and charts](REPORT.pdf) · [LaTeX](REPORT.tex) · [Signed words](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three/triples/top.rs) · [Support computation](solve.rs) · [Independent checker](check.rs)

**51 of 67,509 height-16 classes suffice.** Keep the 23,634 lower triple classes, all original signed factors including ±S on fixture 7, and no pair additions. The resulting fixed dictionaries preserve two-letter coverage at the original minimum height for all 152,076,755 reachable points. The minimum number of height-16 classes summed across the separate fixtures lies between **24 and 51**. [pcc:unverified]

| Fixture | Full height-16 pool | Lower bound | Retained | Gap | Minimum deletions causing a failure in the full pool |
|---|---:|---:|---:|---:|---:|
| 4 | 16,288 | [15](records/weights-4.tsv) | [37](records/keep-4.tsv) | 22 | [60](records/break-4.tsv) |
| 5 | 16,288 | 0 | 0 | 0 | Impossible |
| 7 | 18,645 | 0 | 0 | 0 | Impossible |
| 8 | 16,288 | [9](records/weights-8.tsv) | [14](records/keep-8.tsv) | 5 | [197](records/break-8.tsv) |

Each retained class has a private obstruction in its dictionary. The [construction](cover.rs) uses greedy coverage, deletion and attempted two-for-one exchanges. The exchanges did not improve the final sizes. The lower bound charges each orbit twice its integer weight. A singleton pays both shares, a pair pays one per endpoint. The [independent calculation](audit.rs) sums each class's charges and divides total demand by the maximum charge, rounding up. The proof and exact integer values are in the report. No cardinality optimum is claimed on fixtures 4 or 8. [pcc:unverified]

## Why two height-16 letters?

A top letter is a genuine triple of height 16. Its support is its class up to sign. The support of a word is the set of top classes it uses. Only the 5,050 signed exceptions at (0,14) in [the all-point study](../smoothness_k3_pairfree_20261212/) require a new word. We retain the earlier constructions on all other reachable points, including those at infinity. Four residual points on fixture 8 are fixed by negation. The 102,466 nonimages have no lift. Singular fibres and unresolved fixtures 1, 2, 3 and 6 remain separate. [pcc:unverified]

Of the exceptions, 5,046 admit one top occurrence and all 5,050 admit two distinct top classes. None admits a repeated top letter. The four points requiring two distinct classes are two sign orbits on fixture 4. The representatives at [parameter 163](records/lifts-4-00.tsv) and [parameter 1415](records/lifts-4-03.tsv) share their unique minimizing label of height 36. Each has 176 possible supports. Both use the retained slots −27781 and −25245. [pcc:unverified]

## Deleting classes from the full pool

Every single deletion and every joint deletion of two distinct classes loses zero points. No class is essential in the full pool and there are no minimal destructive pairs. Even counting cross-surface choices, all 2,278,698,786 unordered pairs are safe. Within fixtures 4 and 8 respectively, 128 and 920 classes occur in no minimal support. Fixtures 5 and 7 have no residual targets, so all their classes have zero incidence. [pcc:unverified]

The sharp thresholds in the table follow from packing disjoint supports on every orbit and exhibiting a matching set of deletions on one orbit. The [full checker](proof.rs) checks all minimizing labels against the earlier orbit counts and specializes every signed word on the original models. The [native run](run.txt) and [checker log](checks.txt) list costs. The 52 [expanded tables](EXPORTS.sha256) add 35,492,779 bytes. This study makes no speed or general smoothness claim. [pcc:unverified]

## Reproduce and query

Use recent stable Rust with Cargo, Bash, awk and GNU coreutils. Include the prior `research/smoothness_k3_*` studies and `research/smoothness_fp_20261205` in a sparse checkout. Allow about 7 GB free for the full replay. Run from this directory.

```sh
bash replay.sh --compact
d=/tmp/k3-top
EXPORT_DIR="$d" bash replay.sh
"$d/read" "$d" 4 163 7756 3879
"$d/read" "$d" 4 163 7756 4312
"$d/read" "$d" 8 627 5737 0
"$d/read" "$d" 4 8191 1 1697
```

The compact run enumerates words from all supplied residual ties, checks the deletion certificates and audits both dictionary bounds. It assumes the supplied population and lifts. The full run regenerates the earlier censuses from pinned traces and checks all polynomial witnesses. Use a fresh output directory or omit `EXPORT_DIR` to discard generated data. To reproduce the staged clean run, first run the prior study's full replay with its own export directory. Set `PRIOR_DIR` to that directory when running this study. This checks the input digests and repeats the shared triples regression. Keep the previous directory in place because this mode uses a symbolic link.

The [reader](read.rs) accepts `DIR ID S X Y`. Use the prime as S at infinity and `O O` for the identity. It scans the residual cases and chosen supports. Other points use the prior reader constrained to (0,14). In the polynomial catalog coefficients are in ascending order for X/Z² and Y/Z³. Negate Y modulo the prime for a negative slot. Original atom j negates to 273 − j, ±1000 denote ±S, and zero is padding.

## How to read the records

- `lifts-ID-NN.tsv` lists parameter, x, smaller y, minimum height, old length and all labels. Concatenate the numbered chunks in order. Row numbers are one-based. The first eight label entries are numerators over three, followed by coefficients of N and S. Fixtures with no residuals have no chunks.
- Expanded `cases-ID.tsv` adds the unordered signed words. `pool-ID.tsv` includes every positive top slot. `catalog-ID.tsv` includes each slot used by the residual words.
- Expanded `support-ID.tsv` lists every inclusion-minimal support per orbit. Mode bits 1, 2 and 4 describe availability of one occurrence, a repetition and two distinct top classes before removing supersets. `modes-ID.tsv` counts signed targets by old length and mask.
- Expanded `single-ID.tsv` lists weighted incidence in minimal supports and single-deletion loss for every class. Joint loss is the sum of the two single losses minus overlap plus new failures. The sparse correction files `changes-ID.tsv` are empty apart from headers here. `loss-ID.tsv` includes all zero-loss choices. `break-ID.tsv` gives the sharp deletion example when one exists.
- `keep-ID.tsv` pairs retained classes with private rows. Expanded `chosen-ID.tsv` gives a working support per orbit with a duplicated index for a singleton. This duplication is a storage convention. `lower-ID.tsv` gives a disjoint-list packing and `weights-ID.tsv` the stronger integer certificate.

Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the report. The [session log](../../docs/session-logs/2026-12-12.md) records the two clean stages. Research-kb MCP and Lean were unavailable. Verification used Rust.
