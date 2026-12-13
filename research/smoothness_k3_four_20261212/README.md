# Height-16 triples on K3 fixture 4

[Report and chart](REPORT.pdf) · [TeX](REPORT.tex) · [All forced cases](records/branches.tsv) · [Dictionary](records/witness) · [Deletion losses](records/impact.tsv) · [Replay](replay.sh)

**The minimum lies between 25 and 34 classes.** The prior [15 to 37 interval](../smoothness_k3_top_20261212/) had width 22. The new width is 9. The exact size is open. Together with [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7, this gives **38 to 47** across the four resolved fixtures, each with its own dictionary. [pcc:unverified]

Keep the 272 original signed factors and all 5,504 genuine triple classes through height 14, with no genuine pair additions. Each height-16 class costs one, with both signs available on every fibre. Words allow repetitions and up to two letters at the point's original minimum lift height. The result covers all 67,114,045 reachable points on 8,188 smooth fibres of [fixture 4](../smoothness_k3_20261206/fixtures.tsv). It makes no general smoothness or speed claim. [pcc:unverified]

## Why one compulsory choice helps

The [pair-free reader](../smoothness_k3_pairfree_20261212/) at triple cap 14 leaves 4,274 signed targets of old lengths three, four and five (262, 3,552 and 460). All are on 39 finite fibres, none fixed by negation. The earlier construction handles infinity and fixed points. There are 49,350 nonimages. Parameters 748, 1299, 3645 and 7888 are singular. Fixtures 1, 2, 3 and 6 remain unresolved. [pcc:unverified]

A word's support is its set of height-16 classes. Removing a proper superset preserves feasibility since its smaller support already has a word. The [previous check](../smoothness_k3_top_20261212/check.rs) enumerates every signed word over all 2,728 minimizing labels. The [new verifier](verify.rs) checks 386,926 singleton supports and 356,240 joint supports against the projected lists or the two forced rows. Rows 277 and 934 have identical lists of 176 two-class supports and no singleton. Every feasible dictionary contains at least one such pair. The cases may overlap. [pcc:unverified]

For each other row, [build a list](project.rs) intersecting every support. It includes each singleton and at least one endpoint of each joint support. Any feasible dictionary hits this list. For each forced pair in turn, discard rows whose lists already meet that pair. This grants the two paid classes all their projected coverage, including any credit for words that also require another slot. If the remaining rows have weight W and no free slot meets more than M of that weight, a dictionary of size k must satisfy `W ≤ (k − 2) M`. [pcc:unverified]

All 176 cases have `W > 22 M`. The least surplus is 20,839,536. Two cases even have `W > 23 M`. The [branch table](records/branches.tsv) gives both endpoints, residual row count, W, M, the rounded lower bound and W minus 22 M. The verifier keeps all 16,288 slots, including 128 unused in minimal supports. Positive loads are bounded by 2,137 unsigned 32-bit weights and the check uses 64-bit sums and products. [pcc:unverified]

## Discovery and costs

- [Scores](records/scores) order joint supports by decreasing score, breaking ties by the smaller initial endpoint load in descending order. Charge each unhit support to its lighter current endpoint, taking the first on a tie. Scores came from rounded row duals scaled by ten million for a pilot singleton model that used the first endpoint of each forced support for the two exceptional rows. This model only supplied priorities. [pcc:unverified]
- [Weights](records/weights) came from a second numerical LP with nonnegative variables for ordinary projected columns at unit cost, plus one variable per compulsory pair at zero cost. The latter sum to one. Each pair variable covers the union of its endpoint lists. Each ordinary row requires coverage at least one. After removing dominated ordinary columns, HiGHS 1.10.0 used 3,648 simplex iterations. Multiply the ordinary row duals by 100 million, round and give the two forced rows weight zero. The proof takes these integers as inputs and checks all implications and loads independently. It needs no solver or assumptions on dual optimality. [pcc:unverified]
- The [projection](records/project.txt) has 734,578 incidences. The [verifier](records/verify.txt) makes 112,888,558 load additions. The [search](search.rs) uses a fixed 64-bit xorshift seed of 42, reserves a forced pair on each restart and scores single replacements, including words that need a surviving partner. Its [successful run](records/search.txt) visits 3,275,950,233 replacement candidates counting repetitions. The search uses a 64-bit position mask for joint partners. An earlier pilot had a narrower mask, which changed discovery. The records here use the corrected implementation. [pcc:unverified]
- The [upper check](upper.rs) tries all 765,428 words, finds 6,013 admissible on representatives and replays the signed primitive polynomials and heights of every returned word. Only the two forced rows use two top classes. The six numbered `selected-*.tsv` chunks concatenate to a single table with parameter, x, y, minimum height, original length and signed slots. Slot loss counts a target only when every admissible word requires it. Deleting any retained slot loses between 4 and 64 points in this dictionary. [pcc:unverified]

## Reproduce

Use 64-bit stable Rust with Cargo, Bash and GNU coreutils. Include the earlier `research/smoothness_k3_*` directories and `research/smoothness_fp_20261205` in a sparse checkout. Run from this directory with a fresh output directory. Allow about 7 GB free for a full rebuild. [pcc:unverified]

```sh
d=$(mktemp -d)
EXPORT_DIR="$d" bash replay.sh
"$d/read" "$d" 163 7756 3879
"$d/read" "$d" 163 7756 4312
"$d/read" "$d" 1415 7385 1870
"$d/read" "$d" 8191 O O
```

The full replay rebuilds [the previous study](../smoothness_k3_top_20261212/replay.sh) from pinned traces. To reuse a completed prior export, set `PRIOR_DIR` to its output directory and keep it available. The staged run uses a symbolic link and checks the input digests. The [reader](read.rs) accepts only fixture 4. Use the prime as parameter at infinity and `O O` for the identity. Its fallback requests the earlier pair-free cap-14 reader. Rebuild the report with two runs of `pdflatex -halt-on-error REPORT.tex`. [pcc:unverified]

The [session log](../../docs/session-logs/2026-12-12.md) records the detached runs and unsuccessful attempts to improve either end further. Research-kb MCP and Lean were unavailable. The checks use executable Rust. [pcc:unverified]
