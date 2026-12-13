# The complete two-letter height frontier on four K3 surfaces

[Four-page report and chart](REPORT.pdf) · [LaTeX](REPORT.tex) · [Native sweep](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three/two.rs) · [Run](run.txt) · [Independent check](checks.txt)

**Two letters suffice for 152,075,023 reachable points.** The remaining 1,732 have no two-letter solution at minimum height with this alphabet. The sharp worst finite caps are 12, 8, 10 and 12 on fixtures 4, 5, 7 and 8. These are finite results on 21,492 smooth rational fibres of the [original models](../smoothness_k3_20261206/fixtures.tsv), including the fibres at infinity. [pcc:unverified]

## Which points fail?

The [old census](../smoothness_k3_uncapped_20261211/) minimizes section height first and original word length second. Keep all old signed factors free, including ±S on fixture 7. As in [the three-letter study](../smoothness_k3_three_20261211/), add every new sum of two old factors of height at most the cap, with both signs. Allow repetition, arbitrary mixtures and shorter words. The same alphabet applies to the whole surface. [pcc:unverified]

**The unrestricted obstruction is exact.** Expand each of two letters into at most two original factors. Conversely split any old word of length at most four into two blocks of at most two factors. Both operations preserve the section itself, so they preserve its minimum height. Exactly the old five-letter points are impossible. The separate 102,466 points outside the specialization images have no lift. Singular fibres and the unresolved fixtures 1, 2, 3 and 6 are excluded. [pcc:unverified]

Each cell counts signed failures by old length in the order **three / four / five**. The row links give every distinct cap, the number of additions up to sign and the signed alphabet size including padding. Charges above twelve never change an answer. [pcc:unverified]

| Fixture | Old only | Cap 6 | Cap 8 | Cap 10 | Cap 12 and above |
|---|---:|---:|---:|---:|---:|
| [4](records/counts-4.tsv) | 13,677,738 / 31,054 / 1,614 | 2,031,080 / 29,198 / 1,614 | 532 / 10,794 / 1,614 | 84 / 4,374 / 1,614 | 0 / 0 / 1,614 |
| [5](records/counts-5.tsv) | 574 / 0 / 0 | 10 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| [7](records/counts-7.tsv) | 805,983 / 5,510 / 2 | 139,905 / 5,510 / 2 | 250 / 316 / 2 | 0 / 0 / 2 | 0 / 0 / 2 |
| [8](records/counts-8.tsv) | 13,675,528 / 20,178 / 116 | 2,086,012 / 18,276 / 116 | 222 / 2,978 / 116 | 18 / 350 / 116 | 0 / 0 / 116 |

The original choice of lift would overstate the cap on **2,355,765 signed points**. A different minimizing lift saves two height units in 2,354,917 cases and four units in 848 cases. The full joint distributions are available for [4](records/joint-4.tsv), [5](records/joint-5.tsv), [7](records/joint-7.tsv) and [8](records/joint-8.tsv). For example, on [fixture 7](records/examples-7.tsv) the point (33, 1149) at parameter zero keeps height 14 while its required cap drops from eight to six. [pcc:unverified]

## What was checked?

The native search prices integer labels by unordered signed pairs. It then sweeps the complete ambient lattice through the required height on each fibre. Across 14,113,207 orbits it checks 28,880,377 minimizing labels, with both label signs retained at fixed points. It replays 28,216,565 new signed finite words using primitive polynomials on the original models. The 123,858,458 points with short original words keep cap zero. [pcc:unverified]

The [standalone verifier](check.rs) reconstructs every price from sums and differences of sign representatives using unpacked vectors. Its [second group law](geometry.rs) specializes the lower labels from old words and checks the higher lists against the original tie counts, distinctness, heights and target coordinates. It verifies the old selection, optimal charge and supplied construction for each orbit. The report gives the completeness argument, setup and verification costs. This study makes no claim of minimum alphabet cardinality, general smoothness or speed. [pcc:unverified]

## Replay and queries

Use recent stable Rust, Bash, awk and GNU coreutils. Allow about 6 GB free for a full replay. From this folder run

```sh
bash replay.sh --examples
EXPORT_DIR=/tmp/k3-two bash replay.sh
rustc --edition=2021 -O read.rs -o /tmp/k3-two-reader
/tmp/k3-two-reader /tmp/k3-two 7 0 33 2944
/tmp/k3-two-reader /tmp/k3-two 4 163 2105 231
/tmp/k3-two-reader /tmp/k3-two 4 163 556 2640
/tmp/k3-two-reader /tmp/k3-two 4 8191 1 6494
```

The [reader](read.rs) takes the export directory, fixture, parameter, x and y. Use the prime as parameter at infinity and `O O` for the identity. The examples cover negation, a sharp cap, impossibility and infinity. The reader returns the height, least cap and signed slots with primitive triples. For an impossible target it gives the old length. It distinguishes nonimages and singular fibres.

The short run checks the [sampled obstructions](examples.txt) conditional on their supplied tie lists. Cases can repeat under different tags. The [full replay](replay.sh) regenerates the underlying censuses from pinned [rank traces](../smoothness_k3_panel_20261211/), compares the previous three-letter regression, checks the new [exports](EXPORTS.sha256) and reruns the independent calculation. Use an empty output directory or omit `EXPORT_DIR` to discard generated data after verification. Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the report.

## Record format

- `lookup-ID.bin` contains a sorted row per orbit of old length at least three. All multibyte fields are little-endian. The parameter, x and smaller y are unsigned 16-bit fields. Four unsigned bytes give minimum height, old length, best cap and cap of the original selected lift. Next come an unsigned 16-bit tie count and two signed 16-bit slots. A charge of 255 means impossible and has zero slots.
- `upper-ID.bin` concatenates the tied labels of rows above height 18 in lookup order. Each uses ten signed bytes. The first eight entries are numerators over three, followed by coefficients of N and S. The original census supplies the lower shells. [pcc:unverified]
- `catalog-ID.tsv` contains every positive slot through the entire pool. Read ascending coefficient arrays as X/Z² and Y/Z³. Old atom slots negate by j ↦ 273 − j, ±1000 denote ±S and added slots start at ±1001. Negate Y modulo the prime for a negative slot.
- The 24 expanded files add 237,287,167 bytes to the underlying census. The [compact manifest](SHA256SUMS) covers tracked counts, examples, transcripts and export digests. [pcc:unverified]

The [session log](../../docs/session-logs/2026-12-11.md) records the checks. Research-kb MCP was unavailable. The native replay leaves the earlier unrelated root registry mismatch outside its scope.
