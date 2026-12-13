# Two-letter K3 coverage without pair additions

[Report and chart](REPORT.pdf) · [LaTeX](REPORT.tex) · [Native sweep](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three/two/free.rs) · [Verifier](check.rs) · [All budgets](records/grid.tsv)

**Triple cap 16 suffices with no added pairs.** Every one of the 152,076,755 reachable points on the four full-lattice fixtures has a word of at most two letters at the original minimum height. At triple cap 14, 5,050 points fail with no added pairs, including 4,590 of original length three or four. [pcc:unverified]

Keep the original signed alphabet free, including ±S on fixture 7. Deduplicate additions up to sign and classify by shortest original length. A genuine pair must have height at most P and a genuine triple at most T. Both signs, mixtures, repeated letters and shorter words are allowed. The caps limit the individual added sections. The point's minimum lift height always stays fixed.

## Sharp budgets

Each row gives every [minimal budget](records/frontier.tsv) for full coverage. Increasing either cap preserves coverage. The last two columns refer to P = 0 at that row's own smallest feasible T. Doubles count signed points requiring two triples. [pcc:unverified]

| Fixture | Minimal (P,T) | Triple sections up to sign | Mandatory doubles |
|---|---|---:|---:|
| [4](records/joint-4.tsv) | (0,16), (12,14) | 21,792 | 5,478 |
| [5](records/joint-5.tsv) | (0,12), (8,0) | 1,920 | 0 |
| [7](records/joint-7.tsv) | (0,14), (8,12), (10,10) | 7,122 | 666 |
| [8](records/joint-8.tsv) | (0,16), (12,12) | 21,792 | 1,142 |
| Panel | (0,16), (12,14) | 91,143 | 6,622 |

Fixture 7 illustrates why the last column need not add up to the panel total. Raising T from 14 to 16 lets 664 points use a single triple together with at most one old letter. The two five-letter points still need two triples. Across the panel at (0,16), the corresponding totals requiring two triples are 216 of old length three, 4,674 of length four and all 1,732 of length five. [pcc:unverified]

The [previous five-letter result](../smoothness_k3_triples_20261211/) alone leaves the shorter classes open. On fixture 8 every five-letter target works at (0,14) while 776 shorter ones fail. On [fixture 7](records/examples-7.tsv) over parameter 2428, the point (727,760) at minimum height 22 needs (0,14), (8,10) or (10,0). Its old length is four. [pcc:unverified]

## What is certified?

The [pair-only census](../smoothness_k3_two_20261211/) supplies each point's exact endpoint at T = 0. All original lengths through two keep the free endpoint (0,0). For the rest the [native calculation](run.txt) also searches old plus triple including zero padding, pair plus triple and two triples. It combines all ties before taking the worst point for each pair cap. The [separate verifier](full.rs) recovers the lower ties from original words, checks the upper lists, then verifies that every frontier word attains a minimizing label. It excludes all cheaper splits with unpacked vectors and ordered lists. The [check transcript](checks.txt) records counts. The report gives both directions of the proof. [pcc:unverified]

These computations cover 21,492 smooth rational fibres including infinity. The 102,466 points outside the images have no lift. Singular fibres and unresolved fixtures 1, 2, 3 and 6 are outside the result. Dictionary counts describe full pools at fixed caps. No minimum-cardinality, speed or general smoothness claim is made. [pcc:unverified]

## Reproduce and query

Use Bash, GNU coreutils, awk and recent stable Rust with Cargo. In a sparse checkout include the prior `research/smoothness_k3_*` studies and `research/smoothness_fp_20261205`. Allow about 7 GB free for the full replay. Run from this directory.

```sh
bash replay.sh --compact
d=/tmp/k3-pairfree
EXPORT_DIR="$d" bash replay.sh
"$d/read" "$d" 7 2428 727 760 0 12
"$d/read" "$d" 7 2428 727 760 8 10
"$d/read" "$d" 8 655 246 7934
"$d/read" "$d" 4 1 8025 0 0 16
"$d/read" "$d" 4 8191 1 1697
```

The compact run checks the sampled frontiers given their supplied labels and pair-only endpoints, reconstructs the grid from the joint counts and compares the pair-only and five-letter projections. The [full run](replay.sh) rebuilds the prior censuses from pinned rank traces, regenerates the expanded tables and checks all certificates and reader controls. Use a fresh export directory or omit `EXPORT_DIR` to discard generated files.

The [reader](read.rs) accepts `DIR ID S X Y [P T]`. Without budgets it gives the cheapest solution for P = 0. With budgets it chooses the lowest feasible triple charge, or prints the frontier if nothing fits. At P = 0 it reports whether two triples are indispensable at the requested cap. A displayed word may use two triples even if another split is possible at a higher cap. The examples test a failure, mixed letters, negation, a fixed point and infinity. Use the prime as parameter at infinity and `O O` for the identity. Queries of old length at most two use the prior reader.

## Record format

- [grid.tsv](records/grid.tsv) covers every distinct pair and triple height plus zero. Fixture 0 combines the four surfaces. `miss3` through `miss5` count signed failures by old length. Shorter lengths always have zero failures. `double3` through `double5` count feasible points requiring two triples at P = 0. A dash means that statistic is outside the pair-free question. Counts of additions are per surface up to sign and summed across surfaces for fixture 0.
- `joint-ID.tsv` groups targets by old length, the least triple cap with zero or one old partner (`one`), and the least T at each P. The sentinel 255 means impossible. [Examples](records/examples-4.tsv) include the pair-only endpoint, signed words and all tied labels. The first eight label coordinates are numerators over three, followed by coefficients of N and S.
- Expanded `front-ID.bin` follows the previous `lookup-ID.bin` orbit order. Each row has two unsigned bytes for `one` and the number of corners. Each corner stores P and T as unsigned bytes followed by two signed little-endian 32-bit slots. The reader binary searches the orbit key, reads the frontier file, scans preceding row lengths and looks up the needed slots in the surface catalog.
- Expanded `catalog-ID.tsv` contains the used primitive polynomials with ascending coefficients for X/Z² and Y/Z³. Negate Y modulo the prime for a negative slot. The zero slot is padding. Slots 1 through 272 negate by j ↦ 273 − j, ±1000 denote ±S, pair slots begin at ±1001 and triples at ±10000.
- The 18 [expanded files](EXPORTS.sha256) add 316,849,366 bytes to the prior census. [pcc:unverified]

Build the report with two passes of `pdflatex -halt-on-error REPORT.tex`. The [session log](../../docs/session-logs/2026-12-12.md) records checks and merge outcomes. Research-kb MCP and a Lean toolchain were unavailable. The finite verification uses Rust.
