# Two-letter coverage with genuine triple sums

[Report and chart](REPORT.pdf) · [LaTeX](REPORT.tex) · [Native solver](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three/triples.rs) · [Independent verifier](check.rs) · [Complete grid](records/grid.tsv)

**The least common height cap is 14.** Every one of the 152,076,755 reachable points on the four full-lattice fixtures then has a word of at most two letters attaining its original minimum height. This includes the 1,732 exceptions in the [pair-only study](../smoothness_k3_two_20261211/). The computation covers 21,492 smooth rational fibres including infinity. [pcc:unverified]

| Fixture | Original five-letter points | Least common cap for all reachable points | Alphabet counts by height |
|---|---:|---:|---|
| 4 | 1,614 | 14 | [counts](records/sizes-4.tsv) |
| 5 | 0 | 8 | [counts](records/sizes-5.tsv) |
| 7 | 2 | 10 | [counts](records/sizes-7.tsv) |
| 8 | 116 | 12 | [counts](records/sizes-8.tsv) |

Keep all original signed factors free, including ±S on fixture 7. Deduplicate sections up to sign and classify each addition by its shortest original length. Allow all length-two sections through height P and all length-three sections through height T. Repetition, either sign and arbitrary mixtures are allowed. Only the added letters incur charges. [pcc:unverified]

## Which budgets cover the five-letter class?

The two minimal choices are **(P,T) = (0,16) and (12,14)**. At (12,14), 460 points need a pair and a triple, 28 need two triples and 1,244 allow either. At (12,12), 122 points fail. Even unlimited pairs leave 100 failures with T fixed at 12. The previous census covers all shorter classes at (12,14). Coverage at (0,16) is established here only for the five-letter class. [pcc:unverified]

For example, on fixture 4 at parameter 710 the point (386,3969) has minimum height 44. A pair and a triple need (6,20) or (10,16). Two triples suffice at (0,14) via slots 10053 and −13468. Its negative uses the opposite signs. [pcc:unverified]

The first genuine triple on each surface costs at least its largest finite pair-only cap, so every shorter point keeps its previous optimum when P = T. The [independent check](checks.txt) also tests the residual three- and four-letter cases one step below those caps. The 102,466 nonimages have no lift. Singular fibres and unresolved fixtures 1, 2, 3 and 6 are excluded. This study makes no claim about minimum alphabet size, general smoothness or speed. [pcc:unverified]

## Replay

Use Bash, recent stable Rust with Cargo, awk and GNU coreutils. Run from this directory. The compact check rebuilds the alphabet and checks every five-letter frontier and grid cell conditional on the supplied minimizing labels. The full run regenerates the prior censuses from the [pinned traces](../smoothness_k3_panel_20261211/), checks tie completeness and signed polynomial witnesses, compares the [exports](EXPORTS.sha256) and exercises the reader. Allow about 6 GB free. Use an empty export directory or omit `EXPORT_DIR` to discard the output.

```sh
bash replay.sh --compact
d=/tmp/k3-triples
EXPORT_DIR="$d" bash replay.sh
"$d/read" "$d" 4 710 386 3969 12 14
"$d/read" "$d" 4 710 386 3969 12 14 mixed
"$d/read" "$d" 4 710 386 4222
"$d/read" "$d" 4 8191 1 6494
```

The [reader](read.rs) accepts `DIR ID S X Y [P T [any|mixed|double]]`. Omit budgets for a least common cap on any reachable point. Separate budgets and split filters apply to the original five-letter class only. The reader prints the charges actually used. Use the prime as parameter at infinity and `O O` for the identity. The examples above test a forced double, an infeasible mixed split, negation and an inherited case at infinity.

## Records

- [grid.tsv](records/grid.tsv) counts signed targets, with fixed points counted once. Fixture 0 combines the four surfaces. The columns give failures, points requiring each split and points allowing both. The axes include zero and every distinct charge across the panel.
- [lifts-ID.tsv](records/lifts-4.tsv) lists minimizing labels keyed by parameter, x and smaller y. Each label gives eight numerators over three and the coefficients of N and S. Negate the list for the other sign of the point.
- [five-ID.tsv](records/five-4.tsv) stores mixed and double costs as `P,T` and combined Pareto witnesses as `P,T,i,j`. A semicolon separates alternatives. Expanded files also give signed slots for each split separately.
- Expanded `catalog-ID.tsv` contains the slots used by the certificates. Read ascending coefficient arrays as X/Z² and Y/Z³. Negate Y modulo the prime for a negative added slot. Pair slots start at ±1001 and triples at ±10000. Original slots 1 through 272 negate by j ↦ 273 − j and ±1000 denote ±S.
- The [native transcript](run.txt) and [verification transcript](checks.txt) give costs by surface. The 25 expanded tables add 949,294 bytes to the earlier census. [pcc:unverified]

Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the PDF. The [session log](../../docs/session-logs/2026-12-12.md) records the clean replay. Research-kb MCP was unavailable.
