# Three-letter minima on the four full-lattice K3 surfaces

[Report and chart](REPORT.pdf) · [LaTeX](REPORT.tex) · [Native search](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three.rs) · [Transcript](run.txt) · [Independent counts](checks.txt)

**The sharp caps are 8, 0, 8 and 8** in fixture order. We minimize the height cap on added letters needed to write a minimum-height section above every reachable point in at most three letters. Height six still leaves 9,996 failures. Height eight resolves every one of them. The 102,466 points outside the specialization images have no lift. Fixtures 1, 2, 3 and 6 remain outside this full-lattice study. [pcc:unverified]

## Signed failures by original length

Each row links the complete table of caps, alphabet sizes and work counts. The two columns for each cap count points that previously required four or five old letters, respectively. Counts include both signs and count self-inverse points once. [pcc:unverified]

| Fixture | Old four | Old five | Six, four | Six, five | Eight, four | Eight, five | Least cap |
|---|---:|---:|---:|---:|---:|---:|---:|
| [4](records/counts-4.tsv) | 31,054 | 1,614 | 7,294 | 1,422 | 0 | 0 | 8 |
| [5](records/counts-5.tsv) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| [7](records/counts-7.tsv) | 5,510 | 2 | 318 | 2 | 0 | 0 | 8 |
| [8](records/counts-8.tsv) | 20,178 | 116 | 952 | 8 | 0 | 0 | 8 |

Keep all 272 signed height-four sections and the original ±S on fixture 7 for free. Add every nonzero new sum of two old letters up to the stated height, counting opposite signs as one addition. Allow repetitions and arbitrary mixtures throughout. No additions occur below six. At eight the full pool adds 1,657 pairs of signs on fixtures 4, 5 and 8 and 1,660 on fixture 7. Fixture 5 already succeeds with the original letters. These results establish the cap for the full alphabet. Minimum cardinality remains open. [pcc:unverified]

## Why all tied lifts matter

The [original census](../smoothness_k3_uncapped_20261211/) supplies the 152,018,281 points already covered. The new search takes the remaining 58,474 signed points from both the lower shells and the uncapped patch. It recovers 49,731 minimizing labels across 29,261 negation orbits, including 48 singletons. A second sweep checks the complete lists against the ambient lattice. Infinity fibres participate in the census and have no exceptions. [pcc:unverified]

The native test splits a padded triple into a pair and one letter. The [independent verifier](check.rs) builds its own signed alphabet from the [original atoms](../smoothness_k3_dictionary_20261211/records/atoms.tsv), checks old lengths via pairs and scans 74,720,196 unordered padded triples at six. It checks each positive certificate directly in integer coordinates. Using only the first tied lift would give 1,790 extra failures at six. The [report](REPORT.pdf) proves completeness, gives a worked obstruction and accounts for setup and verification. [pcc:unverified]

## Reproduce and query

Use current stable Rust, Bash, awk, diff and GNU coreutils. Run from the study folder. The first command checks the compact examples against their supplied tie lists. The full replay also rebuilds the census, checks those lists and reproduces the examples. Allow about 5 GB of free space.

```sh
bash replay.sh --examples
EXPORT_DIR=/tmp/k3-three bash replay.sh
rustc --edition=2021 -O read.rs -o /tmp/k3-three-reader
/tmp/k3-three-reader examples 4 163 556 5551
/tmp/k3-three-reader /tmp/k3-three 7 1 305 1383
/tmp/k3-three-reader /tmp/k3-three 4 8191 0 3262
/tmp/k3-three-reader /tmp/k3-three 4 8191 O O
```

The [reader](read.rs) accepts directory, fixture, parameter, x and y. Use the prime for the parameter at infinity and `O O` for the identity. It prints the original minimum height, first passing cap, one word and its signed primitive triples. Length may be shorter than three. The reader loads the fixture lookup into memory and falls back to the original binary census and above-18 patch for old words. Use the literal directory name `examples` for the limited sample. Omit `EXPORT_DIR` to discard the full replay after comparison.

## Records and checks

- `counts-ID.tsv` gives failures and work at each cap. Once all points pass, monotonicity supplies every larger budget. A zero trial count means that the row required no new search.
- `lookup-ID.tsv` and `ties-ID.tsv` share the key consisting of the parameter, abscissa and smaller ordinate. The tie column indexes the sorted list from zero. A label contains eight numerators over three and coefficients of N and S. See the [fixture 4 example](examples/lookup-4.tsv) and its [tie lists](examples/ties-4.tsv).
- `catalog-ID.tsv` gives the slots through the first sufficient cap, their charges, heights, generating pairs, labels and ascending coefficients for X/Z² and Y/Z³. Original atom slots negate by j ↦ 273 − j. Slots ±1000 denote ±S and additions start at ±1001. For a negative slot negate Y modulo the prime. The [sample catalog](examples/catalog-7.tsv) retains only the necessary slots.
- The [native exporter](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/three/emit.rs) verifies primitive polynomial identities and evaluates the new words on the original models. The 16 [expanded tables](EXPORTS.sha256) add 3,693,184 bytes to the earlier census. The [manifest](SHA256SUMS) pins the compact evidence. [pcc:unverified]

The replay uses pinned [rank traces](../smoothness_k3_panel_20261211/). Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the report. The [journal](../../docs/session-logs/2026-12-11.md) records the checks. Research-kb MCP was unavailable. The native replay does not test the earlier unrelated root registry mismatch. No general smoothness or speed claim is made. [pcc:unverified]
