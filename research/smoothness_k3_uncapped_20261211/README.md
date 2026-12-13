# Exact image coverage on four elliptic K3 surfaces

[Four-page report](REPORT.pdf) · [LaTeX](REPORT.tex) · [Native solver](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped.rs) · [Transcript](run.txt)

**Five factors are necessary and sufficient** to attain all reachable height minima with the augmented dictionaries on these four surfaces. Exactly 1,732 points on 11 smooth rational fibres need five. Two fibres on fixture 4 account for 1,570 of them. This is an exhaustive finite result for the [frozen models](../smoothness_k3_20261206/fixtures.tsv). [pcc:unverified]

## Results

The covering height is the largest minimum among points in the specialization image. Each fixture link contains a code for every rational base parameter. The last column links examples with primitive polynomial witnesses. [pcc:unverified]

| ID | Smooth fibres | Reachable points | Newly resolved | Largest covering height | Five factors |
|---|---:|---:|---:|---:|---:|
| [4](records/codes-4.txt) | 8,188 | 67,114,045 | 185,058 | 44 | [1,614](records/examples-4.tsv) |
| [5](records/codes-5.txt) | 1,020 | 1,050,813 | 0 | 16 | [0](records/examples-5.tsv) |
| [7](records/codes-7.txt) | 4,094 | 16,798,886 | 3,136 | 24 | [2](records/examples-7.tsv) |
| [8](records/codes-8.txt) | 8,190 | 67,113,011 | 193,594 | 36 | [116](records/examples-8.tsv) |

The pure dictionary contains the signed height-four sections. Its sharp finite maxima, where attainable, are 5, 3, 4 and 5 respectively. On fixture 7, 375,636 reachable points admit no pure word at minimum height. Adding ±S gives sharp maxima 5, 3, 5 and 5. The 102,466 points outside the specialization images have no rational lift and receive no height. [pcc:unverified]

The [previous census](../smoothness_k3_fibres_20261211/) certifies all lower shells through height 18. This study handles all 381,788 remaining reachable points with a finite closest-vector search in an integral specialization kernel. The search starts with the height of an actual lift. An independent enumeration in the section lattice checks every tie, and pair sums rule out cheaper words. The report proves termination, describes the inherited [rank certificates](../smoothness_k3_panel_20261211/) and separates setup, storage, verification and query costs. Nothing here resolves the missing directions on fixtures 1, 2, 3 or 6. [pcc:unverified]

## Reproduce and query

Use recent stable Rust, Bash, awk and GNU coreutils. Allow roughly 5 GB free for the combined exports. From the repository root run

```sh
cd research/smoothness_k3_uncapped_20261211
EXPORT_DIR=/tmp/k3-uncapped bash replay.sh
bash fibre.sh /tmp/k3-uncapped 4 710 | awk '$1 == 208'
bash fibre.sh /tmp/k3-uncapped 7 1419 | awk '$1 == 2826'
bash fibre.sh /tmp/k3-uncapped 8 8191 | sed -n '1,5p'
```

The arguments are the export directory, fixture ID and parameter. Use the prime for infinity. The reader returns both factor lengths, the minimum height and a selected label for each point. Pure length −1 means no pure optimum. The final example reads the fibre at infinity. Omit `EXPORT_DIR` to discard generated records after verification.

The replay first rebuilds #7842, including #7838 and its zero controls. It uses pinned rank traces. To recompute those too, follow the [FLINT instructions](../smoothness_k3_panel_20261211/). Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the PDF. The shared Linux run used checked integer arithmetic. The counts describe exact operations and data volumes. No timing or speedup claim is made. [pcc:unverified]

## Records

- In `codes-ID.txt`, take five base-36 characters per parameter in order from zero to infinity, with 32 codes per line. Five dashes indicate a singular fibre. The digits give half the covering height, maximum augmented length, maximum attainable pure length, a flag for any pure impossibility, and the image index plus 10 for a branch fibre.
- `fibres-ID.tsv` gives every distribution with slots starting at zero. Height increments by two, length by one. `extrema-ID.tsv` gives all 2,160,082 extremal points including both signs. `base/` retains the earlier results and atom order. [pcc:unverified]
- `new-ID.tsv` gives the point, tie count, minimizing label and word for each newly resolved negation orbit, with a separate pure solution when possible. Negate the sum for the other ordinate. A label uses eight numerators over three followed by coefficients of N and S. Word IDs index the one-based signed atom table, with ±1000 for ±S.
- `sections-ID.tsv` gives the 42,509 polynomial witnesses up to sign for all new extrema, five-factor points, branch extrema and infinity extrema. Read ascending coefficient arrays as X/Z² and Y/Z³. Negate Y for the opposite point. [Expanded digests](EXPORTS.sha256) and [tracked digests](SHA256SUMS) pin the results. [pcc:unverified]

The earlier graph retains its height-18 scope. The new graph shows all fibres forcing five factors. The [session log](../../docs/session-logs/2026-12-11.md) records the checks. The research-kb MCP was unavailable. The earlier unrelated root registry mismatch remains outside this native replay. [pcc:unverified]
