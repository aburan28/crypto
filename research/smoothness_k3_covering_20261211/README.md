# Exact minimum section heights on eight K3 fibres

[Five-page report](REPORT.pdf) · [LaTeX source](REPORT.tex) · [Run transcript](run.txt) · [Rust implementation](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover.rs)

For a point on the smooth fibre at zero, let its minimum be the least Shioda height of a rational section through it. The covering height is the largest such minimum. We computed all 30,686 minima on the [frozen models](../smoothness_k3_20261206/fixtures.tsv), including 15,442 points left open by the [height-eight study](../smoothness_k3_panel_20261211/). All eight computations terminated before an unknown direction could tie. [pcc:unverified]

## Results

The last column counts points attaining the covering height. IDs 1–4 use seed 20261205 and IDs 5–8 use seed 20261206. The report gives the full distribution. Search for `EXTREMAL` in the transcript for every last-shell coordinate in the short model. [pcc:unverified]

| ID | Dictionary | Prime | Fibre order | Covering height | Last points |
|---:|:---|---:|---:|---:|---:|
| [1](records/minima-1.tsv) | [atoms](records/atoms-1.tsv) | 1021 | 1063 | 10 | 2 |
| [2](records/minima-2.tsv) | [atoms](records/atoms-2.tsv) | 2039 | 2113 | 14 | 2 |
| [3](records/minima-3.tsv) | [atoms](records/atoms-3.tsv) | 4093 | 4021 | 16 | 32 |
| [4](records/minima-4.tsv) | [atoms](records/atoms-4.tsv) | 8191 | 8167 | 18 | 2 |
| [5](records/minima-5.tsv) | [atoms](records/atoms-5.tsv) | 1021 | 971 | 12 | 16 |
| [6](records/minima-6.tsv) | [atoms](records/atoms-6.tsv) | 2039 | 2111 | 12 | 268 |
| [7](records/minima-7.tsv) | [atoms](records/atoms-7.tsv) | 4093 | 4093 | 16 | 130 |
| [8](records/minima-8.tsv) | [atoms](records/atoms-8.tsv) | 8191 | 8147 | 18 | 2 |

Three factors suffice to attain every minimum with the indicated dictionary. Two suffice on IDs 1, 5 and 6. On IDs 2 and 7 the height-four sections alone cannot attain 176 and 82 minima respectively, even with unbounded word length. In each case adjoining one generator S and its negative suffices. This necessity concerns attaining the minimum with the stated generators. Other choices of extra generator may work. [pcc:unverified]

## How to check the result

From the repository root with Bash, a recent stable Rust toolchain and GNU coreutils, run

```sh
cd research/smoothness_k3_covering_20261211
EXPORT_DIR=/tmp/k3-cover bash replay.sh
```

Omit `EXPORT_DIR` to discard expanded tables after verification. The script checks [tracked digests](SHA256SUMS) and pinned rank data, runs the native tests, compares the full transcript and compact tables byte for byte, then checks [expanded digests](EXPORTS.sha256). To recompute the earlier trace inputs as well, use C++17, FLINT and GMP from the study directory above. [pcc:unverified]

```sh
(cd ../smoothness_k3_panel_20261211 && JOBS=4 bash replay.sh --recompute)
pdflatex -halt-on-error REPORT.tex
pdflatex -halt-on-error REPORT.tex
```

The shell search increases height until every point occurs. Saturation and a strict projection bound exclude all missing directions through that shell. Reaching the bound first leaves the case unresolved. A [second enumeration](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/audit.rs) checks the full ball size and every tied minimum label in an integral basis. A separate sum over sorted triples checks shortest lengths against direct queries. The final page separates setup, storage in entries, queries and verification on the same inputs. These are exact operation counts on a shared Linux host. No wall-clock speedup or general three-factor theorem follows. [pcc:unverified]

## Reading a certificate

- A label contains eight numerators over three followed by the coefficients of the positive line N and the extra section S. Sum labels componentwise. Both signs of every height-four section have one-based IDs in `atoms-ID.tsv`.
- In `minima-ID.tsv`, the origin has word `-`. For finite x take the smaller ordinate. Split the word into two-character base-36 IDs, with `rs` for S and `rt` for −S on IDs 2 and 7. Negate the sum for the other ordinate. Both signs are checked. A tie can give a different optimal label in the full export.
- In `points-ID.tsv`, each point has a height, tie count, shortest length, least extra count, least pure length (−1 if impossible), a selected label and a word in decimal IDs including ±1000 for ±S. Each `frontier` entry gives the absolute extra coefficient plus the fewest height-four factors at that coefficient among minimizing labels. S already counts as an atom on ID 1.
- In `sections-ID.tsv`, every point of minimum above eight has a primitive witness. Read the ascending coefficient arrays as X/Z² and Y/Z³ with Z(0)=1. The verifier checks the equation, degree bounds, primitivity including infinity and specialization. [pcc:unverified]

The [session log](../../docs/session-logs/2026-12-11.md) records the checks and limitations. The research-kb MCP was unavailable. The earlier root library run stopped on an unrelated extension registry count (1,405 expected, 1,424 observed). The replay here covers the native study. [pcc:unverified]
