# Height smoothness on the eight elliptic K3 pencils

11 December 2026 · K3-panel-v1 · [Six-page report and graph](REPORT.pdf) · [LaTeX source](REPORT.tex)

A point is height-`H` smooth when some rational section through it has Shioda height at most `H`. This study computes the exact truncated minimum through eight on all 30,686 points in the [eight original fixtures](../smoothness_k3_20261206/fixtures.tsv) from [#7004](https://github.com/isogeny-labs/crypto/pull/7004). The [first fixture](../smoothness_k3_full_20261211/REPORT.pdf) from #7829 is a regression control. These are deterministic producer checks [pcc:unverified].

## Results

IDs are one-based file positions. The first four rows use seed 20261205 and the last four use 20261206. All counts include the identity. Improved counts distinct points whose minimum drops relative to the planted rank-nine group, counting a miss as larger than eight. [pcc:unverified]

| ID | p | Rank | Order | At most 4 | At most 6 | At most 8 | Improved | Witness file |
|---:|---:|---:|---:|---:|---:|---:|---:|:--|
| [1](records/minima-1.tsv) | 1021 | 11 | 1063 | 287 | 629 | 1061 | 264 | [1](records/gains-1.tsv) |
| [2](records/minima-2.tsv) | 2039 | 11 | 2113 | 259 | 443 | 1615 | 50 | [2](records/gains-2.tsv) |
| [3](records/minima-3.tsv) | 4093 | 10 | 4021 | 259 | 499 | 2225 | 0 | [3](records/gains-3.tsv) |
| [4](records/minima-4.tsv) | 8191 | 9 | 8167 | 273 | 519 | 2907 | 0 | [4](records/gains-4.tsv) |
| [5](records/minima-5.tsv) | 1021 | 9 | 971 | 247 | 407 | 905 | 0 | [5](records/gains-5.tsv) |
| [6](records/minima-6.tsv) | 2039 | 10 | 2111 | 263 | 425 | 1613 | 0 | [6](records/gains-6.tsv) |
| [7](records/minima-7.tsv) | 4093 | 10 | 4093 | 259 | 495 | 2113 | 2 | [7](records/gains-7.tsv) |
| [8](records/minima-8.tsv) | 8191 | 9 | 8147 | 273 | 515 | 2805 | 0 | [8](records/gains-8.tsv) |

Height-four pairs suffice for the full minimum through eight on six fixtures. On fixtures 2 and 7 they miss the height-eight points (55,943) and (524,485), respectively, among others. The corrected rule takes the better of the pair result and the minimum from the uncovered label images. See [profiles and operation counts](profiles.txt) and report page 6. [pcc:unverified]

## Replay

Run from this directory with recent stable Rust and Bash. The default run builds the standalone [native crate](../smoothness_fp_20261205/native/surface-sections), consumes the 48 saved trace rows, reconstructs the models, checks the arithmetic, repeats the two discovery searches, compares every output byte and runs the tests. The second invocation also rebuilds all modular traces from the original pencils with a C++17 compiler, GMP with 64-bit limbs and FLINT 3 (tested with 3.1.3). Supply CXXFLAGS, LDFLAGS and LD_LIBRARY_PATH for a non-system prefix.

```sh
sha256sum -c SHA256SUMS
POINTS_DIR=/tmp/k3-points bash replay.sh
JOBS=4 bash replay.sh --recompute
```

The optional generic discriminant certificate uses the repository's checker and a separate Cargo manifest. Its auxiliary modulus is fixed by the lab. Actual section equations are checked over each original field. [pcc:unverified]

```sh
cargo run --manifest-path identity/Cargo.toml > /tmp/k3-quartic.json
cmp quartic.json /tmp/k3-quartic.json
pdflatex -halt-on-error REPORT.tex
pdflatex -halt-on-error REPORT.tex
```

## Reading the evidence

- [models.txt](models.txt) contains `p` then 5, 7 and 3 coefficients for the two rational Weierstrass polynomials and the branch discriminant. Coefficients throughout are in ascending degree. The [matrix kernel](matrix.cpp) writes six extension traces for each odd power in `traces/row-ID-power`. [ranks.txt](ranks.txt) records the normalized Frobenius polynomial and Artin–Tate product. [pcc:unverified]
- [panel.rs](../smoothness_fp_20261205/native/surface-sections/src/k3/panel.rs) checks the models, ranks, heights and pairings. The [parity screen](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/parity.rs) and [quartic search](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/hunt.rs) generate [discovery.txt](discovery.txt). These searches can stop at a hit. The determinant bounds and full polynomial checks certify the ball independently of search completeness. [pcc:unverified]
- The checked-in `minima-ID.tsv` stores one row for each pair of opposite points, choosing the smaller ordinate. Negating a section preserves height. The read-back test expands both signs. Replay reconstructs the full labelled `points-ID.tsv` tables, checks them against the original [SHA-256 digests](POINTS.sha256), and optionally exports them to `POINTS_DIR`. In both formats, the first two columns use short-model coordinates at zero. Convert an original point by multiplying its coordinates by the square and cube of twice the constant term of the restricted second cubic after removing the base point and shifting the residual parameter to zero. The origin is `O O`. Both minimum columns use **9 as a sentinel for greater than eight**. Filtering the minimum at any supported cap recovers its exact set. In the expanded tables the label is eight numerators over three followed by the integer coefficients of the positive line and extra section. A dash means a miss. [pcc:unverified]
- Each strict improvement has one row in `gains-ID.tsv`. Read the last three arrays as `X/Z²,Y/Z³`, with `Z(0)=1`. The [read-back test](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile.rs) checks each polynomial by interpolation degree, including primitivity at infinity. It compares with the separate original plane calculation and reconstructs labels without fibre division. [pcc:unverified]
- Report pages 2–3 give the sufficient criterion and arithmetic. A higher-corank complement or an inconclusive bound requires more evidence on a new surface. No conclusion is drawn about minima above eight, efficient recognition at growing primes or any speedup. The scope is a complete deterministic workload on a shared Linux host. All eight cases finished. The earlier root library run was stopped after a separate extension-registry assertion failed (expected 1,405 rows, observed 1,424). The research-kb MCP was unavailable. See the [session log](../../docs/session-logs/2026-12-11.md). [pcc:unverified]

The graph for #7829 retains its original single-fixture scope. No corresponding panel series was found in the index-calculus scoreboard, progress timeline, curve diagrams or performance graphs. The graph here is a vector drawing in the report source and PDF. The generic [quartic record](quartic.json) is `IDC1h33fc041ac5c723dd`. [pcc:unverified]
