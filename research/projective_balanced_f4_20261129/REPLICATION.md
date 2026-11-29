# Balanced projective four-sum F4: independent producer rerun

Independent producer rerun of the frozen panel, 2026-11-29. This is a
second measurement of the same topology and inputs as the merged
[`RESULTS.md`](RESULTS.md), with a separate binary and raw archive. It is
not an independent PCC sign-off. [pcc:unverified]

## Scope and provenance

This executes the frozen [protocol](PROTOCOL.md) from source commit
`1060b40c6b610aed639b34b6d3b4ef533c09cf62` (Rust 1.100.1, release
profile). The two curves are ordinary, prime-order, generic-j toy controls:
`(p,a,b,r)=(769,2,5,751)` has trace 19 and `(12289,2,28,12373)` has trace
-83. Both have nonzero discriminant, no extra `j=0` or `j=1728`
automorphisms, and no embedding degree at most 64. Each cold attempt
independently checks field/group primality, curve order, and generator order. These are
original prime-field curves with no extension-field or conductor step.

The rerun used one CPU, a 4 GiB process address-space cap and a 30-second
process deadline. There were 16 paired cold attempts (`p` by `t=2,3` by
cancel/scalar target by left/balanced) and 64 fresh balanced rank targets.
Every attempt constructed its base and oracle in its own process. Both arms
enabled the same F4 stop report. Raw source/binary hashes and CPU identity
are in the archived `manifest.tsv`; the archive SHA-256 is
`19c4dc7641f2f309dc4b56927612d7cf002edfbbcbbfbabbdab0957655b90cd2`.

## Exactness and rank

| Check | Observed |
|---|---:|
| Process exits | 80/80 zero |
| Independent group-law truth/witness mismatches | 0/80 |
| Raw files matching `SHA256SUMS` | 244/244 |
| Paired calls with complete F4 decision | 8/16, all at `t=2` |
| Paired calls censored by F4 size guard | 8/16, all at `t=3` |
| Rank calls censored by F4 | 64/64 (63 size-guard, 1 budget) |
| Rank sample: accepted relations / independent rows / base columns | 27 / 5 / 5 |

Every accepted witness was independently re-added to its public target. The
rank replay rebuilt the factor base, reconstructed each signed coefficient
row, and computed rank over `F_751`; its output is `rank.json`. All 27 rank
relations came through the separately reported descent/grid fallback after F4
censoring. Rank 5/5 therefore does **not** show F4-only relation collection.
The one 250 ms F4-budget stop was rank target `[20]G`; the other 63 rank calls
hit the size guard. No process timed out. Comparing the two archived panels
cell by cell, all 80 public targets, truth values, signed witnesses,
coefficient rows, base sizes and F4 multiply-add counts agree. Two stop labels
swapped: the merged first panel's `p=769,t=3,cancel` balanced call hit the
250 ms budget while this rerun hit the dense guard; rank target `[20]G` hit
the dense guard first and the 250 ms budget here. Both remain solver-censored
in both panels, so neither is counted as an F4 relation decision.

## Paired cost result

The quantity below is left divided by balanced. Above 1 favors balanced;
below 1 favors left. `process_ns` is whole cold process time through record
construction, including fixture, base, oracle preparation, F4, extraction,
fallback and independent truth check; it excludes stdout serialization. The
F4 count is elimination multiply-adds only. Full field work also includes
the reported descent/grid counters. This local single-run timing is a
diagnostic, not an admitted security-size benchmark.

| `p` | `t` | target | F4 ops left/balanced | cold process left/balanced | F4 status |
|---:|---:|---|---:|---:|---|
| 769 | 2 | cancel | 3.96 | 2.07 | both complete |
| 769 | 2 | scalar | 6.33 | 2.38 | both complete |
| 12289 | 2 | cancel | 3.97 | 1.82 | both complete |
| 12289 | 2 | scalar | 6.33 | 2.47 | both complete |
| 769 | 3 | cancel | 0.134 | 0.286 | both censored |
| 769 | 3 | scalar | 0.154 | 0.369 | both censored |
| 12289 | 3 | cancel | 0.134 | 0.322 | both censored |
| 12289 | 3 | scalar | 0.154 | 0.380 | both censored |

The balanced layout reduces the last planned dense reducer block at `t=3`:
cancel target 5,456,295 to 3,956,202 entries, scalar target 4,553,488 to
2,521,661 (same topology values on both curves). Each remains above the
one-million-entry guard. Balanced reaches this guard after 84.6–119.7
million F4 multiply-adds versus 13.1–16.1 million for the left layout.
Fallback then dominates the complete `t=3` process and makes balanced
2.63–3.50 times slower in these pairs. The smaller aborted block alone is
not a successful F4 decision or a cheaper complete relation source.

At `t=2`, both layouts complete F4. Balanced uses 3.96–6.33 times fewer F4
multiply-adds and 1.82–2.47 times less cold process time on the four paired
controls. These finite toy improvements are a useful topology result; they
do not establish a scalable point-decomposition oracle. The `m=4` test also
does not establish the higher-arity source needed for an exponent below
generic rho on ordinary prime-field ECDLP.

![Paired cold process ratios, with one marking equal cost](COLD_RATIO_FIGURE.png)

## Reproduction and evidence

The machine-readable paired values are [`PAIR_SUMMARY.tsv`](PAIR_SUMMARY.tsv)
and [`PAIR_RATIOS.tsv`](PAIR_RATIOS.tsv). The figure and this report's PDF
show the same eight cold process ratios. To restore and verify the raw tree:

```sh
cd research/projective_balanced_f4_20261129
sha256sum -c runs.tar.xz.sha256
tar -xJf runs.tar.xz
(cd runs/panel-20261129-v1 && sha256sum -c SHA256SUMS)
# Check out source_sha from manifest.tsv for byte-identical rank.json output.
cargo run --locked --release --example projective_balanced_f4_rank -- runs/panel-20261129-v1
pdflatex -interaction=nonstopmode -halt-on-error COLD_RATIO_FIGURE.tex
pdftocairo -png -singlefile -r 150 COLD_RATIO_FIGURE.pdf COLD_RATIO_FIGURE
pandoc REPLICATION.md -o REPLICATION.pdf --pdf-engine=xelatex \
  -V geometry:margin=0.60in -V fontsize=9pt \
  -V linestretch=0.94 -V papersize=letter
```

Packing `runs/` twice with the protocol date, sorted names, normalized
ownership/mode and `xz -6 -T1` produced byte-identical archives. The two
smoke records in `/tmp/pdp-smoke-{left,balanced}.json` were diagnostic input
format controls and were not substituted into the frozen panel. Related
methods are Semaev 2004 Theorem 1, PKM 2016 §§2–4, the repository's
`semaev_projection.rs` and `semaev_leading_form.rs`, and the preceding
`research/projective_chain_f4_20261128/RESULTS_EXTENSION.md`.
