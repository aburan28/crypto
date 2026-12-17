// Run report for research/elliptic_net_lhalf_ideas2_20261217.
// Build: typst compile report.typ report.pdf
#set page(width: 210mm, height: auto, margin: 16mm)
#set text(size: 9.5pt)
#set par(justify: true)

= Elliptic-net L[1/2] ECDLP: kernel re-run and a second ranked idea list

#text(size: 8.5pt, fill: luma(90))[
  Date 2026-12-17. Conductor task T-14011, PR \#8545. Line: Kaiyi Zhang, _Elliptic Curve Discrete Logarithms in L[1/2] Time_, Hexagon 2612.02490v1. Every result is `[pcc:unverified]`. Nothing here implements Sections 5 to 10 or Appendix A of the preprint, so nothing here bears on the `L[1/2]` bound, on any crossover, or on any curve in use.
]

== What was run

Three kernels already on `main` were re-run on one host (Apple M4 Pro, shared, no isolation) and one toolchain (rustc 1.93.1), at `origin/main` 8fe58978ce.

#table(
  columns: (1fr, 1.05fr, 1.1fr),
  stroke: 0.5pt + luma(200),
  [*Kernel*], [*Tests now*], [*What its pull request recorded*],
  [Sections 3 and 4 port (`src/cryptanalysis/elliptic_net_lhalf.rs`), \#8444 and \#8507], [17 passed, 0 failed, 2 ignored, in 10.92 s], [17 passed, 0 failed, 2 ignored, in 17.9 s],
  [Lattice Gaussian-sum kernel, \#8518], [11 unit and 7 integration passed; ledger 45 120 doubling steps, 180 480 exponentials, residual `9.020e-10`], [the same counts and digits],
  [Common-weight constant crate, \#8519], [11 unit and 3 integration passed; the two opt-in tests pass], [the same],
)

The ledger of the Gaussian kernel prints the same digits as its README.

== The new checks

A new crate with no external dependency runs seven checks; six are exact and one is an `f64` diagnostic in logarithms.

#figure(
  image("layers.svg", width: 100%),
  caption: [Stages of the preprint and what has been run. Source: `layers.svg` in this directory.],
)

#table(
  columns: (auto, 1fr, 1.25fr),
  stroke: 0.5pt + luma(200),
  [*Idea*], [*Found*], [*Still open*],
  [J1 common weights], [Signed units at least degree on ten of eleven `(A, h)`; at `(6, 2)` the denominators are powers of two, `D_w = 4`; the preprint's weights have `D_w = 3`], [whether integer weights exist for every `(A, h)`; for `p > 3` the lifting layer is empty at every instance checked],
  [J2 start level], [On four Poisson cosets the least excess is `2^19.95` to `2^67.95` times `1/R`; `J'` = 22, 40, 56, 72 against `J` = 60, 76, 92, 112; `p0'` = 5339 to 32052 against `p0` = 12825 to 48692], [the recursion path; the proof of the shell bound with the new lower bound; a run with `J'` in place of `J`],
  [J3 digit recovery], [364 isolating spheres over `F_47`, `F_53`, `F_59`, `F_61`: the same witness, 1074 gate evaluations against 2038 by subsums], [the cost of a weighted sum inside the interval routine],
  [J4 Section 6], [the total weight of the representations of a target is exactly 1 on every target tried; the top-ball bounds hold on up to 506 million tuples per case], [the cone expansion and the slope split with the Tate series],
)

== What this is not

- The start-level numbers are a diagnostic on four test cosets in rank 2, not on the recursion path. The shell argument behind them is `[DERIVED-UNCERTIFIED]`.
- Weights at the lemma's own degree were computed for three small instances only.
- The scripts of PR \#8529 were not run; they are frozen evidence.
- No `PCC-*` claim is minted.

The transcripts are `transcript-kernels.txt` and `transcript.txt`; the idea list is `IDEAS.md`.
