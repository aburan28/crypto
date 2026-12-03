# Native Prime31 graph retuning results

On ten matched public Prime31 targets, total support B1200 used 21.4% fewer
median group additions than B677. B677 remained fastest. Its median cold
process time was 58.2 ms versus 132.6 ms at B1200. These are shared-host
single-thread development measurements [pcc:unverified].

## Source and controls

The archived 8-lane collector was rebuilt with the original graph seed-panel
lock, public Hybrid677 fixture and arithmetic bytes. The archived collector,
the pre-change current AVX-512 collector, and both entry points of the
parameterized collector reproduced normalized SHA-256
`a3f1e8a9589e420dd5a4a0fa1af5c626ae701be8dd02868687fd3b5cba0743f8`.
On that fixture all recovered 987654321 and charged 10,987,751 group
additions including 10,068,344 probes. Both current focused builds passed
five native tests. The first candidate test compile failed because two
tests needed a const parameter. Its log is retained.

The panel used lever 8 on the current collector with one thread. B counts
total signed-pair support before sign expansion. Every B kept 168 Y7
large-prime points. B677 uses 509 regular points. The larger arms append
canonical points chosen by a deterministic x-coordinate scan. The paired
inputs, ordering and time limits were frozen before execution in
`23e50ad39a`. The focused crate compiles the exact native graph collector
and original arithmetic and fixture. The full graph package was outside
this build closure.

## Matched panel

| Total support B | Verified solves | Queries | Median group adds | Median process wall (ms) | Median process CPU (ms) |
|---:|---:|---:|---:|---:|---:|
| 677 | 10/10 | 11–12 | 10,987,838 | 58.2 | 52.5 |
| 900 | 10/10 | 5 | 9,713,921 | 84.4 | 78.3 |
| 1050 | 10/10 | 3 | 8,816,602 | 115.1 | 111.1 |
| 1200 | 10/10 | 2 | 8,638,362 | 132.6 | 127.5 |
| 1500 | 10/10 | 2 | 13,504,003 | 442.7 | 435.1 |

The verifier independently replayed 72,305 signed rows across the 50
primary native runs, each residual coefficient stream and each recovered
point. The repeated B677 arm produced identical normalized output and
counted work. All 62 timed processes completed. The additional 12 processes
are ten matched rho runs and the two A/A repeats. The rho A/A trajectories,
counted work and scalars matched.

| Median stage (ms) | B677 | B1200 |
|---|---:|---:|
| Pair table and index, sum of stage medians | 13.1 | 39.6 |
| Collection | 27.8 | 53.5 |
| Sort, signed replay and graph rank | 8.4 | 32.0 |

The medians describe the measured stages and need not sum to the median
process. B1200's median peak RSS was 36,070 KiB versus 14,108 KiB for B677.
Cold process wall includes setup, verification and report emission. The
group-addition metric includes the original fixture, pair table, residuals,
successful and empty queries, row replay and target verification. Field
work for the appended points is separately recorded. Rank and index work
are represented in the timed stages. This panel did not price them in
group-addition equivalents.

## Matched rho

The historical pinned RhoV3 v5 and v6 negation policies each recovered all
ten public points. The Python checker replayed all twenty scalars. Median
group additions and doublings were 42,835.5 for v5 and 46,804 for v6.
Median paired graph/rho v6 ratios were 237.3 for B677 and 186.5 for B1200
using group additions alone. The wrapper ran both policies within each rho
process, so the combined process timing is not an individual policy's cold
wall time. Median internal policy times were 8.35 ms (v5) and 7.81 ms (v6).

The counted retune agrees with the pre-existing expectation of about
1.27× fewer group additions at B1200. On this native engine the counted
saving did not improve wall time or CPU time. This fixed-field development
run makes no scaling or PCC claim.

## Replay

- Build the graph binary with the locked manifest in
  `../beat-rho-seed-panel-20261128/Cargo.toml` using
  `cargo build --locked --release --bin m31-ic-fast-panel --manifest-path <manifest>`.
  Use the archived collector bytes from `ca2cab3b1c2fe113639657e9aac2eb558ab7eaf7`
  in a separate export to replay the archived version. The dependency and
  binary hashes and all build and test outputs are in the retained receipts.
- Build the matched rho wrapper under the hash-checked historical worktree
  documented in PR #5867. Generate a fresh panel with
  `python3 panel.py run <new-output> --graph <binary> --rho <binary>`.
- To verify retained data, extract `evidence/receipts.tar.gz` into a new
  directory and decompress each `evidence/stdout/*.out.gz` alongside the
  receipts under its original `.out` name. Run
  `python3 panel.py verify <directory>` and compare with
  `evidence/summary.json`. The compressed process files retain the exact
  output bytes and are separately hashed by the benchmark record.
