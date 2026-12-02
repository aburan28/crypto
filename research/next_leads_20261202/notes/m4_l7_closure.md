# MutantXL closure at m = 4, ℓ = 7 on the binary Koblitz chain: plan, memory estimate, control

Status: local probe and document review, 2026-12-02.
Host: Apple M4 Pro, 14 cores, 51,539,607,552 bytes (48 GiB) RAM, macOS 27.2, arm64.
Scratch: `/Volumes/SSD990/llm/tmp/opencode/m4l7/`.
Repository read, not modified:
`/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130`
(worktree of `isogeny-labs/crypto`, HEAD `d4041a9b70972166aa3fc296b8fd80c2bdf4228a`, 2026-12-02).

## 1. Is there an m = 4, ℓ = 7 cell to run?

### Takeaway
No. The cell is registered twice — B1 at n = 17 and B2 at n = 18 — but no draw
file for either was ever generated, and the committed m = 3 (19, 7) draws cannot
be rebuilt at m = 4 under the default build because that system has 66 unknowns
and the default bitmask caps systems at 64. The lead's "paired unsat draws" do
not exist as artifacts in this checkout.

### Cited findings
- The instrument is `src/cryptanalysis/partial_enlargement.rs`; its driver is
  `examples/pe_closure.rs` (`--draws`, `--draw`, `--degree`, `--mode`,
  `--batch`, `--max-cols`, `--max-rows`, optional `--order`, `--restrict`,
  `--seed-degree`, `--checkpoint`; `examples/pe_closure.rs:44-72`).
- The driver reads `m`, `n`, `ell`, `v_basis`, `x_r` from the draw line,
  rebuilds with `build_decomposition_system(&basis, &x_r, &1, m, &st)`, and
  asserts the rebuilt `n_vars` equals the draw's (`examples/pe_closure.rs:80-99`).
- The m = 4, ℓ = 7 cells are registered as B1 = (m, n, ℓ) = (4, 17, 7),
  N = (m−2)n + mℓ = 62, C(N, ≤4) = 597,619, and B2 = (4, 18, 7), N = 64,
  C = 679,121 (`research/dreg_closure_m4l6_20261018/PROTOCOL.md:40-41`).
- Both were deferred, not run: "A2, B1, B2, C2: not run"
  (`research/dreg_closure_m4l6_20261018/RESULTS.md:28`); "A2 (m4-16-6) joins
  the B cells and C2 as deferred: no draws, no measurement"
  (`.../PROTOCOL.md:179`); "The B cells are not run in this budget"
  (`.../PROTOCOL.md:141`).
- The only m = 4 draw file committed for that study is `m4-15-6.jsonl`
  (ℓ = 6); `research/dreg_closure_m4l6_20261018/draws/` contains no
  `m4-17-7.jsonl` or `m4-18-7.jsonl`.
- The registered generation command would be
  `dreg_ladder --cells 17:7:3 --m 4 --unsat 4 --ffd-max 3 --max-draws 4096
  --seed 20261018` (`research/dreg_closure_m4l6_20261018/run.sh`, `gen` case;
  same form as the A1 generation recorded in `.../PROTOCOL.md:96-99`).
- The default build's bitmask is `u64`: `Mask = u64` unless the non-default
  `wide-vars` feature is enabled, so `MASK_BITS = 64`
  (`src/cryptanalysis/pq_groebner_f2.rs:74-84`; `wide-vars` is not in
  `default = ["redis-native-tls", "jemalloc"]`, `Cargo.toml:234,240`).
  `build_decomposition_system` returns `None` when `n_vars > MAX_VARS`
  (`src/cryptanalysis/koblitz_groebner.rs:1015-1019`).
- At m = 4, n = 19, ℓ = 7, `n_vars = 2·19 + 4·7 = 66 > 64`, so the committed
  m = 3 (19, 7) draws (draws 0 and 3 of
  `research/dreg_closure_scale_20261016/draws/m3-19-7.jsonl`) cannot be reused
  with the recorded binary; they do not even build. A `wide-vars` build would
  be a different instrument (128-bit masks) and is untested at this size.
- The m = 4, ℓ = 6 A1 pair that *does* exist is draws 42 and 214 of
  `research/dreg_closure_m4l6_20261018/draws/m4-15-6.jsonl`
  (`.../RESULTS.md:12-19`).

### Inferences
- A ≥ 200 GB host alone does not unblock this measurement: there is nothing to
  measure until a draw-generation run exists. Generation, not memory, is the
  first cost.
- The natural cell is B1 (n = 17, N = 62), the smaller of the two registered
  ones; B2 adds 13.6 % more columns for no extra degree information.
- Reusing C1's committed (19, 7) pair at m = 4 is not a shortcut: it changes
  the system (66 vs 40 unknowns), it needs an unrecorded `wide-vars` build, and
  the m = 3 unsatisfiability result does not certify the m = 4 system.

### Gaps
- No committed m = 4, ℓ = 7 draw exists anywhere in the checkout (searched
  `research/**/*.jsonl` for `"m":4 … "ell":7`; only the unrelated gluing bench
  matches), so there is no committed unsatisfiable pair to cite.
- The unsatisfiable-draw rate at S = n − mℓ = −11 (B1) is unmeasured. The
  nearest recorded rate is 2/251 at S = −9 for (4, 6) (95 % Clopper–Pearson
  0.1 %–2.8 %, `.../RESULTS.md:44-47`); the driver study found none at S = −14
  (`.../PROTOCOL.md:44-46`).

## 2. Exact command and workload, when draws exist

For B1, a draw line with `"m":4, "n":17, "ell":7, "n_vars":62` is built into
the chained S₃ system with 3·17 = 51 equations and 62 unknowns. `D` is read
only from `--degree`; the draw's `committed_outcome` is printed but not used to
choose the degree.

```sh
F4_F2_MAX_ROWS=50000000 F4_F2_MAX_COLS=50000000 RAYON_NUM_THREADS=14 \
  target/release/examples/pe_closure \
    --draws research/dreg_closure_m4l6_20261018/draws/m4-17-7.jsonl \
    --draw 0 --degree 4 --mode partial --batch 64 --max-cols 700000
```

`--max-cols 700000` admits B1 (597,619) and B2 (679,121); the driver's default
is 1,200,000 (`examples/pe_closure.rs:71`). `--max-rows` is unset by default
(`usize::MAX`, line 72). For B2, change `17` to `18` and the draw file name; no
other flag changes.

Columns were computed from C(N, ≤4) = 1 + N + C(N,2) + C(N,3) + C(N,4) with
`awk` (command in §3); the values reproduce `PROTOCOL.md:40-41` exactly.

## 3. Peak-memory estimate

### Takeaway
The incremental engine's hard ceiling at B1 is 44.6 GB and at B2 57.7 GB
(one row per column, the engine's layout bound); the measured efficiency of the
engine puts the expected peak at 31 GB (B1) and 40 GB (B2). The dense-closure
scaling that the lead quotes puts it at 79 GB / 102 GB. Every *unrestricted*
reading is above the 30 GB probe threshold, so the big cell is not run here.
The restricted order measured in §4 projects 19.6 GB / 25.3 GB, but that is
conditional on refuting before the completion pass.

### Cited findings
- The engine's peak is `peak_matrix_rows · ceil(columns/64) · 8` bytes
  (`src/cryptanalysis/partial_enlargement.rs:140-160`); the partial engine
  holds at most one row per column plus one batch, "about 73 GB at 760,099
  columns" (`research/koblitz_ic_leads_build_20261024/PROTOCOL.md`, Amendment 7).
- Anchor 1, the m = 4, ℓ = 6 cell (A1, n = 15, N = 54): degree-4 columns
  341,326; peak RSS 25,846,376 kB = 25.85 GB; wall 24:27
  (`research/dreg_closure_m4l6_20261018/runs/fresh-m4-15-6.d42.log`, dense
  engine). That is 1.775 × cols²/8.
- Anchor 2, the same engine family at m = 4, ℓ = 5 (n = 11, N = 42):
  degree-4 columns 124,314; peak RSS 1,313,300 kB = 1.345 GB; 184.9 s;
  `peak_matrix_rows` 83,515 of 124,314 columns
  (`research/koblitz_ic_leads_build_20261024/runs/g1-m4-11-5.d8.jsonl`).
  That is 0.696 × cols²/8.
- Anchor 3, the m = 3, ℓ = 7 degree-5 cell (C1, n = 19, N = 40): columns
  760,099; peak RSS 52,599,268 kB = 52.60 GB; 31,631.7 s
  (`.../runs/c1pe/pe5-m3-19-7.d0.jsonl`). That is 0.728 × cols²/8. The dense
  engine on the same cell aborted at 169 GB and later at about 424 GB
  (`research/dreg_closure_m4l6_20261018/RESULTS.md`, C1; Amendment 7) — this
  is the origin of the "≥ 200 GB" figure in the engines note. It is a dense
  number, not a `pe_closure` number.
- The m = 3 (19, 7) census at degree 4 is > 4 on 4/4 draws with 3.7 GB peak
  (`research/dreg_closure_scale_20261016/RESULTS.md:25`); the ℓ = 7 step is
  present already at m = 3, so the m = 4 cell tests whether it survives m = 4.

### Inferences
- Projection formula: expected RSS ≈ r · C²/8 with r = 0.70 (pe anchors 0.696
  and 0.728), hard ceiling C²/8.
- B1 (n = 17): C = 597,619, C²/8 = 44.64 GB → expected 31.3 GB, ceiling 44.6 GB.
- B2 (n = 18): C = 679,121, C²/8 = 57.65 GB → expected 40.4 GB, ceiling 57.7 GB.
- Dense scaling from A1 (r = 1.775): 79.1 GB (B1) and 102.2 GB (B2). This is
  the conservative reading and matches the protocol's 3·C²/8 projections
  (134 GB / 173 GB) within the factor 1.7 by which that projection
  overestimated A1 (44 GB projected, 25.8 GB measured).
- The engines note's ≥ 200 GB is not the right scale for the incremental
  engine: `pe_closure` did the larger degree-5 C1 layout in 52.6 GB. But even
  the incremental estimate (31 GB) is above the 30 GB probe threshold, and the
  hard ceiling is 45 GB.
- The completed A1 control (§4) measured the restricted order at 0.44 ×
  cols²/8 in RSS. Applied to B1/B2 that is 19.6 GB / 25.3 GB — under 30 GB —
  but only if the refutation lands inside the restricted phase. If the queue
  empties, the completion pass runs at the unrestricted cost above, so the
  31–45 GB / 40–58 GB figures remain the safe budget. The 30 GB threshold is
  therefore order-dependent, not a property of the cell.

### Gaps
- The peak-row fraction at a *refuting* degree-4 closure on an m = 4, ℓ = 7
  system is unmeasured; the 0.70 ratio comes from one m = 4, ℓ = 5 refutation
  and one m = 3, ℓ = 7 degree-5 refutation. If the B1 closure refutes early,
  the peak could be below 31 GB; if it fills the layout, 44.6 GB.
- Wall time for B1 is unmeasured. The completed restricted A1 run took 468.5 s
  at 342,541 columns; scaling by columns^2 gives ≈ 1,430 s for B1 and ≈ 1,850 s
  for B2. The unrestricted G1 extrapolation (§3, ≈ 1,700 s) and the dense A1
  run (24 min) bracket 0.5–3 h per draw. Use 1–3 h for the default order.

## 4. Probe on this host (48 GiB)

The B1/B2 cells were not run: 31–45 GB and 40–58 GB are above the ~30 GB
threshold, and there are no draws. The control is the largest committed
m = 4, ℓ = 6 cell that fits: A1 draw 42 at degree 4, the same draw whose dense
run is the 25.85 GB anchor above.

Hard cap: macOS has no `ulimit -v` or `ulimit -d`
(`bash: ulimit: virtual memory: cannot modify limit: Invalid argument`), so the
cap is the example's own `--max-cols` / `--max-rows`. With `--max-cols 350000`
and `--max-rows 350000`, the matrix peak is bounded by
(350,000 + 64) · ceil(341,326/64) · 8 = 14.94 GB, and a layout above 350,000
columns returns `"built":false` instead of allocating.

```sh
/usr/bin/time -l target/release/examples/pe_closure \
  --draws research/dreg_closure_m4l6_20261018/draws/m4-15-6.jsonl \
  --draw 42 --degree 4 --mode partial --batch 64 \
  --max-cols 350000 --max-rows 350000
```

### Build

The committed HEAD does not build with the host's default `rustc 1.93.1`
(Homebrew): the lockfile's AWS crates require 1.94.1, and with
`--ignore-rust-version` the library fails on `atomic_try_update` at three
sites (`src/cryptanalysis/ecbench/diagnostic_runtime.rs:139`,
`src/cryptanalysis/ecbench/pencil.rs:86`, `src/ml_dataset/koblitz_m3.rs:125`).
The binary used here was built with

```sh
RUSTC_BOOTSTRAP=1 RUSTFLAGS="-Zcrate-attr=feature(atomic_try_update)" \
  CARGO_TARGET_DIR=/Users/adamburan/.cache/pe-target-m4l7 \
  rustup run 1.99.1 cargo build --release --ignore-rust-version --example pe_closure
```

`Finished release profile in 13m 03s` (`.../m4l7/build-pe5.log`). The binary is
1,331,632 bytes, sha256
`b8da578ccd1835135ecb890364d277ce054ee63dc584f0e9808e2e6ba7704f36`. No
repository file was changed.

### Results

Cross-platform check, the m = 4, ℓ = 5 refutation (G1 draw 8), same flags as
the recorded Linux run:

| field | recorded (`koblitz_ic_leads_build_20261024/runs/g1-m4-11-5.d8.jsonl`) | this host |
|---|---:|---:|
| refuted / saturated / capped | true / true / false | true / true / false |
| columns | 124,314 | 124,314 |
| peak matrix rows / bytes | 83,515 / 1,298,157,160 | 83,515 / 1,298,157,160 |
| word ops | 114,984,073,688 | 114,984,073,688 |
| wall (s) | 184.9 | 182.4 |
| peak RSS | 1,313,300 kB | 1,625,423,872 B |

The counted fields are bit-identical; the macOS peak RSS is 1.24× the recorded
Linux `VmHWM` (page accounting, jemalloc), and the wall time is 1 % lower.

A1 (m = 4, ℓ = 6, n = 15, draw 42), the 25.85 GB dense anchor, at degree 4
through `pe_closure` under the 14.94 GB engine cap:

```sh
/usr/bin/time -l .../pe_closure \
  --draws research/dreg_closure_m4l6_20261018/draws/m4-15-6.jsonl \
  --draw 42 --degree 4 --mode partial --batch 64 \
  --max-cols 350000 --max-rows 350000
```

The registered low-first, unrestricted order was tried twice and both runs
were killed by the host's process daemon when the session server restarted
(at 25 min and at 10 min). Both records are empty
(`.../m4l7/a1-m4-15-6.d42.jsonl` and `.../a1r-m4-15-6.d42.jsonl`, 0 bytes);
they are interruptions, not results. At 15 min into the first attempt the
process held 8.8 GB RSS and was still building (observed with `ps`, not a
`/usr/bin/time` peak). No OOM occurred; the 14.94 GB cap had not been reached
at the last observation.

The completed control is the same draw, same degree, with Amendment 5's
restricted order (`--order low --restrict`, the same closure, smaller peak):

```sh
/usr/bin/time -l .../pe_closure \
  --draws research/dreg_closure_m4l6_20261018/draws/m4-15-6.jsonl \
  --draw 42 --degree 4 --mode partial --batch 64 \
  --max-cols 350000 --max-rows 350000 --order low --restrict
```

Record: `.../m4l7/a1res-m4-15-6.d42.jsonl`; exit 0; wall 468.5 s
(561.5 s user, 1,034.1 s sys); peak RSS 6,425,460,736 B = 6.43 GB
(`/usr/bin/time -l`). Engine fields: `refuted:true`, `saturated:true`,
`capped:false`, `columns:342541`, `peak_basis_rows:115957`,
`peak_matrix_rows:116553`, `peak_matrix_bytes:4,991,265,672` (4.99 GB),
`final_rows:115957`, `absorbs:108`, `expanded:6762`, `products:220391`,
`word_ops:437,644,794,397`, `completion_at_rows:null`,
`refuted_in_completion:false`.

| A1 draw 42, degree 4 | dense (`dreg_closure`) | `pe_closure` restricted |
|---|---:|---:|
| refuted | true (rank 1) | true |
| columns | 341,326 | 342,541 |
| peak matrix rows / bytes | — (25.85 GB RSS) | 116,553 / 4.99 GB |
| peak RSS | 25,846,376 kB = 25.85 GB | 6.43 GB |
| wall | 1,467 s (24:27) | 468.5 s |
| word ops | 2,873,336,798,759 | 437,644,794,397 |

The restricted run refuted inside the restricted phase, so the completion pass
never ran; its peak is 0.34 × cols²/8 in matrix bytes (0.44 × cols²/8 in RSS),
matching Amendment 5's 0.33–0.42 for the m = 4 (11, 5) cell. It is 4.0× smaller
and 468.5 s vs 1,467 s than the dense run on the same draw.

## 5. Go/no-go for a ≥ 200 GB host

### Takeaway
GO on memory, NO-GO as the lead is written, because the draws do not exist.
A 200 GB host is ample for either registered cell (45–58 GB hard ceiling plus a
checkpoint of roughly the same size again); the blocking cost is generating an
unsatisfiable pair at S = −11 / −10, which has never been done. A 48 GiB host
may even suffice with `--restrict` (19–25 GB expected), but that route's ℓ = 7
peak is unmeasured.

### Cited findings
- Checkpoint size scales with basis rows: 56.2 GB at 593,672 basis rows for
  C1's 760,099-column layout (`.../runs/c1pe/progress.txt`,
  `d3-checkpoints.tsv`). For B1's 597,619 columns the equivalent is roughly
  35–45 GB, so a run plus one checkpoint fits well inside 200 GB.
- Generation cost at m = 4 is about 70 s per draw at (15, 6) on one process
  (`research/dreg_closure_m4l6_20261018/PROTOCOL.md:11.1`, "about 70 s per
  draw"); `--shard I/J` splits a cell across processes without changing the
  stream (`examples/dreg_ladder.rs` header).
- The only measured unsatisfiable rate at m = 4, S = −9 is 2/251; at S = −11
  (B1) it is unmeasured and expected lower.

### Inferences
- A 200 GB host should run B1, not B2: same degree question, 12 % fewer
  columns (597,619 vs 679,121), 31–45 GB instead of 40–58 GB, and a smaller
  checkpoint.
- Run the first draw with `--restrict` (19–25 GB expected on a 48 GiB host)
  and keep the unrestricted run as the fallback if the restricted phase
  saturates without `1`; record `completion_at_rows` and
  `refuted_in_completion` so the reader knows which phase decided it.
- The run order that makes sense: generate B1 draws first (sharded, fixed seed
  and range, exact solution count at `--ffd-max 3`), commit the file and its
  sha256, then measure the first two unsatisfiable draws at `--degree 4`. Do
  not measure a satisfiable draw as if it were unsat; a saturation without
  refutation on a satisfiable draw is the soundness control, not a degree
  reading.
- Budget generation pessimistically: 4,096 draws at 70–150 s is 80–170
  process-hours; with 14–32 shards that is 3–12 h wall, before any closure.
  If the rate is as low as S = −14 (zero found), the cell needs a larger
  `--max-draws` or a different surplus.
- The reading at D = 4 is two-valued and both branches are useful: a
  refutation keeps the m = 4 row at D = 4 (2^68.43); a saturation without `1`
  puts the degree at ≥ 5 (2^71.13). A capped run is neither. Degree 5 at
  B1 is not a fallback measurement: C(62, ≤5) = 7,068,621 columns, so the
  one-row-per-column bound is 6.2 TB (B2: 8.3M columns, 8.6 TB).

### Gaps
- Whether an unsatisfiable B1 draw exists at all in the first 4,096 draws is
  unknown; the registered protocol assumed four and never tested it.
- No cost row or ECC2K-130 claim follows from the cell until it refutes or
  saturates; this note is a feasibility and instrument note only.
