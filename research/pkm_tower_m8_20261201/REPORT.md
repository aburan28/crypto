# PKM / Kummer-tower solving degree at N = 21: feasibility on this Mac

Status: local feasibility probe and document review, 2026-12-01/02.
Host: Apple M4 Pro, 14 cores, 51,539,607,552 bytes (48 GiB) RAM, macOS 27.2,
arm64. Scratch: `/Volumes/SSD990/llm/tmp/opencode/pkm21/`.
Repository read, not modified: `/Volumes/SSD990-2/pkm-oracle-parity-full-20261128`
(a worktree of `isogeny-labs/crypto`).

## 1. Can the m = 3, N = 21 cell be decided on this machine?

### Takeaway
No. A deciding N = 21 run needs a productive degree-8 F4 round. The only
recorded attempt at that round died at 99.6 GiB, twice this host's RAM. The
native `f4_fp_tower` cell is projected at 133-146 GB. This host comfortably
runs the degree-7 prefix (7.6 GB peak in the probe below), but it cannot reach
the deciding round.

### Cited findings
- The two committed N = 21 systems are
  `research/ic_next10_20261014/03-pkm-degree/systems/pkm_kummer_p2013265921_m3_t7_x221026520.ms`
  (sha256 `9ac42003d541bf7cf460923cd8ab10ab548628996cf77959a200b477af652ce2`)
  and `..._x704078485.ms`
  (sha256 `2ebd134efb43d5c44cbcc7c241e8169b62bba463b0d78af2b86d6444d0972667`).
- The msolve 0.6.5 long run at N = 21 stopped at 15,458 s inside the 6th
  degree-7 round, at 15.3 GB peak, with no degree-8 step
  (`research/pkm_m3_n21_msolve_20261018/RESULTS.md`).
- The `-t 16` rerun completed degree 7, selected 398,409 degree-8 pairs, and
  exited 139 at `VmHWM_kB=104410572` = 99.6 GiB of a 108.8 GB cap, before the
  round reported `new` (`.../runs-mt/pkm_kummer_p2013265921_m3_t7_x221026520.mem`;
  log line `8 398409 398687` ends in `timeout: the monitored command dumped core`).
  Under item-03/A1 this is inconclusive, not a plateau reading.
- The native projection is 133-146 GB and 2.5-7.4e15 multiply-adds for one
  system (`research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` §17,
  around lines 3255-3261); the frozen protocol requires a >= 192 GB host for
  one process, 384 GB for two (`research/pkm_lead1_m3n21_20261016/PROTOCOL.md`
  §2 "Host").
- The card states the same prerequisite: 192-256 GB for m = 3
  (`backlog/XP-20261015-pkm-m3-n21-m4-n20/README.md`, "Prerequisites").
- The "three productive degree-8 rounds within 5 GB" in item-03 is the
  **m = 4, N = 20** cell, not m = 3, N = 21
  (`research/ic_next10_20261014/03-pkm-degree/README.md` §2.2). It does not
  transfer: the m = 4 cell hit its 5 GB cap at a degree-8 round with 13,262
  pairs, while the m = 3, N = 21 degree-8 round selected 398,409 pairs and hit
  99.6 GiB.

### Inferences
- 48 GiB is 2.1x below the measured msolve degree-8 peak and about 2.8-3x
  below the native projection. On the measured numbers, neither engine can
  decide N = 21 here.
- A 20-minute run can fill only part of degree 7. By A1 that is not evidence
  about D.

### Gaps
- No degree-8 memory measurement exists for `-t 1` or `-t 12`; 99.6 GiB is the
  `-t 16` figure and is a lower bound on that round's requirement.
- No run in the repository record has completed a degree-8 round at N = 21.

## 2. What the cell is, and the exact commands

### Takeaway
The cell is the raw chain presentation at `p1 = 2013265921 = 15*2^27 + 1`:
22 variables (21 Kummer tower variables plus one free abscissa `u0`), 23
equations, two targets. The committed `.ms` file is the emitter's recorded
output; a copy plus one `msolve` command reproduces the run.

### Construction
- `p1 = 2013265921 = 15*2^27 + 1`; Kummer, `m = 3`, `t = 7`, `N = 21`,
  `g = 1`; curve `a = 1806201461`, `b = 537238689`; targets
  `x_R = 221026520` and `704078485` (`gen/m3_t7.jsonl`).
- Variables: `y0_0..y0_6`, `y1_0..y1_6`, `y2_0..y2_6`, `u0` (22).
- Tower: `x_i = g*y_{i,0}`, `y_{i,j+1} = y_{i,j}^2`,
  `y_{i,6}^2 = 1`, written as `y_{i,j+1} - y_{i,j}^2` and `1 - y_{i,6}^2`.
- Chain: `S3(x1,x2,u0) = 0`, `S3(u0,x3,x_R) = 0`, with
  `S3(x1,x2,x3) = (x1-x2)^2*x3^2
   - 2*((x1+x2)*(x1*x2+a)+2b)*x3
   + (x1*x2-a)^2 - 4b*(x1+x2)`
  (`src/cryptanalysis/ec_index_calculus.rs`, `semaev_s3`/`semaev_s3_in_x3`,
  lines 179-224).
- Input degrees: `4,4,2,...,2` (23 equations); 22 unknowns. This is the raw
  presentation (the summation links are not reduced modulo the tower).

### (a) Emit the msolve input
The committed `.ms` file is already the output of this pipeline; its Magma
twin's header records `examples/pkm_tower_pilot.rs --export-magma-rows`
(`gen/magma/pkm_kummer_p2013265921_m3_t7_x221026520.magma`). To rebuild it
from scratch:

```bash
cd /path/to/crypto
cargo build --release --example pkm_tower_pilot --example ic_next10_03_pkm_degree

cargo run --release --example pkm_tower_pilot -- \
  --engine tower --p 2013265921 --kinds kummer --m 3 --controls tower \
  --t-min 7 --max-t-m3 7 --planted 0 --random 2 --ladder-t none \
  --max-nnz 1000 --budget 60 --out rows_m3_t7.jsonl

cargo run --release --example pkm_tower_pilot -- \
  --export-magma-rows rows_m3_t7.jsonl --export-dir magma_m3_t7

cargo run --release --example ic_next10_03_pkm_degree -- \
  convert magma_m3_t7/pkm_kummer_p2013265921_m3_t7_x221026520.magma \
  sys_m3_t7_x221026520.ms
```

`--seed` defaults to `0x504B4D54 = 1347112276`, the seed recorded in
`gen/m3_t7.jsonl`. `--max-nnz 1000` stops the measurement at once but still
writes both target rows; the exporter rebuilds the system from each row's
`p, curve, g, m, t, x_r`.

Or use the committed file, which is what this probe ran:

```bash
SYS=/Volumes/SSD990-2/pkm-oracle-parity-full-20261128/research/ic_next10_20261014/03-pkm-degree/systems
mkdir -p /Volumes/SSD990/llm/tmp/opencode/pkm21
cp "$SYS/pkm_kummer_p2013265921_m3_t7_x221026520.ms" \
   /Volumes/SSD990/llm/tmp/opencode/pkm21/
```

### (b) Run msolve and read the solving degree
```bash
cd /Volumes/SSD990/llm/tmp/opencode/pkm21
/usr/bin/time -l -o t7.time timeout 86400 \
  msolve -t 12 -v 2 \
    -f pkm_kummer_p2013265921_m3_t7_x221026520.ms \
    -o t7.out > t7.log 2>&1
```

On this 48 GiB host, use `timeout 1800` only as a degree-7 prefix probe; a
deciding run needs the 24 h wall and a >= 128 GB host (section 6). The
one-target wall for a decision is not measured; the 0.6.5 `-t 16` run needed
7,088 s just to reach the degree-8 round, and 0.11.0 is faster on the
degree-7 rounds (section 4). Target 1 is the same command with
`..._x704078485.ms`; run the two sequentially on a 128 GB host, or
concurrently with `-t 6` each on a 256 GB host.

Binary used: `/opt/homebrew/bin/msolve` -> `Cellar/msolve/0.11.0/bin/msolve`,
version `0.11.0`, sha256
`ebeecabcd328d313e49ec11515f23ad1dfa4b81c497ae1bfef8f60f84e951819`.
msolve 0.11.0 writes the `-v 2` round table to **stderr** (verified here:
the stdout-only log is empty; the table appears when `2>&1` is added), so
redirect both streams. `-t 12` leaves two of the 14 cores for the OS; the A1
protocol splits threads as `vCPUs/2` when two targets run at once (`-t 6` or
`-t 7` each).

Read the degree and verdict:

```bash
awk '/^ +[0-9]+ +[0-9]+ +[0-9]+ +[0-9]+ x /{
       n++; if ($1>D) D=$1; if ($8>0 && $1>P) P=$1;
       if ($4>R) R=$4; if ($6>C) C=$6 }
     END{printf "rounds=%d D_msolve=%d D_last_productive=%d max_rows=%d max_cols=%d\n",
                n,D,P,R,C}' t7.log
tail -2 t7.out    # "[-1]:" = unit ideal / no solution
```

`D_msolve` is the largest `deg` column over F4 rounds. `D_last_productive`
is the largest degree of a completed round that added basis elements. The
degree sequence is not monotone, so read the maximum, not the last value;
for a stopped run the productive degree is a lower bound only. This is
item-03's rule (`research/ic_next10_20261014/03-pkm-degree/parse.sh`).

## 3. Sanity run: the N = 15 control

### Takeaway
The command path works. msolve 0.11.0 at 8 threads finished the committed
N = 15 control in 332.74 s at 3.79 GiB, with `D = 7` and `[-1]:`, matching the
0.6.5 record on the degree, verdict, largest matrix and every degree-7 line
(the last two of the 25 round lines differ by one pair count).

### Command
```bash
SYS=/Volumes/SSD990-2/pkm-oracle-parity-full-20261128/research/ic_next10_20261014/03-pkm-degree/systems
cd /Volumes/SSD990/llm/tmp/opencode/pkm21
cp "$SYS/pkm_kummer_p2013265921_m3_t5_x1289903598.ms" .
/usr/bin/time -l -o t5.time timeout 900 \
  msolve -t 8 -v 2 -f pkm_kummer_p2013265921_m3_t5_x1289903598.ms \
    -o t5.out > t5.log 2>&1
```

### Result (measured here)
- exit 0; wall 332.74 s; user 1,319.74 s; sys 20.00 s;
  `maximum resident set size` 4,071,751,680 bytes = 3.79 GiB.
- 25 F4 rounds; `D_msolve = 7`; `D_last_productive = 7`; largest matrix
  100,807 x 82,416; output `[-1]:`.
- The committed 0.6.5 control is 25 rounds, `D = 7`, 1,299 s single-thread,
  `VmHWM_kB=2354460` = 2.25 GiB, same `[-1]:`
  (`research/pkm_m3_n21_msolve_20261018/reports/run-20261018T0627Z/README.md`;
  `.mem` and `.out` in `runs/`).
- The two degree-7 lines match field for field:
  `20637 20689 91252 x 82416 / 2352 new / 18329 zero` and
  `30464 31934 100807 x 79241 / 3958 new / 26506 zero`.
  Only the times differ (23.02 s and 83.00 s here versus 150.68 s and 590.37 s
  at one thread). Total CPU is 1.6% above the 0.6.5 wall.

### Inferences
- msolve 0.11.0 is an acceptable stand-in for 0.6.5 at this control: same
  degree, same verdict, same largest matrix, and 23 of 25 round lines equal
  (the final two differ by one pair count).
- On this cell, 8 threads gave a 3.9x wall speed-up at essentially unchanged
  total CPU.

## 4. Bounded N = 21 probes

### Takeaway
The degree-7 prefix runs and is cheap in memory (7.6 GB peak at 600 s), but
it does not decide D. Two bounded probes completed 2 and 3 of the seven
recorded degree-7 rounds; neither reached degree 8. A 20-minute run cannot
reach the deciding round.

### Probe A: 600 s cap, clean record
Command:
```bash
cd /Volumes/SSD990/llm/tmp/opencode/pkm21
./run_watch.sh pkm_kummer_p2013265921_m3_t7_x221026520 12 600 40000000
```
`run_watch.sh` is the msolve call with `/usr/bin/time -l` plus an RSS
watchdog at 40,000,000 kB (macOS has no `prlimit` or working `ulimit -v`).

Result (measured here):
- exit 124 (wall cap); wall 600.19 s; user 3,669.15 s; sys 30.26 s;
  `maximum resident set size` 7,558,496,256 bytes = 7.04 GiB; watchdog peak
  7,381,344 kB; the 40 GB cap never fired.
- 23 F4 round lines, 22 of them completed; `D_msolve = 7`;
  `D_last_productive = 7`; largest matrix 203,174 x 228,589.
- Two degree-7 rounds completed, both with the committed counts:
  `20631 20701 98282 x 101435 / 2354 new / 18321 zero` in 23.13 s, and
  `29876 32501 170445 x 194842 / 4269 new / 25607 zero` in 213.65 s.
  The third degree-7 round (`33319 63245 203174 x 228589`) was cut by the
  wall cap.
- No degree-8 line appeared. `t7.out` is empty (a killed refutation writes no
  answer), so the verdict is not observed.

### Probe B: 1,200 s cap, interrupted by the harness restart
The first 20-minute probe ran from 04:54:44Z and was killed by the harness
restart at about 05:09Z (SIGTERM, exit 143), not by its own 1,200 s cap. Its
log is preserved as `runs/first_interrupted_m3_t7.log`; the `/usr/bin/time`
summary was lost with the wrapper.
- Three degree-7 rounds completed (new 2,354, 4,269 and 5,421; the third took
  541.53 s), and a fourth had started (`28015 109558`).
- Observed RSS at 09:28 elapsed was 7,445,040 kB = 7.10 GiB (`ps -o rss`).
- `D_msolve = 7`, `D_last_productive = 7`; no degree-8 line.

### Inferences
- At `-t 12`, this host's wall times for the first three degree-7 rounds were
  23.1 s, 213.7 s and 541.5 s, against 154.4 s, 1,127.4 s and 2,498.8 s for
  the 0.6.5 single-thread records: a 4.6-6.7x speed-up. The `-t 16` trace
  shows two more degree-7 rounds before degree 8.
- Extrapolating the recorded single-thread round times (the first five sum to
  14,227 s) at 4.5-5x puts the end of degree 7 at roughly 1.5-2 h on this
  host, and the degree-8 round after that. A 20-minute run stops inside
  degree 7, as observed.
- Memory is not the limit during degree 7; the measured 7.0-7.1 GiB at the
  third round is consistent with the 15.3 GB single-thread peak at the sixth.

## 5. Memory and time expectation, with sources

| cell / engine | peak memory | wall | source |
|---|---:|---:|---|
| N=15, msolve 0.6.5, 1 thread | 2.25 GiB | 1,299 s, finished, D=7 | `pkm_m3_n21_msolve_20261018/reports/.../README.md` |
| N=15, msolve 0.11.0, 8 threads (here) | 3.79 GiB | 332.7 s, finished, D=7 | this probe |
| N=18, f4_fp_tower, 4 threads | 12,961 MiB (13.6 GB) | 176.4 min, finished, D=7 | oracle §16.9 |
| N=21, msolve 0.6.5, 1 thread | 15.3 GB at stop | 15,458 s, inside 6th degree-7 round | `RESULTS.md` |
| N=21, msolve 0.6.5, 16 threads | 99.6 GiB at exit 139 | 7,088 s, degree-8 round, no `new` | `runs-mt/...mem` |
| N=21, msolve 0.11.0, 12 threads (here) | 7.04 GiB at 600 s | 600 s, 2 degree-7 rounds | this probe |
| N=21, f4_fp_tower (projected) | 133-146 GB | 86-138 h at 1 thread; 14-60 h at 32 | card / oracle §17 |

The native projection's basis: N=15 to N=18 grew peak RSS 12x
(1,084 to 12,961 MB) and the address space reached 96% of a 14 GB cap; one
more such step gives 133-146 GB (oracle §16.11 item 1 and §17). The card's
table gives 146 GB / 2.5e15 multiply-adds / 86 h at the last ratio and
133 GB / 7.4e15 / 138 h at the geometric mean, one thread.

Threading inflates memory: the N = 15 control used 3.79 GiB at 8 threads
against 2.25 GiB at one thread. The 99.6 GiB degree-8 figure is at 16
threads, so a 12-thread rerun might be lower, but not by the factor of two
that 48 GiB would need; this is an inference from the control, not a
degree-8 measurement.

A finished N = 21 row is cheap to check: `pkm_tower_check verify` searches
`|V|^m = 128^3 = 2,097,152` triples per row (`PROTOCOL.md` §3 stage 4), so
verification is not the bottleneck.

## 6. Go / no-go, host size, smallest informative cell

### Takeaway
**No-go** for a deciding N = 21 run on this 48 GiB host. **Go** only for a
bounded degree-7 prefix, which does not decide D.

Context: the thesaurus's open-leads rank 1 is the m >= 8 tower (D(8,3) = 9 or
>= 10; certification needs ~140 GB), and the m = 3, N = 21 cell is the
plateau diagnostic before it, not the exponent-deciding cell
(`/Volumes/SSD990-2/workspace/docs/ic-thesaurus/prime-field.md`, section B,
rank 1).

### Host size needed
- msolve: at least 128 GB for one target (99.6 GiB measured at the degree-8
  round plus headroom); 256 GB recommended, which is the A1 addendum's next
  host class (`RESULTS.md`, "Addendum: Amendment A1").
- native `f4_fp_tower`: at least 192 GB for one process, 384 GB for two
  (`PROTOCOL.md` §2), on a 133-146 GB projection.
- 48 GiB is not a borderline case: it is 2.1x below the measured msolve
  degree-8 peak and 2.8-3x below the native projection.

### Smallest informative cell
- At m = 3 the smallest unmeasured cell is N = 21 itself. N = 18 is the
  largest cell that fits here (12,961 MiB = 13.6 GB native, D = 7 already
  recorded); a re-run adds no discrimination.
- No smaller m = 3 cell can test the plateau: N = 15 and N = 18 are both
  already at D = 7, and the plateau question is whether N = 21 leaves 7.
- If the goal is the m >= 8 open lead rather than this cell, the smallest
  unmeasured rung is m = 8, N = 12. It was censored at 6.4 GB and 1,800 s on
  a 4 vCPU/15 GB host, still inside a degree-7 round, with max printed degree
  8 (`research/pkm_m8_runs_20261115/README.md`, "Out-of-preset extension").
  That fits this host's memory, but its systems are not committed: the
  generator is `scripts/gen_mixed.py`, which this task's no-Python rule
  excludes. It is a separate card, not a drop-in for this one.

## 7. Gaps and caveats

- The Rust emitter was not rebuilt in this session (no release binary in the
  worktree, and building into the repo would modify it). The emit command is
  transcribed from `examples/pkm_tower_pilot.rs` (`--export-magma-rows`),
  `examples/ic_next10_03_pkm_degree.rs` (`convert`), and the committed Magma
  header; it was not executed here. The msolve leg was executed.
- msolve 0.11.0 differs from the 0.6.5 used by the committed runs. It matches
  the N = 15 control exactly and the N = 21 degree-7 rounds through the three
  reached, but a full-cell identity is not established.
- The degree-8 memory at `-t 1`/`-t 12` is unmeasured; 99.6 GiB is the
  `-t 16` VmHWM at the allocation failure and is a lower bound.
- Probe B's peak is a single `ps` observation (7.10 GiB), not a `time -l`
  maximum; the wrapper was killed by the harness restart.
- macOS has no working `ulimit -v` (it returns "cannot modify limit: Invalid
  argument"), so no address-space cap was imposed. The RSS watchdog was the
  only guard; it never fired.

## 8. Files left in scratch

`/Volumes/SSD990/llm/tmp/opencode/pkm21/`:
- `systems/pkm_kummer_p2013265921_m3_t5_x1289903598.ms` (N = 15 control)
- `systems/pkm_kummer_p2013265921_m3_t7_x221026520.ms` (N = 21 target 0)
- `run_watch.sh` (msolve + `/usr/bin/time -l` + RSS watchdog)
- `log_m3_t5.txt`, `out_m3_t5.out`, `time_m3_t5.txt`
- `runs/pkm_kummer_p2013265921_m3_t7_x221026520.{log,out,time,watch.status}`
- `runs/first_interrupted_m3_t7.log`
