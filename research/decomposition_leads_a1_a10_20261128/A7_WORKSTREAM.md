# A7 proof-complexity degree workstream

Date: 2026-11-29. Every new statement below is `[pcc:unverified]`.
This workstream does not mint a PCC claim and does not reinterpret an OOM,
timeout, subset-shell result, or implementation guard as a mathematical
negative.

## Outcome

The requested exact `c=5` cell is not launch-ready from the commands frozen in
`HIGHMEM_JOBS.md`. The current probe defaults to an exact-mode limit of 5,000
modes. Consequently, joint `d=4` (20,686 modes) and ball `d=5` (21,700 modes)
take the randomized `subset_core_plus_shell_n3` branch unless
`CHARDESIGN_EXACT_LIMIT` is set explicitly. A subset failure is inconclusive.
Joint `d=5` has 81,922 modes and is also rejected before allocation by the
source's fixed 6-GiB dense-matrix guard, even on a 64-GiB worker.

The first 1,200-second local closure-certificate replay was `INCOMPLETE`. A
separately authorized 3,600-second replay then passed in 866.541 seconds and
admitted one exact joint `d=4` run with `CHARDESIGN_EXACT_LIMIT=20686`. That
run built the complete 18,569 by 20,686 Fourier matrix but reached only exact
RREF rank 1,500 before its 3,600-second wall fired. It is `INCOMPLETE`, not a
negative, and the c=5 joint design degree remains unknown.

The next discriminating run is the already frozen 10-hour exact joint `d=4`
cell on the admitted high-memory route, or a separately reviewed exact linear-
algebra implementation that emits an independently checkable result. If `d=4`
eventually separates, stop with observed joint degree 4. If it does not, a
reviewed source amendment must make the fixed 6-GiB matrix guard configurable
before exact joint `d=5` can run. Dense-matrix payloads, excluding the closure
basis and allocator overhead, are 2.862 GiB for joint `d=4`, 3.002 GiB for
ball `d=5`, and 11.334 GiB for joint `d=5`.

## Source and input custody

| Object | Custody |
|:--|:--|
| workspace revision containing the probe | `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2` |
| `artifacts/lead1-chardesign/src/main.rs` | SHA-256 `13dabdd80679e794a159b8fbbdd3f3f896a6fd4f85b04f29a12bb3e90ac12be8` |
| `artifacts/lead1-chardesign/Cargo.lock` | SHA-256 `a4ee69e358a26e81a52bce53c40c59b30907a14b03f6c1f4e67ef9d8cc341045` |
| `family_p65537_n3_k10_D5.cert` | SHA-256 `c5746830cf82ac1c38ffa7a8416bead7cbb684d20f0be6be832e90c97c6fca7f` |
| independent `chaincheck.c` at the crypto branch input | SHA-256 `5ec14e5016fa471143255d38acfa749cc01de25b78fdfe978749c35ebd918a76` |
| cached independent c=5 chain-check result | SHA-256 `c3cbf3541fc8d87f5a6df3fdafdf5d6f5455ca995d67d80ac4c98e9dbe64a7b1` |

The cached chain-check record says `verified=true`, `p=65537`, `k=10`,
`D=5`, `columns=21700`, `rank=18569`, `one_in_V=0`, with a completed lower
closure sweep over 3,163 eligible rows and zero bad shifts. This verifies the
closure certificate, not the later character-design rank computation.

The research-KB wrapper was unavailable (`research-kb: no executable found`).
Fallback sources were the committed `lead1-bgip.md`, its raw artifacts, the
probe source, the closure certificate/check record, and the A7 custody record.

## Bounded local validation

This host has 17 GiB RAM, a 16-GiB cgroup, and no swap, so it is not the
required at-least-64-GiB execution host. Rust 1.87.0 was installed in user
space and built the source-frozen probe; the resulting executable SHA-256 is
`080ca6c16a10183f5c68bf229bf9d72380016ed5eaf95e4c110397e41cb2ac1d`.
GCC 14.2.0 built the independent checker from the tracked C source; its
executable SHA-256 is
`d2e8de9355d05c38e6d9e3f19439023715641bdb8cc95897b9d83e05c930b4eb`.

The checker was first run with one OpenMP thread and a 120-second limit against
the smaller `(k,c)=(6,4)` lower certificate. It returned:

```json
{"verified":true,"p":12289,"k":6,"D":4,"columns":794,"rank":605,"rank_claimed":605,"steps":604,"generator_weight":2,"one_in_V":0,"one_claimed":0,"closure_sweep":"done","sweep_rows":111,"sweep_bad":0,"kind":"lower"}
```

A negative control changed only the claimed rank from 605 to 604. The checker
returned `verified=false` and exit status 1.

The live c=5 replay then ran with `OMP_NUM_THREADS=1`, a 14-GiB process-tree
ceiling, and a 1,200-second wall ceiling. Its retained child log is empty and
the watchdog receipt is `a7_local/c5-chaincheck-watchdog.json`:

```json
{"status":"timeout","exit_code":-9,"wall_seconds":1200.196,"peak_rss_gib":3.0048,"killed_by":"wall_budget","memory_ceiling_gib":14.0,"wall_budget_seconds":1200.0}
```

Per the no-retry rule, no second local replay was started. Because the input
replay gate did not finish, no character-design rank cell was launched.

The user's later explicit continuation authorized one separately frozen second
replay. `a7_local/ATTEMPT2_PROTOCOL.md` used four OpenMP threads, a 14-GiB
process-tree ceiling, and a 3,600-second wall. It finished in 866.541 seconds
at 3.0054 GiB peak RSS and exactly matched the cached independent c=5 closure
verdict: rank 18,569, completed lower sweep over 3,163 eligible rows, and zero
bad shifts. The child log SHA-256 is
`c3cbf3541fc8d87f5a6df3fdafdf5d6f5455ca995d67d80ac4c98e9dbe64a7b1`.

That PASS admitted one separately frozen exact joint `d=4` run with the full
20,686-mode set. The producer rebuilt the closure basis, built all 18,569
Fourier rows, and reached exact RREF rank 1,500 at column 1,500. The external
3,600-second wall then fired at 5.9114 GiB peak RSS. Its raw log SHA-256 is
`eb1e4c2284d18cb3db1d8380492671e73a812e96e302dd6b0c267c471418006f`.
There is no terminal rank or separator Boolean, so this cell is `INCOMPLETE`,
not a negative result. No d=5 cell ran. Full receipts and commands are in
`a7_local/RESULT.md` and `a7_local/D4_EXACT_PROTOCOL.md`.

## Evidence already available

- At `c=4`, the `(k,c)=(6,4)` joint probe reports failures at `d=0,1,2`
  and separation at `d=3` (694 modes, rank 605), hence the recorded finite
  design degree is 3.
- At `c=5`, exact joint degrees through `d=3` report no separation. At `d=3`
  there are 3,676 modes and reported rank 3,668.
- The ball `d=4` arm reports an exact failure (6,196 modes, rank 6,196). It is
  a control and does not decide the joint degree.
- The existing joint `d=4` artifact used
  `subset_core_plus_shell_n3`, reported rank 4,568, and found no separator.
  That is explicitly inconclusive for the full 20,686-mode space.
- An earlier full-matrix joint `d=4` attempt finished Fourier construction
  and then hit the old host cgroup OOM at about 8.8 GiB anonymous RSS. It did
  not produce an exact rank or degree.

The files named `*.json` are not strict JSON: the Rust formatter emits
`min_design_degree_success:Some(3)` or `None`. `jq` rejects the artifacts.
Treat them as raw probe logs unless the producer is amended to emit `3` or
`null` and a schema checker accepts the result.

## Corrected high-memory commands

Build the source-frozen, dependency-free crate in the reviewed command image,
then build the independent chain checker:

```bash
cargo build --release --locked \
  --manifest-path /work/workspace/docs/notes/pursue-exotic-leads-20261126/artifacts/lead1-chardesign/Cargo.toml

cc -O2 -fopenmp \
  -o /work/a7/chaincheck \
  /work/crypto/research/chain_sd_bounds_20261115/native/checker/chaincheck.c
```

Replay the input certificate first, one process, 58-GiB process-tree ceiling,
10-hour wall ceiling, no automatic retry:

```bash
cd /work/workspace
python3 tools/lead_sweep.py watch \
  --mem-gib 58 --wall 36000 --log /work/a7/c5-chaincheck.log -- \
  env OMP_NUM_THREADS=1 /work/a7/chaincheck \
  /work/crypto/research/chain_sd_bounds_20261115/certs/family_p65537_n3_k10_D5.cert
```

Run exact joint `d=4`:

```bash
cd /work/workspace
python3 tools/lead_sweep.py watch \
  --mem-gib 58 --wall 36000 --log /work/a7/joint-d4.log -- \
  env CHARDESIGN_DMIN=4 CHARDESIGN_EXACT_LIMIT=20686 \
  /work/workspace/docs/notes/pursue-exotic-leads-20261126/artifacts/lead1-chardesign/target/release/lead1-chardesign \
  chardesign-cert \
  /work/crypto/research/chain_sd_bounds_20261115/certs/family_p65537_n3_k10_D5.cert \
  18 0 3 4 joint
```

The declared ball control must also force its complete 21,700-mode matrix:

```bash
cd /work/workspace
python3 tools/lead_sweep.py watch \
  --mem-gib 58 --wall 36000 --log /work/a7/ball-d5.log -- \
  env CHARDESIGN_DMIN=5 CHARDESIGN_EXACT_LIMIT=21700 \
  /work/workspace/docs/notes/pursue-exotic-leads-20261126/artifacts/lead1-chardesign/target/release/lead1-chardesign \
  chardesign-cert \
  /work/crypto/research/chain_sd_bounds_20261115/certs/family_p65537_n3_k10_D5.cert \
  18 0 3 5 ball
```

If and only if exact joint `d=4` fails, amend the source so the 6-GiB guard is
an explicit environment-controlled ceiling, freeze the new source hash, and
set that ceiling above 12,169,676,944 bytes but below the external 58-GiB
watchdog. Then run exact joint `d=5` with
`CHARDESIGN_DMIN=5 CHARDESIGN_EXACT_LIMIT=81922`. With the current source this
cell deterministically emits `BLOCKED`; launching it unchanged would not work
on the requested question.

Each submission must additionally retain the task image digest, native binary
SHA-256, command, non-secret environment, watchdog JSON, combined log, exit
status, peak process-tree RSS, and original absolute deadline. A watchdog
resource kill is `INCOMPLETE`.

## Missing result certificate

`chaincheck` independently verifies only the degree-bounded closure basis.
The character-design probe currently emits ranks and a Boolean but no
independently checkable design certificate. Therefore a completed exact run is
still producer evidence, not a certified design degree in the sabotage-
resistant sense.

For a separating degree, the producer should emit the ordered mode list and a
nonzero coefficient vector `mu`; an independent checker must reconstruct the
Fourier matrix, verify `A*mu=0`, and verify `sum(mu)!=0`. For every lower
nonseparating degree needed for minimality, it should emit a row-space witness
that the all-ones vector lies in `rowspan(A)` (or an independently replayable
rank/RREF certificate). The checker must also bind the closure-certificate
hash, mode (`joint`), parameters, source hash, and field. Until this exists,
describe the result as an exact producer computation `[pcc:unverified]`, not a
certified degree.

## Decision rule

Let `delta_5` be the least joint degree whose **complete** mode set separates,
after complete failures at all smaller degrees and a verified closure input.
Subset-shell negatives do not enter this minimum. Compare `delta_5` with the
recorded finite `delta_4=3`. Two finite points do not prove an asymptotic
linear lower bound: any m=2 kill from their slope must name the extrapolation
assumption and remains conditional until an actual degree law is proved or
certified at further c values.
