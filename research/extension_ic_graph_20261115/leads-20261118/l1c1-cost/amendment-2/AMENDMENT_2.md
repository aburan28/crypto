# Amendment 2: second-host wall replication on Runpod

Lane `l1c1-cost`, amendment written 2026-12-01. This file is committed before
any data it governs. All results it produces will be [pcc:unverified]. The owner
chose Runpod for runs on 2026-12-01.

## 1. Why

In run 1 (`../runs/`), every wall verdict is labelled INDICATIVE because the host
was shared. PROTOCOL.md §2 says a wall verdict becomes "isolated host" only through
an amendment that declares an isolated host. This amendment was written to
declare one. The host turned out to be shared (§3), so it no longer does. It
now governs a second-host replication with all 128 targets timed.

## 2. What runs

The frozen wall procedure of `run.sh` (`target()`, the wall branch, then
`collect primary`), and nothing else, runs again on a dedicated host for **all 128
measured targets of run 1**. Run 1 timed only the first 64. The inputs are fixed
by run 1:

- the same `public.json` files, the prepare outputs and the counted and audit
  outputs, shipped from run 1's scratch directory and checked against run 1's
  committed `RAW.sha256` (`package.sh`);
- the same seeds: `collect_seed` and `order_seed`, derived from the committed
  nonce with the frozen generator;
- the frozen binaries `l1c1_cost_frozen`, `fresh-scaling-gen` and
  `l1c1_analyze`, byte-identical to run 1's, with each SHA-256 checked against
  `../runs/build.log`. Nothing is rebuilt.

Per target, `pod-wall.sh` runs the five wall processes in the frozen derived
order (`base`, `l1`, `c1`, `l1c1`, `base-aa`), each pinned with `taskset` to the
first CPU in the process's allowed set, then `collect primary`. It then runs the frozen analysis on the
new `targets.tsv` and run 1's `aa.tsv`, with run 1's boot seed.

## 3. Host

- **Pod:** Runpod CPU, flavor `cpu5c` (compute-optimized, non-burstable vCPUs),
  4 vCPU and 8 GB (`cpu5c-4-8`), image `runpod/base:1.0.2-ubuntu2404`.
  The first draft named `cpu5c-8-16`. That size was out of stock at launch
  (stockStatus null), so it was changed before any data. One wall arm peaks at
  about 13 MB RSS.
- **What runs on it:** only the measurement process (one at a time, pinned to
  CPU 2) and an idle transfer server (`pod-server.py`, glue only).
- **Host record:** `log/host.txt` records `lscpu`, `nproc` and the cgroup CPU
  quota.
- **Cap and cost:** a 4 h lifetime cap; cost under $2 at the listed price.
- **Isolation label: not isolated.** The first launch (pod `d038jwiz3mib7m`,
  terminated) showed that the host is a shared physical machine:
  - an AMD Ryzen Threadripper 7960X, 48 threads;
  - a load average of 19.6 from other tenants at boot;
  - the 4 vCPUs are a CPU quota, not a CPU set, so `taskset -c 2` was refused;
  - the CPU frequency is scaled.

  Calling this "isolated host" would be relabelling, so `controls.kv` keeps
  `host_isolated=0`, and every wall verdict stays **INDICATIVE**. The run is now a
  second-host replication of the wall ratios, on different hardware with
  different co-tenant load, with all 128 targets timed. The first launch produced
  no wall data: its first process was refused before it ran. Its logs are kept
  in `first-launch/`.

## 4. Decision rules (unchanged)

PROTOCOL.md rules 4–6 apply to W, together with the two wall A/A gates. The
wall A/A must contain 1, else INVALID-WALL-AA, and its 99% interval must lie
within [0.95, 1.05], else NO-WALL-VERDICT-NOISE-FLOOR. The counted verdicts in
`../runs/` are not re-derived. The pod's analysis recomputes them from the same
counted columns, and they must be identical.

**New gate, WALL-DET.** Two things must hold for every target:

- each wall `*.det.json` must be byte-identical to run 1's (first 64 targets);
- the untimed columns of each `line.primary.tsv` must equal run 1's (all 128).

Otherwise the wall replication is INVALID. `pod-wall.sh` records
`wall_det=pass|fail` and stops on a fail.

## 5. Not outcome-blind in one respect

Run 1's indicative wall ratios on targets 0–63 are already public. This
replication tests only the host-noise question, and its rules were fixed before
run 1. The point estimates are not a new discovery, and the README will not
present them as one.

## 6. Pre-run checks done locally (no isolated data)

- `package.sh` built a 161 MB bundle, SHA-256 `89c82fc9…dd0597b`. Every
  shipped file matched run 1's `RAW.sha256`, and every binary matched
  `build.log`.
- A one-target smoke test of `pod-wall.sh` on the local shared host, target
  t0000, took about 21 s. All five wall `det.json` files and the untimed collect
  columns were byte-identical to run 1's. The smoke timings are discarded.

## 7. Files

`pod-wall.sh` (pod runner), `package.sh` (bundle builder), `pod-server.py`
(transfer glue), and `SOURCES.sha256` (hashes of these files).
