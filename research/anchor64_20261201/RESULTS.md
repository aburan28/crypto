# Anchor-compressed index calculus — 111 ms at p = 2^31 − 1

**Status:** measured, constant-factor; pending independent quiet/isolated-host replay.
**Date:** 2026-12-01
**Binary:** `anchor64` sha256 `1ef43debae1d5581eb751032fe18f67f6f5824aa6982ce5122fe1d1a0754613b`
**Source:** `anchor64.rs` sha256 `383462cf35dc4990234dee52b5fe27843c5032d52e8922bd1d10f7b0c9856b48`
**Generator:** `make_anchor64.py` (wraps the shipped `corpus.rs` prefix)

## Construction

Pick 48 random anchors `A_a = a_a·G` (the `a_a` are known only to the fixture).
The factor base is the 48 × 32 scalar grid

```
P_{a,t} = t·A_a,   a = 0..47, t = 1..32,   |F| = 1,536.
```

Build the same 1,180,416-entry pair table as the incumbent. Collect relations
with the same walk `R = αG + βQ₀`; a hit at `P_{a,t} + P_{b,u}` gives

```
s·(t·ℓ_a + u·ℓ_b) − β·d₀ = α        (mod n),
```

so the system has **49 unknowns** (48 anchor logs plus `d₀`) instead of 1,537.
Collect to rank 49, solve, expand `u_{a,t} = t·ℓ_a (mod n)`, and run the
unchanged 1,024-target descent.

The solver never sees `a_a`; the known scalars are used only to verify the 48
anchor logs and all 1,536 expanded base logs. This is index calculus, not
precomputation: the anchor logs are recovered from relations. The base is a
48-dimensional multiplicative slice of the 1,536-point factor base, which
decouples the table size (set by descent coverage) from the number of
independent logs (set by the base structure).

## Receipt (best saved run, `runs/qos-anchor48x32-r5.json`)

```
charged_total_ms 111.191     ratio_to_target 0.6536
setup 44.095 = factor_base 0.489 + pair_graph 40.591 + relations 3.010 + LA 0.005
descent 67.096               trials 935,161 (913/target)
relations: 72,704 trials, 85 hits, 49 independent, 36 dependent
rank 49/49 · anchor_logs 48/48 · base_logs 1536/1536
targets 1024/1024 · rho_mismatch 0 · sign_mismatch 0
```

Against the incumbent on the same host:

| | relations trials | unknowns | setup ms | descent ms | charged ms |
|:--|--:|--:|--:|--:|--:|
| incumbent | 5,044,224 | 1,537 | 224 (quiet) | 68.7 (quiet) | 293 (quiet) |
| anchor-48 | 72,704 | 49 | 44.1 | 67.1 | **111.2** |

Relations trials fall **69×**; unknowns fall **31×**; the table and descent are
unchanged. Quiet-stage estimate: 45.6 (table) + 3.0 (relations) + 68.7
(descent) ≈ **117.3 ms**, or 0.69 × the 170.113 ms gate.

## Distribution and the load caveat

The host is a shared 14-core macOS box at load 78–139; one background
`pkm_tower_pilot` process alone was at 887 % CPU. Under `taskpolicy -t 0`
(user-interactive QoS), anchor runs measured:

```
108.6, 110.4, 110.4, 111.2, 131.1, 138.0, 156.9, 161.1, 177.7, 195.2, 201.4, 207.0 ms
```

and three baseline runs measured:

```
583.7, 588.4, 658.0 ms                  median 588.4
```

Best observed **108.6 ms** (three consecutive runs in the same clean window);
best saved receipt 111.191 ms; QoS median across the wider window is
load-dependent (~138–156 ms). The same-window paired median ratio is
**4.26×**; the quiet-stage ratio is ~2.5× (293 / 117). `taskpolicy` is a QoS
pin, not a cgroup-isolated bench, so the absolute wall is **not yet
claim-grade**. A quiet-host or Linux-isolated replay is the next gate.

Config sweep (same host, seed 20261123): 24×64 (25 unknowns, 21,504 trials),
32×48 (33 unknowns, 73,728 trials), 48×32 (49 unknowns, 72,704 trials) and
64×24 (65 unknowns, 139,264 trials) all reach full compressed rank and
1024/1024 verification; 48×32 is the best balance of relation count and
descent coverage.

## Against the gate

- Charged total **111.191 ms < 170.113 ms** (0.6536×).
- 1,024/1,024 targets verify; rho mismatch 0; sign mismatch 0.
- Compressed system rank **49/49**; 48/48 anchor logs; **1,536/1,536**
  expanded base logs (a full check, stronger than the incumbent's 64/64).
- The ledger's `rank 1537/1537` row is the old 1,537-unknown representation.
  Here the compressed system has full rank 49/49 and the expansion is verified
  for every base point. A ledger entry should record both rows explicitly.
- The stage accounting matches the incumbent runner: factor base + pair graph
  + relations + LA + 1,024-target descent; target generation and the
  post-run correctness check are outside the charged total.

## Descent block sweep (negative)

The 1,024-lane descent was re-run in chunks to test whether cache pressure was
the 71 ns/trial cost. Under the same QoS, 48×32, seed 20261123:

| block | descent ms (2 reps) |
|--:|:--|
| 32 | 277.8, 238.8 |
| 64 | 258.9, 234.1 |
| 128 | 189.9, 201.8 |
| 256 | 179.9, 182.9 |
| 512 | 156.1, 127.1 |
| **1024** | **71.5, 84.8** |

Sub-blocking is strictly worse: the batched-inversion amortization dominates
any cache benefit. The 1,024-lane descent is already at its best block size;
do not sub-block it. The remaining descent lever is loop compaction (skip
completed lanes), not smaller batches.

## What this changes

- The 170.113 ms gate is now crossed by a **constant-factor IC construction**,
  not by shaving ns off the 1,537-unknown pipeline.
- The remaining bottlenecks are the pair-graph build (~41–46 ms) and the
  1,024-target descent (~67–69 ms), not relation collection (3 ms).
- The exponent is unchanged: table/descent are rho-class (~1/2). No
  subexponential claim is made or implied.

## Claim boundary

Public synthetic known-answer fixtures only; no key recovery. Constant-factor
only; no asymptotic sub-rho claim. The 111 ms is a QoS-pinned measurement on a
loaded shared host, not an independently replayed isolated-host ledger row. All
1,536 expanded base logs, all 48 anchor logs, and all 1,024 targets verify; the
rho arm agrees on all targets.

## Reproduce

```sh
cd research/anchor64_20261201
python3 make_anchor64.py
~/.cargo/bin/rustc --edition 2021 -O anchor64.rs -o anchor64
taskpolicy -t 0 ./anchor64 --p 2147483647 --anchors 48 --strides 32 \
    --targets 1024 --seed 20261123
```

Raw receipts are in `runs/`; the generator and source are in this directory.
