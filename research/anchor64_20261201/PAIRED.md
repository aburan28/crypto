# Paired replay — anchor48x32 vs incumbent, 2026-12-02

Receipt: `runs/paired-20261203T044925Z.json`
Harness: `paired_replay.py` (alternating A/B order, same window, load recorded per pair)

| | charged ms | setup ms | descent ms |
|:--|--:|--:|--:|
| incumbent (`corpus`, 1537 unknowns) | 347.950 | 296.758 | 63.703 |
| anchor48x32 (49 unknowns) | **96.262** | 36.304 | 60.160 |
| ratio | **0.2676** (95 % CI 0.2660–0.2718) | 0.122 | 0.944 |

Anchor median is **0.566 × the 170.113 ms gate**. 11 pairs, all runs verified
1024/1024 targets, rank 49/49 and 1537/1537 respectively.

Binaries: `corpus` sha256 `d0ec6956…`, `anchor64` sha256 `dcb118fa…`.

## Why this is stronger than the 2026-12-01 receipt

The Dec 1 number (111.191 ms, ratio 0.6536) was best-of-12 on a host at load
78–139 with a 24 % spread, compared against a gate rather than against a
same-window incumbent. This is paired: both arms run alternately in the same
window, so host speed cancels. The ratio spread across pairs is **±1 %**, and
the effect (3.7×) is an order of magnitude larger than the noise. Load during
the run was 13.3, i.e. no quiet-host trick was needed.

## Caveats

- Same physical host, not an isolated/cgroup bench. The paired ratio is robust
  to host speed; the absolute 96.262 ms is still host-dependent.
- 11 pairs is enough for the ratio CI but not for a distributional claim.
- The `corpus` binary is the research baseline (mode `corpus`), not the shipped
  `prime_graph_ic_ladder`; both are 1537-unknown incumbents but the numbers are
  not interchangeable with the ladder receipts.

## What the stage split says

Descent is now **62 % of the anchor total** (60.2 of 96.3 ms) and is unchanged
by the anchor compression (0.944 ratio — same table, same 1024 targets). Setup
is down to 36.3 ms (3.0 relations + 32.6 pair graph + 0.5 factor base + LA).

So the next constant-factor work is entirely in the descent (prefetch / tile
A/B, P1 in `TRIAGE-20261202.md`) and in the pair-graph build (P2). Relation
sampling is no longer the lever.

---

## 2026-12-03 — descent win: interleaved batch inversion, L = 32

The goal loop attacked the descent and found a real win: **interleaved batch
inversion over 32 lanes**, replacing the per-target inversion.

| | descent ratio | implied descent @ ref | charged ratio |
|:--|--:|--:|--:|
| baseline (this file) | 0.944 | 60.2 ms | 0.2676 |
| r83 L = 8 | 0.804 | 51.2 ms | — |
| r84 L = 16 | 0.716 | 45.6 ms | 0.2150 |
| **r85 L = 32** | **0.7093** | **45.2 ms** | **0.1999** |
| r86 L = 64 | 0.736 | 46.9 ms | 0.2063 |

L = 32 is the pass: the descent ratio is at the 0.71 target (−25 % vs the
0.944 baseline), and the charged ratio is 0.1999 — **~72 ms charged at
reference host speed, ~0.42× the 170.113 ms gate**.

Best source snapshot: `~/.ecdlp-pursuit/delphi/bench/anchor64.best.rs`
(the `const L: usize = 32;` variant). Receipt: `bench/last_paired.json` at
round 85; binary sha recorded in `bench/best_paired.json`.

Caveat: the charged-ratio CI in that window was wide (0.1983–0.2690) because
one pair was a load outlier; the descent ratio is the graded metric and its
MAD stayed under the stability gate.

