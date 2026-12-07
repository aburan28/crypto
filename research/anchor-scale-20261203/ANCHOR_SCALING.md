# anchor64 fixed-base scaling study — 2026-12-03

**Question:** how does the anchor-compressed index-calculus harness scale in `p`
when the factor base is held fixed (`--anchors 48 --strides 32`, B = 1536,
1,024 targets, seed 20261123)? In particular, is the online/descent exponent
near 1/3 (the `Engine 1A` claim in
`/Volumes/SSD990-2/prime-ecdlp-cuberoot-ic-20261202/REPORT.md` §2.1), near 1/2,
or something else?

**Short answer:** with a fixed 1,536-point base the online work is **Θ(n)**, not
n^{1/3}. The measured operation-count exponent is **1.005 ± 0.01 (R² = 0.9999)**.
The n^{1/3} figure belongs to a different table policy (offline table grown as
n^{2/3}), not to this harness as configured.

---

## 1. What was run

Binary (unmodified): `/Users/adamburan/ic-work/crypto/research/anchor64_20261201/anchor64`
(571,528 bytes). The harness source and binary in that directory are owned by a
concurrent goal loop and were rebuilt at 17:10, **after** the 27 primary runs
finished (~17:09:35). The rebuild is algorithmically identical on the
deterministic path: re-running the current binary reproduces
`trials=72704, hits=85, descent_trials=935161` at 2^31 and
`trials=2123776, hits=83, descent_trials=29300825` at 2^36 exactly
(`runs/verify_p*.json`). Only wall-clock constants move. Nothing in
`research/anchor64_20261201/` or `~/.ecdlp-pursuit/` was edited.

Exact primary command (one per p, three reps):

```
./anchor64 --p <P> --seed 20261123 --targets 1024 --anchors 48 --strides 32
```

`<P>` is the largest prime below 2^k (the field is single-limb Montgomery,
`p < 2^63`, so all of these are legal):

| 2^k | p | offset |
|--:|--:|--:|
| 2^31 | 2147483647 | −1 |
| 2^32 | 4294967291 | −5 |
| 2^33 | 8589934583 | −9 |
| 2^34 | 17179869143 | −41 |
| 2^35 | 34359738337 | −31 |
| 2^36 | 68719476731 | −5 |
| 2^37 | 137438953447 | −25 |
| 2^38 | 274877906899 | −45 |
| 2^39 | 549755813881 | −7 |
| 2^40 | 1099511627689 | −87 |
| 2^41 | 2199023255531 | −21 |
| 2^42 | 4398046511093 | −11 |

Load policy: `sysctl -n vm.loadavg` before and after every run; a point is
discarded if either load1 > 25, and the sweep aborts above 40. The host ran at
load1 37–55 at the start; points were taken in a window at load1 **16.6–23.9**
(primary) and **11.3–14.7** (extension). **No point was discarded** and no run
was abandoned for load. Per-run load1 is in every `runs/*.json`.

## 2. Results (median of 3 reps; extension rows are single runs)

| log2 p | p | setup ms | fb ms | pair-graph ms | relations ms | LA ms | descent ms | charged ms | trials/target | rank | all ok |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| 31 | 2147483647 | 35.37 | 0.50 | 32.35 | 2.44 | 0.002 | 49.75 | 84.34 | 913 | 49/49 | yes |
| 32 | 4294967291 | 38.54 | 0.53 | 30.02 | 7.98 | 0.002 | 79.24 | 117.25 | 1,822 | 49/49 | yes |
| 33 | 8589934583 | 46.61 | 0.54 | 32.34 | 13.35 | 0.002 | 166.56 | 216.63 | 3,782 | 49/49 | yes |
| 34 | 17179869143 | 51.45 | 0.57 | 29.54 | 21.87 | 0.003 | 254.37 | 307.21 | 7,160 | 49/49 | yes |
| 35 | 34359738337 | 91.08 | 0.60 | 33.11 | 56.39 | 0.003 | 576.71 | 669.22 | 14,872 | 49/49 | yes |
| 36 | 68719476731 | 109.50 | 0.63 | 33.21 | 74.89 | 0.003 | 992.89 | 1,101.62 | 28,614 | 49/49 | yes |
| 37 | 137438953447 | 244.55 | 0.67 | 34.41 | 209.47 | 0.003 | 2,143.33 | 2,419.81 | 59,580 | 49/49 | yes |
| 38 | 274877906899 | 468.15 | 0.68 | 34.39 | 424.78 | 0.004 | 4,532.46 | 4,989.10 | 121,187 | 49/49 | yes |
| 39 | 549755813881 | 598.93 | 0.70 | 35.32 | 559.47 | 0.003 | 9,896.56 | 10,495.50 | 234,813 | 49/49 | yes |
| 40 † | 1099511627689 | 1,946.65 | 0.74 | 30.81 | 1,915.09 | 0.002 | 15,343.74 | 17,290.39 | 511,374 | 49/49 | yes |
| 41 † | 2199023255531 | 4,019.91 | 0.76 | 29.56 | 3,989.58 | 0.002 | 28,796.49 | 32,816.39 | 976,490 | 49/49 | yes |
| 42 † | 4398046511093 | 5,930.74 | 0.80 | 30.72 | 5,899.22 | 0.002 | 57,656.39 | 63,587.13 | 1,866,900 | 49/49 | yes |

† Not reachable with the stock 50 M relation-sampling cap — see §4. These rows
come from `anchor64_probe`, a **copy** of `anchor64.rs` with exactly two changes:
`max_trials` 50,000,000 → 500,000,000 and an `eprintln!` of the collector stats
on failure. `anchor64_probe.rs` is in this directory; the original binary was
not touched. The *counts* (trials, hits, trials/target) are determined by the
algorithm and are directly comparable; the probe's ms values are indicative
only, because it was compiled from the source revision the goal loop wrote at
17:10.

Full JSON lines: `runs/e<exp>_p<p>_r<rep>.json` (primary),
`runs/probe_e<exp>.json` (extension), and
`runs/e1[012]_p*_r*.json` with `status=exit_nonzero` for the stock-binary
failures at 2^40 … 2^42.

## 3. Fits

OLS of `ln(ms)` on `ln(p)`. `analyze.py` regenerates all of this.

### Primary range, stock binary (p = 2^31 … 2^39, 9 points)

| metric | exponent α | R² |
|:--|--:|--:|
| setup_ms | +0.550 | 0.934 |
| pair_graph_ms | +0.024 | 0.568 |
| relations_ms | +0.972 | 0.988 |
| descent_total_ms | +0.957 | 0.996 |
| charged_total_ms | +0.881 | 0.989 |
| **descent_trials_per_target** | **+1.002** | **0.9999** |
| relations trials | +0.955 | 0.987 |

### Primary + probe extension (p = 2^31 … 2^42, 12 points)

| metric | exponent α | R² |
|:--|--:|--:|
| setup_ms | +0.718 | 0.946 |
| pair_graph_ms | −0.000 | 0.000 |
| relations_ms | +1.007 | 0.994 |
| descent_total_ms | +0.946 | 0.998 |
| charged_total_ms | +0.902 | 0.995 |
| **descent_trials_per_target** | **+1.005** | **0.9999** |
| relations trials | +0.999 | 0.993 |

The time exponents sit slightly below 1 because the per-trial cost *falls* as
walks get longer and the 32-lane batch inversion amortises better:
53 ns/trial at 2^31 → 30 ns/trial at 2^42. That is a constant-factor
improvement, not a change of exponent. **The load-independent number — descent
trials per target — is α = 1.005 with R² = 0.9999, i.e. exactly linear in p.**

Why `setup_ms` fits at 0.55–0.72: setup is a mixture of one Θ(1) term and one
Θ(p) term. The pair graph is constant (1,180,416 entries, 30–35 ms,
α ≈ 0.00); relation sampling is linear (α ≈ 1.0) but only overtakes the graph
around p ≈ 2^35. A single power law through a knee therefore reports an
intermediate exponent. The asymptotic setup exponent is 1, driven by relation
sampling; the only genuinely sublinear component is the pair table.

Local octave slopes (all p ratios are 2.00) confirm the same thing: charged
slope runs 0.48 → 0.89 → 0.50 → 1.12 → 0.72 → 1.14 → 1.04 → 1.07 → 0.72 →
0.92 → 0.95, i.e. it converges to ≈ 1 as descent dominates.

## 4. Valid parameter range and failures

* **2^31 … 2^39, stock binary:** all pass, `all_targets_ok=true`, 1024/1024
  targets, rank 49/49.
* **2^40, 2^41, 2^42, stock binary:** **fail** in 1.7 s with
  `{"failed":"no full rank","anchors":48,"strides":32,"unknowns":49,"trials":0,"hits":0}`
  (exit 1). This is *not* a rank or anchor-structure failure: the hardcoded
  relation-sampling budget in `main` is `50_000_000` trials
  (`collect_relations(..., 50_000_000, ...)`). Instrumenting a copy shows the
  collector actually needs **54,427,648 / 111,230,976 / 169,618,432 trials**
  (107 / 112 / 100 hits) to reach rank 49 at 2^40 / 2^41 / 2^42. With the cap
  raised to 5×10^8, all three reach rank 49/49 and 1024/1024 targets.
* **Hard ceiling:** `Fp::new` asserts `p < 2^63` (single-limb Montgomery), so
  that is the algorithmic field limit. The practical limit under the
  "~2 minutes per run" budget is p ≈ 2^42 (64 s charged); 2^43 would be
  ≈ 128 s by the measured doubling-per-bit and was not attempted.

So the harness is valid for the whole requested range 2^31 … 2^39, and up to at
least 2^42 once the sampling budget is raised. The failure mode at 2^40+ is a
constant in the harness, not a property of the anchor construction.

## 5. Internal consistency

* **Table size is constant:** 1,180,416 entries at every p (⌊B(B+1)/2⌋ with
  B=1536), 22.3–22.9k x-collisions ("collapsed"). Correct — a fixed base builds
  a fixed table.
* **Descent trials/target is exactly the predicted n/(2M):** the table stores
  canonical x only, and each x has two y-signs, so P(hit) ≈ 2M/p and
  E[trials/target] = p/(2M). Measured/predicted = 1.004, 1.002, 1.039, 0.984,
  1.022, 0.983, 1.023, 1.041, 1.008, 1.098, 1.048, 1.002 across 2^31 … 2^42 —
  within seed noise everywhere, and the ratio itself is flat in p. Doubling p
  doubles the walk length, as it must with a fixed table.
* **Relation sampling scales the same way:** collector hits stay at 78–128
  (it stops as soon as rank 49 is reached) while collector trials grow
  ×2 per octave (72,704 → 15,135,744 → 169,618,432), so relations_ms is Θ(p).
* **Restarts grow as expected:** `restart_after = 8192`, so at 2^39 with
  ≈ 235k trials/target there are ≈ 29 restarts/target (observed 28,844 for
  1,024 targets), and 232,849 at 2^42. No pathology.
* **No rank failures anywhere:** rank 49/49, `anchor_logs 48/48`,
  `base_logs 1536/1536`, `sign_mismatch 0`, `setup_target_ok true`,
  `all_targets_ok true` at every successful p. **There is no evidence the
  48-anchor base is too small**; the 2^40+ failures are sampling budget, and the
  same base reaches full rank there when allowed to sample long enough.
* Per-trial descent cost: 53.2 ns (2^31), 42.5, 43.0, 34.7, 37.9, 33.9, 35.1,
  36.5, 41.2, 29.3, 28.8, 30.2 (2^42).

## 6. Verdict

**No: at its configured base size the anchor engine's online cost does not scale
like n^{1/3} — it scales like n^1.** Across 2^31 … 2^42 (a 2,048× increase in p)
the descent's operation count per target rises from 913 to 1,866,900, a fitted
exponent of **1.005 (R² = 0.9999)**, and descent wall time rises 49.8 ms →
57.7 s, α = 0.946 with R² = 0.998 (slightly sublinear only because per-trial
cost drops 53 → 30 ns as batch inversion amortises). The charged total goes
84 ms → 63.6 s, α = 0.902 over the full range, again trending to 1 as descent
dominates; setup is Θ(1) below ~2^35 (the pair graph is a flat 30–35 ms) and Θ(p)
above it, which is why a single power law reports a misleading 0.55–0.72. This is
not a contradiction of the cube-root report, it is the same n/M law with a
different table policy: the harness builds 1,180,416 pairs once and holds them,
so walk length is p/(2M); `Engine 1A` instead grows its offline pair table to
n^{2/3} (≈ 3.3×10^8 entries at 42 bits), which is ≈ 278× larger and yields
n/(2·3.3×10^8) ≈ 6,700 online adds — almost exactly the 6,725 it reports. The
anchor compression is a real constant-factor win at 2^31 — today's point is
84 ms at load1 24, against the paired receipt's 96.262 ms vs a 347.950 ms
incumbent (`PAIRED.md`), at the same 1,024/1,024 verification — but it does not
change the exponent; with a fixed base the online exponent is 1, and the only
sublinear component is the offline pair-graph build (α ≈ 0.00, constant).
