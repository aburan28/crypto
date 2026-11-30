# Split (auxiliary-variable) vs full Semaev systems over F_p: measured with the in-house Rust F4

**Date:** 2026-11-29/30. **Status:** development measurement on the shared 4-vCPU container, single
thread, `[pcc:unverified]`. This is not a benchmark, not a speed claim against rho, and not a
leaderboard row. Protocol (frozen before data, four amendments): [`PROTOCOL.md`](PROTOCOL.md).
Parent note: [`../README.md`](../README.md) §3.1.

## Question

The splitting of Amadori–Pintore–Sala 2018 §3.3 (following Faugère et al. and Petit et al.)
replaces one summation polynomial `S_{m+1}(X_1..X_m, x_R)` by small `S_3` equations linked by
auxiliary partial-sum abscissae `Y_j`. One decomposition attempt was solved on identical seeded
instances in each of three forms:

- **FULL**: `S_{m+1}(X, x_R) = 0` plus `X_i^k = 1`.
- **CHAIN**: `S_3(X_1,X_2,Y_1), S_3(Y_1,X_3,Y_2), …, S_3(Y_{m−2},X_m,x_R)`.
- **TREE** (m = 4 only): `S_3(X_1,X_2,Y_1), S_3(X_3,X_4,Y_2), S_3(Y_1,Y_2,x_R)`.

The factor base is `μ_k` (roots of `x^k − 1`), with `k ≈ p^{1/m}` on the ladder.

## Method

- **Solver.** Every arm uses `crypto_lib::cryptanalysis::f4_fp::solve` (degree-bounded F4 over `F_p`
  plus substitution; grevlex; `D = 2k + 16`; 180 s deadline; `RAYON_NUM_THREADS=1`). The driver is
  [`examples/split_semaev_f4.rs`](../../../examples/split_semaev_f4.rs) via
  [`split_ab_f4.py`](split_ab_f4.py). The timed span is the in-process wall time around `solve`.
- **Building FULL.** `S_{m+1}` comes from Singular resultants mod `p`. Building it is untimed,
  curve-level precomputation.
- **Seeds.** `sha256("split-ab/v1|b|m|i")`; policy `isogeny-labs/experiment-seeds/v1`.
- **Run order.** Arm order alternates per instance, and the first arm is re-run at the end (A/A).
- **Correctness gate.** The arms' F_p X-projections must be equal, and equal to
  `{X ∈ proj(FULL) : the chain has an F_p partial-sum witness}` computed independently in Python.
  Where FULL did not finish, TREE is checked against a brute force over `μ_k^4`
  ([`tree_check.py`](tree_check.py)). A planted positive control ([`tree_planted.py`](tree_planted.py),
  [`planted_ab.py`](planted_ab.py)) sets `x_R = x(P_1+…+P_4)` so that decompositions must exist.
- **Gate outcome.** Every instance on which at least two arms finished passed. No gate failed.

## Results

Ladder, median over 4 instances, ratio = arm / FULL on the same instance
([`results_f4.md`](results_f4.md) has every row):

| m | bits | k | FULL s | CHAIN s (ratio, faster on) | TREE s (ratio, faster on) | A/A spread |
|--:|--:|--:|--:|--:|--:|--:|
| 3 | 11 | 13 | 0.144 | 0.334 (2.32, 0/4) | — | 0.24 |
| 3 | 13 | 20 | 1.51 | 4.11 (2.72, 0/4) | — | 0.05 |
| 3 | 15 | 32 | 18.9 | 52.0 (2.75, 0/4) | — | 0.02 |
| 3 | 16 | 40 | 46.0 | 70.1 (2.04, 1/4) | — | 0.06 |
| 3 | 17 | 51 | 71.5 | unfinished 4/4 | — | 0.05 |
| 4 | 12 | 8 | 6.90 | 1.49 (0.21, 4/4) | **0.444 (0.06, 4/4)** | 0.11 |
| 4 | 14 | 11 | 27.7 | 17.4 (0.62, 4/4) | **2.35 (0.08, 4/4)** | 0.03 |
| 4 | 16 | 16 | unfinished 4/4 | unfinished 4/4 | **30.3 (finished 4/4)** | 0.03 |

All arms were unfinished at m = 3, b = 18 and at m = 4, b = 18; those ladders were stopped there
(Amendments 3 and 4).

**Planted instances** (decompositions exist; 6–12 F_p X-tuples each; all gates pass): at m = 4,
b = 12, TREE is 3.7–14× faster than FULL and CHAIN 2.2–4.3×. At b = 14, TREE is 3.3–11× faster and
CHAIN 1.1–1.6× ([`planted_ab_out.json`](planted_ab_out.json)). The split's edge is smaller when
substitution has roots to follow. The four tree-only b = 16 rows and four planted b = 14/16 TREE
runs match brute force exactly, and every planted tuple was found.

**Mechanism k-sweep** (Amendment 1, b = 16, median ratio over 4 instances):

| k | 3 | 4 | 6 | 8 | 12 |
|:--|--:|--:|--:|--:|--:|
| m = 3, CHAIN/FULL | 1.30 | 1.23 | 1.32 | 1.55 | 1.75 |
| m = 4, CHAIN/FULL | 0.12 | 0.15 | 0.16 | 0.22 | — |
| m = 4, TREE/FULL | 0.05 | 0.06 | 0.08 | 0.07 | — |

Caveat: at m = 4 and k ≤ 6, FULL's top-level F4 does nothing, because the input already contains the
univariate `X_i^k − 1`. Its time is then mostly substituting into the dense 6561-term `S_5` (F4 is
2–7 % of wall time). From k = 8 up FULL runs real F4 (solving degree 2, 2691 × 6561 matrices). At
m = 3 and k ≤ 4, everything takes milliseconds and the A/A spread is 0.76–0.99, so those ratios are
noise-dominated.

![split vs full](split_ab_f4.svg)

## What it shows

1. **Preregistered decision rule** (split faster or slower on ≥ 3/4 instances on each of the top
   three compared rungs, beyond the A/A spread):
   - **m = 3: CHAIN is slower.** This is met on rungs 14, 15 and 16.
   - **m = 4, first ladder: formally undecided.** Only two rungs (12, 14) had both arms finished,
     and the rule needs three. That was settled by Amendment 5; see the next section.
2. **The hypothesis H1 of Amendment 1 is only partly right.** It said splitting helps once
   `k ≤ 2^{m−1}`.
   - At m = 4 the split wins at every k tested (3–16), and its edge shrinks as k grows: CHAIN goes
     from 0.12 to 0.62 between k = 3 and k = 11. This matches H1.
   - At m = 3, the predicted crossover for k ≤ 4 does not happen. CHAIN stays 1.2–1.8× slower at
     every k.
   - The observed rule is closer to this: split when the summation polynomial is the dominant
     object (`S_5` is dense, with 9^4 = 6561 terms). At m = 3, `S_4` (125 terms) is already cheap,
     and splitting only adds variables.
   - TREE beats CHAIN throughout (balanced partial sums: three equations of the same shape and
     smaller matrices).
3. **Bearing on the parent audit.** Splitting cuts the per-attempt solve cost by a constant factor
   (about 4–15× here, at m = 4). It does not change which targets decompose, the decomposition
   density, or the lack of a provable solving-degree bound (obstacles O1 and O2 in `../README.md`).
   The FULL arm's growth with k (`X_i^k = 1` of degree `p^{1/m}`) is the cost those obstacles
   describe, and it shows on every arm.

## Amendment 5: the third m = 4 rung (2026-11-30)

Frozen before data. Clean re-run with nothing else on the CPU: b = 12, 13, 14, 15 at 180 s
(`a5_rungs_final_out.json`), then b = 16 at 900 s with a 12 GiB per-process memory cap
(`a5_long16_final_out.json`). Same seeds, solver source unchanged; binary hash in `FROZEN_A5.sha256`.
All numbers are `[pcc:unverified]`.

| m = 4 | k | FULL | CHAIN / FULL | TREE / FULL | A/A spread |
|--:|--:|--:|--:|--:|--:|
| b = 12 | 8 | 7.01 s | 0.22 (quicker 4/4) | 0.07 (quicker 4/4) | 0.13 |
| b = 13 | 10 | 10.7 s | 0.91 (quicker 4/4) | **0.12 (quicker 4/4)** | 0.06 |
| b = 14 | 11 | 27.9 s | 0.62 (quicker 4/4) | **0.08 (quicker 4/4)** | 0.08 |
| b = 15 | 13 | 119 s | 0.98 (quicker 3/4) | **0.05 (quicker 4/4)** | 0.03 |
| b = 16 | 16 | memory cap 4/4 (12 GiB, after 460–480 s) | timed out 4/4 (900 s) | **28–31 s, finished 4/4** | — |

- **Decision rule, m = 4, TREE: "split faster" is met.** On each of the top three compared rungs
  (13, 14, 15) TREE was quicker on 4/4, with median ratio beyond the A/A spread.
- **Decision rule, m = 4, CHAIN: neither "faster" nor "slower".** At b = 15, the ratio 0.98 is within
  the spread, on 3/4 instances.
- **b = 16.** FULL cannot finish in this container's memory, so b = 16 gives no paired ratio. TREE
  solves every instance in about 30 s, and each matches the brute-force set over μ_k⁴ (`tree_check.py`).
  The planted b = 16 controls in `tree_planted_out.json` cover the case with solutions.
- **Replay.** b = 12 and 14 rerun the original instances. 7 of 8 replay within the preregistered
  tolerance. The exception is TREE at (12, 2): 0.39 s → 0.57 s, a sub-second run.
- **Execution notes.** Two attempts were excluded and kept: a first A5a that overlapped a library
  build, and a first A5b where the kernel OOM-killed FULL at 13.9 GB and the driver crashed on the
  empty report. The driver now records such runs as unfinished. See `PROTOCOL.md`.

So at m = 4 the balanced S_3 tree is the right form throughout the measured range. Its advantage
over the full S_5 grows with size: 8× at b = 13, 12× at b = 14, 18× at b = 15. Beyond that, the full
system no longer fits in 16 GB. This remains a constant-factor gain per decomposition attempt, and
the parent audit's obstacles O1 and O2 are unchanged.

## Errors and corrections along the way

- **msolve misparses nested parentheses.** A parenthesised `S_3` chain returned `[-1]` where Singular
  and brute force give 6 solutions. The first msolve ladder (superseded by Amendment 2, kept in
  `ladder_out.json`/`ladder.log`) expanded every polynomial and passed its own count gate. Its m = 3
  direction matches the Rust-F4 result: CHAIN about 2–3× slower.
- **Solver change.** On the owner's instruction, every Rust-F4 number here replaces msolve. The note
  that `f4_fp` was "about 3.5× slower" compared different work. Like for like, the gap is 1.8–2.9×,
  with the same F4 trace and about the same instruction count but 3× the L1 data misses
  ([`../f4_vs_msolve/README.md`](../f4_vs_msolve/README.md)). This does not affect the paired
  comparison, which uses one solver for every arm.
- **Sympy bottleneck.** Parsing the 140 kB `S_5` with sympy took minutes, so a direct parser for
  Singular's output replaced it. It is checked equal to sympy term for term.

## Reproduce

```
cargo build --release --example split_semaev_f4
cd research/unconditional_ic_fp_20261129/split
python3 split_ab_f4.py ladder_f4.json ladder_f4_m3_out.json      # stop after m=3, b=18 (Amendment 3)
python3 split_ab_f4.py ladder_f4_m4.json ladder_f4_m4_final_out.json   # stop at m=4, b=18 (Amendment 4)
python3 split_ab_f4.py mechanism_f4.json mechanism_f4_out.json
python3 tree_check.py ladder_f4_m4_final_out.json; python3 tree_planted.py; python3 planted_ab.py
python3 analyze_f4.py
```

Tools: Singular 4.x, msolve (superseded arm only), Rust `f4_fp` at this commit, Python 3.13 with
sympy and matplotlib.
