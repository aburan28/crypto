# qsplit: subalgebra powering in the quartic split, and skipping impossible line searches (frozen protocol)

Lane `qsplit`, round 10, 2026-12-03. The commit that first adds `SOURCES.sha256`
at this path freezes this protocol, before any measured data. Every result
will be [pcc:unverified].

## 1. Lead and evidence before the freeze

A development profile of run-1 t0000 in the fqkara configuration (an
instrumented copy, discarded) gave relations 1019.7e9 bitops
[pcc:unverified]:

| Stage | Bitops |
|---|---:|
| line sieve | 307.5e9 |
| line enumeration | 288.8e9 |
| quartic split | 136.5e9 |
| `check_equation` | 136.4e9 |
| candidate root loop | 65.3e9 |

The quartic split was untouched by rounds 1–9.

Line enumeration's Frobenius was split further on the quadtab configuration
(same t0000, 1040.7e9 relations):
- x^p mod z: 74.9e9;
- the Frobenius columns: 59.6e9;
- the matrix steps: 14.9e9.

**Change 1 (`QSPLIT=1`), the quartic split.** Each split attempt computes
t = r^(p+1) mod Q, where Q = q1·q2 is a product of two distinct irreducible
quadratics. It then computes t^((p−1)/2) mod Q by square and multiply on
cubic polynomials.
- Modulo each q_i, t is the F_p constant N_i = N(r mod q_i).
- So (t − N1)(t − N2) ≡ 0 mod Q, that is, t² = s·t − n with s, n in F_p.
- The patch reads s and n from t² mod Q and checks the relation exactly.
- It then powers in F_p[T]/(T² − sT + n), about four F_p products per step
  instead of a cubic product and reduction.
- It returns A·t + B, the same polynomial as before.
- If t is constant or the check fails, the original powering runs.

**Change 2 (`DEGSKIP=1`), line enumeration.** After the known roots (a of
them) and irreducible quadratics (b) are divided out of G, every factor of the
rest z (degree n ≥ 6) has degree ≥ 3. So a divisor of z has degree 0, n, or
in 3..n−3.
- If no target degree k equals a' + 2b' + t with a' ≤ a, b' ≤ b and t of that
  form, G has no divisor of a target degree.
- In that case the original code produces no line and never sets `need`, so
  it makes no random draw.
- The patch then returns the coarse factors without the Frobenius and
  distinct-degree search on z.
- The integer test is charged one word per (target, a', b') triple.

**Development A/B** [pcc:unverified, discarded]. The dev build had both
changes applied to an instrumented copy.
- Every output, the summary outside costs, and the rank checks were identical
  with both flags on and with each alone. Targets: run-1 t0000, and ladder
  t0001 and t0002 at p = 383, 661, 1009 and 1511.
- Relations ratio:
  - QSPLIT alone: 0.9565 on t0000 (quartic split 136.5e9 → 92.1e9);
  - DEGSKIP alone: 0.966 / 0.976 / 0.986 at p383 / 661 / 1009 (on quadtab);
  - both: 0.940 on t0000, 0.939 at p383, 0.931 at p1511.

The research-kb tool was not reachable from this container (no binary). No
knowledge-base receipt is recorded, and no novelty claim is made. Powering in
a known subalgebra and degree-feasibility pruning are standard techniques.

## 2. The change (`build/patch_qsplit.py`)

The patch applies to `jv_sieve.rs` only. Both changes are active only under
their own flags. Without them the patched binary runs the fqkara code
exactly.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`.
  t0000 was a development target.
- **Arm A:** the fqkara run's `fqkara_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1`.
  Its hash is checked against `../fqkara/runs/build.out`.
- **Arm B:** `qsplit_prepare` with the same flags plus `QSPLIT=1 DEGSKIP=1`.
  `build/build.sh` builds it: the fqkara build plus `patch_qsplit.py`.
- **Order:** A then B at even positions, B then A at odd positions. One
  process at a time.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY:** on every target, every output file of B except
  `pipeline.summary.json` is byte-identical to A's. B's summary equals A's
  once `phases`, `rank_checks` and the wall field are removed.
- **RANK:** B's `rank_checks` equal A's in full once every key ending in
  `wall_ns` is removed.
- **PC1:** A's summary equals run 1's summary (costs and timings removed).
  A's relations, front and descent equal the fqkara run's committed arm B
  values.
- **PC0:** on the first 2 targets, the patched binary without `QSPLIT` and
  `DEGSKIP` gives outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums, with a paired cluster bootstrap 95% interval
(20,000 resamples, seed 20261211).

- **Primary: `R_relations`.** MATERIAL-REDUCTION if U < 0.8; else REDUCES if
  U < 1.0; else INCREASES if L > 1.0; else INCONCLUSIVE.
- **Secondary:**
  - `R_front`, `R_descent_prepare`, `R_prepare_total`;
  - `R_linear_algebra` (expected exactly 1);
  - `E2E_with_l1c1_descent`, using run 1's counted `C_l1c1` for both arms;
  - `R_relations_vs_frozen_pipeline`, `E2E_vs_original_baseline`;
  - `CPU_prepare_indicative`.
- **Prediction made before the data:** `R_relations` about 0.940 (t0000 dev).
  `R_front` about 0.945. `R_descent_prepare` about 1.000, since the descent
  does not use either changed path. The verdict comes from the rule, not from
  this prediction.

## 6. Pre-freeze checks

- The dev A/B above.
- `patch_qsplit.py` applied cleanly to the fqkara run's build tree.
- The runner is fqkara's runner with the binaries, flags and the PC1
  reference changed.
- **Smoke test.** The runner ran from a scratch copy with the SOURCES check
  off and one target (t0000). IDENTITY, RANK, PC1 and PC0 passed, and it
  stopped at its 128-target count check, as expected. Relations went from
  1019.7e9 to 958.3e9 [pcc:unverified, discarded]. t0000 is remeasured in the
  frozen run.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SF=<fqkara run scratch> S=<empty dir> bash run.sh
```

Local only, build at `-j 1`, no paid compute and no network use.
