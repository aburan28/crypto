# Historical wave-3 ECDLP representation study

**Status:** historical source/evidence migration, not a new experiment or native implementation. All measurements and producer checks below are `[pcc:unverified]`. No PCC claim, leaderboard row, benchmark row, or cryptographic-scale result is introduced.

[Visual](representation.svg) · [PDF report](REPORT.pdf) · [evidence manifest](EVIDENCE.md) · [frozen source notes](sources/README.md) · native follow-up lane: [cryptanalysis#2593](https://github.com/isogeny-labs/cryptanalysis/pull/2593).

## Question and scope

Can a P-256-compatible curve representation make ECDLP relations smaller or easier for SAT/SMT encodings? The historical workspace compared three routes on public toy instances:

- **B11:** Renes–Costello–Batina (RCB) complete strongly-unified standard-projective formulas, compatible with prime-order short-Weierstrass curves.
- **B12:** LadderPrime's additive differential-addition form on the original base field, with an x-only target and explicit sign handling.
- **B13:** a speculative Montgomery model over `F_{p^3}`, where the toy curve's 2-torsion splits.

The work used existing Python/Z3/CNF harnesses. Those sources are preserved verbatim as historical evidence, not offered as a new Python research deliverable. Any new performance comparison must first provide a matched native implementation.

## Frozen inputs and source custody

The primary clean-domain instance is `p=101`, `E: y^2 = x^3 + 94x + 68`, `P=(0,13)`, subgroup order `r=31`, public target `Q=(71,12)`, and scalar width five bits. The second word-level instance is `p=97`, `a=73`, `b=68`, `P=(4,6)`, true order 48. These are historical frozen toy fixtures, not newly selected standard-panel measurements.

The CNF work also uses the frozen D-bench manifest at `sources/bench/manifest.json`, SHA-256 `500b1c0663ba64fd45c9bef7eebd68d487a94fb9db1036cfba5d7527b524ab01`. The multi-scalar wall instances are named `ms251_wk8`, `ms509_wk10`, `ms1021_wk10`, and `ms2053_wk10` in the historical receipts.

Committed source hashes are listed in `SHA256SUMS`. The original detailed reports are preserved byte-for-byte through `historical/.artifacts.json`; the runnable-at-the-time Python snapshots are under `sources/`.

## Correctness controls

- B11 exhaustive reference censuses covered both toy curves, projective-representation invariance, exceptional-pair counts, and Python/Z3 builder parity. A doubling-transcription `fsub`/`fadd` error was caught before the recorded receipt.
- B12 checked every scalar in `[0,r]` on both toys, including neutral points. The additive form had zero mismatches. The multiplicative form failed on the `x=0` base at p=101, as its theorem's domain predicts.
- B13 checked the Montgomery model equation and all 32 scalars. Bring-up found and fixed two errors: initializing with raw `x(P)` instead of `(x(P)-r)/s`, and using only `A[0]` rather than the full extension-field coefficient `A`. Final census and builder-parity mismatches were zero.
- SAT readback recomputed `[k]P` from public coordinates only. X-only gates accept `{d,r-d}`; the full-point gate accepts only `d`. CaDiCaL runs require `--modelalllits=true`, and scalar extraction uses the corrected `abs(l)` indexing helper.

These are producer controls, not independent signed verification.

## Word-level structural results

The same p=101 public instance was used for all three rows. `F_p fmul` counts base-field modular multiplications; B13's extension multiplication expands to nine such operations. Wall times are single-run historical Python observations, not qualified performance measurements.

| encoding | DAG nodes | depth | ITE | Bool | F_p fmul | total base ops | historical solve | recovered k | producer gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| B11 RCB over F_p | 3,978 | 279 | 15 | 9 | 162 | 322 | 1.25 s | 11 | full point pass |
| B12 LadderPrime over F_p | 2,420 | 166 | 20 | 15 | 181 | 228 | 2.70 s | 20 | x-only pass; full point rejects `-Q` |
| B13 Montgomery over F_p^3 | 24,106 | 478 | 62 | 24 | 1,314 | 2,568 | 53.94 s | 20 | x-only pass; full point rejects `-Q` |

Derived structural ratios, not new measurements: B13/B12 is **9.96× DAG nodes**, **2.88× depth**, **7.26× base-field multiplications**, and **11.26× total base operations**. B13 retains B12's sign ambiguity while adding extension-field cost. The direct B13 encoding therefore does not support the hypothesis that the Montgomery equation alone simplifies the solver relation.

For the separate p=97 multi-scalar word-level comparison, RCB used 9,722 DAG nodes, depth 368, 36 ITEs, 17 Boolean nodes, and zero inversions; guarded affine used 10,928 nodes, depth 1,078, 155 ITEs, 179 Boolean nodes, and 38 inversions. Three repeated word-level runs showed overlapping wall-time spreads, so no runtime winner is asserted.

## CNF single-scalar and x-only results

CaDiCaL 3.1.0 historical runs used `--modelalllits=true` and a 300-second cap. Clause counts are the primary structural observations; times are historical and instance-sensitive.

| rung | Jacobian clauses | RCB clauses | LadderPrime clauses | historical outcome |
|---|---:|---:|---:|---|
| easy | 235,201 | 275,842 | 547,433 | 0.28 s / 0.21 s / 36.92 s sign flip |
| small | 342,405 | 406,048 | 838,411 | 0.58 s / 12.34 s / 4.93 s sign flip |
| med | 481,889 | 553,186 | 1,129,805 | 0.84 s / 22.73 s / timeout |
| hard | 837,849 | 905,392 | 1,963,341 | 23.59 s / 0.98 s / timeout |
| xhard | 856,399 | 974,084 | 2,002,777 | 16.14 s / 1.13 s / timeout |
| vhard | 1,087,779 | 1,216,402 | 2,635,889 | 27.38 s / timeout / timeout |

The x-only ladder is approximately 2.3–2.45× the Jacobian clause count. Its easy/small `r-d` branches are expected sign alternatives, not extraction bugs. Fixed-base RCB/Jacobian chains precompute doublings, whereas the ladder performs sum-plus-double per bit; this structural difference is the recorded explanation, not a proof that no better ladder encoding exists.

## CNF multi-scalar wall results

| rung | guarded clauses | RCB clauses | RCB/guarded | guarded time | RCB time |
|---|---:|---:|---:|---:|---|
| ms251_wk8 | 1,428,005 | 702,898 | 0.49× | SAT 124.38 s | SAT 0.24 s |
| ms509_wk10 | 2,303,510 | 1,101,970 | 0.48× | SAT 138.58 s | timeout |
| ms1021_wk10 | 2,787,325 | 1,311,882 | 0.47× | timeout | timeout |
| ms2053_wk10 | 3,925,357 | 1,746,068 | 0.44× | timeout | timeout |

RCB halves clauses on these multi-scalar relations, but the same-instance wall outcomes are non-monotonic. In particular, the guarded control solved `ms509_wk10` while smaller RCB CNF timed out. The supported conclusion is a clause-size result with no general solve-time headroom claim. [pcc:unverified]

## B13 CNF boundary

No B13 CNF was generated. A multiplier-only estimate using B12's 547,433-clause easy instance and the 7.26× base-fmul ratio gives roughly **4.0 million clauses**. This is explicitly an extrapolation, not a measured CNF receipt; addition/reduction logic and Tseitin sharing can change the constant.

## Decision and next discriminating work

- **B11:** retain RCB as a compact multi-scalar representation candidate. Next: matched `exclude_k` UNSAT/DRAT certificates and a controlled diagnosis of the single-scalar `vhard` timeout.
- **B12:** retain the additive ladder for small word-level or variable-base prototypes. Next: census and measure the multiplicative variant only on nonzero-x bases, keeping the additive fallback.
- **B13:** do not launch a direct CNF wall campaign from these data. A different extension-field encoding would need a new structural reason to overcome the measured base-multiplier expansion.

The native protocols for those follow-ups are in cryptanalysis#2593. They are proposals, not executed results.

## Reproduction and evidence limits

Historical commands included:

```sh
cd experiments
../.venv/bin/python exp_b11_rcb.py
../.venv/bin/python exp_b11_cnf.py --timeout 300
../.venv/bin/python exp_b11_multiscalar_cnf.py --timeout 240
../.venv/bin/python exp_b11_wall.py --timeout 300
../.venv/bin/python exp_b12_ladder.py --timeout 180
../.venv/bin/python exp_b12_cnf.py --timeout 300
../.venv/bin/python exp_b13_fp3.py --timeout 60
```

Environment in the historical receipts: CPython 3.12, Z3 5.5.0, CaDiCaL 3.1.0, and the frozen local benchmark harness. The full CNF campaigns were not rerun for this migration. Fresh packaging checks before the source snapshot compiled all seven wave-3 scripts, parsed the four JSON receipts, and reran only the B11/B12 word-level controls; B13's values come from the earlier observed stdout.

Raw logs/receipts and the explicitly post-call B13 transcription are linked from `EVIDENCE.md` and stored content-addressed in `s3://clyde-frog/store`; remote verification passed for all 15 files across the raw-evidence and historical-report manifests. `HOST.md` is a post-call host observation, not a retroactive isolation manifest. No A/A isolation, complete historical hardware manifest, independent replay, or native matched baseline/candidate timing is claimed.

## Sources checked

KB catalog `d47bbc4827ae4884b5df841f6110b2f2`, last refresh 2026-11-20, lexical only; it predates this study.

- `source:a6d2354c9c7af5dd926c26eea574a3e7`, `crypto:research/notes/index-calculus/RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY.md`: solver comparisons remain scoped to the exact encoding and instance.
- `source:93b67e67eb5aafb2a00d34744342c4d3`, `research-pdfs:SUMMARIES/RPAPER-efd-bibliography-costs.md`: RCB counts and prime-order model restrictions.
- `source:b0669336102394a07a536bfa1de74e94`, `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-003.md`: matched instances and representation-versus-instance confounding.
- Renes, Costello, Batina, *Complete Addition Formulas for Prime Order Elliptic Curves*, EUROCRYPT 2016, ePrint 2015/1060.
- Hışıl–Pala, *LadderPrime*, IJISS 15(1), March 2026, DOI 10.55859/ijiss.1867564, Theorems 1/3/4 and Algorithm 1.
- SafeCurves ladder/model restrictions and EFD `add/madd/dbl-2015-rcb` formula entries.

The local lead-atlas CLI and shared lab-contract checkout were encrypted and unreadable; this limitation is recorded rather than treating a KB miss as absence.

## Canonical graphs and result indexes

The SAT/SMT survey, EFD operation-count record, IC leaderboard, scoreboard, and benchmark progress report were checked for applicability. They remain unchanged because this PR migrates a historical toy encoding study and adds no new native timing, IC/rho ratio, validated benchmark record, or new best result. The explanatory visual is local to this study; no canonical graph source requires a data change.
