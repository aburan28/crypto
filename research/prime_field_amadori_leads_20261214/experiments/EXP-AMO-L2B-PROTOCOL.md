# EXP-AMO-L2B — native non-F4 solver for the L2 RR-divisor link system

Status: **frozen 2026-12-15 before any implementation or measurement run.**
All predictions and thresholds are `[pcc:unverified]`. Follow-up to the
frozen L2 protocol (EXP-AMO-L2-PROTOCOL.md) and the measured clean negative
recorded in its 2026-12-15 run record (charged cost 104–112x the better
native arm, 99.8% of C_L2 the F4 row-reduction stage; lead stopped under the
predeclared kill rule). Owner request 2026-12-15, recursive goal chain after
merged PR #8311.

## Question

The L2 Riemann–Roch divisor formulation is verified exact (whole-V parity
9/9, per-part parity 9/9) but loses on cost because its solver stage is F4.
Question: can the same link system be decided **natively** — without F4 — at
a charged cost below the audit-corrected raw-support break-even?

## Mechanism (frozen)

The four link equations in (x₀..x₃, α, σ, τ), with e₁..e₄ the elementary
symmetric functions of the abscissae (from the frozen L2 protocol):

```
eq1: e₁α² + 2ασ − 1 = 0
eq2: e₂α² − σ² − 2ατ = 0
eq3: e₃α² + 2στ − a = 0
eq4: e₄α² − τ² + b = 0
```

eq1 forces α ≠ 0 (at α = 0 it reads −1 = 0; the L2 decoder already records
the α = 0 chart as absent by construction). Given a candidate abscissa
4-tuple, e₁..e₄ are determined in F_p and the system is 4 equations in the
3 unknowns (α, σ, τ):

1. From eq1: 2ασ = 1 − e₁α²  (σ = A/(2α), A = 1 − e₁α²).
2. From eq2: 2ατ = e₂α² − σ²  (τ = B/(2α), B = e₂α² − σ²).
3. Substitute σ, τ into eq3 and eq4 and clear denominators **fraction-free**
   (multiply through by powers of α, never divide): two univariate
   polynomials P₃(α), P₄(α) in F_p with deg P₃ ≤ 6, deg P₄ ≤ 8. The
   implementation derives them by symbolic substitution on the cleared
   equations — the hand-derived closed forms are NOT hardcoded; a unit test
   cross-checks the derived coefficients on a known zero-sum quadruple.
4. Candidate α values: roots of gcd(P₃, P₄) over F_p via a fraction-free
   pseudo-remainder sequence (the prime31 lane's `prem` precedent: repeated
   fraction-free pseudo-division preserves the gcd up to units over a field).
   Root-finding uses the repository's native finder
   (`prime_fast::find_roots_fp64_cz`, Cantor–Zassenhaus with degree-≤3
   shortcuts); α = 0 candidates are discarded (step 0).
5. Back-substitute σ = A/(2α), τ = B/(2α); verify all four link equations
   numerically; then reuse the existing `decode_root` verification path
   (affine zero-sum and [d]G = Q) so the accepted-tuple semantics are
   identical to the F4 path.

Boundary handling (recorded per cell, never silently dropped): α = 0 never
occurs; repeated abscissae classify as `RepeatedRoot`; P₃ ≡ 0 (eq3 degenerate
after elimination) → candidates are the roots of P₄ alone; P₄ ≡ 0 → roots of
P₃ alone; both ≡ 0 → the subset is degenerate-compatible, decided by
`decode_root`; PRS early termination with a zero remainder → gcd is the last
nonzero remainder. Every candidate root still passes `decode_root`; the
parity gate compares **verified tuples only**, so boundary-class counts may
differ between the F4 and native paths and are recorded, not compared.

## Scope and enumeration

Domain constraints are replaced by enumeration: whole-V enumerates all
C(s,4) abscissa 4-subsets of the base V; per-part enumerates the
(s/4)⁴ one-point-per-part tuples (the Split4/Expanded4 scope). No domain
equations, no F4, no vanishing ideal.

## Fixtures and seeds

- **Development cells (P_toy):** T101, T211, T1009 × seeds 0,1,2 (the frozen
  manifest; base size 16).
- **Holdout cell (H16), frozen now, before any run:** p = 1021, a = 1, b = 6,
  r = 991 (prime, cofactor 1, #E = r verified by full Legendre enumeration),
  G = (2, 1017) with [r]G = O verified, Q = [5]G = (579, 508) with [r]Q = O
  verified, 4a³ + 27b² = 976 ≠ 0 (nonsingular). Seeds 0,1,2; base size 16;
  base-selection streams are the manifest's generic construction at fixture
  id "H16" (a manifest extension in the spirit of #8319 D4 — recorded, the
  construction is domain-separated by fixture id).
- **Ladder rungs (cost measurement):** T16, T20, P24a × seeds 0,1,2 with the
  frozen base sizes; whole-V parity against the exhaustive oracle is also run
  at the rungs (the oracle is cheap at these sizes) so exactness is checked
  where cost is measured.

## Acceptance and decision rules (frozen)

- **Exactness (required for any positive result):** on every P_toy cell, the
  holdout cell, and every ladder rung, the whole-V verified-tuple set equals
  the exhaustive affine oracle set, and the per-part verified set equals the
  Split4-verified and Expanded4-verified sets. A mismatch is an
  implementation defect and a negative for that implementation.
- **Cost (the positive gate):** per cell, the native solver's complete
  charged cost C_native (ledger field + group ops plus root-finder field
  multiplications, base generation shared and not double-charged) must
  satisfy the audit-corrected raw-support break-even

      C_native < C_Split4 · N_whole / N_part

  where N_whole and N_part are the whole-V and per-part verified support
  counts of the same cell (the T101 rep0 ceiling this formula gives on the
  recorded F4 numbers is 27,021,002; every cell gets its own ceiling from
  its own measured counts). The looser "within ~1.5x Split4 per relation"
  screen is NOT accepted (it would still be a 50% per-relation loss).
- **Positive gate:** exactness on all cells including the holdout, the cost
  gate on all cells, and exact scalar replay of every recovered relation
  (the existing replay subcommand). No exponent claim follows from toy cells.
- **Negative/inconclusive:** cost gate failed on any cell → record the ratio
  per cell; a timeout/cap is inconclusive, not a negative; no tuning of
  seeds, degree bounds or budgets after seeing outcomes.

## Charged ledger

Charge: e₁..e₄ evaluation; P₃/P₄ construction; every PRS pseudo-division
step (field ops); root-finding (gcds and square roots); back-substitution
and link-equation verification; all `decode_root` group work and the [d]G=Q
checks; enumeration overhead. Record per cell: subsets enumerated, candidates
accepted/rejected by class, PRS steps, root-finder field multiplications,
peak RSS where measured. Wall time only as a contended diagnostic.

## Sources checked (KB + repo)

- KB receipt: `kb_status` revision d47bbc48, last refresh 2026-11-20 —
  **stale** for this work and lexical-only (hybrid_current = false); fallback
  noted. Queries run: "pseudo-division polynomial remainder sequence solve
  small system F_p without Groebner"; "Riemann-Roch divisor Amadori prime
  field elliptic curve discrete log"; "univariate polynomial root finding F_p
  gcd X^p - X subresultant"; "split graph factor base relation collection
  prime field". Top hits: `source:066837e5` (extension-field decomposition /
  Weil-restriction note) and `source:3521256f` (IC boundary ledger) — adjacent
  mechanisms, not this exact elimination; no direct prior art found for a
  fraction-free elimination of these link equations. A miss is not absence.
- Repo research: `research/prime31_ic_20261115/native/PRIME31_FROBENIUS_PSEUDO
  GCD_BATCH_PROTOCOL_20261118.md` (fraction-free `prem` precedent,
  Prime31-Frobenius-specific); `research/prime31_ic_20261115/rr9/HORNER_*`
  (Horner elimination of the Prime31 14-variable chart);
  `research/prime_split_graph_triangular_20261210/` (shared triangular
  extraction — rejected its own proposed advantage);
  `research/prime_gag_split_graph_protocol_20261211/` (presentation planning).
  **Correction:** the SCALE_SYNTHESIS draft's candidate name "qq-horner
  pseudogcd machinery" matches no file in this repo or the goals tree; the
  actual machinery is the fraction-free pseudo-division precedent above plus
  the repo's native root-finder.

## Non-claims

No sub-rho, exponent, security, leaderboard, benchmark or PCC claim. The
break-even gate is a cost screen, not an asymptotic statement. This protocol
needs its own admission; it does not reopen the stopped L2 formulation — the
F4 L2 numbers stay as recorded.
## Run record (2026-12-15, native execution — POSITIVE GATE MET)

Native execution of this protocol in the root crate (PR #8406). All results
`[pcc:unverified]`.

### Provenance

- Source commits: `2c9d2cbbb63cecb1a641ec1f529bf1aefbc7fd89` (the solver and
  its tests — identical to the code the records were produced by) and
  `a1c6966a1c` (the driver's recovered-relation dump + scalar replay; a
  record-generation wrapper only — the solver code path is unchanged).
- Protocol sha256: `9798685d45313b9e0cbe5cf281d454f8f7f93e39c20ac030b7e1ba1823e83b46`.
- Seed manifest sha256: `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e`.
- Host: local Linux, AMD Ryzen Threadripper PRO 9975WX. No isolation tier;
  counted ops are the metric; `wall_ms` values are contended diagnostics, not
  claimed. Release build with CODEGEN_UNITS=16 LTO=off DEBUG=0 (op counts
  profile-independent).
- Exact command:
  `./target/release/examples/aps_pair_root_join_check rr-native --out research/prime_field_amadori_leads_20261214/runs/rr-native-20261215 --degree 24 --budget-ms 60000`
- Raw records: `runs/rr-native-20261215/` (12 cell + 9 rung records,
  `RECORDS.sha256`, 22 files); first run preserved at
  `runs/rr-native-20261215-attempt1/` (identical counts; no replay fields).
- Unit tests: aps_rr_native 6/6, aps_rr_divisor 3/3, aps_pair_root_join
  14/14 — 23/23 green at `2c9d2cbbb6`, no regressions.

### Two solver bugs found by the independent Python cross-check (before any Rust result was trusted)

1. Montgomery/canonical mix-up in the a16/b64 scalings (`from_mont(curve.a)`
   fed to Montgomery mul) — P3[4]/P4[6] wrong, gcd lost its roots.
2. `quad_roots` read the constant coefficient from the monic leading slot
   (g[2] instead of g[0]) — on the true gcd X²+54 it returned {10, 91}
   instead of {42, 59}. The random PRS test never hit a degree-2 gcd; the
   test now prescribes gcd degrees 1..4 with coprime cofactors.
Both fixes are pinned by tests, including a regression guard on the exact
cross-checked P3/P4 values for the Python-verified quadruple.

### Cell results (P_toy × seeds 0,1,2 + holdout H16 × seeds 0,1,2)

12/12 cells: whole-V parity EXACT against the exhaustive oracle; per-part
verified set == Split4 == Expanded4 in every cell; cost gate PASSED in every
cell. Charged cost (counted ops; ceiling = C_Split4·N_whole/N_part):

| fixture | rep | parity | tuples | C_native | ceiling | gate | C_native/C_F4 | C_Split4/C_native | per-rel gain vs Split4 |
|---|---|---|---|---|---|---|---|---|---|
| T101 | 0 | exact | 141/141 | 358,960 | 27,021,002 | pass | 908.4x | 8.54x | 75.3x |
| T101 | 1 | exact | 159/159 | 363,380 | 26,215,317 | pass | 898.9x | 8.62x | 72.1x |
| T101 | 2 | exact | 146/146 | 359,969 | 25,273,411 | pass | 906.2x | 8.66x | 70.2x |
| T211 | 0 | exact | 62/62 | 344,062 | 30,348,307 | pass | 944.2x | 8.54x | 88.2x |
| T211 | 1 | exact | 57/57 | 342,204 | 27,914,106 | pass | 952.6x | 8.59x | 81.6x |
| T211 | 2 | exact | 62/62 | 344,207 | 36,209,723 | pass | 944.2x | 8.48x | 105.2x |
| T1009 | 0 | exact | 24/24 | 338,870 | 17,640,072 | pass | 963.2x | 8.68x | 52.1x |
| T1009 | 1 | exact | 11/11 | 333,656 | 16,068,277 | pass | 977.9x | 8.76x | 48.2x |
| T1009 | 2 | exact | 13/13 | 334,502 | 18,995,834 | pass | 975.4x | 8.74x | 56.8x |
| H16 | 0 | exact | 11/11 | 330,507 | 10,734,801 | pass | 986.7x | 8.86x | 32.5x |
| H16 | 1 | exact | 18/18 | 331,614 | 13,222,125 | pass | 983.7x | 8.86x | 39.9x |
| H16 | 2 | exact | 12/12 | 330,828 | 17,526,996 | pass | 985.9x | 8.83x | 53.0x |

C_native is 32–109x below the break-even ceiling in every cell; the native
whole-V solve is 899–987x cheaper than the F4 whole-V solve (the stopped L2
formulation's F4 stage), 8.5–8.9x cheaper in total charge than the Split4
arm while supplying 8.8x more relations, and 32–105x cheaper per relation.
T101 rep0 solver counters: 1820 subsets enumerated, 141 nonconstant gcds
(exactly the zero-sum subsets), 282 alpha candidates (2 per solution
subset), 282 verified decodes (280 informative + 2 b0), 0 decode errors,
0 root-finder fallbacks.

### Rung results (P_ladder × seeds 0,1,2; whole-V native vs exhaustive oracle)

9/9 rungs: oracle parity EXACT at every base size (s = 24/36/88); found in
1 attempt (8/9) or 5 (T20 rep0); field ops per base draw 1.93M (T16) /
10.7M (T20) / 422M (P24a); contended wall 25–29ms / 152–352ms / ~7–10s.
Descriptive rung context (vs the merged #8311 join records, not a frozen
gate): the join's Θ(s²) pair tables beat the native Θ(s⁴) enumeration on
cold cost at these sizes (2–631x per case), while native carries a 10–50x
smaller retry factor (1–5 vs 1–50 base attempts) and 8.8x the relation
supply. The native solver is the relation generator; the enumeration cost
structure at rung sizes is the next engineering question, not a gate.

### Independent replay

Driver-embedded replay (d' = A·(−B)⁻¹ mod r recomputed from the record
labels, checked against the solver's d and [d']G = Q from the fixture):
**12/12 cell replays and 34/34 rung relation replays pass** (e.g. T16 rep0
recovers d = 14029, matching the frozen target scalar).

### Decision under the frozen rules

- **Exactness:** met on all 12 cells including the holdout H16, and at all
  9 rungs.
- **Cost gate:** met on all 12 cells (32–109x margin under the ceiling).
- **Exact scalar replay:** met (46/46).
- **Positive gate: MET.** No exponent claim follows from toy cells; the rung
  comparison is descriptive. No PCC claim, leaderboard row or speed claim is
  made. All numbers `[pcc:unverified]`.

### Follow-up (needs its own fresh protocol/admission)

The Θ(s⁴) per-base enumeration is the native solver's cost structure at rung
sizes; the join's Θ(s²) tables win cold cost there. A hybrid (seed candidate
subsets from the join tables, decide them with the native solver) and larger
base sizes (31–48 bits, per the scale synthesis) are the next measurements.
## Audit response (2026-12-16, audit comment on PR #8406)

The 2026-12-15/16 independent audit (pinned head `2c9d2cbbb6`) reviewed the
L2B successor without new execution. Its acceptance blockers, the PRS
deviation and the receipt gaps are addressed here; the frozen protocol text
above is unchanged (deviations are declared, not rewritten).

### Declared deviation: fraction-free PRS → counted Euclidean division

The frozen mechanism (lines 37–45, 58, 114 above) specifies fraction-free
elimination and pseudo-division for the gcd of P₃/P₄. The implemented solver
(`src/cryptanalysis/aps_rr_native.rs`, commit `2c9d2cbbb6`) instead uses
counted Euclidean division with explicit field inversions (`poly_divmod` /
`poly_gcd`, every inversion and multiplication charged to the ledger), plus
a counted Cantor–Zassenhaus root finder with a deterministic attempt cap and
the repo finder `find_roots_fp64_cz` as a recorded fallback. Rationale:
exact per-operation charging is simpler and the growth management PRS needs
is not required over a field (no coefficient domain to protect); the frozen
protocol is preserved verbatim and this paragraph is the declaration. The
audit's generic-gcd utility test (`prs_gcd_matches_brute_force_common_roots`)
is retained as a utility test.

### Blocker resolution

| Audit blocker | Resolution (branch `opencode/aps-rr-native-audit-response-20261216`) |
|---|---|
| Per-part set equality tested without requiring `split4_complete`/`expanded4_complete` | Gate now requires both comparators complete (`pp_comparable`); incompleteness or mismatch fails acceptance. Completeness flags recorded per cell. |
| `cost_gate` ignores `rootfind_fallback`, prints failure without setting `all_pass=false` | Gate requires `rootfind_fallback == 0` on both arms (uncharged work ⇒ incomplete ledger ⇒ gate fails) and sets `all_pass=false` on any gate failure. Per-arm fallback totals recorded. |
| Rational ceiling floored before strict comparison; zero denominators unlabelled | Exact u128 cross-product gate `C_native·N_part < C_Split4·N_whole` with `gate_case` labels (`cross_product` / `no_part_relations` / `no_whole_relations`; labelled cases never pass). Floored ceiling retained descriptively for continuity. |
| Ladder summary discards `rootfind_fallback` and individual attempt failures | Rung records now carry `rootfind_fallback_total`, `gcd_degree_gt2_total` and a per-attempt array (field/group ops, subsets, fallback, gcd fault, oracle parity, informative-found). Fallback or fault on any attempt fails acceptance. |
| Existing `Replay` reads `ladder_*.json`, not `rr_native_rung_*.json`; no independent replay | Partially addressed here: rung records now carry complete signed-relation/scalar witnesses per attempt. An external independent replay tool is declared open (receipt infrastructure, Goal 2 below). |
| `decode_root` link-equation checks use uncharged `f4_fp::eval` | `decode_root` now verifies through a charged mirror (`charged_link_eval` in `src/cryptanalysis/aps_rr_divisor.rs`): per variable with exponent k>0 charge `powmod_muls(k)+1` field multiplications, per term one accumulator addition — the `f4_fp` routed-verification cost model. Value-identity and charge-exactness are unit-tested. |
| Higher-degree actual link gcd should be flagged, not silently fallback'd | `NativeCounters` now records `gcd_degree_histogram` for every actual link gcd and `gcd_degree_gt2` (plus a `gcd_degree_gt2_fault` class count). Nonzero `gcd_degree_gt2` fails cell and rung acceptance. |

### Reachable-gcd diagnostic result

The audit theorem (valid domain ⇒ monic gcd of cleared P₃/P₄ is 1 or
α²−t₀, degree ≤ 2 in α) is used as a diagnostic, not a gate input: every
subset's actual gcd degree is recorded; the post-audit panel re-run below
reports `gcd_degree_gt2 = 0` on all cells and rungs and the histogram total
equals the enumerated-subset count (degenerate P₃≡0/P₄≡0 branches never
fire, consistent with constant terms −2/−1).

### Receipt gaps: closed vs open

Closed by this response: driver acceptance contract (completeness-gated
per-part check, fallback-failing exact cost gate, per-attempt rung
accounting, charged link-eval, gcd diagnostic); PRS deviation declared.

Still open — no new comparison claim until these close (Goal 2, receipt
infrastructure): explicit derived stream maps; materialized paired-workload
hashes; signed output inventories; external independent replay tooling
(independent of the producer driver); failure-complete charged accounting
for the uncharged-fallback path itself. The M31 task is not re-launched: no
new smaller-field trials are run for it, and the H16/panel below is not M31
evidence. Seed manifest blob `028c3a55d2b5241a80a81c6351d89923fd837400`
remains frozen; old schedules and the `rr-native-20261215` records dir are
preserved (the post-audit re-run writes a new dir).

### Post-audit panel re-run (2026-12-16)

Frozen panel re-executed unchanged after the blocker fixes: same fixtures,
seed manifest (blob `028c3a55d2b5241a80a81c6351d89923fd837400`), degree
bound and comparator budget; new records dir
`research/prime_field_amadori_leads_20261214/runs/rr-native-20261216-postaudit/`
(the `rr-native-20261215` records are preserved and cited above). Command:

    aps_pair_root_join_check rr-native --out <new-dir> --degree 24 --budget-ms 60000

(binary built from branch head `adb8344a563`, stable toolchain 1.100.1,
release profile; run under concurrent machine load ≈60/64 threads — no
comparator arm timed out, every cell records `pp_comparable = true`).

Result: **12/12 cells and 9/9 rungs, verdicts unchanged from the
pre-audit run** `[pcc:unverified]`:

- whole-V parity exact on every cell; per-part set equality holds against
  both Split4 and Expanded4 with both comparators complete (`pp_comparable`
  gate satisfied everywhere — no `timed_out` cells under load);
- `rootfind_fallback = 0` on every cell, every rung and every attempt
  (charged link-eval did not introduce fallbacks);
- exact u128 cross-product cost gate passes on all cells (margins 32–109x,
  e.g. T1009 rep0: C_native = 348,710 vs ceiling 17,640,072);
- rung ladder: T16 ×3 (wall 27–30 ms), T20 ×3 (164–375 ms), P24a ×3
  (7,244–7,415 ms), all found with oracle parity, fallback and gcd-fault
  counts zero on every attempt;
- reachable-gcd diagnostic: `gcd_degree_gt2 = 0` on all cells and rungs;
  histograms contain only degrees 0 and 2 (whole-V T101 rep0: {0: 1679,
  2: 141}; per-part {0: 240, 2: 16}), matching the audit theorem — the
  degenerate branches never fire;
- `C_native` rose 1.4–17.9% vs the pre-audit records on every cell (e.g.
  T101 rep0 358,960 → 416,770; H16 rep0 330,507 → 335,017), the expected
  effect of charging the previously uncharged link-eval verification in
  `decode_root`; the rise is largest where link-eval dominates the ledger,
  and the cost gate still passes with margin everywhere.

Verification (independent of the driver): a record-diff script checked
verdict-field invariance vs the old dir, absolute `fallback = 0` /
`gcd_degree_gt2 = 0` / `pp_comparable` constraints on all 21 records, and
the expected C_native rise; all checks pass. `RECORDS.sha256` generated in
the same format as the old dir.

Qualification carried forward: no new comparison claims until the open
receipt gaps above close; no PCC, leaderboard or speed claims are made
here; all numbers `[pcc:unverified]`.