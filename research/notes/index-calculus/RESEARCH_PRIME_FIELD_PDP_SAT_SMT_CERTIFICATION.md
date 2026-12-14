# Prime-field point decomposition under SAT/SMT: the matched comparison and the certification chain

**Date.** 2026-12-12, updated 2026-12-13/14 (tranche 4: the c-fold
reduction fires the B=40 falsifier — first prime-field PDP UNSAT
certification beyond B=20 at p=1021; tranche 5: p=4093 both cells time out
at the cap; tranche 6: the first p=4093 certificate — `s VERIFIED` within
a 10800 s cap; program closure: all four pinned items answered, Item D
closed by adjudication; tranche 7: the frontier reaches p=16381 (14-bit),
certified in ~25 min, with the time characterization corrected to
instance-dependent).  **Status.** Accounting note over workspace
measurements.
Every number below is quoted from a frozen receipt in the `ecdlp-sat-smt`
workspace (`~/work/ecdlp-sat-smt`, local git repo, no remote; artifacts are
pinned by SHA-256 and will be pushed to the store when credentials allow).
**Toolchain.** Python + Z3 5.5.0 + CaDiCaL 2.1.3 + drat-trim (workspace
convention; labelled per AGENTS.md "Implementation language" — a native
replacement is future work, and no Python timing here is quoted as a
performance claim).  **Class.** Accounting — no operation count moves; the
certification status of prime-field PDP changes.  **Conductor task.** T-617.
**Visuals.** [`research/prime_pdp_sat_smt_certification_20261212/`](../../prime_pdp_sat_smt_certification_20261212/)
(`cert_chain.svg`; the PDF needs a Chromium-bearing host — none on this one).

**The question.**  The binary-field survey
([`RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY.md`](RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY.md))
classed SAT as exhausted as an exponent lead for the point decomposition
problem (PDP) and enumerated why; the enumeration PDP over prime fields
already runs ~700x faster than root-finding
([`RESEARCH_PDP_SPEEDUP_AND_ISOGENY.md`](RESEARCH_PDP_SPEEDUP_AND_ISOGENY.md),
PR #1560).  What, then, does the SAT/SMT angle add for prime fields — and is
anything there *certifiable* that enumeration is not?  Two measurements
answer it: a matched comparison (F1b) and a certification chain (F1c).

---

## 1. The matched comparison (F1b, 2026-12-11)

**Design.**  Same curve, same factor base, same 14 targets, same m=3, across
three rungs.  Arms: **enum** = pairs-and-solve (subtract + factor-base lookup,
counted in group additions, full exhaustion); **smt** = the Z3 QF_BV encoding
of the F1 lead (membership disjunctions over the distinct factor-base
x-values, on-curve y constraints, strict x-ordering, Jacobian addition chain,
cross-multiplied equality with Q, no inversions).  Ground truth: an
independent full 3-sum census under the identical non-degeneracy rules.
Receipt: `experiments/f_exp/out_f1b_matched.json`; audit gate
`tools/audit_verify.py::audit_f1b` re-derives everything with its own group
law: **192 PASS / 0 FAIL / 11 SKIP**.

| rung | targets | enum (group ops / wall) | smt (verdict / wall) |
|---|---|---|---|
| p=1021, B=50 (\|FB\|=42, density ≈0.97) | 5 | 1680 ops, 0.002–0.025 s | 4 sat (49.57–171.39 s), 1 timeout (240.22 s) |
| p=1021, B=20 (\|FB\|=14, density ≈0.24) | 5 | 168 ops, <0.001 s | 2 sat (57.9, 98.01 s), 2 unsat (50.3, 61.48 s), 1 timeout (120.7 s) |
| p=4093, B=60 (\|FB\|=66, density ≈1.0) | 4 | 4224 ops, 0.005–0.018 s | 0/4 decided within 300 s |

Census/oracle agreement 14/14; every SMT witness re-checked by exact group
law.  **Enumeration dominates wall by ~10^3–10^5x wherever both arms
resolve**, at 168–4224 group operations per target.  At B=20 (7 distinct x)
the SMT arm still takes 58–98 s: the Jacobian chain and field width dominate,
not factor-base size — the workspace's A1/A6 finding, reproduced for PDP.

**Timing is not a stable statistic.**  The published F1 query (p=1021,
B=50, Q=(484,351)) spans 37.37 s (published, 2026-12-06) → 89.03 s (fresh
process, Z3 5.5.0, witness verified) → >240 s (in-process, third query) →
>300 s (Z3 4.12.6).  The side-probe query ran 228.73 s then 47.88 s on the
same build.  Verdicts were stable wherever resolved; **do not quote a single
solve time as the cost of the encoding.**

**Where SMT adds value (both demonstrated, neither is speed):**

- **UNSAT verdicts** for non-decomposable targets, correct 2/2 at B=20 —
  but no proof object (section 2).
- **Native side constraints**: forbidding a witness's x-values, both arms
  agreed natively (SMT 47.88 s verified witness; enum 139 pairs; corrected
  rerun after the audit caught a distinct-x gap in the enum mirror — the
  first run is preserved frozen with a `superseded_by` note).

---

## 2. The certification chain (F1c, 2026-12-12)

**Why.**  Z3 gives correct UNSAT verdicts but no proof object on three routes
(default pipeline, `Tactic('qfbv')` at 6.97 s — 9x faster than the default
pipeline — and the qfbv-tactic solver), while tiny QF_BV instances and the
J3 ECDLP UNSAT *do* prove in the same environment (181–10933-char proofs).
The gap is PDP-specific.  The viable route is the J3 pipeline: own CNF
emitter → CaDiCaL `--checkproof` → drat-trim.

**Emitter.**  `experiments/f_exp/exp_f1c_cnf.py`: a gate-level mirror of the
F1 Z3 encoding on `toy/bv_cnf.py`'s Blaster/Field — channelled membership
selectors, on-curve constraints, strict ordering via negated ge probes, the
F1 Jacobian chain verbatim (Field ops ≡ URem semantics), `Hb ≠ 0` as the
single clause over Hb's bits, projective equalities asserted.  Bring-up
caught a real bug: `eq_lists` is *derived* (returns a conjunction literal;
the caller must assert it) — the first CNF dropped all five assertions and
CaDiCaL answered SAT for the UNSAT cell; after the fix, verdicts matched the
Z3 arm and the census on every cell.

| cell | verdict | certificate | wall |
|---|---|---|---|
| p=61, B=12, UNSAT | Z3 unsat 1.95 s | cadical UNSAT 2.32 s → **16,686,847-byte DRAT** → drat-trim **`s VERIFIED`** (57,172/103,058 clauses; 95,153/256,648 lemmas); re-verified from pins in 4.06 s | ~10 s total |
| p=61, B=12, SAT | Z3 sat 1.56 s | cadical SAT 14.75 s; witness [(0,29),(1,14),(2,17)] on-curve, in-FB, ordered, sum==Q | ~15 s |
| p=1021, B=20, UNSAT (484,351) | Z3 unsat 61.48 s, no proof | uncapped cadical UNSAT 1264.53 s process / 1488.52 s real → **777,728,304-byte DRAT** (7,286,998 added / 7,290,500 deleted clauses) → drat-trim **`s VERIFIED`** in 1160.367 s (307,136/482,944 clauses; 1,225,218/7,286,999 lemmas; 152,450,173 resolution steps) | **~46 min total** |
| p=1021, B=20, SAT (335,691) | Z3 sat 57.9 s | cadical SAT **763.82 s**; witness [(3,473),(4,902),(17,951)] verified; an independent uncapped run reproduced the same witness byte-for-byte | ~13 min |
| p=1021, B=50 (both cells) | Z3 sat 49.57 s / unstable | 900 s cap: no verdict | — |

SHA-256 pins (ephemeral /tmp artifacts): toy CNF `30f19e55…`, toy DRAT
`5e4f34d0…`, p=1021 CNF `752bb23e…`, p=1021 DRAT `d9ba6a22…`
(`out_f1c_toy_supplement.json`, `out_f1c_p1021_supplement.json`).  Audit gate
`tools/audit_verify.py::audit_f1c` (independent witness re-verification, CNF
re-emission byte-identity, drat re-verify + pins): **201 PASS / 0 FAIL**.

**The A6 wall, in the certification direction.**  The bit-blasted CNF (483k
clauses at w=10) sits ~8–13x above word-level Z3 wherever both decide
(763.82 s vs 57.9 s on the SAT cell; ~35 min uncapped vs 61.5 s on the UNSAT
verdict), and the wall deepens with factor-base size (both B=50 cells time
out at the 900 s cap while Z3 decides in ~50–170 s).  Membership encoding is
not the bottleneck (B=20 with 7 disjunctions costs as much as B=50 with 21):
the arithmetic chain is.

---

## 3. What moved, what did not, and the new boundary

**Moved.**  The certification status of prime-field PDP: **the first
externally checked certificates of prime-field PDP non-decomposability** —
toy scale in seconds, p=1021 B=20 in ~46 min wall (25 min solve + 19 min
verification).  NR-19 ("Z3 produces no proof object for PDP UNSAT") is
partially closed: the route is demonstrated and pinned; cells above the wall
remain open.

**Did not move.**  The charged-cost ordering: enumeration is the oracle at
every size and density measured (F1b), and the SMT arm's value is
certification and constraints, not speed.  No operation count changed.

**New boundary (open), refined 2026-12-12 evening.**  The original
formulation — "certification above the wall at p=1021 B=50" — turned out to
ask for a cell that does not exist.  The 3-sum census over the R1 fixture by
factor-base width B:

| B | \|FB\| | census sums | non-decomposable of 993 group points |
|---|---|---|---|
| 20 | 14 | 248 | 745 |
| 30 | 26 | 899 | 94 |
| 35 | 28 | 963 | 30 |
| 40 | 30 | 977 | 16 |
| **45** | 36 | **993** | **0** |
| 50 | 42 | 993 | 0 |

**At B ≥ 45 the census covers the entire group** — UNSAT PDP cells are
vacuous at dense factor bases (the IC-design reading: relation yield is
~100% once 3-sum coverage passes the group order, so the certification
question lives only at sparse bases).  The meaningful boundary is the largest
base where UNSAT cells exist — **B=40** here (16 of 993 remain).  The
boundary cell (Q=(779,452), census-non-decomposable): **Z3 word-level decides
UNSAT in 243.65 s without a proof object; the CNF (137,573 vars / 483,184
clauses) times out in cadical at the 900 s cap.  The boundary HOLDS.**  A
solver-portfolio probe (kissat + CryptoMiniSat defaults, 900 s caps, all
eight runs concurrent) decided 0/4 p=1021 cells — including both B=20 cells
cadical decides — so the wall is encoding-side at B=40/50 and
solver-dependent at B=20; certification above the wall needs an encoding or
engine change, not a solver swap.

**The encoding lever moves the wall once (tranche 3, carry-save).**  A1's
carry-save partial-product core (`fieldstrat.StratField(mulp="cs",
red="div")`, gated on 60+ solves) cuts the PDP CNF by **39.8%** (290,664
clauses at B=20; 290,904 at B=40), and at B=20 the UNSAT cell is now
**certified within the 900 s cap**: cadical UNSAT 733.23 s → DRAT 512.51 s →
drat-trim **`s VERIFIED`** in 103.3 s — ~22.5 min total, versus the
schoolbook encoding's cap timeout and ~46 min uncapped chain (semantic gate:
the verdict matches census, Z3 and the schoolbook cadical run).  At B=40 the
carry-save encoding **still times out at the cap** — the boundary HOLDS.
The wall now sits concretely between B=20 and B=40 at p=1021 for the CNF
route.  Remaining levers: Montgomery/fold reduction for the 2^10−3 form (the
A2 machinery; a larger encoding change), the Lead 2B native CDCL(F_p) route
(whose s=5..12 screen ran with DRAT(T) checking but whose UNSAT rows cost
~2^{2s} decisions and whose e<0.5 gate was not met, e≈1.33
[PCC-20261120-114937], producer-recorded), or accept the B=20/B=40
characterization.  Falsifier: decide AND prove UNSAT within a 900 s cap at
p=1021 B=40, or the native route extended to membership-disjunction PDP.

**The falsifier FIRES (tranche 4, c-fold, 2026-12-13).**  For
p = 2^w − c with c odd and (c+1)² ≤ 2^w, 2^w ≡ c (mod p), so
acc = hi·2^w + lo ≡ lo + c·hi (mod p): a two-stage fold (v = lo + c·hi,
then v₂ = lo₂ + c·(v ≫ w) < 2^w + c² ≤ 2p−1) plus one conditional
subtraction — O(w) ripple gates per stage, versus the popcount(p)·w
acc_bit rows of div (popcount(1021) = 9 → 90 rows per mul).  This is
`fieldstrat.reduce_foldc`, gated before use: exhaustive pure-Python range
check over every acc < p² at p=61 and p=1021 and 200k random 2w-bit accs
at p=1009 (c=15) and p=16381, circuit value/wrong-value/search gates at
four primes × {sb, cs} (wrong-value UNSAT, no spurious models), and
small-instance ECDLP witnesses passing the coordinate-only gate at p=1021
in 2.7 s and p=251 in 37.9 s, where cs/div times out at 600 s on both
(the hard rmax=4096 instance is a 900 s parity timeout under BOTH
reductions — instance hardness, not fold unsoundness; the foldc encoding
is 2.8× smaller than div on it, 1.96M vs 5.5M clauses).

Stacked on carry-save, c-fold cuts the PDP CNF **77.5%** from schoolbook
(108,910 clauses at B=20; 109,150 at B=40) and fires the falsifier: the
B=40 UNSAT cell is decided within the 900 s cap — cadical UNSAT 414.4 s →
DRAT 548,280,319 B / 1467.9 s → drat-trim **`s VERIFIED`** in 135.4 s
(~33.6 min total; an independent 3600 s-cap probe on the same CNF bytes,
sha c72af9577768c565, exits UNSAT as well).  The cell is cap-adjacent and
timing-sensitive as ever: a first run under concurrent load timed out at
the cap (`foldc_run.log`, superseded by the receipt rerun), the rerun on a
quiet host decides in 414.4 s, and the concurrent probe agrees — the claim
is "decidable within the cap uncontended", not "decidable under any load".
The B=20 chain correspondingly
shortens to ~3.6 min uncontended (79.4 + 96.8 + 39.9 s; ~12 min under
load; semantic gate PASS — verdict matches census, Z3 and both prior
cadical configurations).  The reducer alone (sb/foldc, −37.6% vs
schoolbook) also certifies the B=20 cell within the cap (UNSAT 328.0 s →
DRAT 100.0 s → `s VERIFIED` 46.4 s, ~7.9 min): both levers independently
move the B=20 wall, and the stacked pair is what moves B=40.
**This is the first prime-field PDP UNSAT
certification beyond B=20 at p=1021.**  The CNF-route wall was an
encoding-size wall: −77.5% clauses moves B=40 from timeout to decided.
Receipts: `out_f1c_foldc.json`, `foldc_gate.json` (workspace
`experiments/`).  What remains open: B≥45 cells are vacuous (census
coverage), so B=40 is the largest non-vacuous UNSAT cell at p=1021 and the
CNF route now certifies the whole p=1021 PDP question at the 900 s cap —
the intermediate rungs (B=30/35, 94/30 non-decomposable points) were not
individually run, but the clause count is near-flat in B (108,910 → 109,150
from B=20 to B=40), suggesting they sit between the two certified rungs
[extrapolation].  Next levers: the p=4093 cells (the A6 wall's original
scope) under cs/foldc, or the Lead 2B native CDCL(F_p) route extended to
membership-disjunction PDP.  Falsifier (updated): decide AND prove UNSAT
within the cap at p=4093, or the native route extended to
membership-disjunction PDP.

**Tranche 5 (p=4093 scaling, 2026-12-13): the wall scales with prime
width.**  The F1b R2 fixture (p=4093 = 2^12−3 — c-fold eligible, c=3;
a=3493, b=1541) is census-SAT on all four of its B=60 targets (density
≈1.0), so the UNSAT question at p=4093 lives at sparser bases.  Under
cs/foldc both directions time out at the 900 s cap: the B=20
census-UNSAT cell Q=[1]P=(2415,3424) (145,908 clauses, sha
e23f2867…) — cadical timeout; and the B=60 census-SAT cell Q=(3102,635)
(146,736 clauses, sha 871ca30a…) — also a timeout, although the census
witness exists (cadical finds no model within the cap; the cell-2
semantic gate records pass=false honestly).  The encoding-size lever
that moved p=1021 (−77.5% clauses, B=40 within cap) does not move
p=4093: 12-bit arithmetic and the longer Fermat chain (p−2 = 4091, 12
bits) make propagation harder per clause, and the wall scales with
prime width.  A 3600 s-cap probe on the B=20 cell (same CNF bytes, sha
e23f2867…) **decides UNSAT at ~3046 s internal** — beyond the 900 s cap,
within the probe's: the cell is decidable, just ~7.4× the time p=1021's
B=40 cell took (414 s), consistent with the wall scaling with prime
width.  No proof object was produced at that scale (the probe was a bare
run; the p=1021 B=40 DRAT chain alone took 1468 s).  The strict falsifier
("decide AND prove UNSAT within the cap at p=4093") therefore does not
fire at the 900 s cap; the refined characterization is that the CNF
route's certification frontier scales with the prime's width: p=1021 up
to the B=40 coverage boundary within 900 s, p=4093 decidable at ~51 min
per cell.  Receipts:
`out_f1c_p4093.json`; audit extension `audit_f1c_tranches` (re-emission
sha pins for the cs/div, cs/foldc and p=4093 receipts — all identical,
no encoding drift; independent census re-derivation for both p=4093
cells; witness re-verification; gate/falsifier field consistency):
campaign audit **214 PASS / 0 FAIL / 12 SKIP**.

**Tranche 6 (the first p=4093 certificate, 2026-12-13).**  The tranche-5
B=20 UNSAT cell is now **certified**: cadical UNSAT + DRAT (rc=20) in
3195 s → DRAT 1,247,318,183 B → drat-trim **`s VERIFIED`** in 578.7 s
(rc=0; 0 RAT lemmas in core) — ~63 min total, within a 10800 s cap (CNF
sha e23f2867… — the same bytes the probe ran; DRAT sha
c5fc85b2…).  The strict tranche-4 falsifier ("decide AND prove UNSAT
within the cap at p=4093") **fires at the 10800 s cap**; it does not fire
at the program's 900 s cap, so the tranche-5 characterization stands and
the frontier extends: p=1021 to the B=40 coverage boundary within 900 s,
p=4093 B=20 certified within ~63 min.  This is the first prime-field PDP
UNSAT proof object at the A6 wall's original scope.  Audit extended with
the cert-receipt checks (verdict line, sha pin, CNF-sha consistency with
the tranche-5 cell, live DRAT re-hash of the 1.25 GB artifact): campaign
audit **218 PASS / 0 FAIL / 12 SKIP**.  Receipts:
`out_f1c_p4093_cert.json`, `p4093_cert.log` (workspace + ephemeral log).

**SAT-side nuance.**  For SAT cells the witness plus the coordinate-only gate
is already a checkable certificate — the DRAT gap is specifically about
UNSAT.  At B=50 every target is decomposable (witness certificates via Z3 in
~50–170 s); the open certification question is UNSAT at sparse bases beyond
B=20.  Receipts: `out_f1c_boundary.json`, `out_f1c_portfolio.json`
(workspace `experiments/f_exp/`).

**Relation to the cold lane.**  The enumeration mechanisms this workspace's
F1b prices as the oracle are the ones the repo's cold lane measures in
group-addition units (#7899 crossover map, #7910 scaling, #7923 rev1 —
merged, with the winner reported unresolved across accounting units:
adds/group-law calls say both-lazy, point comparisons say full by 7.8Mx–142Mx;
resolved 2026-12-13 by PR #8038 — the inversion was ~99.999998% artifact of
two defects, D1 (the both-lazy arm's linear-scan membership) and D2 (the
rival arms' unpriced BTreeSet lookups); with membership charged identically
for every arm the residual is ~2x and the winner stays reported unresolved
because the units still disagree.  This lane's rev2 receipt — the D1-only
fix, PR #8034, closed as superseded — measured the same mechanisms on the
same seeds and is kept as history).  The two lanes agree on the structure: the
charged oracle is enumeration; the solver family's edge is certification and
constraint handling, not asymptotics.

**Program closure (2026-12-13).**  The pinned program — prime-field PDP
certification-and-accounting closure — has all four items answered:

| item | status | record |
|---|---|---|
| A — unit-robust mechanism accounting | closed 2026-12-13 | superseded by PR #8038 (D1+D2 ChargedSet: the published inversion was ~99.999998% artifact, ~2x residual, winner unresolved across units); this lane's D1-only rev2 receipt kept as history (PR #8034 closed) |
| B — reflect F1b/F1c into the research record | closed 2026-12-13 | PR #8035 (this note) |
| C — certification above the bit-blast wall | closed 2026-12-13 | tranches 1-6: the frontier scales with prime width — p=1021 certifies to the B=40 coverage boundary within 900 s (cs/foldc, -77.5% clauses); p=4093 B=20 certifies within ~63 min (10800 s cap); B>40 at p=1021 is vacuous (census coverage), p=4093 B>20 open |
| D — Lead 2B native CDCL(F_p) exponent gate | closed by adjudication 2026-12-13 | gate e<0.5 refuted twice: the s=5..12 screen fits e_hat≈1.331 (a_hat≈0.787 — gate a<1.5 met; 24/24 rows independently verified) [PCC-20261120-114937]; the audit measures theory_conflicts = 2^{2s} (slope e=2.000000 on exhaustive UNSAT s=5..8, e=1.993111 on planted SAT, min raw nogood width 2s), refuting e<0.5 (PR #1845, cryptanalysis).  The native route is refuted as an exponent improvement; its structural signature (~2^{2s} decisions on UNSAT rows) matches the CNF route's wall — same story, native encoding |

Both falsifier clauses of this note are answered: the p=4093 cells were
decided and proved (within the 10800 s cap; not within 900 s — tranches
5-6), and the native route — already a membership-disjunction predicate
(m=3 disjoint-window chained S3) — is gated out by the two independent
exponent measurements.  The certified frontier stands as: p=1021 to the
B=40 coverage boundary within 900 s; p=4093 B=20 within ~63 min; audit
218 PASS / 0 FAIL / 12 SKIP over the campaign receipts.

Remaining open threads (not program blockers): the hardened protocol's
held-out ladder (cryptanalysis `experiments/prime-field-m3-cdclt-20261031/`
— hardened draft, not frozen, blocked on the typed IR, prime-field
propagator, independent explanation/UNSAT-proof checker, matched
exporters, cost instrumentation, analysis/power source and resource
preflight; its named first step: drive Boolean trail assignments through a
source-bound F_p theory and compare every response and explanation with
exhaustive small-field semantics at development scale); certified frontier
beyond p=4093 (larger primes at the 10800 s cap, p=4093 B>20 proofs); and
this note's PDF (no Chromium/LaTeX on this host).

**Post-closure extension (tranche 7, 2026-12-14): the frontier reaches
p=16381 — and a time characterization is corrected.**  2^16−3 = 65533 is
composite, so 2^14−3 = 16381 is the next c-fold-eligible prime after
4093.  Fixture by the family convention (`find_instance(16381, 1000,
seed=16381)`: a=7315, b=5394, P=(10796,13573), r=2020); the B=20
census-UNSAT cell Q=[1]P (187,900 clauses, cs/foldc, CNF sha
7c9feb2c…) is **certified**: cadical UNSAT + DRAT in 1380.1 s → DRAT
1,472,972,457 B → drat-trim **`s VERIFIED`** in 103.8 s — ~25 min total,
far within a 21600 s cap (semantic gate PASS; audit 222 PASS / 0 FAIL /
12 SKIP).  The certified frontier now spans 10-, 12- and 14-bit primes
(B=20 cells at each measured width).  **Correction:** the tranche-5
phrasing "the wall scales with prime width" was too strong.  What scales
with width is the encoding size (clauses ~w²: 108,910 → 145,908 →
187,900); solve time is instance-dependent — p=16381 decided AND proved
in 1380 s, FASTER than p=4093's 3195 s (probe ~3046 s), which was the
slowest per-cell instance measured.  The frontier claim stands (certified
at p=16381); the time claim is corrected to "instance-dependent, encoding
size ~w²".  Receipts: `out_f1c_p16381.json`, `p16381_run.log` (workspace
commits 9670339 + audit output).

---

## 4. Sources checked (KB)

`kb_status` rev `d47bbc4827ae4884b5df841f6110b2f2` (last refresh 2026-11-20;
stale relative to this note — stated).  Queries run at session start:
"prime decomposition point problem ECDLP SAT SMT solver", "SATIC point
decomposition binary field SAT solver Groebner replacement".  Accepted hits:
`source:a6d2354c…` (RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY, crypto — the binary
verdict this note's prime arm complements); `source:bd4cd2e7…`
(RQ-ECDLP-f0a7b0, crypto-autoresearcher vault — the research question this
note partially answers); `source:2c9dc2ce…` (KN-LIT-92b022, the WDSat binary
PDP line); `source:aa29d3ff…` (EXP-GLVSAT-71d2e8 spec — GLV-aware SAT for
prime-field PDP, draft, execution unauthorized);
`paper:39305258…` (the survey REPORT.pdf).  Repository prior art: the
enumeration PDP result (PR #1560), the cold lane (above), Lead 2B (above).
Gap: no peer-reviewed paper evaluates any SMT solver on prime-field PDP
(the binary survey's finding holds on the prime side too).

## 5. Reproduction

```
# workspace (local, ~/work/ecdlp-sat-smt, branch f1b-pdp-matched-comparison)
cd experiments/f_exp
../.venv/bin/python exp_f1b_matched.py     # matched comparison (F1b)
../.venv/bin/python exp_f1c_toy.py         # toy certification cell (F1c)
../.venv/bin/python exp_f1c_cnf.py         # p=1021 ladder (F1c)
../.venv/bin/python exp_f1c_toy_supplement.py
../.venv/bin/python exp_f1c_p1021_supplement.py
cd ../.. && .venv/bin/python tools/audit_verify.py   # 201 PASS / 0 FAIL
```

The p=1021 certificate additionally requires the uncapped proof run
(`cadical --binary=false --checkproof=1` on the emitted CNF; ~25 min) and
drat-trim (~19 min on the 777 MB proof).
