# Prime-field best-lead run specs — dispatch card (2026-12-10)

**Date:** 2026-12-10
**Tracking PR:** https://github.com/isogeny-labs/crypto/pull/7688
**Status:** frozen, dispatch-ready specs; **no experiment was run in this card.**
**Standing:** every figure, threshold and reading below is `[pcc:unverified]`.
No benchmark, leaderboard, security, speed or complexity claim is made here.
Authorized scope: public benchmark / toy synthetic targets only.

## Why this card exists

Owner request: *"pull the exact run spec for the profiling step and the
host-blocked D(8,3) spec, open it as a task."* This card assembles the two
frozen run specs for the **current best live prime-field ECDLP lead** so a
host-capable session can dispatch either one without re-deriving parameters,
thresholds or decision rules. Nothing here is re-derived — each spec is
transcribed from the cited frozen source.

## Bottom line (what "best lead" means)

As of the 2026-11-26 cross-repo synthesis (updated 2026-12-04) and the
2026-12-09 thesaurus, **no index-calculus arm beats matched negation-map
Pollard rho on an ordinary prime-order `E(F_p)`** at any tested size (~12–44
bits), and no ordinary-curve arm has a measured or sealed cost exponent below
`1/2`.

- The only **measured sub-rho** result is the supersingular `r | p+1`,
  embedding-degree-2 MOV-transfer **positive control** (ws#107) — provably
  non-transferring to ordinary curves (crypto-lean#40, 6 Lean theorems). It is
  the lab's detector-works control, not a lead on the target class.
- The best **live lead on ordinary curves** is the **PKM / radical-symmetric
  divisor tower solving-degree question** (Tier-I rank 1,
  `workspace:reports/Prime field index calculus leads.md`): does the F4/Gröbner
  solving degree `D(m,t)` plateau or grow as the Kummer/isogeny tower height `t`
  grows? Every sub-√p claim reduces to this. Current state is **leaning toward
  closure** (uncollapsed ladders grow ≥+1 per `t`-step; the degree-flat
  presentations collapse base-poly degree and are closed as asymptotic routes).

The two specs below are the decisive next measurements for that lead.

---

## Spec A — lead-1 F4 profiling (cheap, decisive; do this first)

**Source:** `workspace:docs/notes/prime-field-lead-assessment-20261121.md`,
lead 1 and "Single highest-value next step"; instrument via the `profile` and
`optlevel` skills; LFD theory in `isogeny-labs/lfd-summation-systems`.

**Thesis.** One kernel — F4 `solver_F_p_multiply-adds` (~5e8–5e9 per run) — is the
universal wall behind every falsified algebraic arm. Two independent causes can
make it big, with opposite fixes: a forced **solving degree** (algebraic: the
Macaulay matrix is intrinsically huge) or low **machine attainment**
(implementation: ops run far below peak). Separate them before investing.

**Run (local, hours, no large host):**

1. Build the native solver: `cargo build --release --bin ca-icx` (cryptanalysis
   `suite/`), per the repo's Rust-first rule. Do not prototype in Sage/Python.
2. Construct one PKM `m = 3` decomposition system on a frozen 20-bit toy rung
   (`fp20`); pin its exact ICV1 from the registry / exhaustive-ground-truth set
   (`docs/ic/STANDARD_PANEL.md`), not by hand. Fix the protocol hash and freeze
   seeds before outcomes (`docs/experiment-seeds.md`).
3. Solve with the in-house F4 and record **(a)** the exact integer terminating
   solving degree `D` at which F4 stops, and **(b)** the Macaulay matrix
   dimensions (rows × cols) and nonzero count.
4. **Axis 1 — solving degree (the decisive axis):** compare `D` to the LFD /
   last-fall-degree bound for this exact summation system
   (`lfd-summation-systems`; read it off the theory, do not re-derive). Over
   `F_p` the field equation `x^p − x` has degree `p`, so last-fall machinery does
   not port directly — the controlling invariant is the **degree of regularity of
   the affine Semaev ideal** (`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
   §3.2–3.3). Report `D` vs the theoretical minimum.
5. **Axis 2 — roofline:** run the identical solve under `perf stat` (and `ncu` if
   a GPU path is used) for % of peak, compute- vs memory-bound classification;
   and compute a reference-solver op-count (block-Wiedemann / sparse-FGLM / GBLA /
   M4GB) on the **byte-identical Macaulay matrix**.

**Decision (kill rule from the assessment note, lead 1):** if the solving
degree already equals the LFD/`d_reg` bound **and** the solver is `>50%` of peak
on a block-Wiedemann/sparse path → the wall is fundamental for this formulation;
skip to Spec B (only the exponent can help). Otherwise the ~5e9-op wall is an
implementation gap: fixable now, and a force-multiplier across every algebraic
arm.

**Why first.** It is cheap and forks the entire next phase. Report the two signs
(the `D_reg(t)` trend vs the LFD bound, and the %-peak) — a result is declared
only from a measured Macaulay rank profile with a polytope-matched null, never
from the solving degree alone (ACTIVE.md current goal, standing constraint).

---

## Spec B — host-blocked D(8,3) / corrected sparse-PKM relation-finder panel

**Sources:** `workspace:docs/notes/parallel-lead-chase-20261204/HOST_DISPATCH_HANDOFF.md`
(cell 1), and `research/prime_leads_chase_20261113/CONTINUATION_PROTOCOL.md`
(Panel A, the decisive test; the D(8,3) closure is now a parallel degree
diagnostic only).

**Standing caveat (do not overclaim).** The whole-solve dense-entropy charge
(2026-11-18) **withdrew** the optimistic `E ≈ 0.43` that `D(8,3)=9` would imply.
So cell 1 funds the **degree question only** (`D(8,3)=9` SURVIVE vs `≥10` KILL for
PKM `m≥8`); it is **not** a rho-beating arm. The decisive end-to-end test is
Panel A, with the whole single-target call floor charged.

### B.1 — Panel A: corrected sparse PKM relation-finder (priority 1, decisive)

Load-bearing quantity: fix arity `m = 8`, factor-base size `B`, and let the
complete charged work of one sparse solver invocation scale as `c(B) = B^(γ+o(1))`.
With `B = p^β` and the optimistic all-output single-target model
`W_all(p,B) = max(1, p/B^7)·c(B) + B^2`:

```
γ ≤ 2:  E_all = 2/(9−γ)
γ ≥ 2:  E_all = γ/7
```

so the optimistic model beats exponent `1/2` only if **`γ < 7/2`**. If a solver
returns at most one useful relation per invocation, the gate tightens to `γ < 3`.

**Frozen panel.** Growing primes with `2^t | p−1`, `B = 2^t`, ratios `log_B p`
bracketing 7, 8, 9 (ratio 7 = optimistic whole-batch boundary; 8 = one-output vs
all-output; 9 = keeps naturally unsatisfiable targets). Start at the smallest
native-replayable cells; require two held-out larger `t` before fitting a slope.

Per cell: construct curve / prime subgroup / Kummer base / target from public
data after the protocol hash is fixed; use natural `R = aP + bQ` targets with the
answer hidden; keep satisfiable **and** unsatisfiable natural targets (planted
decompositions are interface controls only, never in the fit); run the strongest
pinned sparse external solver **and** an independently checked native
implementation on byte-identical polynomial inputs; record every sparse matrix
dimension and nonzero count, arithmetic work, round degree, wall/CPU, peak RSS,
cap/censoring, invocation count, extracted decompositions, distinct useful rows,
rank increment; **charge** factor-base generation, target masks, signs, rejected
candidates, witness extraction, relation filtering, linear algebra, and final
`[x]P = Q` verification; compare the complete projection with a protocol-matched
rho reference in the same counted unit (§5a GAE band `{0, 0.1, 1}`).

**Decision rule (CONTINUATION_PROTOCOL.md §A3):**
- **ADVANCE:** all correctness/replay controls pass; the two largest uncensored
  held-out sizes contain natural positive solves; useful-output rank recorded;
  and the **upper** confidence bound for complete per-call work has **`γ < 3.5`**
  in the optimistic all-output model. (A full attack claim additionally needs the
  projected exponent below the matched rho bound.)
- **KILL this sparse mechanism at measured scale:** the **lower** confidence bound
  has **`γ ≥ 3.5`**, or output/rank/setup charges force total exponent ≥ `1/2` on
  the preregistered family.
- **INCONCLUSIVE:** top cells censor, natural positives absent, source replay
  fails, or the interval straddles the gate.

Prerequisite (unchanged): recover and pin the missing L1 closure source named by
the manifest (or an independently checked replacement); preserve exact generator,
solver, curve, subgroup, target and factor-base identities.

### B.2 — D(8,3) degree-9 PC closure (parallel diagnostic, not decisive)

Cell 1 of `HOST_DISPATCH_HANDOFF.md`: isolab-eks, **32 vCPU / 192–256 GiB Spot**;
stop at level-9 complete **or** OOM. Certifies `D(8,3)=9` (SURVIVE) vs `≥10`
(KILL) for the PKM `m≥8` degree question. Exact system-generation / closure /
`msolve` / `isolab submit` commands, memory basis and decision rules:
`workspace:docs/notes/parallel-lead-chase-20261204/evidence/H-pkm-m8-divisor-tower-hostblocked/HOST_BLOCKED_SPECS.md`.
Run only as a parallel diagnostic after source recovery; it must not substitute
for Panel A.

### Pre-dispatch checklist (lab standing rules, for every isolab-eks cell)

In order: (1) commit + push the exact source/spec (the `check-experiment-git`
gate); (2) `scripts/checkpoint.sh init`, then push `.resume/RESUME.md` to S3 (run
launchers are refused until this succeeds); (3) open a `bench.record/v1`
(`python3 tools/benchrec.py init …`); (4) submit with `--verify-commit
--verify-s3-sha`; (5) re-pull pinned curve facts from `ecdb` (`ECDB_TOKEN` from
secret `ecdb/api`) rather than trusting frozen copies; (6) land the replay
certificate + validator report + matched-rho §5a band for the validation gate.
CAS/Sage/native cells have no isolab path — run on a host that has the tool, then
bring the artifact back for replay.

---

## Dispatch order

1. **Spec A** (local, hours) — forks the program: fundamental solving-degree cost
   vs fixable implementation gap.
2. **Spec B.1 — Panel A** (host, `≥` the native-replayable cells; then isolab-eks
   for held-out `t`) — the decisive end-to-end `γ`-gate.
3. **Spec B.2 — D(8,3)** (isolab-eks, 192–256 GiB) — parallel degree diagnostic.

If Spec A reports a fundamental solving-degree cost (`D` at the LFD bound, solver
`>50%` peak), Spec A alone already narrows the program and Panel A becomes the
exponent test that must carry it.

## Sources assembled

- `workspace:reports/Prime field index calculus leads.md` (2026-11-26, upd. 2026-12-04)
- `workspace:docs/notes/prime-field-lead-assessment-20261121.md` (lead 1; single highest-value step)
- `workspace:docs/notes/parallel-lead-chase-20261204/HOST_DISPATCH_HANDOFF.md` (cells; cell 1 D(8,3))
- `crypto:research/prime_leads_chase_20261113/CONTINUATION_PROTOCOL.md` (Panel A; γ gate)
- `crypto:docs/ic/STANDARD_PANEL.md` (P-alias → ICV1 registry)
- `workspace:docs/ic-thesaurus/prime-field.md` (canonical status, through 2026-12-09)

Every empirical figure cited above is `[pcc:unverified]`.
