# Genus-3 HECDLP: affine-(2,2,2) transfer, coverage measurements and a group-level reduction (the isogeny on points is open)

> **Scope correction, 2026-12-04 (red-team review `RED_TEAM.md`, recorded as `ERRATA.md` E3).** Read every
> "75.8%" and "coverage" figure below as: *of prime-order curves whose septic `f` is irreducible over `F_p`
> (Frobenius a 7-cycle on the Weierstrass points, about two thirds of prime-order curves), the fraction with at
> least one affine-type kernel whose codomain the label function reports as a plane-quartic Jacobian over `F_p`.*
> The other third (cycle type (5,3)) has no rational `(2,2,2)` kernel. The "18.6% to 75.8% lift" compares different
> populations and is withdrawn. Nothing here is constructive: no isogeny on points, no quartic model, no transfer was run.
> The earlier title said "constructive 75.8% transfer"; that wording is retracted. `[pcc:unverified]`

Started 2026-12-02 (Claude Code, branch `aburan28/zen-curie-krcrbw`, draft PR
#6501). Standing: research note; every empirical number `[pcc:unverified]`.
Public/toy scope only; **no speed claim, no breakthrough claim**.

## One-paragraph statement

The lab can already build, over `F_p`, the **plane-quartic model** `X` of the
codomain `B = J(C)/K` of an affine-type `(2,2,2)`-isogeny from a genus-3
hyperelliptic Jacobian, and measured that **≈75.8 %** of prime-order genus-3
curves have a kernel `K` whose `B` is a genuine `F_p` plane-quartic Jacobian
(vs ≈18.6 % for Smith's classical pair-type route). What is missing — and what
this lead attacks — is the **isogeny on points**: taking an actual class
`D ∈ J(C)(F_p)` to `Φ(D) ∈ Jac(X)(F_p)` as a divisor Diem's `Õ(p)` line sieve
can consume. Without it the 75.8 % is about *codomains*, not a usable transfer.

## What this round delivers

1. **`THEORY.md`** — the **two-point reduction** (`[theorem]`): solving
   `D_2 = [k]D_1` in a prime-order `G` needs `Φ` evaluated on only **two**
   classes (because `gcd(#K, r) = gcd(8, r) = 1`), localising the open problem to
   *"represent `D + K` as an effective divisor on `X`"*. Two concrete evaluation
   routes (A theta-coordinate isogeny; B geometric correspondence) with
   load-bearing assumptions, kill criteria, and the ~24 % twist boundary.
2. **`PROTOCOL.md`** — the controlled-experiment freeze: gates G1–G6, pre-registered
   predictions P1 (grounding, now) and P2 (transport, next), and the decision rule.
3. **`src/` + P1 run** — independent, pure-Python re-computation of the
   lab's `p = 47` example: point counts, genus-3 charpoly, `#J`, primality, and
   `#Jac(X) = #J`. All P1 numbers independently recomputed and checked `[pcc:unverified]`.

## Verified P1 result (`data/verify_p47.json`, `reports/run_p47.log`)

Independently recomputed, from scratch (no flint/sympy, exact integer arithmetic):

- `#C(F_47), #C(F_47^2), #C(F_47^3) = 41, 2267, 103469`
- genus-3 L-key `(-e1, e2, -e3) = (-7, 53, -375)`; **`#J(F_47) = 90523`, prime** —
  matches the lab's published value and `P_J`.
- `#X(F_47), #X(F_47^2) = 41, 2267` (match `C`); `#X(F_47^3)` by `x`-fibre root
  counting confirms `#Jac(X)(F_47) = #J(F_47) = 90523` (= `P_X = P_J`).

So the transfer **target** is confirmed sound: a prime-order plane-quartic DL
isogenous to the original genus-3 HECDLP. The remaining open step (P2) is the
evaluation map `Φ` on the two target classes.

## Lean proof of the reduction (`lean/`)

The group-theoretic content of Prop 1 is kernel-checked against Mathlib in
`lean/TwoPointReduction.lean`. A hom whose kernel is `m`-torsion is
injective on a subgroup whose element orders are coprime to `m`. For two
elements of that subgroup, `d₂ = k • d₁ ↔ φ d₂ = k • φ d₁`, and `#φ(G) = #G`.
The genus-3 case is `m = 2` with `#G` odd. `tools/lean/proof-gate.sh` gives
PASS on 7 theorems using only `propext`, `Classical.choice` and `Quot.sound`
(`lean/RECEIPT.md`). The geometric inputs (the isogeny is defined over `F_p`,
maps rational points to rational points, and has kernel inside `J[2]`) are
hypotheses, not proved; see the fidelity table in `lean/PROOF_MAP.md`.
Standing `[pcc:unverified]`.

pcc claim `PCC-20261202-e9c501` (`kind: theorem`, `claim_type: data`) binds
both genus-3 endpoints by statement hash and pins `lean/PROOF_MAP.md` and
`lean/RECEIPT.md` by SHA-256. It becomes citable as `[pcc:ID]` once the
`sign` job on `main` has signed its verdict; until then, cite it as
`[pcc:unverified]`. The general laws are proposed upstream as
`CryptoLean.Group.KernelTransport` in crypto-lean PR #49.

## Files

```
THEORY.md       reduction + routes + kill criteria (the intellectual content)
PROTOCOL.md     frozen gates G1–G6, predictions P1/P2, decision rule
src/            historical pure-Python P1 harness (ff.py, charpoly.py,
                verify_p47.py); kept as evidence, not a reference tool
                (AGENTS.md "Implementation language: no Python")
validation/     independent native (Rust) replay of P1 and its report
REPORT.md/.typ/.pdf  round-1 report with figures (research-visuals)
figures/        plotting source, plotted data, SVG and PNG
data/           verify_p47.json
reports/        run_p47.log
lean/           TwoPointReduction.lean, PROOF_MAP.md (gate fields, fidelity),
                RECEIPT.md + receipt/ (proof-gate PASS, axiom audit)
```

## Reproduce

Record of reference, the native replay (Rust, no dependencies; about 50 s):

```
cd validation/p1-native-replay && cargo build --release
./target/release/p1-native-replay --repo <crypto checkout> \
    --commit 84f87b88d1680fcdd802cb4e92a515f1dacd43b8 --out <path>.json
```

Historical Python run (kept as evidence; see `ERRATA.md` E1):
`python3 src/verify_p47.py`.

Report and figures: `figures/make_figures.py` (layout only, reads
`data/verify_p47.json`), then render `REPORT.typ` with Typst.

## Native chi_18 evaluator and larger-p census (goal item 3)

`native/chi18/` (Rust, no dependencies) ports the chi_18 twist-label evaluator of `research/g3_affine_twist_20261121`.
Gates G1, G2, G4 and G5 pass on all recorded rows; an independent replay by a validator agent (G3,
`validation/CHI18_REPLAY.md`) reproduces all 1680 recorded evaluations. A frozen census
(`native/PROTOCOL_CHI18_CENSUS.md`) labelled 1000 prime-order curves at ten primes `53 <= p <= 97`: Jacobian fraction
`r = 0.495 [0.473, 0.517]`; at least one usable kernel on 736/1000 = 0.736 [0.708, 0.762], overlapping the earlier
0.758 figure. Report: `REPORT_CHI18.md` / `REPORT_CHI18.pdf`. The label uses `kappa_p = chi_p(-1)`, an extrapolation
above `p = 47`. Everything `[pcc:unverified]`; no isogeny on points, no speed claim.

## Prior art reused (all `[pcc:unverified]`)

- `research/g3_affine_twist_20261121` — `χ_18` twist labels; 75.8 % coverage.
- `research/g3_affine_isogeny_20261123` — explicit `F_p` quartic **model** (the
  "Next: isogeny on points" this lead picks up).
- `research/g3_transfer_gates_20261120` — affine vs pair kernel taxonomy.
- `docs/notes/hyperelliptic-isogeny-hecdlp-20261126` (workspace) — exponent map.

## Next (P2)

Implement the chosen route (A or B) at toy `p`, evaluate `Φ(D_1), Φ(D_2)` on `X`,
and brute-force the image DL to confirm `[k]Φ(D_1) = Φ(D_2)` against the planted
`k` (gate G3), with the Smith pair-type positive control (G4).
