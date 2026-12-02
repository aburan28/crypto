# Genus-3 affine-(2,2,2) transfer: round-1 report

Study `research/g3_affine_isogeny_points_20261202`, 2026-12-02. PDF:
[`REPORT.pdf`](REPORT.pdf) (source [`REPORT.typ`](REPORT.typ)). Standing of every
number: `[pcc:unverified]`. Scope: one public toy instance at `p = 47` and one
group-theoretic lemma; no cryptographic-size statement and no measured speed.

## What round 1 established

| Component | Result | Evidence |
|:--|:--|:--|
| P1 point counts (exact computation) | For the lab's published `p = 47` example (hyperelliptic `C: y^2 = f(x)`, genus 3, and the plane quartic `X` from an affine-type `(2,2,2)` kernel): `N_k = 41, 2267, 103469` for `k = 1, 2, 3` on both curves; L-key `(-7, 53, -375)`; `#J(C)(F_47) = #Jac(X)(F_47) = 90523`, prime; `P_X = P_J`. | `data/verify_p47.json`, `reports/run_p47.log`; independent native replay below |
| Two-point reduction (Prop 1), kernel-checked | Kernel of `φ` in the 2-torsion and `#G` odd ⇒ `d₂ = k•d₁ ↔ φ d₂ = k•φ d₁` and `#φ(G) = #G`; the logarithm transfers given `φ` at `d₁, d₂` only. | `lean/TwoPointReduction.lean`; proof gate PASS, 7 theorems, standard axioms only (`lean/RECEIPT.md`) |
| pcc claim | `PCC-20261202-e9c501` binds both genus-3 endpoints by statement hash and pins `lean/PROOF_MAP.md`, `lean/RECEIPT.md`. Local `pcc verify` exit 0. Not yet verified: the `sign` job on `main` has no `PCC_SIGNING_KEY`. | `pcc/claims/PCC-20261202-e9c501.json`; PRs #6521, #6529 |
| Library upstream | `CryptoLean.Group.KernelTransport` in crypto-lean (kernel `m`-torsion, orders coprime to `m`), beside the reverse-map `CoprimeTransport.dlog_transport_iff`. | aburan28/crypto-lean PR #49 (open); local library gate PASS, 1835 theorems, 0 failing |

## Figure 1: point counts

![P1 point counts](figures/p1_point_counts.svg)

Recorded projective point counts `N_k` of `C` and `X` over `F_{47^k}` (log
scale, `p^k + 1` as reference), and the derived power sums
`s_k = p^k + 1 - N_k = 7, -57, 355`, identical for both curves and inside the
derived Weil bound `±6 p^{k/2}`. Values: `figures/p1_point_counts.data.json`,
read from `data/verify_p47.json`. Exact counts, so no sampling interval applies.

## Figure 2: pipeline status

![Pipeline status](figures/pipeline.svg)

Green: exact computation (P1). Blue: kernel-checked in Lean. Grey: literature
(Diem's line sieve on plane quartics, heuristic exponent 1, asymptotic in
`q ≫ d`). Dashed orange: open. The evaluation of `Φ` on points (P2) is open and
was not pursued in this session.

## Independent replay of P1

Verdict **REPRODUCED** `[pcc:unverified]`
([`validation/P1_REPLAY.md`](validation/P1_REPLAY.md)). The lab's validator
agent wrote a standalone Rust binary (`validation/p1-native-replay/`, no
dependencies, independent of `src/`). It recomputes `#C` and `#X` over
`F_{47^k}` by two methods each and gets `41, 2267, 103469` for `k = 1, 2, 3`,
plus `4881515` at `k = 4`, the value the L-polynomial predicts. It also
confirms the L-key, `#J = #Jac(X) = 90523` (prime), `P_X = P_J`, the Weil
bound, that `f` is squarefree and that `X` is smooth. Negative controls (one
coefficient changed in `f`, one in `X`) change every count. Result: 50 checks,
50 PASS, 49.8 s on 4 threads; the producer's rerun of the same binary passes
the same 50 checks in 47.5 s. One provenance finding, F1: the committed log
and JSON of the Python run disagree on one flag because the JSON was edited
after the run. No value is affected; see [`ERRATA.md`](ERRATA.md), entry E1.

## Scope, assumptions and limits

- One curve pair at `p = 47`. The 75.8% coverage figure in `THEORY.md` is the
  earlier study's measurement at `p ≤ 47`, not re-measured here.
- The Lean statement assumes the geometric inputs: `Φ` is an `F_p`-isogeny of
  Jacobians, maps `J(F_p)` into `B(F_p)`, and has kernel inside `J[2]`.
- The exponent comparison (rho 3/2, GTTD 4/3, plane-quartic line sieve 1) is
  literature and asymptotic, not measured at toy size.
- The producer's P1 harness (`src/*.py`) is pure Python, which AGENTS.md
  "Implementation language: no Python" does not allow for research results. It
  stays unchanged as historical evidence; the native replay is the record of
  reference for P1.

## Remaining dependency and next step

The transfer is usable on an instance only once `Φ` can be evaluated on the two
target classes as effective divisors on `X` (P2, gates G3/G4 in
`PROTOCOL.md`); that step is open. Claim `PCC-20261202-e9c501` reaches verified
standing once `PCC_SIGNING_KEY` is configured for the `sign` job, and
crypto-lean PR #49 lands once CI can run on that account. Until then the
claim is cited as `[pcc:unverified]`.
