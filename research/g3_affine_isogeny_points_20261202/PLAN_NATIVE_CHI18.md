# Plan: native Rust port of the chi_18 twist-label evaluator (goal item 3)

2026-12-03. A plan only; nothing here is implemented or measured. Standing `[pcc:unverified]`.

## What item 3 needs

The question is how often an affine-type `(2,2,2)` codomain of a prime-order genus-3 Jacobian is a plane-quartic
Jacobian over `F_p` rather than its twist, at `p` above the earlier `p ≤ 47`. That is the label
`s = chi(-1) * chi(f(t)) * chi(S_L)` of `research/g3_affine_twist_20261121/RESULTS.md`. It does not need the
explicit quartic model (`research/g3_affine_isogeny_20261123`), which is the expensive theta and descent part.

## What exists

| Piece | Where | Size | Language |
|:--|:--|:--|:--|
| Field tower `F_p[z]/(f)`, quadratic and quartic extensions, Tonelli-Shanks | `fpeval.py` classes `Kb`, `Quad`, `Tower` | about 150 lines | Python, no flint |
| Frozen formula `S_L` as a polynomial in 28 fourth roots, for the 64 kernels | `derive.py` output, `formulas/` | data file | JSON |
| Label evaluation, Lagrangian bookkeeping | `fpeval.py`, `run.py` | about 270 + 150 lines | Python |
| Positive control (Smith pair type, trigonal maps) | `smith.py` | Python | needs a decision, see risks |
| Prime-order curve generation, `#J` from point counts | `run.py`, `../g3_transfer_gates_20261120/census.py` | Python | Python |

## Work packages (Rust, no dependencies, one crate under `research/<study>/native/`)

1. **Field tower.** `F_p` for `p < 2^31` in `u64`; `F_p[z]/(f)` of degree 7; the quadratic and quartic towers;
   Frobenius and square-root tests. Check against the Python tower on random elements (exported test vectors).
2. **Curve and group order.** Random monic irreducible septic over `F_p`; `#C` over `F_p, F_{p^2}, F_{p^3}` by a
   native counter; Frobenius polynomial; prime `#J`. Reuse the replay crate's counting
   (`validation/p1-native-replay`) rather than a new counter.
3. **Kernels.** The two `F_p`-stable affine-type Lagrangians from the Frobenius action on the 8 labelled roots.
4. **Formula evaluation.** Load the frozen `S_L` data; evaluate over the tower; check the value lies in `F_p`
   (a gate the Python run already used) and take its Legendre symbol.
5. **Controls.** Reproduce the earlier labels exactly on the 311 kernels of `g3_affine_isogeny_20261123` (those
   were cross-checked against point counts of the explicit quartic), then run the Smith pair-type control.

## Gates (frozen before data)

- G1: native labels equal the recorded Python labels on all recorded `p ≤ 47` rows, every row.
- G2: `S_L` lies in `F_p` for every Frobenius-stable kernel (as in the Python run).
- G3: replay by an independent implementation of the same label (a second agent, no sight of the first).
- G4: A/A: two seeds on the same `p` give overlapping intervals; the label does not depend on the choice of
  fourth roots, `zeta8`, or labelling.
- Decision: a change in the twist-only fraction is reported with a Wilson interval per `p`; nothing is claimed
  without G1 to G4.

## Cost

About 1000 lines of Rust. Runtime is likely seconds per kernel in Rust at `p` near 10^3, against about 1 s for the
Python run at `p ≈ 47`. The tower degree is 28 (7 times 4), so multiplications cost about 28^2 field operations.
Expected wall time for a few thousand curves at `p ≈ 10^3 .. 10^4`: hours on one core. An estimate only.

## Risks and open points

- The frozen formula depends on `kappa_p`, a per-prime constant calibrated by Smith's pair-type control
  (`RESULTS.md`, calibration section). The calibration needs the Smith construction, whose solver is Python;
  either port it or replace the calibration by a derivation of `kappa_p` (open).
- The earlier study's labels are `[pcc:unverified]` and agreed with point counts only on 311 kernels at `p ≤ 47`.
- Sample sizes: at a prime-order density near `1/(3 ln p)` per random septic, a few thousand curves per prime need
  a few hundred thousand septics; the earlier census reached 100 per prime.
- Python is not an acceptable final path (AGENTS.md). The Python run stays as historical evidence.
- Nothing in this plan evaluates an isogeny on points or constructs a quartic model.

## Decision for the owner

Approve the port (suggested order: packages 1, 2, 4, then 5 and 3), or keep item 3 blocked.
