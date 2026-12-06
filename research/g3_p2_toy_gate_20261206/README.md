# g3_p2_toy_gate (current goal: genus-3 HECDLP breakthrough, O5/P2)

The open obstruction O5 (`research/g3_affine_isogeny_points_20261202/OBSTRUCTION.md`):
evaluate the `(2,2,2)` isogeny `Φ: J(C) → B = Jac(X)` on the two target classes
as concrete divisors on the plane quartic `X`, then solve the image DL — the
"isogeny on points" (P2) that the group-level Prop 1 does not supply.

- `PROTOCOL.md` — round 1: the fake-resistant **gate design + protocol**
  (analytical, local, no run). Defines the homomorphism-on-G fake (the trivial
  `Φ|_G: D↦D+K`, no `X`-divisor), the gate that forces a concrete `X`-divisor
  checked by `Jac(X)`'s own group law on inputs outside `G` (realisation,
  kernel, additivity, degree/pairing, order, end-to-end DL), the separation
  argument, and the native round-2 implementation plan.

Authorized scope: toy/synthetic genus-3 curves at tiny `p` only; academic
cryptanalysis of the owner's pinned research goal; no operational target. New
directory; does not edit the owning lane. All statements `[pcc:unverified]`.
