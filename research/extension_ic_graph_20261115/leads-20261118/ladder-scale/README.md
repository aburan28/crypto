# ladder-scale (cube-root goal 4)

Extend the counted graph extension-IC ladder past p1009 to measure the total
exponent and the distance to matched rho at larger ℓ.

- `MOD_L_WIDTH_AUDIT.md` — round 1. The task's named precondition: a static
  mod-ℓ width audit of the `l1c1-cost` pipeline. Establishes the ℓ-width law,
  the per-site integer-overflow bounds, the cost-model width-correctness, and a
  staged cap-lift plan (p1511/p1777 need only the guard lifted; p2027 needs one
  identity-preserving reduce-before-add at `l1c1_cost.rs:750`; the ladder is
  reachable to p ≤ 2027 before ℓ exceeds u64). Count-only, local, no EKS.

Next rounds (not in this PR): Step A reruns the counted ladder at p1511/p1777;
Step B applies the line-750 fix and extends to p2027. Each carries a resume
checkpoint, a benchmark record, and the §5a distance to the matched rho band.

All quantitative statements `[pcc:unverified]`.
