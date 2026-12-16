# Intrinsic height-four sections on an explicit elliptic K3

Frozen before witness search. Follow-up to [#7004](https://github.com/isogeny-labs/crypto/pull/7004). This study isolates a coordinate-input solver for the height-four affine slice. The larger lattice, second-fibration and Semaev comparison in [#7687](https://github.com/isogeny-labs/crypto/pull/7687) has its own protocol.

## Fixed model and inputs

Start from `y² = x³ + (t² − (t²+t+1)²)x + (t²+t+1)²`. Base-change along `z² = t² + 1`. Use the coordinate `w` with `t=(w²−1)/(2w)` and `z=(w²+1)/(2w)`, then set `s=w−1`. Write `U=2w`, `T=w²−1`, and `F=T²+TU+U²`. The short Weierstrass coefficients are `A=T²U²−F²` and `B=U²F²`. Require an exact squarefree discriminant of degree 24. The fixed fields are 13 and 29. Require a nonsingular odd prime-order fibre at `s=0` of order greater than 3. Enumerate every finite coordinate target on it. The identity lies outside the affine height-four slice. A failed premise fails its fixture without replacement. The two explicit sections are `(0,UF)` and `(U²,U²(w²+1))`. They and their negatives serve as planted controls. All inputs are deterministic.

## Search and acceptance

For each target pin `x₀,y₀` and write `X=x₀+x₁s+⋯+x₄s⁴`. The unique formal square root of `X³+AX+B` through `y₀` supplies coefficients `yᵢ`. The candidate enumerates `x₁,x₂,x₃` and treats `y₇` as an affine polynomial in `x₄`. When it vanishes identically, use `y₈`, whose quadratic coefficient is nonzero away from a flex because `y₀≠0`. Recheck degree-six `Y` by exact polynomial equality. The reference enumerates all `x₁,…,x₄` and applies the same equality. Abort on any missing planted witness, any mismatch of complete coefficient sets, or any failed re-evaluation. The comparison counts triples, prefix evaluations, survivors checked and reference tuples, with no wall-time or speed claim. Record misses and the number of `y₇` linear, inconsistent and quadratic cases. Run the same exact panel twice and compare bytes.

The input scope is the explicit Weierstrass model above. The instrument does not assume a minimal-model conversion for the rank-nine pencil from #7004 or a solver for heights six and eight. Sources used for the geometric premises are [Schütt–Shioda](https://arxiv.org/abs/0907.0298), §§7.12, 11.8 and 12.1, and the bounded-height system in the [#7004 report](../smoothness_k3_20261206/README.md). KB unavailable, as the MCP was absent and the repository wrapper found no executable.
