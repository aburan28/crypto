# Generating-pair probability: small and large invariant factors

This checks one input to Section 6.4 of the pinned
[Kaarelson v2 preprint](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf).
It does not verify the other success events, oracle coverage, solver cost, or
a finite cube-root crossover.

Write `G ≅ Z/n₁ × Z/n₂` with `n₂ | n₁`, `N=|G|≤2p`, and
`L=ceil(log₂ p)`. The theorem's size condition with `m≥2` implies
`p≥300²`, so `G` is nontrivial by Hasse's bound. The standard prime-by-prime
generating-pair count used by the paper gives, for independent uniform pairs
in `G²`,

`Pr(generate G) ≥ (6/π²) φ(n₂)/n₂`.

The probability is no smaller than one third of that bound after conditioning
both independent points to be nonidentity: replace either identity in a
generating pair by the other element. Every resulting nonidentity generating
pair has at most three preimages, counting itself. The paper's point sampler
is uniform among nonidentity affine points, so its looser factor `1/16` is
safe for this comparison.

The paper uses the denominator `e^γ ln L + 3`. The small-argument handling
can be stated explicitly:

* If `1≤n₂≤15`, direct enumeration gives `n₂/φ(n₂)≤3` (equality at 6 and
  12; `φ(1)=1`). Since `L>1`, this is below `e^γ ln L+3`.
* If `n₂≥16`, then `ln ln n₂>1`. The
  [Rosser–Schoenfeld totient bound](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9)
  in the preprint gives `n₂/φ(n₂)≤e^γ ln ln n₂+3/(ln ln n₂)`. As
  `n₂²≤N≤2p`, we have `ln n₂≤L` for this input range, so the first term is
  at most `e^γ ln L` and the second at most 3.

Consequently the preprint's stated looser generation lower bound
`σ_gen ≥ (6/π²)/(16(e^γ ln L+3))` is consistent with these cases. The
finite check can be reproduced with Python's integer `gcd` over `1..15`;
the analytic inequality and group-generation count are used as cited
mathematical inputs, not independently formalized here.
