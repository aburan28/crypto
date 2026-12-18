# ECDLP and changes of mathematical representation

The elliptic-curve discrete-logarithm problem (ECDLP) asks for the scalar $k$ modulo $r$ given a generator $G$ of a subgroup of order $r$ and the point $Q=[k]G$. This note records how to evaluate public claims that a change of representation makes that problem easier.

## What transfers from the Erdős proof

The unit-distance proof preserves an exact relation, $z\overline z=1$. It changes the setting so that many more differences satisfy the relation, then counts how often those differences occur in finite point sets. For ECDLP, the relation to preserve is $Q=[k]G$, including the meaning of $k$ modulo $r$. The analogue of the counting step is a justified end-to-end complexity bound.

The analogy has a limit. A counterexample to Erdős's conjecture only needed a favorable family of point sets. A claim about a named curve must specify which inputs from the curve it covers. A result for a restricted family or a different curve has a different scope.

[OpenAI's unit-distance proof overview](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [NIST elliptic-curve domain parameters](https://csrc.nist.gov/pubs/sp/800/186/final)

## What a change of coordinates establishes

Suppose $\phi$ is a bijection from the subgroup to a set of new labels. Transport the group law by defining $\phi(P)\star\phi(R)=\phi(P+R)$. It follows by induction that $\phi([k]G)=[k]_\star\phi(G)$, where the right side means repeated application of the transported law. Because $\phi$ is injective, the original and transported equations have the same scalar solutions.

That establishes equivalence. If both translations are efficient, an algorithm in either representation also solves the equivalent problem in the other, up to translation costs. To show an improvement, a public argument must identify which step becomes cheaper and account for encoding, preprocessing, memory, per-instance work, and success probability. Shoup's generic-group lower bound provides a baseline under its stated model. It applies to algorithms that see group elements as opaque encodings and use the group operation. It is not a lower bound on every algorithm that can inspect actual point representations.

[Shoup, Lower Bounds for Discrete Logarithms and Related Problems](https://www.shoup.net/papers/dlbounds1.pdf)

## Questions for tracking public claims

- [ ] Identify the exact curve, subgroup, and input distribution the claim covers.
- [ ] Check the proof that the new formulation preserves the scalar equation and covers the claimed inputs.
- [ ] Record the cost model, preprocessing, per-instance time, memory, and success probability.
- [ ] Distinguish a reported weakening from a demonstrated result at deployed parameter sizes.
- [ ] Require separate evidence for P-384 or an argument that explicitly justifies how the result scales to it.

Schneier reported that a source told him P-256 was broken. The joint ONCD, NSA, and CISA statement confirms private disclosures affecting some cryptography in use. These sources leave the method, costs, and model attribution open.

[Schneier's report](https://www.schneier.com/blog/archives/2026/12/nsa-urging-transition-to-post-quantum-cryptography.html) · [Joint agency statement](https://www.nsa.gov/Press-Room/Press-Releases-Statements/Press-Release-View/Article/4662453/joint-statement-from-oncd-nsa-and-cisa-on-recent-advances-in-cryptographic-and/)
