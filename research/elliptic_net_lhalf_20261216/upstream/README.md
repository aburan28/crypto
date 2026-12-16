# Elliptic Curve Discrete Logarithms in L[1/2] Time

**Kaiyi Zhang · Tsinghua University**
16 December 2026 · Research preprint · Version 1 · 37 pages

[Paper](paper.pdf) · [TeX](build/main.tex) · [Proof guide](proof-guide.md) · [中文导读](GUIDE.zh.md) · [Release downloads](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1) · [Citation](CITATION.cff)

Given points $P,Q$ on a smooth elliptic curve over an explicitly presented finite field $\mathbb F_q$, find the least $x\ge 0$ with $[x]P=Q$, or determine that no such $x$ exists. A second output format includes the order of $P$ even when the search fails. The input supplies neither the order nor a factorization. The results cover prime and extension fields, including characteristics two and three.

## Two theorems and their evidence

| Result | Worst-case time on one deterministic tape | Evidence |
| --- | --- | --- |
| Theorem 1.1 | $L_q[1/2,c]$ for some absolute $c>0$ | The [earlier Lean 4 proof](https://github.com/kzoacn/math/releases/tag/ec-dlog-lean-v1) covers the complete machine. See the [specification](../../lean/ec-dlog-lean/certified/ECSolve/Specification.lean) and [theorems](../../lean/ec-dlog-lean/certified/ECSolve/Verification.lean). |
| Theorem 1.2 | $L_q[1/2,\sqrt{12}]$ | Mathematical proof in Sections 3–10 and Appendix A. The [Lean supplements](../../lean/ec-dlog-sqrt12/) check specific implications under explicit hypotheses. The full algorithm with this constant has no end-to-end Lean verification. |

The second algorithm isolates a solution by summing elliptic-net weights over spheres of digit vectors. It reduces these sums to lattice Gaussian sums. Once the fixed polynomials have been evaluated at an interpolation node, the head can finish the numerical work there without returning to the long coefficient arrays.

The [earlier sphere preprint](../A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/) proposed the same leading constant on multiple tapes. Here we prove the time bound for a single head and retain the dense arrays. The two papers have different space bounds. Section 1.3 discusses other approaches and the scope of the comparison. All time estimates are asymptotic.

## Reading and reproducing the work

- [English proof guide](proof-guide.md) and [中文导读](GUIDE.zh.md) explain how to follow the derivation. The [interactive comparison](https://github.com/kzoacn/math/releases/download/ec-dlog-sqrt12-v1/cost-guide.html) is a standalone HTML file in Chinese. Download it and open it locally.
- [Seven groups of checks](../../experiments/ec-dlog-sqrt12/) compare selected algebraic and numerical calculations with independent evaluations. They do not constitute a working implementation of the full algorithm.
- [Reproduction instructions](../../scripts/ec-dlog-sqrt12/) cover the paper, finite tests, Lean checks and archive generation. The [standalone supplement](https://github.com/kzoacn/math/releases/download/ec-dlog-sqrt12-v1/proof-checks.zip) contains the two new proofs, a comparison with the public specification, checks and logs.
- The [pdfLaTeX ZIP](https://github.com/kzoacn/math/releases/download/ec-dlog-sqrt12-v1/hexagon-source.zip) contains 14 files at the archive root. Its entry point is `main.tex`. [File checksums](SHA256SUMS.txt) cover this directory.

## Provenance and license

Kaiyi Zhang set the research objective. OpenAI Codex contributed substantially to the algorithm design, mathematical arguments, formalization, experiments and writing. This preprint is primarily AI-generated. As of this version, no part has been both checked and understood by a human. Independent review is welcome.

The paper, TeX and accompanying notes are licensed under [CC BY 4.0](../../LICENSES/CC-BY-4.0.txt). Code and Lean sources use the [MIT license](../../lean/ec-dlog-sqrt12/LICENSE).
