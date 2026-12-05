# A Deterministic Subexponential-time Algorithm for the Discrete Logarithm Problem

Shuchang Liu, Bingsheng Zhang, and Kui Ren. Cryptology ePrint Archive, paper 2026/3020. The archived manuscript is dated 23 November 2026 and was submitted to ePrint on 24 November 2026. [ePrint record](https://eprint.iacr.org/2026/3020) · [Archived PDF](eprint-2026-3020.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Statement and scope

Assuming the Cauchy–Hermite Boolean tensor contraction construction in OpenAI's Appendix D, Theorem 1.1 gives a deterministic worst-case time bound of $2^{O(b/\sqrt{\log\log b})}$ and space bound of $2^{O(b/(\log b)^{1/4})}$, where $b=\lceil\log_2 p\rceil$. The theorem covers prime-order elliptic curves over $\mathbb{F}_p$ for $p>3$ and the multiplicative group $\mathbb{F}_p^*$, including subgroup membership for an arbitrary base.

Section 3 studies affine-interval factor bases with deterministic coverage. Sections 4 and 5 use exact counting and terminal-preserving tensor contraction to recover and certify relations. The Prime31 summation-polynomial study tracks its own exact empty-target query and cold setup costs. [Prime31 study](../../prime31_summation_compression_20261122/README.md)

## Archived copy

The PDF is the supplied 25-page manuscript, preserved byte for byte. Its SHA-256 is `a3dce4f9939394d74dc1b273408d09c3e47586bb0a80fb0264a0d5a990fc1023`.


## December 4, 2026: concrete-cost critique and proposed independent audit

Ajitesh Saroha, *The Deterministic Discrete-Logarithm Algorithm of Liu, Zhang and Ren Is Slower than Exhaustive Search below a Tower Bound: A Parameter Fix, and an Extension to Every Elliptic Curve* (title abbreviated), [ePrint 2026/3145](https://eprint.iacr.org/2026/3145), received December 1 and approved December 4. The [original paper](https://eprint.iacr.org/2026/3020) was received November 24 and revised December 3. This is a new source for the previously archived paper (#5284), not a new algorithm claimed by this repository.

The critique's abstract reports an unconditional lower bound for the specified certification-query enumeration, independent of the assumed contraction construction. It attributes the very late onset of the recursion to fixed precision constants. It also reports a memory lower bound over a wide range of input lengths. The author's proposed parameter correction and generalization to non-prime-order curves remain distinct from the negative cost assessment; no practical security impact is demonstrated in the abstract. The original asymptotic theorem is conditional, and the December 3 abstract retains that condition. A claim of asymptotic subexponential behavior is not a concrete cost estimate. [pcc:unverified]

Evidence boundary: both primary ePrint metadata and abstracts inspected; full critique PDF and mirror returned unavailable, and the December 3 full revision was not compared. The lower bound is an author claim, not independently checked. In particular, the chronology does not establish that the critique applies unchanged to the December 3 revision. No hardware results are reported in the accessible abstracts. This source is not evidence for the unrelated P-256 rumor.

### Proposed defensive proof audit (unexecuted)

Question: does the critique's lower bound still apply to the exact December 3 specification, including its certification procedure, or did the revision change a premise? Treat the two manuscript versions separately. Do not infer that a finite-range cost objection refutes an asymptotic theorem.

- Acquire the December 1 critique and the November 24 / December 3 versions of the original manuscript. Record canonical IDs, hashes, exact theorem and equation locations and publication dates. Compare the assumptions and distinguish explicit enumeration from costs merely used in an upper-bound proof.
- Independently review the negative cost derivation with symbolic inequalities, not a discrete-log implementation. Use abstract bit-length fixtures 20, 32, 64, 128, 256, 384 and 521; no production keys, target points or key-recovery experiments. Baselines: the stated exhaustive-search cost and conventional square-root group-operation cost, with units kept separate from bit operations. Track proof assumptions, enumeration lower bounds, memory bounds, and any unpriced setup costs; do not convert abstract terms into hardware timings.
- Acceptance: an independent reviewer can reproduce the stated lower-bound inequality from the pinned manuscript versions and identify every assumption. A changed enumeration rule, incorrect inequality or mismatch of cost units falsifies the corresponding finite-range inference. Unavailable full text or ambiguous definitions are inconclusive. Record results only after review; no PCC claim or measured performance row.
- Resources: one reviewer, estimated two to four hours after obtaining the manuscripts, no allocated compute. No executable benchmark is needed for the proposed source-level audit.

Prior art: the existing archive above, the linked Prime31 study, and the November 7 [atlas survey](../../prime_field_lead_assessment_20261107/atlas_survey.md) (hashed-factor-base tensor lead and exact-contraction cost caveats). The live KB MCP and local wrapper were unavailable; the atlas snapshot and repository search are fallback only. Exact-ID and author searches of crypto code and all-state PRs found no matching critique; incomplete historical coverage remains. Source-to-lead mapping: ePrint 2026/3145 -> this note, [PR #6861](https://github.com/isogeny-labs/crypto/pull/6861); predecessor #5284. No experimental or claim admission requested.

The next step is manuscript acquisition and independent source-level verification, not improving or implementing the proposed DLP construction.
