# Higher-genus index calculus: asymptotic regime audit (run 1)

Status: literature-based mathematical note, not a new algorithm or benchmark.

## Prior work and scope

Read the charter merged in PR #6206 on main. Its run log contains no previous results. A bounded PR search for "higher genus" returned existing implementation, cover and transfer investigations; this note does not repeat those investigations. The scope is a defensive interpretation of published bounds, not a solver or target-specific parameter study.

## Published results (theorem statements, as reported by authors)

- Diem, *Index calculus with double large prime variation for curves of small genus with cyclic class group* (2006), https://arxiv.org/abs/math/0606607 : for fixed genus g >= 2, a nonsingular curve over F_q given by a bounded-degree plane model and with cyclic degree-zero class group admits expected soft-O(q^(2-2/g)) time. This is an asymptotic upper bound, not a lower bound or a concrete security estimate.
- Gaudry, Thomé, Thériault, Diem, *A double large prime variation for small genus hyperelliptic index calculus* (2007), https://doi.org/10.1090/S0025-5718-06-01900-4 : earlier fixed-genus result for g >= 3 in the restricted imaginary Weierstrass/cyclic Jacobian setting. Do not conflate the rigorous restricted variant with the heuristic analysis of a different variant.
- Diem, *On the discrete logarithm problem for plane curves* (2012), https://doi.org/10.5802/jtnb.815 : an expected soft-O(q) bound for nonhyperelliptic genus-three curves given by plane quartics. The more general plane-degree statement has hypotheses on the plane model and existence of a completely split line section; genus alone does not establish those hypotheses.
- Enge, Gaudry, Thomé, *An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves* (2009), https://arxiv.org/abs/0905.2177 : heuristic subexponential complexity for specified families with degrees low relative to genus and base field size not growing too rapidly relative to genus. It is not a fixed-genus theorem.
- Recent context: Barbulescu, Barcau, Pasol, Turcas (2026), https://arxiv.org/abs/2601.17142 : density of positive Mordell–Weil rank for genus-two Jacobians over Q, with quantum-cryptography implications. This is not a classical finite-field index calculus complexity improvement. Bounded search, not an exhaustive claim of novelty or absence.

## Derived observation (proof by substitution; not an independent proof of the cited theorems)

For fixed g, the Weil bounds give (sqrt(q)-1)^(2g) <= N = #J(F_q) <= (sqrt(q)+1)^(2g). Hence log N = g log q + O_g(q^(-1/2)), and a bound polynomial in q with fixed positive exponent remains exponential in log N. The soft-O notation hides logarithmic factors, not an asymptotic transition to subexponential time. In particular, the fixed-genus theorem applies to genera 2, 3, 4, 5 under its stated hypotheses, whereas the growing-genus L(1/3) family result cannot be inferred for any of those fixed genera by substituting g into its exponent. A genus-three plane quartic result is model-specific, not a theorem about all genus-three curves.

## Evidence labels and limitations

- Established: published theorem statements under their own hypotheses.
- Derived: asymptotic regime distinction above.
- Negative inference: no generic fixed-genus subexponential conclusion follows from the cited growing-genus theorem.
- Unverified: concrete costs, constants, finite-size behavior and applicability to specific curve families. No new conjecture or performance claim.
- Source inspection: author abstracts/publisher article metadata and available theorem excerpt; not a full proof audit. No code, experiments, CI or key computations executed.
- Future literature notes should record the curve model, field, group hypotheses, asymptotic variable, and proof/heuristic status separately.
