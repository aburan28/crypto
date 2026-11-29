# Fixed-sum pair-curve geometry: deterministic check protocol

Frozen 2026-11-29 before running the checker. This is a public-toy algebraic check, not a solver benchmark or an asymptotic claim. [pcc:unverified]

## Sources and question

The previous symmetric pair lift and cap screen are in `research/projective_pairlift_f4_20261129/{PROTOCOL,RESULTS}.md` and `research/projective_pairlift_cap_20261129/RESULTS.md`. Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004), https://eprint.iacr.org/2004/031, supplies the summation-polynomial construction; its PDF returned HTTP 403 in this runtime. Petit, Kosters and Messeng, *Algebraic Approaches for the Elliptic Curve Discrete Logarithm Problem over Prime Fields* (PKC 2016), §§2–3, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf, explicitly separates low-degree map presentation from the still unresolved Gröbner complexity. The Stacks Project, §53.8, https://stacks.math.columbia.edu/tag/0BY6, supplies genus terminology. The repository KB wrapper had no executable and no KB MCP tool was loaded. No prior-art absence or novelty claim is made.

Question: does a fixed-sum `S3` pair admit a rational projective parameter in the generic target case? Use the existing explicit `S3` formula and the elliptic group law to derive a map from `E` to its `(2,2)` zero locus, a rational inverse on a dense chart, and the identity/2-torsion degenerations. Then state what the map does and does not imply for a cold no-preprocessing PDP oracle.

## Deterministic finite validation

- Primary public toy curve: `E/F_769: y²=x³+2x+5`. Enumerate all affine points in lexicographic `(x,y)` order; choose the first non-2-torsion point `G`, set `Q=G`, and compare the projective zero set of bihomogenized `S3(x1,x2,x(Q))` over `P¹(F_769)^2` with `{(x(P),x(Q-P)):P∈E(F_769)}`. Check bijection, including both infinity boundary points, and check that the two partial derivatives never vanish together at a zero. No sampling or random stream is used.
- On the same curve, set `Q=O` and check that the projective zero set is the diagonal, while `S3(x1,x2,∞)=(x1-x2)²` in affine coordinates.
- Degenerate public toy curve: `E/F_101: y²=x³+2x+3`, `T=(-1,0)` (verify the curve is nonsingular and T has order 2). Check the polynomial identity `S3(x1,x2,-1)=((x1+1)(x2+1)-f'(-1))²` over `F_101`, and compare its projective zero set with the image of `P↦(x(P),x(T-P))`. Count pair-image multiplicities. This distinguishes a doubled rational graph from the generic genus-one curve.
- Preserve the full checker source and JSON output. On failure exit nonzero; do not alter fixtures or retry with selected targets. The result is algebraic validation on two small fields only. Solver rank, relation collection and per-attempt cost are outside this check.
