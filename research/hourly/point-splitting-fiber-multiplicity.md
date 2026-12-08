# Point splitting: fiber multiplicity is not hypersurface singularity

Follow-up to #6204, #6210, #6243; charter: research/hourly/point-splitting.md. All three earlier PRs were confirmed merged and the current main-branch charter read. A bounded related-PR search returned nine results, including the original charter; it is not a comprehensive novelty search.

## Proven correctness distinction

For the nonsingular teaching curve E: y^2=x^3+x over F_7, its discriminant is -64 = 6 mod 7. Use Semaev's standard S3 formula (A=1, B=0):

S(u,v,t)=(u-v)^2*t^2-2*(u+v)*(u*v+1)*t+(u*v-1)^2.

Fix u=0,v=1. Then S(0,1,t)=(t-1)^2. The specialized auxiliary-variable polynomial has a double root at t=1, with derivative zero there. Yet the full gradient of S at (0,1,1) is (-8,0,0), or (6,0,0) modulo 7, hence the ambient affine hypersurface is nonsingular at that point by the Jacobian criterion. The degree does not drop in this specialization.

The point (0,0) has order two, while (1,3) lies on the curve since 3^2=2 mod 7. These are teaching-curve coordinates only. Repeated roots of a specialized fiber and singularities of the ambient hypersurface are distinct notions; neither should be inferred solely from the other in this example. In particular, the implication from repeated fiber root to ambient singularity is false. This is distinct from earlier finite-root loss under degree drop and from rational-lift existence.

## Executed synthetic validation

Python/SymPy exact arithmetic, with the formula above, evaluated all seven t values, obtaining [1,0,1,4,2,2,4] modulo 7. Symbolic differentiation gave the gradient [6,0,0] modulo 7. Both assertions passed. The factorization was independently displayed by SymPy. Rust was not present in the local environment. No solver code, performance benchmark, real key or deployed target was involved.

## Literature and scope

- Igor Semaev, Summation polynomials and the discrete logarithm problem on elliptic curves (2004), Theorem 1 and Section 2, https://eprint.iacr.org/2004/031 ; author-posted full-text HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (formula and theorem checked).
- Koray Karabina, Point Decomposition Problem in Binary Elliptic Curves (2015), https://arxiv.org/abs/1504.02347 (abstract checked; auxiliary-variable motivation in binary setting).
- Complexity bounds on Semaev's naive index calculus method for ECDLP, https://doi.org/10.1515/jmc-2019-0029 (recursive resultant definition checked in publisher HTML).

The counterexample is an elementary independent derivation, not a claimed novel theorem or algorithmic improvement. No conjectures or asymptotic claims are advanced. It uses a torsion point and does not establish generic behavior or prevalence. No repository CI was run.
