# Higher-genus index calculus: rational support audit (run 2)

Status: elementary representation correctness note, not an algorithmic improvement. Follow-up to merged PRs #6206 and #6221. Read the main charter and previous asymptotic regime audit. A bounded search of 12 related PRs was performed; no duplicate of this specific note was identified.

## Literature context
Diem, *Index calculus with double large prime variation for curves of small genus with cyclic class group*, https://arxiv.org/abs/math/0606607 : the expected soft-O(q^(2-2/g)) theorem is for fixed g >= 2, bounded-degree plane models, cyclic degree-zero class groups. The hypotheses are not established for the toy curves below. Cantor, *Computing in the Jacobian of a hyperelliptic curve*, https://doi.org/10.1090/S0025-5718-1987-0866101-0 : original computational Jacobian arithmetic reference (bibliographic record and abstract inspected). Falcone and Filippone, *Mumford representation and Riemann-Roch space of a divisor on a hyperelliptic curve*, https://doi.org/10.1007/s12095-024-00713-2 (2024), section 1 and Remark 1: unique reduced representative in the odd-degree model with rational Weierstrass point at infinity. The 2024 work concerns Riemann–Roch spaces and codes, not a new index calculus complexity result.

## Proven observation
A rational Jacobian class can have a reduced divisor with no rational affine point in its support. Over F_3 let u=x^2+1 and let f=u*h be squarefree of degree 2g+1. For the smooth projective model C:y^2=f(x), take the two geometric branch points (i,0),(-i,0), where i^2=-1 in F_9. Their sum is Frobenius invariant and is a single degree-two closed point Q. The divisor Q-2O is rational. The geometric points are distinct Weierstrass points and are not hyperelliptic conjugates of one another (each is fixed by the involution). Hence this divisor is reduced for g>=2, with Mumford pair (u,0). By uniqueness it is nonzero and has no alternative reduced representative supported entirely on rational points. The principal divisor of u is 2Q-4O, so the class has order two. This is a representation example only; it says nothing about membership in a cryptographic prime-order subgroup or existence of longer non-reduced representations.

## Exact synthetic validation
For genera 2,3,4,5 respectively, choose h=x^3+x+1, x^5+1, x^7+1, x^9+x. Local Python/SymPy modular polynomial checks returned:
| g | deg f | gcd(f,f') | f mod u |
|---|---:|---|---|
|2|5|1|0|
|3|7|1|0|
|4|9|1|0|
|5|11|1|0|

u evaluated at 0,1,2 gives 1,2,2 modulo 3, so u is irreducible. Reproduction: in SymPy set x=symbols('x'), u=Poly(x**2+1,x,modulus=3); for each listed h construct f=u*Poly(h,x,modulus=3) and compute gcd(f,f.diff()), f.rem(u), f.degree(). These are the checks actually executed, not a group arithmetic benchmark. Rust was not installed locally.

## Negative result and limitations
Rationality and degree-one support are different properties, even at each of the four fixed genera. Do not infer a split-support representation merely from rational Mumford coefficients. This is a standard consequence of divisor theory, not a new theorem about index calculus complexity, and the special order-two examples do not demonstrate the behavior of generic divisor classes. No conjecture, new speedup, target-specific attack, key computation or CI result claimed. Source inspection was limited to the Diem and Cantor abstracts and the relevant section of Falcone–Filippone. No deployed curve or real key used.
