# Summation polynomial point splitting

## Scope
Review published summation polynomial identities and point-splitting formulations; compare their mathematical assumptions and limitations using small synthetic examples.

## Evidence requirements
- Cite original papers and distinguish theorems from heuristics.
- Use reproducible small synthetic examples; no production keys or deployed targets.
- Record negative results and limitations.
- Do not claim a breakthrough without independent verification.

## Run log
Initial charter; no experimental results yet.

### 2026-11-30: Rational lift versus algebraic-closure identity

**Status:** established mathematical caveat; exact toy counterexample, not a new attack or performance result.

Semaev's summation-polynomial construction describes zero-sum configurations over an algebraic closure. A zero with coordinates in the base field does not by itself establish that the corresponding points are rational over that field. This distinction matters when comparing an algebraic identity with a group-law assertion. Karabina's binary-curve paper separately discusses the use of auxiliary variables and the trade-off between degree and variable count; its setting is not evidence for an unconditional prime-field speedup.

**Exact counterexample.** Consider the nonsingular teaching curve E: y^2 = x^3+x+1 over F_5. Its discriminant is -16(4+27) = 4 modulo 5. The standard third summation polynomial for y^2=x^3+ax+b is

```
S3(u,v,w) = (u-v)^2*w^2
             - 2*((u+v)*(u*v+a)+2*b)*w
             + (u*v-a)^2-4*b*(u+v).
```

For a=b=1 and u=v=w=1 this evaluates to -20, hence zero modulo 5. But the curve equation at x=1 requires y^2=3, and the squares in F_5 are {0,1,4}. Thus none of the three coordinates lifts to a rational point, even though the summation identity vanishes. Over the quadratic extension a point with x=1 exists; its tangent slope is 4/(2y), and the doubling formula gives x(2P)=1. Since P is not the identity and 2P=P would imply P=O, it follows that 2P=-P. This supplies the algebraic-closure witness.

**Proof of the limited positive statement.** If all specified coordinates already lift to rational affine points on a short Weierstrass curve in odd characteristic, every geometric point with those coordinates has y equal to one of the rational square roots (including y=0). Consequently the algebraic-closure existential statement for a summation polynomial is also a rational existential statement for that tuple. This does not select a particular sign or establish that any specified subgroup or additional condition is met.

**Negative result / scope.** Base-field polynomial zeros alone are not certificates of rational group-law relations. The example has repeated coordinates and is only a correctness illustration, not a prevalence estimate, an implementation benchmark, or evidence that any cryptographic curve is weakened. No software experiment was run; all arithmetic above is exact and manually checkable. No complexity claim follows.

**References**
- Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*, IACR ePrint 2004/031, https://eprint.iacr.org/2004/031 (abstract and bibliographic record checked; PDF access returned HTTP 403).
- Koray Karabina, *Point Decomposition Problem in Binary Elliptic Curves*, 2015, https://arxiv.org/abs/1504.02347 (author text checked).
- *Complexity bounds on Semaev's naive index calculus method for ECDLP*, https://doi.org/10.1515/jmc-2019-0029 (definition and algebraic-closure convention).
