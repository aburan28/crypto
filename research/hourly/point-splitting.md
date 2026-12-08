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


### 2026-11-30: Projective boundary of the affine split (follow-up to #6210)

**Proven correctness limitation.** A specialized resultant with its original degree convention is not in general equivalent to existence of a finite common root. This is distinct from the rational-lift issue: every external coordinate in the example below has rational lifts.

On the nonsingular teaching curve E: y^2=x^3+x+1 over F_5, take the external tuple (0,0,2,2). Both P=(0,1) and Q=(2,1) are on E. The tuple has a zero-sum witness (P,-P,Q,-Q), so S4 vanishes by Semaev's defining property. But the two affine S3 equations for the split (0,0)|(2,2) specialize to

    S3(0,0,t) = t+1,
    S3(2,2,t) = t+3   (mod 5).

Their finite roots are respectively 4 and 2; they share no root even over an algebraic closure. Their degree-two homogenizations are U V + V^2 and U V + 3 V^2, and share [U:V]=[1:0]. The generic degree-two resultant therefore specializes to zero, while the resultant recomputed at actual degree one is 2 modulo 5. This is not a contradiction: the degree convention differs. At the group-law level, the given split joins two cancelling pairs through the identity point, which has no finite x-coordinate.

**Exact arithmetic check (executed in JavaScript):** for t=0,1,2,3,4, the two S3 values were respectively (1,3),(2,4),(3,0),(4,1),(0,2). Zero common finite roots. The discriminant is 4 mod 5 and both curve right-hand sides are 1 mod 5. The proof of no geometric finite root follows from subtracting the two linear equations, independent of enumeration.

**Negative result and limits:** The naive affine split does not preserve all valid external coordinate tuples under specialization. This example is deliberately degenerate, not a frequency estimate, a cryptanalytic speedup, a new attack, or a claim about the correctness of Semaev's original resultant theorem. No real keys or deployed curves, no solver implementation, and no performance benchmarks. No conjectures are advanced.

**References:** Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*, 2004, Theorem 1, https://eprint.iacr.org/2004/031 ; author-posted text (Section 2 and Theorem 1 checked) https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves . Koray Karabina, *Point Decomposition Problem in Binary Elliptic Curves*, https://arxiv.org/abs/1504.02347 (abstract checked; binary setting and auxiliary-variable motivation only). See also https://doi.org/10.1515/jmc-2019-0029 (recursive resultant definition checked in publisher HTML). The projective-boundary argument above is an elementary independent derivation.
