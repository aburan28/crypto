# Point splitting: rational symmetric coefficients need not lift to rational coordinates

Date: 2026-11-30. Follow-up to #6204, #6210, #6243 and #6267; charter: research/hourly/point-splitting.md. The main-branch charter and separate fiber-multiplicity note were read; #6204 and #6267 were confirmed merged. Bounded related-PR searches included point splitting, sign, symmetric/nonsplit, and symmetric/discriminant terms. This is not an exhaustive novelty search.

## Proven correctness caveat

In odd characteristic, the symmetric coefficient map (u,v) -> (s,r)=(u+v,uv) has a base-field preimage exactly when T^2-sT+r splits over that field. This is immediate from Vieta's identities; the discriminant s^2-4r is a square (including zero) exactly in the split case. In particular a rational point on a symmetric quotient need not be the image of a rational ordered tuple. This concerns the abscissas themselves, before any elliptic-curve ordinate or sign condition, and is distinct from the charter's earlier rational-ordinate example.

On the teaching curve E: y^2=x^3+x over F_7 (discriminant 6 mod 7), Semaev's S3 formula with A=1, B=0 is

    S3(u,v,t)=(u-v)^2*t^2-2*(u+v)*(uv+1)*t+(uv-1)^2.

As a polynomial identity it equals H(u+v,uv,t), where

    H(s,r,t)=(s^2-4r)*t^2-2*s*(r+1)*t+(r-1)^2.

At (s,r,t)=(0,2,1), H=-7=0 mod 7, and t=1 is the abscissa of the rational point (1,3). However the required quadratic T^2+2 has no F_7 root: its discriminant is 6, not in {0,1,2,4}. There is no rational ordered pair (u,v) with these symmetric coordinates. Over the algebraic closure the quadratic does split, and the polynomial identity still holds.

**Negative result:** replacing ordered coordinates with unrestricted base-field symmetric coefficients is not automatically equivalent on rational solution sets. This example does not contradict the published use of symmetries with additional constraints, establish a general impossibility theorem, or imply any complexity improvement.

## Executed synthetic checks

Python exact arithmetic enumerated all 49 coefficient pairs for each t in {1,3,5}, each with nonzero square curve right-hand side. For each of the 147 cases, direct enumeration of all 49 ordered pairs independently agreed with the discriminant prediction for the preimage cardinality. For each existing preimage the original S3 value agreed with H. Among H=0 coefficient pairs the counts were:

| t | No rational preimage | One ordered preimage | Two ordered preimages |
|---|---:|---:|---:|
| 1 | 3 | 2 | 2 |
| 3 | 4 | 0 | 3 |
| 5 | 4 | 0 | 3 |
| Total | 11 | 2 | 8 |

These are exact finite counts on one tiny teaching curve, not estimates for larger fields or factor-base systems. An ordered preimage in this table is only an abscissa pair, not a certificate of rational curve points or of a group relation. The witness quadratic was separately checked at every field element. Rust was not installed; no new executable source is added. No CI or performance benchmark was run.

## Original literature and limitations

- Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004), Theorem 1, https://eprint.iacr.org/2004/031 ; author-posted HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (formula and symmetry checked).
- Yun-Ju Huang, Christophe Petit, Naoyuki Shinohara and Tsuyoshi Takagi, *Improvement of FPPR method to solve ECDLP*, Pacific Journal of Mathematics for Industry 7, article 1 (2015), https://doi.org/10.1186/s40736-015-0012-6 (publisher HTML, Sections 1 and 2.4: symmetric variables in binary extension-field setting, not a prime-field speedup theorem).

This is an elementary representation-correctness audit, not a claim of new mathematical discovery. No conjectures or untested algorithmic ideas are advanced. Generic frequency, subgroup effects, solving degree and performance are untested. No deployed curves or real keys were used.
