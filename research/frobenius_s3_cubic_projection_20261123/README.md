# Cubic trace multipliers for the binary S3 selector

At field degree 23, cubic Frobenius-equivariant trace multipliers span the 13-dimensional left kernel of the normalized two-coordinate equation at every nonzero sum, for both tested Frobenius subspaces. At field degrees 47, 71, and 79 the entire cubic multiplier space has pointwise rank 4, while the left kernels have dimensions 25, 37, and 41. The unrestricted result follows from spectral block ranks and a span certificate in both subspaces at each size. [pcc:unverified]

| Field degree | Selector dimension | Cubic equivariant space | Pointwise rank | Full left-kernel dimension |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 3 | 6 | 5 | 5 |
| 23 | 11 | 35 | 13 | 13 |
| 47 | 23 | 50 | 4 | 25 |

## Construction

Let \(\tau(u)=u^2\) on \(K=\mathbb F_{2^n}\). For each tested field, take \(U=\ker g(\tau)\), where \(g\) is one of the two odd-degree factors of \((z^n+1)/(z+1)\) over \(\mathbb F_2\). Write \(k=\dim U=(n-1)/2\). The verifier checks that \(U\) is trace zero and totally isotropic under the trace pairing, so \(U^\perp=U+\mathbb F_2\). The Frobenius coordinate functions are \(Z_i(s)=s^{2^i}\) for \(0\le i<k\). Moore invertibility makes them a basis for linear coordinate functions over \(K\). Products with distinct indices give a basis for the filtered polynomial functions, since squares reduce to linear forms. Frobenius equivariance restricts their coefficients to \(\mathbb F_2\).

A multiplier \(\alpha\) annihilates the unknown \(x\) in \(x^2+sx=p(s)\) exactly when \(\sqrt\alpha+s\alpha\in U^\perp\). The symbolic calculation squares this expression and applies \(g(\tau)(\tau+1)\). It uses the function-ring reductions \(Z_i^2=Z_{i+1}\) and \(Z_{k-1}^2=\sum_{i<k}g_iZ_i\). The resulting matrix has 232 columns at degree 23 and 2,048 columns at degree 47. Construction uses these polynomial coordinates without enumerating the elements of \(U\). The field-arithmetic check independently verifies the multiplier condition at every evaluated representative. [pcc:unverified]

For \(s\ne0\), the kernel of \(x\mapsto x^2+sx\) on \(U\) is \(\{0,s\}\), so the left kernel has dimension \(n-k+1\). The pointwise rank is constant on each Frobenius orbit by equivariance. At 7 and 23 bits the verifier visits every nonzero orbit. At 47 bits it samples 128 nonzero sums per subspace and checks the following symbolic certificate over the entire function space. [pcc:unverified]

## Span certificate at 47 bits

Write \(\alpha_0=1\) and, for \(1\le r\le3\),

\[
\alpha_r(s)=\sum_{j=0}^{r-1} Z_{-j}(s)\prod_{i=1}^{r-j-1}Z_i(s),
\qquad Z_i(s)=\tau^i(s).
\]

The script forms the span of each \(\alpha_r\) multiplied by the Frobenius-invariant scalar functions of degree at most \(3-r\). A Frobenius-invariant scalar takes values in \(\mathbb F_2\). For both 47-bit factors, this span has dimension 50 and equals the entire equivariant cubic space. At every sum its evaluations are therefore in the span of four values. [pcc:unverified]

For the lower bound on rank, \(T_s(a)=\sqrt a+sa\) sends \(\alpha_r(s)\) to \((\tau^r+\tau^{-r})s\) for \(r>0\) by cancellation, and sends 1 to \(1+s\). On \(U\), \(u=\tau+\tau^{-1}\) has minimal polynomial of degree 23. If a Frobenius conjugate of an eigenvalue \(\zeta\) fixes \(\zeta+\zeta^{-1}\), it sends \(\zeta\) to itself or its inverse. The powers of 2 modulo 47 have odd order 23, so inversion is excluded. The three operators are \(u,u^2,u^3+u\), which are independent on every nonzero \(s\in U\). The value \(1+s\) has trace one. This gives rank four at every nonzero sum. [pcc:unverified]

## Unrestricted cubic multipliers

The coefficient Frobenius \(\sigma\) on \(K\) has a normal basis and therefore has each \(n\)-th root of unity as an eigenvalue once after extending scalars to \(E=\mathbb F_{2^k}\). Let \(\zeta\in E\) be a root of \(g\). Write \(Q=\{2^i\bmod n:0\le i<k\}\), let \(\phi\) act on the coordinate functions, and set

\[
Y_j=\sum_{r=0}^{n-1}\zeta^{-jr}\phi^r(Z_0),\qquad j\in Q.
\]

These satisfy \(\phi(Y_j)=\zeta^jY_j\), \(Z_1=\sum_{j\in Q}\zeta^jY_j\), and \(Y_j^2=\zeta^{2j}Y_{2j}\). In the coefficient block \(\sigma=\zeta^\ell\), the squared multiplier test applies \(g(\zeta^\ell\phi)(1+\zeta^\ell\phi)\) to \(\alpha+\zeta^\ell Z_1\phi(\alpha)\). The first operator is diagonal on products of distinct \(Y_j\). A monomial's coefficient must vanish when its weight plus \(\ell\) lies outside \(Q\cup\{0\}\), where the weight is the sum of its indices modulo \(n\). For each degree-four monomial, all contributing terms add one previously absent index, and hence have the same nonzero coefficient. The verifier first solves those rows over \(\mathbb F_2\), then handles the lower-degree rows over \(E\), including repeated-index reductions. [pcc:unverified]

The blocks for \(\ell=0,1,-1\) give the three Frobenius orbit representatives. If their kernel dimensions are \(d_0,d_+,d_-\), the unrestricted binary dimension is \(d_0+k(d_++d_-)\). The two choices of \(g\) gave the same dimensions at each field degree. [pcc:unverified]

| Field degree | Block dimensions | Unrestricted dimension | Scalar-multiple dimension |
| ---: | ---: | ---: | ---: |
| 7 | 6, 6, 5 | 39 | — |
| 23 | 35, 33, 33 | 761 | 312 |
| 47 | 50, 50, 50 | 2,350 | 2,350 |
| 71 | 109, 111, 110 | 7,844 | 7,844 |
| 79 | 134, 137, 135 | 10,742 | 10,742 |

For \(k>3\), multiplying the four displayed \(\alpha_r\) by arbitrary Boolean scalars of degree at most \(3-r\) gives an admissible subspace of dimension \(\sum_{j=0}^3(4-j)\binom{k}{j}\). Indeed, the four \(\alpha_r(s)\) are independent at every nonzero sum by the argument above, which also holds at 71 and 79 bits, where the orders of 2 are 35 and 39. Any polynomial dependency would force each scalar to vanish off zero. The indicator of zero has degree \(k\), so the allowed scalar degrees exclude such a dependency. Equality of dimensions at 47, 71, and 79 bits proves this subspace is the entire cubic family. In particular, unrestricted coefficients still give only four pointwise directions. [pcc:unverified]

For each of the six subspaces at these sizes, the verifier also finds a rational target on \(y^2+xy=x^3+x^2+1\) and a nonzero sum that passes all four checks. Adding the actual normalized S3 right-hand side raises the image rank from \(k-1\) to \(k\). These false positives rule out sufficiency of the cubic projection even on the S3 target family, in the tested geometries. Higher-degree multipliers, additional target-dependent equations, and other formulations remain open. Rank coverage, the solving degree of a projected presentation, and the index-calculus exponent are separate quantities. [pcc:unverified]

## Compiled quadratic selector projection at 23 bits

For a fixed Frobenius geometry, write \(A\) for the packed row space of coefficient constraints that force \(\operatorname{Tr}(\alpha(s)(x^2+sx))=0\). For a target \(t\), let \(v_m(t)\) be the linear functional on the multiplier coefficients that returns the coefficient of \(s^m\) in \(\operatorname{Tr}(\alpha(s)p_t(s))\). A multiplier produces a selector equation of degree at most two precisely when it annihilates \(A\) and all the \(v_m(t)\) with \(|m|>2\). Compile the quotient by \(A\) once, then reduce by the high-degree functionals after specializing each target. Dualizing the images of the remaining functionals gives exactly the degree-at-most-two selector equations in the projected span. This builds the quadratic equations without forming or closing a system of quartic polynomials. The coefficient stage still uses the cubic and quartic supports in the selector variables. [pcc:unverified]

The comparison uses four shared targets, a planted target with two distinct solution sums, and eight seeded additional targets for each 23-bit factor. The unrestricted cubic multiplier space has dimension 761. The compiler uses 562 selector monomial coordinates in its coefficient stage, including the 495 high-degree coefficient functionals. It outputs 33 independent quadratic selector equations for every target. The other controls, unrestricted quadratic multipliers and equivariant cubic multipliers, give one quadratic selector equation each. Adding the controls' consequences through degree three leaves the original system's solving degree at four. [pcc:unverified]

| Presentation | Variables | First fall degree | Last fall degree | Solving degree | Columns at solving degree |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct normalized equations | 22 | 3 | 4 | 4 | 9,109 |
| Direct equations plus the 33 compiled quadratics | 22 | 3 | 3 | 3 | 1,794 |
| 33 compiled selector quadratics alone | 11 | 3 | 3 | 3 | 232 |

The direct and augmented systems have reduced basis degree zero on the 13 misses and degree two on the 13 hits. The selector-only system has reduced basis degree zero on the misses, degree one on the 11 singleton sums, and degree two on the two multiple-sum targets. For the online check, bounded closure either produces the constant 1 or yields an affine slice of at most eight assignments. Evaluation of the input quadratics validates the slice, then half trace recovers both orientations of every nonzero sum. The extraction code receives no root count or reference points, and the verifier compares its output with the independent rank-and-recovery reference. [pcc:unverified]

On this bounded-closure benchmark, the original two-coordinate extraction takes 15.30 s over the 26 targets. The compiled extraction takes 2.56 s, including 1.85 s of fixed setup across the two factors, target specialization, closure, and recovery of the original orientations. Both totals include normalization and exclude the independent reference computation. The complete toy comparison below also runs the compiled method. [pcc:unverified]

The degree reduction is for the specialized presentation at 23 bits. At 47 bits the unrestricted cubic multiplier span fails on rational targets even if all its projected equations are retained, so the quadratic subspace of that span also fails. [pcc:unverified]

## Quartic multipliers at 47 bits

For the two 47-bit subspaces, increasing the multiplier degree to four gives block dimensions 281, 281, and 283. The unrestricted dimension is 13,253, which equals \(\sum_{j=0}^4(5-j)\binom{23}{j}\), the scalar-multiple span of \(\alpha_0,\ldots,\alpha_4\). The fourth telescoping image adds \(u^4s\), so these five values are independent at every nonzero sum. The same span argument now gives pointwise rank five. Each subspace again has a rational target and a nonzero sum passing all five checks with inconsistent augmented rank. An exact projection using only target-independent trace multipliers of this form therefore requires multiplier degree at least five on these geometries. [pcc:unverified]

## Affine charts and mixed-coordinate elimination

Let a selector chart \(C\subset U\) have codimension \(r\). Extend its free Boolean coordinates by affine functions on \(U\). A degree-\(d\) multiplier on \(C\), multiplied by the indicator of \(C\), extends by zero to a global multiplier of degree at most \(d+r\). On a chart excluding zero, the unknown \(x\) may be restricted at each \(s\) to a complement of \(\langle s\rangle\), since \(x\mapsto x^2+sx\) has the same image on that complement. For a chart containing zero, the extension also requires the cancellation condition at zero. Thus a chart containing a published quartic false positive cannot reject it using only trace multipliers with \(d+r\le4\). [pcc:unverified]

The mixed-coordinate experiment uses the full Boolean equations in \(x,s\) at the two 47-bit witness targets. It first takes the degree-capped Macaulay rows and then optionally closes their span under multiplication by a single variable whenever the input row has degree below the cap. Both operations use the Boolean field equations to reduce powers. To test whether the row space separates a witness, the verifier keeps each monomial involving \(x\) as a separate column and evaluates only the pure selector terms at that witness. A row with zero \(x\)-part and nonzero evaluation separates the witness. The small built-in control has a witness separated only after closure. [pcc:unverified]

Degree-three closure completed in both 46-variable systems. Its selector-only subspace has dimension 25 and equals the span of \(f_2\), \(f_1\), and \(s_i f_1\), where \(f_j(s)=\operatorname{Tr}(\alpha_j(s)p(s))\) for \(j=1,2\). This equality was checked by taking the rank of the union of the computed and independently generated rows. Both witnesses survive. The degree-two trace multipliers already put the same 25 rows in the degree-four Macaulay selector span, whose computed dimension is 25. Hence the mixed-coordinate products give no additional selector rows there. The complete degree-four Macaulay spans leave both witnesses alive, including after setting \(s_0=1\) and \(x_0=0\) in their symmetry charts. Both degree-four closure pilots reached the time cap, so they leave the full degree-four closure question open. [pcc:unverified]

The closure verifier tracks the span of rows whose variable products have already been inserted. It initializes that span with all raw sources of nominal degree below the cap, since the raw matrix already contains their products. Before multiplying a low-degree pivot, it reduces the pivot by that span. Multiplying the remainder gives the same enlarged span, and a zero remainder requires no new products. On both degree-three witness runs the rank and the selector span agree with the repeated-product algorithm. The number of submitted rows drops from 8,602 to 6,486. In two capped degree-four runs the partial selector rank reached 272 and neither witness separated before the 360-second cap. Full degree-four closure remains open. [pcc:unverified]

## Quadratic field multiples

Write \(F=x^2+sx+p(s)\), where \(p\) is affine. Over Boolean coordinates, field squaring is linear. Consequently both \(sF=sx^2+s^2x+sp(s)\) and \(xF=x^3+sx^2+xp(s)\) are quadratic, using \(x^3=x\cdot x^2\). Their binary coordinates belong to \(V_3(F)\), since each is a linear combination of products of coordinates of \(F\) by variables. They preserve the solution set and can be generated directly as quadratics. If \(G\) is the system obtained by adjoining these coordinates, then \(V_D(G)=V_D(F)\) for \(D\ge3\) because every input row of \(G\) lies in \(V_D(F)\), which is already closed under the permitted products. The construction can still change \(V_2\). [pcc:unverified]

For the telescoping multiplier \(\alpha_r\) with \(r\ge2\), the term with \(j=0\) has a factor \(s\). Multiply \(sF\) by the remaining \(r-1\) Frobenius-linear factors. The other terms in \(\alpha_r\) have degree at most \(r-1\). This derives \(\operatorname{Tr}(\alpha_r p)\) in \(V_{r+1}(F)\) and saves one degree relative to the raw bound \(r+2\) for these consequences. The left-kernel coverage still depends on the multiplier family. [pcc:unverified]

On the same 28 seven-bit targets used for the quotient comparison, adjoining both multiples lowers the last fall degree and solving degree from three to two in all 28 cases. The first fall degree also drops from three to two. The mixed-coordinate column count at the solving degree drops from 42 to 22. With \(sF\) alone the solving degree drops on 21 targets. On the four 23-bit targets, the solving degree and last fall degree remain four, as implied by the \(V_D\) equality. This establishes a degree reduction on the seven-bit panel. A reduction at larger field sizes or in the decomposition exponent remains open. [pcc:unverified]

## Quotient coordinates

For nonzero \(s\), introduce \(w=p(s)/s^2\) in the trace-zero subspace of the coefficient field. Let \(H\) be the odd-degree half trace. The two constraints are

\[
s^2 w=p(s),\qquad sH(w)\in U.
\]

Both are bilinear in the two coordinate blocks apart from the affine right-hand side. They give an exact test for a nonzero sum. If \(x^2+sx=p(s)\), then \(w=(x/s)^2+x/s\), and \(sH(w)\) equals one of \(x,x+s\). Conversely \(H(w)^2+H(w)=w\), so the second constraint supplies a solution \(x=sH(w)\in U\) to the original equation. For a nonzero S3 target, \(p(0)\ne0\). Otherwise the original product at sum zero would be 1, and substituting into S3 would force the target abscissa to be zero. Thus the first quotient constraint excludes the zero sum. [pcc:unverified]

The degree comparisons use the same target abscissae within each pair. They omit targets admitting the diagonal \(s=0\) in the original presentation. The original presentation retains two orientations for each admissible sum and the quotient presentation gives one point per sum. A linear-image rank test determines the nonzero sums before computing the reduced basis from those points. The verifier measures closure membership of that basis. [pcc:unverified]

| Field degree | Targets | Original and quotient variables | First fall in both | Last fall in both | Solving degree in both | Columns at solving degree |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 28 | 6, 9 | 3 | 3 | 3 | 42, 130 |
| 23 | 4 | 22, 33 | 3 | 4 | 4 | 9,109, 46,938 |

At 23 bits the two planted targets have reduced basis degree two in the original presentation and one in the quotient presentation. The two refuted targets have basis degree zero in both. Degree-three closure of the quotient equations at the 47-bit witnesses still gives the same 25-dimensional selector space from the first two telescoping trace equations. Both witnesses survive. [pcc:unverified]

For both Frobenius subspaces at 23, 47, 71, and 79 bits, the verifier also constructs independent quotient values from pairs of distinct rational factor-base abscissae. Their span is the entire trace-zero subspace. A fixed linear subspace for \(w\) that covers all these rational pairs must therefore retain \(n-1\) coordinates. [pcc:unverified]

## Subspace resultant

Let \(L_U(X)=\sum_{j=0}^k c_j X^{2^j}\) be the monic subspace polynomial with roots \(U\). In these Frobenius geometries its coefficients are the binary coefficients of \(g\), so \(c_0=c_k=1\). For fixed \(s\in U\setminus\{0\}\), define \(P_s(Y)=\sum_{i=0}^{k-1}d_i(s)Y^{2^i}\) by

\[
d_{k-1}=1,\qquad d_{i-1}=c_i+d_i s^{2^i}\quad(1\le i<k).
\]

The recurrence matches every coefficient of \(P_s(X^2+sX)\) with \(L_U(X)\) except that of \(X\). Evaluating at the nonzero \(s\) matches the last coefficient. The map \(x\mapsto x^2+sx\) on \(U\) has two-element fibers, so its image has \(2^{k-1}\) distinct points. These are exactly the roots of \(P_s\). The resultant is therefore

\[
\operatorname{Res}_X(L_U(X),X^2+sX+p(s))=P_s(p(s))^2 .
\]

The unsquared value is a division-free consistency check. At \(s=0\) the correct test is \(L_U(p(0))=0\), because squaring is a permutation of \(U\). The pointwise recurrence rejects both published 47-bit quartic witness sums. [pcc:unverified]

For a fixed target, write \(p(S)\) as an affine linearized polynomial modulo \(L_U(S)\). In \(d_i\), each power of \(S\) has exponent \(\sum_{r=i+1}^{j-1}2^r\) for some \(j\le k\). Each \(p(S)^{2^i}\) reduces to at most \(k+1\) terms before multiplying. Only the terms with \(j=k\) can overrun \(2^k-1\), and their exponents are below \(2^k+2^{k-1}\). Replacing \(S^{2^k}\) by the lower terms of \(L_U\) therefore needs just one step per overrun. There are at most \(O(k^2)\) such overruns, and each contributes at most \(k\) terms. The other products contribute at most \(O(k^3)\) terms. Adding a scalar multiple of \(L_U(S)/S\), the indicator of zero on \(U\), sets the value at \(s=0\). This gives an exact polynomial with \(O(k^3)\) terms in the univariate power basis and ordinary degree below \(2^k\). [pcc:unverified]

The monomials \(S^e\) with \(0\le e<2^k\) form a basis for \(K\)-valued functions on \(U\), and those with \(\operatorname{popcount}(e)\le d\) form a basis of the degree-\(d\) Boolean filtration over \(K\). Each \(S^{2^i}\) is linear on \(U\), and the independent powers with the required popcounts have the same count as the squarefree Boolean monomials. The scalar-coordinate span over \(\mathbb F_2\) is measured separately after expanding in Boolean coordinates. [pcc:unverified]

| Field degree | Targets across both factors | Nonzero univariate terms per residual | Residual Boolean degree |
| ---: | ---: | ---: | ---: |
| 7 | 56 | 8 | 3 |
| 23 | 8 | 200 | 11 |
| 47 | 2 | 1,822 | 23 |
| 71 | 2 | 5,034 | 35 |
| 79 | 2 | 8,138 | 39 |

At 23 bits the ordinary degree is 2,047 and the Boolean expansion contains 2,047 or 2,048 nonzero monomials. The span of its binary coordinate equations is zero through degree eight and has dimensions 11, 22, and 23 in degrees nine, ten, and eleven. Those are input-row degrees. The direct, quotient, and quadratically augmented systems have measured solving degree four on the four shared first-factor targets. [pcc:unverified]

For 7 and 23 bits the independent rank-and-recovery check, pointwise recurrence, and dense polynomial GCD return the same solution sums. The dense GCD test records sparse construction, dense conversion, GCD, and isolation separately. It expands the polynomial to \(2^k\) coefficient slots at 23 bits. Scanning the recurrence also visits \(2^k\) sums. Both extraction methods have work that scales with \(2^k\). Sparse root isolation remains open. [pcc:unverified]

## Three-summand join by fixing the third point

Take signed factor-base points with abscissae in \(1+U\) and a target point \(R\) on the toy curve. For each allowed third point \(C\), compute \(W=R-C\) and solve the two-coordinate equation at \(x(W)\). The normalized unknown \(x\) is the first abscissa translated by 1. For every recovered nonzero selector sum, the half trace gives the two orientations of the same pair of abscissae. Look up their rational lifts and check \(P+Q=W\) for each possible signing. Record each unordered signed triple once per target with three distinct abscissae. An identity intermediate can only give a cancelling pair, which repeats an abscissa. [pcc:unverified]

All factor-base points lie in \(2E(K)\), so both solvers reject targets outside that subgroup up front. Membership for a finite point \(W=(t,y)\) is equivalent to \(\operatorname{Tr}(t)=1\). Doubling gives \(t=\lambda^2+\lambda+1\), hence the forward implication. For the converse, take a solution \(\lambda\) to this equation, let \(u^2=y+(\lambda+1)t\), and set \(v=(\lambda+u)u\). The curve equation at \(W\) gives \(u^4+tu^2+1=0\), so \(u\ne0\) and \((u,v)\) lies on the curve. Its double is \(W\). The two solvers share this gate and the intermediate-point calculations. The reference enumerates one signed pair point and computes its complement by group arithmetic with batched inversion. [pcc:unverified]

The image coefficients depend on the sum \(s\) alone and can be cached across targets. A fixed \(R\) and an intermediate abscissa \(t\) allow at most two different third points because \(W\) has at most two signs and \(C=R-W\) is unique for each. With \(B\) factor-base abscissae and all \(2B\) thirds allowed, an eligible target has between \(B\) and \(2B\) nonidentity intermediate abscissae. The cached recurrence must therefore visit \(\Theta(B2^k)\) selectors per target in this sliced join. The individual GCD arm constructs a sparse residual for each distinct intermediate abscissa, then materializes its dense coefficient array and isolates the common roots. [pcc:unverified]

The batch arm builds a balanced product tree of the residuals modulo \(L_U\). A single GCD of the root polynomial with \(L_U\) has exactly the union of the selector roots. To recover the intermediate labels, take the GCD of the surviving root polynomial with each child product, descending only into children with a nonconstant GCD. Because \(L_U\) is squarefree, the resulting leaf polynomials give the full root sets, including any root shared by multiple leaves. [pcc:unverified]

All four methods produced identical signed triple sets. The three resultant arms also agreed on the selector roots for every intermediate. At 7 bits the panel exhausts the finite targets and signed thirds for each subspace, and independently checks the 142 subgroup rejections by group arithmetic. At 23 bits it uses eight signed thirds per subspace and five targets, one planted and four shared with the two-coordinate comparison. Of the 80 intermediate abscissae, 47 give no selector root. Each GCD leaf constructs 200 nonzero terms and materializes 2,048 coefficient slots. The batch arm stores seven internal polynomials with 2,048 slots each per target. [pcc:unverified]

| Field degree | Targets across both factors | Verified signed triples | Direct group join | Cached recurrence | Individual dense GCD | Batch dense GCD |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 282 | 560 | 0.160 s | 0.254 s | 0.486 s | 0.415 s |
| 23 | 10 | 37 | 3.01 s | 9.62 s | 15.11 s | 3.92 s |

Totals include shared factor-base setup once per factor, intermediate construction, failed searches, and pair recovery. The scan total also includes its image cache. The supplied target and third-summand panels are fixed across arms. At 23 bits, direct arithmetic takes 0.081 s per verified triple and batched GCD takes 0.106 s. This counts triples with distinct abscissae. [pcc:unverified]

In a separate planted panel of eight intermediates per factor, the reduced 23-bit products become fully dense after combining four 200-term residuals. At 47 bits, each input has 1,822 terms and a reduced two-leaf product has 229,090 or 265,541 terms depending on the factor. The next schoolbook products would require over 52 billion coefficient pairs each. They were capped before multiplication. This measures the support of explicit product representations. A joint method that avoids forming the growing products remains open. [pcc:unverified]

## Relation rank and complete toy solves

The doubling subgroups at field degrees 7 and 23 have prime orders 71 and 4,196,903. To derive these orders, let \(a_0=2\), \(a_1=1\), and \(a_j=a_{j-1}-2a_{j-2}\), the Frobenius trace recurrence for this curve over \(\mathbb F_2\). The subgroup order is \((2^n+1-a_n)/2\). The verifier checks that a nonidentity generator has this order. On the subgroup, Frobenius acts by a scalar \(\mu\) satisfying \(\mu^2-\mu+2=0\) modulo the order. The verifier identifies the root by comparing the Frobenius image of the generator with its scalar multiple. [pcc:unverified]

Choose one signed representative per Frobenius orbit of factor-base abscissae. A point equal to the \(j\)-th Frobenius image of a representative contributes \(\mu^j\) in its column, or \(-\mu^j\) for the opposite sign. This reduces 7 columns to 1 at 7 bits and 943 columns to 41 at 23 bits. The collection target is a random known multiple of the generator. For every verified triple, accumulate its signed weights, reduce the row over the prime order, and retain a pivot only if it raises rank. After triangular back substitution, search for a triple of the challenge shifted by another known multiple of the generator. Subtract the known shift from the triple's computed logarithm. The verifier checks the resulting scalar and every recovered representative against point multiplication. [pcc:unverified]

The direct group join, the batch resultant join, and the compiled quadratic join use the same deterministic offsets, signed thirds, and challenge for each factor. At 23 bits they attain rank 41 after 18 and 16 collection attempts, with 59 and 52 verified collection triples, respectively. Three attempts across the two factors have no triples. Each solve then succeeds on its first descent attempt. The compiled join verifies every proposed selector with the exact pointwise resultant before sign recovery. It falls back to individual GCD extraction if bounded closure leaves more than eight affine candidates or times out. The measured runs have zero fallbacks and zero false positive selectors. The 7-bit direct and batch controls attain rank one and recover the challenge on each factor. [pcc:unverified]

| Field degree | Factor \(g\) encoded as an integer | Independent rows | Verified collection triples | Direct-join total | Batch-join total | Compiled-join total | Generic search |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 23 | 2,787 | 41 | 59 | 5.13 s | 6.51 s | 5.28 s | 0.32–0.33 s |
| 23 | 3,189 | 41 | 52 | 4.38 s | 5.68 s | 5.02 s | 0.25–0.28 s |

The join totals include factor-base and orbit setup, fixed compilation where used, target generation, unsuccessful searches, sign recovery, modular row reduction, back substitution, descent, and verification. The generic measurement is an independent baby-step giant-step search on the supplied challenge, including its baby-table build. The compiled join's search phase takes 4.01 s and 3.68 s, compared with 4.68 s and 3.96 s for the direct join. The fixed setup offsets that gain in the complete run on both factors. These measurements leave the asymptotic decomposition question open. [pcc:unverified]

## Sum–product linearization in a quadratic extension

Let \(K=\mathbb F_{q^2}\), \(q=2^k\), and take the factor-base abscissae in \(a+\mathbb F_q\) with \(a\notin\mathbb F_q\). For \(x_1=a+u_1\), \(x_2=a+u_2\), put \(s=u_1+u_2\) and \(p=u_1u_2\). The original product is \(z=a^2+as+p\). For a finite target abscissa \(t\) on an ordinary binary curve with coefficient \(b_E\ne0\), S3 is

\[
z^2+tz+t^2s^2+b_E=0.
\]

After substitution this equation is affine linear over \(\mathbb F_2\) in the \(2k\) binary coordinates of \(s,p\). The number of solutions is at most four, uniformly in the target. To see this, write \(a^2=Aa+B\) with \(A\ne0\) and \(t=b+ca\), with \(A,B,b,c\in\mathbb F_q\). The \(a\)-coordinate of the S3 equation has nonconstant part

\[
A(1+c^2)s^2+(b+Ac)s+cp.
\]

If \(c=0\), this gives at most two values of \(s\). For each value the constant-coordinate equation is monic quadratic in \(p\). If \(c\notin\{0,1\}\), solve the \(a\)-coordinate equation for \(p\) and substitute into the constant coordinate. The \(p^2\) term supplies a nonzero coefficient of \(s^4\), and the other terms have degree at most two. If \(c=1\), the substitution makes \(p\) affine linear in \(s\) with slope \(b+A\). The surviving coefficient of \(s^2\) is \(b^2+(b+A)^2=A^2\ne0\). These bounds hold for the affine system because the constant terms do not affect the stated leading coefficients. [pcc:unverified]

Solve the binary linear system, enumerate its at most four solutions, and recover \(u_1,u_2\) from \(U^2+sU+p=0\) in \(\mathbb F_q\). With \(s\) fixed this is another binary linear system. Rational lifting and a constant number of signed group checks give every verified pair. For a given field representation the per-target decomposition uses polynomial work in \(k\), replacing enumeration over \(2^k\) candidates. The sliced three-summand join uses \(B_0\operatorname{poly}(k)\) work with \(B_0\) abscissae in the rational factor base, by fixing each signed third point. The direct complement-lookup implementation uses \(\Theta(B_0^2)\) checks when all thirds and all signed left points are included. A fixed bound on the number of two-coordinate candidates is what changes the enumeration exponent in this comparison. [pcc:unverified]

Exhaustive controls over \(\mathbb F_{2^6}\) and \(\mathbb F_{2^{10}}\) agree with independent S3 pair enumeration for every field abscissa and with direct signed group sums for every represented point. The sampled controls at field degrees 14, 22, and 34 verify planted pairs and check that the candidate bound holds. The signed three-summand comparison includes 12 planted targets at each of field degrees 10, 14, and 22. The 10-bit run uses every signed third, and the other runs use a bounded panel of signed thirds. [pcc:unverified]

| Field degree | Verified triples in both arms | Direct pair checks | Linear parameter candidates |
| ---: | ---: | ---: | ---: |
| 10 | 286 | 23,232 | 1,296 |
| 14 | 145 | 23,316 | 384 |
| 22 | 218 | 431,664 | 432 |

### Obstruction in the prime-degree Frobenius bases

For the earlier prime-degree geometries, put \(W=\operatorname{span}_{\mathbb F_2}\{uv:u,v\in U\}\). Then \(W=\ker\operatorname{Tr}\). To see this, extend scalars to \(\mathbb F_{2^k}\). The tensor product with the coefficient field \(\mathbb F_{2^n}\) is a field because \(\gcd(n,k)=1\). Products of nonzero Frobenius eigenvectors are nonzero and add their weights modulo \(n\). The eigenweights of \(U\) are one of the two size-\(k\) doubling orbits \(Q\). The set \(Q+Q\) is stable under doubling and excludes zero because \(-Q\) is the other orbit. Cauchy–Davenport gives \(|Q+Q|\ge 2k-1>k\) for the geometries here, so the sumset includes both nonzero orbits. The product span is therefore \(n-1\) dimensional, and trace isotropy identifies it with the trace-zero space. The verifier reproduces these dimensions by direct binary rank in both factors at all five tested prime degrees. [pcc:unverified]

Replacing \(p=u_1u_2\) by \(p\in W\) leaves every sum \(s\in U\) alive at each nonzero trace-compatible rational target on the toy curve. Since the shift is 1, the original product \(z=1+s+p\) has trace one. The equation \(z^2+tz=t^2s^2+1\) has two roots because \(\operatorname{Tr}(s)=\operatorname{Tr}(1/t^2)=0\). They differ by \(t\), which has trace one. Exactly one root has trace one and yields \(p\in W\). The relaxed linear system thus has \(2^k\) solutions, one per sum, and the omitted product-membership condition still has to be enforced. This rules out the product-span relaxation as a bounded-candidate solver for these prime-degree geometries. [pcc:unverified]

The quadratic-extension result changes the factor-base geometry. It gives a decomposition bound for composite field degrees. In the coset controls the relative trace of \(a\) is 1 and \(k\) is odd, so every factor-base point has absolute trace-one abscissa. The finite doubles on this even-degree toy curve have trace-zero abscissa by the same doubling criterion. Since the doubling subgroup has index two, every three-term sum in the coset controls lies outside it. The native recovery experiment accounts for this constraint by shifting its targets. [pcc:unverified]

## Native Rust comparison and larger extension degrees

The four-candidate bound holds for any proper subfield \(F\subset K\) and shift \(a\in K\setminus F\). The nonconstant part of the equation is \(A s^2+D s+p^2+tp\), with \(A=a^2+t^2\) and \(D=ta\). If \(t\in F\), reduce modulo \(F\). Since \(A\notin F\), a scalar coordinate of the resulting equation gives at most two sums, and the equation in \(p\) gives at most two candidates for each sum. If \(t\notin F\), reduce modulo \(F+Ft\). A nonzero projected coefficient of \(s^2\) or \(s\) gives at most two sums. For each sum the map \(p\mapsto p^2+tp\) is injective on \(F\). [pcc:unverified]

If both projected coefficients vanish, write \(A=A_0+A_1t\) and \(D=D_0+D_1t\). The \(t\)-coordinate expresses \(p\) as an affine quadratic in \(s\). If \(A_1\ne0\), the other coordinate has leading term \(A_1^2s^4\), giving at most four sums. If \(A_1=0\), then \(a+t\in F\). The condition \(ta\in F+Ft\) now implies \(a^2\in F+Fa\), so \(a\) has degree two over \(F\). The preceding quadratic-extension calculation gives the bound in this last case. This extends polynomial-time S3 extraction and the one-pass sliced join to cubic extensions and other proper-subfield cosets. [pcc:unverified]

The native harness uses the pinned `Gf2` field kernel from `src/cryptanalysis/semaev_decomp.rs`. It builds three arms using identical field arithmetic: direct signed complement lookup with batched inversion, sum–product linearization with per-candidate recovery, and the same linearization with a fixed subfield Artin–Schreier map for recovery. The latter solves \((u/s)^2+u/s=p/s^2\) for nonzero \(s\). The harness checks all three signed triple sets on every trial. It also compares both S3 extractors with exhaustive algebraic pairs on every target at field degrees 6, 9, and 10. [pcc:unverified]

Each seed supplies 24 uniform finite curve targets and 24 planted three-summand targets per geometry. Every signed third is included. A shared modular eliminator tracks cumulative rank of signed relation coefficients modulo the largest prime factor of the toy curve order. It stops processing rows at full column rank. The full-rank prefix charges factor-base and map setup, target and intermediate generation, unsuccessful searches, sign recovery, and rank reduction. This measures relation coefficient rank rather than discrete-log recovery. [pcc:unverified]

| Uniform panel | Rank reached | First full-rank target | Direct time to full rank | Linearized time to full rank with cached recovery |
| --- | ---: | ---: | ---: | ---: |
| 22-bit quadratic, seed 11781661 | 1,058 / 1,058 | 5 | 0.817 s | 0.142 s |
| 22-bit quadratic, seed 12675811 | 1,058 / 1,058 | 6 | 0.972 s | 0.131 s |
| 18-bit cubic, either seed | 3 / 32 | — | — | — |

At 22 bits, each full uniform panel performs about 107 million checks in the direct complement join. The linearized join examines 48,046 and 56,680 sum–product candidates and achieves the same full-rank prefixes as the direct join. At 18 bits the quadratic coset reaches rank 254 of 254 on both uniform panels. The cubic coset has 32 factor-base abscissae and reaches rank 3 of 32 on both. This matched field-degree comparison shows how a cheaper decomposition can still lose relation yield when the factor base shrinks. The modular rank reduction uses prime 991 at 22 bits. [pcc:unverified]

The JSON field "full_rank_prefix" records the number of targets and the elapsed work for the direct, linearized, and cached linearized arms, in that order. Its value is null when the panel does not reach full rank.

### Native prime-subgroup recovery

Let \(G\) generate the largest odd prime-order subgroup of order \(r\) in the toy instance, and let \(T\) have maximal 2-power order. The relation targets are \(jG+T\), and the descent targets are \(Q+jG+T\). The point \(T\) places the targets in the three-summand coset and vanishes under projection to the odd subgroup. The coefficient matrix uses nonzero projected factor-base points up to sign as its columns. The experiment charges target generation, decomposition, elimination, descent, and point verification of the representative logs and recovered scalar. [pcc:unverified]

The Frobenius compression uses the scalar \(\mu\) satisfying \(\mu G=\tau G\), so signed orbit images contribute weights \(\pm\mu^i\). The split projection uses \(\sigma=\tau^k\) and chooses \(\epsilon\in\{1,-1\}\) by \(\sigma G=\epsilon G\). Then \(P+\epsilon\sigma P\) belongs to the chosen eigensubgroup of order \(N_\epsilon\). Multiplication by \(N_\epsilon/r\) maps it into the order-\(r\) subgroup. This replaces scalar multiplication by the full curve cofactor with one point addition and a smaller scalar multiplication. The projected generator is scaled by \(2N_\epsilon/r\), which is invertible modulo \(r\) in the measured groups. [pcc:unverified]

All four methods recover the same challenge scalars in both seeded runs at 14, 18, and 22 bits. The 22-bit curve has 1,058 factor-base abscissae. It gives 264 distinct nonzero projected columns up to sign and 24 columns after Frobenius compression. Each arm reaches full rank on its first collection target and descends on its first shifted challenge. [pcc:unverified]

| 22-bit seed | Direct group join | Linearized join | Linearized with Frobenius compression | Linearized with compression and split projection |
| ---: | ---: | ---: | ---: | ---: |
| 11781661 | 270.32 ms | 12.14 ms | 9.15 ms | 7.74 ms |
| 12675811 | 271.99 ms | 11.08 ms | 8.85 ms | 8.06 ms |

The times include setup and verification. The split projection reduces setup from approximately 1.9 ms to 0.8 ms within the compressed arm. An independent baby-step giant-step check takes about 7–11 microseconds on the supplied 991-order subgroup challenges, including its baby table. The result establishes a faster complete relation-based recovery on these toys. The largest subgroup and generic baseline remain relevant to any scaling claim for this curve family. [pcc:unverified]

## Solving-degree ceiling for the direct coset S3 baseline

The constant-size sum–product fiber also bounds the solving degree of the direct equations. Work in the Boolean quotient and use a degree-compatible monomial order. Write the input in the variables \(x=u_1\) and \(s=u_1+u_2\), with \(p=x^2+sx\). The binary coordinates of the direct input are the affine linear sum–product equations with this substitution, and they have degree at most two. If the linear sum–product equations are inconsistent, a binary combination of the input already gives 1. Otherwise row reduction eliminates \(p\) and gives affine equations in \(s\) alone. These equations are binary combinations of the direct input. Their affine slice of sums has dimension \(d\le2\), because it is a projection of an affine fiber with at most four points. [pcc:unverified]

Use \(d\) free Boolean coordinates for that affine slice. Its \(2^d\) point indicators \(\chi\) have degree at most two. For each sum \(s_\chi\), the row \(\chi F_j(x,s_\chi)\) can be derived by multiplying the original input by \(\chi\) and reducing the affine selector equations. This costs degree at most four. At the fixed sum, \(F_j(x,s_\chi)\) is affine linear in \(x\). For any polynomial \(g\) of degree at most three that vanishes on the solutions, \(g(x,s_\chi)\) belongs to this affine ideal, including when the fiber is empty. Linear substitution expresses it as a combination of the affine equations with product degrees at most three. After multiplying by the point indicator, these products have degree at most five. Adding them over the affine slice gives \(g\) modulo the affine selector equations, again with products of degree at most five. Thus \(g\) lies in the degree-five multiplication closure. [pcc:unverified]

There are at most eight oriented solutions, since every sum–product candidate gives at most two roots. The standard monomial set of their Boolean point ideal has size at most eight and is closed under divisibility. A squarefree minimal leading monomial of degree four or greater would require at least 15 distinct proper divisors in that set. Hence the reduced basis has degree at most three, including the possible square relations of degree two before passing to the Boolean quotient. The closure argument gives solving degree at most five for the direct coset S3 presentation. In particular, a tenfold reduction in solving degree from this baseline is impossible for a nontrivial satisfiable instance with positive solving degree. [pcc:unverified]

An exact membership check on 56 toy instances across seven quadratic and cubic geometries gives direct solving degree at most three. Every nonempty tested fiber has reduced basis degree at most two. The bound and the certificates concern solving degree. They are separate from the earlier measured exponent for pair extraction and the wall-clock gain in native recovery. [pcc:unverified]

## Higher-summand degree certificates

The native probe constructs the direct higher Semaev polynomials by iterating a homogeneous quadratic resultant. For fixed abscissa \(u\) and remaining variable \(X\), the quadratic in the intermediate \(T\) has coefficients \(A=u^2+X^2\), \(B=uX\), \(C=u^2X^2+1\). For a previous polynomial \(P(T)\) of prescribed homogeneous degree \(d\), set \(Z=AT\) and reduce \(A^dP(Z/A)\) modulo \(Z^2+BZ+AC\). If the remainder is \(UZ+V\), the new polynomial is

\[
  \frac{V^2+BUV+ACU^2}{A^d}.
\]

The division is exact in the polynomial ring before any evaluation. Keeping the prescribed degree on rows with zero leading coefficient accounts for roots at infinity in the next step. Controls compare the first resultant with S3 on every small coset pair and check reversed input order and signed group sums, including repeated abscissae. [pcc:unverified]

For each selected target, the verifier obtains the exact Boolean coefficients by a Möbius transform of the direct evaluation table. For every candidate degree \(D\), let \(H_D\) be the binary span of the coefficient words of degree at least \(D\). Any binary linear combination of input coordinates of degree below \(D\) is a functional annihilating \(H_D\). A point with nonzero evaluation in \(H_D\) satisfies every such combination. This certifies solving degree at least \(D\) under bounded multiplication closure, even allowing degree-based linear row preprocessing of the direct input. [pcc:unverified]

| Field degree | Summands | Boolean variables | Certified direct solving-degree lower bounds |
| ---: | ---: | ---: | ---: |
| 9 | 3 | 9 | 5–6 |
| 9 | 4 | 12 | 11–12 |
| 9 | 5 | 15 | 15 |
| 9 | 6 | 18 | 18 |
| 12 | 4 | 16 | 12 |
| 12 | 5 | 20 | 20 |

The measured solution counts are nonpowers of two, so an affine linear system in the original variables cannot describe these fibers. For the four 20-variable instances, three Boolean nonsolutions satisfy every quadratic that vanishes on the true points, one witness per target. The fourth instance instead has a cubic minimal leading term in degree reverse lexicographic order, certified by evaluating consecutive monomials on its 300 points. Its leading monomial has mask 917504. Therefore each 20-variable instance needs a basis of degree at least three in those variables and that order. The direct systems solve in degree at most \(w+1\) for \(w\) Boolean variables because this cap permits every variable product of every multilinear row. Combining these bounds rules out a tenfold drop for a single exact solution-ideal basis on these panels in the original variables and fixed order. [pcc:unverified]

### Charted resultant with a quadratic basis

An auxiliary-variable formulation reaches degree two on all four of the certified degree-20 baselines. It constructs an exact Boolean graph over the original 20 variables. The construction and the complete solution reconstruction are included in the degree accounting. The original-coordinate basis obstruction above still applies if one eliminates the auxiliary variables symbolically. [pcc:unverified]

For a five-summand target, lift the 16 factor coset abscissae to the curve over the quadratic extension of the coefficient field. Each lift exists there because its defining Artin–Schreier equation has coefficients in the original field. Enumerate the signed sums of unordered three-abscissa prefixes and subtract each signed sum from a fixed lift of the target. For a finite residual apply the sum–product S3 linearization and recover the two roots in the base coset. All field products, inversions, and point operations on this branch use scalar values. The binary equations for extracting the remaining pair on a fixed branch are affine linear. Verify the signs at the residual and restore the prefix permutations. An identity residual contributes the entire affine chart with equal suffix abscissae. This also handles cancellation through infinity. [pcc:unverified]

The resulting charts are disjoint. An unordered suffix pair with distinct abscissae gives an affine line with one orientation bit. A suffix pair with equal abscissae gives a point, unless the identity-residual chart already contains it. Parallel affine charts can be merged without splitting them into point lists: the disjoint union of \(b+V\) and \(c+V\) is \(b+(V+\langle b+c\rangle)\). The verifier normalizes the bases and repeats these mergers. [pcc:unverified]

Use a selector \(z_i\) for every chart except chart zero, and one variable per local axis. Chart zero is active when all explicit selectors are zero. Emit zero products between variables owned by different charts, the within-chart gates \(z_i r_{ij}+r_{ij}\), and all auxiliary Boolean square equations. Add one affine equation per original coordinate expressing it as a function of the selectors and local axes. In a degree-compatible order with the original variables ahead of the auxiliaries, the leading terms are the original-coordinate variables, the forbidden and gated products, and the auxiliary squares. The surviving squarefree monomials consist of the empty monomial, each explicit selector, and nonempty products within one chart's axes. Their count is \(\sum_i 2^{\dim V_i}\), the exact number of graph points. The leading terms therefore generate the initial ideal, and the emitted degree-two rows form a Gröbner basis. Reconstruction evaluates the linear coordinate graph on each chart. [pcc:unverified]

| Target | Reconstructed points | Charts after merging | Auxiliary variables | Sparse basis rows | Direct lower bound → charted degree |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 1,460 | 283 | 910 | 414,096 | ≥20 → 2 |
| 24 | 300 | 81 | 227 | 25,829 | ≥20 → 2 |
| 34 | 350 | 91 | 259 | 33,606 | ≥20 → 2 |
| 82 | 1,236 | 263 | 815 | 332,192 | ≥20 → 2 |

The independent direct-resultant computation confirms all four complete solution sets over the original variables. Each candidate run visits 5,984 distinct signed-prefix sums counted within their prefix groups and solves 5,093–5,232 distinct intermediate systems. A separate parser verifies the emitted leading terms, their standard-monomial counts, and the sparse row counts. With a disk export, candidate construction and reconstruction take 5–28 ms on this machine, excluding the independent reference and parser. The tenfold bound is a solving-degree result for the lifted presentation. Its cost includes the signed-prefix search and tens to hundreds of thousands of sparse basis rows. [pcc:unverified]

### M31 transfer

The native M31 control uses \(p=2^{31}-1\) and the curve coefficients \(a=847514846\), \(b=2087444724\) from the repository's Prime31 S3 example. The matched factor base is the first length-16 run of consecutive nonzero abscissae with two rational signs, starting at 154076. The four label bits enter each abscissa affinely, \(x=154076+\sum_{j=0}^3 2^j u_j\). This keeps the domain linear in the Boolean labels in both arms. The panel consists of three planted sums of five distinct points, a planted three-point sum to test cancellation, and two unplanted finite targets. [Prime31 S3 example](../../examples/prime31_monic_s3_pair_oracle.rs)

The M31 direct input is the S6 resultant and the 20 Boolean equations over \(\mathbb F_p\). The coefficient of the product of all 20 label variables is the alternating evaluation sum over the Boolean cube. It is nonzero on all six targets. The Boolean equations alone leave the entire cube, so bounded closure below degree 20 cannot solve the direct presentation. The reference computes the full solution set by an exact homogeneous resultant. It cross-checks the norm step against 256 specializations of the upstream Sylvester determinant, including zero leading coefficients. [pcc:unverified]

The charted arm uses an exact S3 quadratic in the second suffix abscissa for each fixed first suffix abscissa and residual. It checks membership in the 16-label base and verifies both signs. This costs about 88,000 suffix quadratic queries per target. The output uses the same graph-basis leading monomials as in characteristic two, with \(v^2-v\), \(zr-r\), and signed affine coordinate differences. Both arms agree on the full solution sets. The parser verifies the text exports and counts their standard monomials. [pcc:unverified]

| M31 control | Targets | Solutions per target | Auxiliary variables | Basis rows | Direct lower bound → charted cap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Five distinct abscissae | 3 | 120 | 119 | 7,160 | ≥20 → 2 |
| Signed cancellation | 1 | 840 | 773 | 299,135 | ≥20 → 2 |
| Misses | 2 | 0 | 0 | 1 | ≥20 → 2 |

The constant at the end of a miss is obtained after the suffix queries. The table charges their degree-two cap to those runs. Building the shared base takes 23.3 ms. Chart extraction, writing the basis, and reconstructing the original solutions take 43–64 ms per target. Direct exact evaluation takes 40–41 ms per warm target and 152 ms for the first, which builds the polynomial cache. These direct timings measure exhaustive evaluation and checking, with the direct solving-degree bound certified separately. The M31 result covers this 16-abscissa base. Larger pair-spectrum workloads and prime-degree binary n83 remain separate measurements. [pcc:unverified]

#### Cold, same-seed single-target timings

Seed 11781661 supplies a fixed planted point at abscissa 16739214. The unplanted control uses the same seed with the unplanted generator and yields a fixed point at abscissa 1501288703. Each arm rebuilds the identical factor base and its own target-dependent data for each repetition. The runner checks both target coordinates, all factor-base points, and equality of the complete ordered solution sets. There are nine repetitions per target and arm, with rotating arm order. Every repetition solves one target with fresh algorithm data. [pcc:unverified]

The direct-resultant solver computes a homogeneous resultant per multiset of five labels and restores all orderings of any zeros. Its cache is local to one solve. The charted solver builds the pair charts and their quadratic graph, then reconstructs all ordered solutions. The independent signed-group solver builds a table of signed pair sums, looks up the complement of each signed triple, and restores the same ordered outputs. The timing compares in-memory solution sets. Shared output equality checks and writing the benchmark records occur after the timer. [pcc:unverified]

| Fixed target | Solutions | Direct resultant | Charted resultant | Signed-group lookup |
| --- | ---: | ---: | ---: | ---: |
| Planted, \(x=16739214\) | 120 | 139.74 ms | 68.22 ms | 27.87 ms |
| Unplanted, \(x=1501288703\) | 0 | 143.05 ms | 68.48 ms | 27.50 ms |

Entries are the medians of the nine setup-inclusive single-target times per arm. The charted solver is 2.05 times as fast as direct resultant on the planted instance. The signed-group lookup is fastest on both. These timings are separate from the Boolean solving-degree certificates. [pcc:unverified]

#### Native F4 comparison on the same targets

The indexed charted solver builds a map from finite pair-sum abscissae to unordered factor-base pairs. For each of the 136 pairs with repetition it computes the roots of the quadratic S3 in the intermediate abscissa. The inputs are rational, so each finite root represents a signed sum of the pair. Both residual signs give the same set of abscissa pairs by negating both points. An identity residual takes the existing diagonal chart. The index replaces approximately 88,000 suffix quadratic queries with 136 cold pair-resultant queries and one lookup at each distinct residual. The chart graph restores all ordered labels. [pcc:unverified]

The F4 arm uses the same prefix slicing, with two membership polynomials for the same 16-abscissa base and a bivariate S3 for each distinct residual. It shares the membership rows and runs the repository's original prime-field F4 implementation through its finite-domain visitor. The comparison uses four Rayon workers, a degree cap of 34, a staircase stop at 16, and native sibling batching for root recovery. The ordinary finite-domain visitor also completes on both targets. F4 completes all 5,504 residual systems in each repetition with batching, including those with no pair solutions. The runner verifies exact equality of the final ordered solution sets and independently checks the indexed result with signed group arithmetic. [pcc:unverified]

| Fixed target, seed 11781661 | Ordered solutions | Indexed charted, median | Batched F4, median | Median paired speedup |
| --- | ---: | ---: | ---: | ---: |
| Planted | 120 | 30.24 ms | 923.39 ms | 30.54× |
| Unplanted | 0 | 29.90 ms | 878.74 ms | 28.88× |

The nine repetitions per target each run in a fresh process, and each arm rebuilds the base and its own solver data for a single target. The times include setup and complete recovery. The minimum paired speedup among all 18 repetitions is 11.88×. These results compare complete prefix-sliced solvers on this 16-abscissa M31 workload. A separate attempt to solve the direct 20-variable degree-20 S6 system with native F4 returned undetermined under its allocation limits, so it is recorded separately from the completed comparisons. [pcc:unverified]

#### IC integration

`indexed-s3` is an opt-in five-summand oracle for finite prime-field factor bases. It builds the quadratic pair index in setup and returns the first signed witness that sums to the target. Setup visits one chart per unordered pair of abscissae, with repetition. A miss visits every unordered signed triple, with repetition. The IC framework handles relation verification, rank, and recovery. The table above measures full ordered solution recovery in the standalone experiment.

```sh
cargo build --locked --release --bin ic
cargo test --locked --release --lib indexed_resultant
target/release/ic bench --bits 31 --family p31-subexp \
  --factor-base prime-abscissa:size=16 --oracle indexed-s3 \
  --seed 11781661 --max-trials 64 --rho-runs 0
```

The unit test replays the exact factor base and both targets from the matched experiment. The CLI command exercises the IC pipeline on its standard Mersenne-field benchmark curve.

#### Larger six-summand M31 presentation

The six-summand continuation uses the same curve, 16-abscissa base, and seed 11781661. Its direct S7 Boolean presentation has 24 label variables. Rather than evaluate all \(2^{24}\) assignments separately, the exact resultant reference visits the 54,264 unordered multisets and weights each value by its ordered multiplicity and Boolean parity. The resulting top-degree coefficient is nonzero for both targets. Hence the direct input reaches degree 24. The structured solver joins 136 quadratic S3 pair charts to signed four-summand prefixes, then constructs a degree-two Boolean graph basis for the complete ordered output. An independent signed group calculation checks the output, and the basis parser checks the leading terms and standard-monomial count. [pcc:unverified]

| Seed 11781661, one target per process | Ordered solutions | Distinct signed relation rows | Direct degree lower bound → structured cap | Structured basis | Structured median | Direct resultant median | Paired median speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Planted | 720 | 1 | ≥24 → 2 | 719 auxiliaries, 258,864 rows | 78.04 ms | 1,366.80 ms | 16.91× |
| Unplanted | 0 | 0 | ≥24 → 2 | Constant refutation | 64.67 ms | 1,343.15 ms | 20.57× |

Each arm rebuilds its own solver data for one target. Both timings include the factor-base setup. The structured time includes generating and writing every basis row, including the 258,121 quadratic cross-chart products on the planted target. The nine repetitions per target use fresh processes and alternate arm order. Equality checks, independent signed-group control, signed-witness enumeration, and parsing the export occur after the timers. The minimum paired speedups were 16.31× on the planted target and 14.52× on the miss. All 720 ordered planted solutions come from one abscissa multiset and one signed point choice, so they provide one distinct relation row. On this planted search, the median work per distinct verified row is 78.04 ms for the structured method and 1,366.80 ms for direct resultant evaluation. The basis is much wider than the direct 24-variable input. These wall times compare complete exact-resultant solution recovery on this finite panel and do not include Gröbner matrix processing or a complete ECDLP solve. [pcc:unverified]

Run `RUSTC=rustc research/frobenius_s3_cubic_projection_20261123/run_m31_charted.sh larger-six 11781661 planted` or replace `planted` with `unplanted`. Set `S3_BASIS_DIR` to an existing directory to include basis export. The raw nine-repetition records are in [m31-larger-six.jsonl](m31-larger-six.jsonl).

#### Successive resultant arithmetic

The fixed M31 reference now caches the quadratic coefficient polynomials and powers for each appended base abscissa and formal input degree. Its polynomial multiply accumulates each output coefficient in a bounded `u128` before reducing modulo the M31 prime. The recurrence still carries the prescribed formal degree through specializations and performs the same exact division. The six-summand runner enables the step cache by default; `S3_DISABLE_RESULTANT_STEP_CACHE=1` selects the uncached control. These changes affect the direct resultant evaluation, not the randomized `genroot` fiber step. [pcc:unverified]

| Same seed 11781661, nine paired fresh-process runs | Ordered roots | Previous direct median | Updated direct median | Median paired ratio |
| --- | ---: | ---: | ---: | ---: |
| Planted | 720 | 1.278 s | 0.945 s | 1.33× |
| Unplanted | 0 | 1.255 s | 0.926 s | 1.36× |

The matched runner checks every non-timing JSON field, including the degree-24 coefficient and distinct signed relation rows. The five-summand runner also reproduces all six frozen rows outside timing fields, including the Sylvester controls. The previous binary is commit `41f17111e90b`; the updated binary uses this change. Both timings charge factor-base setup and complete direct target evaluation. The [benchmark runner](bench_m31_resultant.py) accepts the two compiled binaries and writes the [raw observations](m31-resultant-optimized.jsonl). The earlier larger-six and multi-target tables retain their original measured baselines; their direct times should not be used as the updated implementation's cost. No Gröbner or complete ECDLP cost was measured here. [pcc:unverified]

#### Composing the final two quadratics

For a fixed target abscissa, the six-summand reference now eliminates the last two S3 intermediates once per ordered pair of factor-base abscissae, giving a target-dependent quartic. It evaluates the resultant of each cached four-summand prefix against that quartic in a degree-four quotient algebra. A four-by-four norm determinant uses six pairs of minors. If the last quadratic or composed quartic loses its leading coefficient, the calculation uses the exact formal-degree five-prefix fallback. The M31-specific arithmetic folds products at the 31-bit Mersenne boundary. The exact expanded recurrence remains available with `S3_DISABLE_COMPOSED_FINAL=1 S3_DISABLE_TARGET_SPECIALIZATION=1`; `S3_PROFILE_RESULTANT=1` prints prefix and scan times. [pcc:unverified]

| Same seed 11781661, nine paired fresh-process runs | Ordered roots | Cached degree-32 direct median | Composed-quartic direct median | Median paired ratio |
| --- | ---: | ---: | ---: | ---: |
| Planted | 720 | 0.983 s | 0.047 s | 20.21× |
| Unplanted | 0 | 0.976 s | 0.047 s | 20.53× |

All non-timing fields match on every run, including signed relation rows and the nonzero degree-24 top coefficient. The [nine-pair records](m31-resultant-quartic.jsonl) use the preceding cached-resultant binary at commit `ea7bc2420fe` as baseline. A separate [16-seed planted/miss panel](m31-resultant-quartic-panel.jsonl) checks 32 targets against that same binary. The intermediate [scalar-final records](m31-resultant-scalar-final.jsonl) document the 7.5× step before quartic composition. Across the 32-target panel, composed direct time totals 1.466 seconds, versus 30.010 seconds for the cached degree-32 direct evaluation. In those same candidate processes, the indexed structured search totals 2.109 seconds without basis export, so the composed direct path is faster on this panel. The seed-panel minimum paired direct ratio is 18.07×. The five-summand frozen outputs and two target-at-base-abscissa degenerate controls also match full expansion. [pcc:unverified]

Build each checkout with `S3_OUTPUT_BIN=/absolute/path/to/binary RUSTC=rustc research/frobenius_s3_cubic_projection_20261123/run_m31_charted.sh larger-six 11781661 planted`, then run `python3 research/frobenius_s3_cubic_projection_20261123/bench_m31_resultant.py OLD NEW OUT.jsonl --repetitions 9`. Add `--seed-count 16 --repetitions 1` for the panel. The result is a fixed M31 six-summand reference improvement; a complete IC relation pipeline, Gröbner processing, and ECDLP solve were not timed in this comparison. [pcc:unverified]

#### Matched six-summand native F4

The completed F4 control uses the same public M31 curve, 16-abscissa factor base, seed 11781661, target, and complete ordered six-summand solution set as the composed-quartic resultant. It enumerates four-summand signed prefixes, then solves a two-variable suffix system for each of the 44,545 distinct nonidentity residual abscissae. Each suffix has two factor-base membership polynomials and one bivariate S3 equation. The current repository F4 finite-domain visitor uses Grevlex, degree cap 34, staircase stop 16, sibling batching, and four Rayon workers. Every returned pair passes signed point-sum verification before the ordered solutions are assembled. The resultant visits all 54,264 unordered six-multisets. Both arms rebuild their factor base and are timed through complete output recovery. [pcc:unverified]

| Seed 11781661; nine fresh processes per target | Ordered roots | Current native F4 median | Composed resultant median | Median paired ratio | Minimum paired ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Planted | 720 | 18.220 s | 44.28 ms | 417.70× | 365.14× |
| Unplanted | 0 | 18.958 s | 44.14 ms | 423.45× | 366.80× |

Arm order alternates between runs. All 18 F4 arms completed every residual system with no timeout, and the output sets agree with the resultant and independent signed-group arithmetic. External process wall time exceeds the sum of the two arm timers by a median of about 60 ms. The current-source F4 build needs `RUST_MIN_STACK=134217728` for its Rayon workers on this workload: the default and 32 MiB stacks aborted on overflow, and those attempts have no completed timing. Its per-worker elapsed aggregate is invalid on this host, so the records set it to `null`; the setup-inclusive F4 arm timer agrees with external wall. One planted/miss control with `F4_FP_LINEAR_ROOTS=1` completed in 18.419/19.450 seconds F4 and did not materially improve this workload. [pcc:unverified]

The F4 source adapter selects exact byte ranges from the F4 parent and four children, pins the SHA-256 of each whole source file plus the GEMM dependency, and preserves the dependency closure. The measured binary used main source commit `056aa69f919` and Rust 1.100.0 on an AMD EPYC 9V74 host. Its SHA-256 is `bf36c8b913f2604bf4fab480f95175d72aba8cd4e0042041fd14508f75490899`. See the [nine-pair raw records](m31-six-current-f4-matched.jsonl), [linear-root control](m31-six-current-f4-linear-roots-smoke.jsonl), [benchmark driver](bench_m31_six_f4.py), and [current-source build wrapper](build_m31_current_f4.sh). The earlier five-summand F4 table uses a different, frozen November F4 source. [pcc:unverified]

```sh
CARGO_TARGET_DIR=/tmp/m31-f4-build S3_BUILD_ONLY=1 \
  research/frobenius_s3_cubic_projection_20261123/build_m31_current_f4.sh
python3 research/frobenius_s3_cubic_projection_20261123/bench_m31_six_f4.py \
  /tmp/m31-f4-build/release/m31-current-f4-matched /tmp/m31-six-f4.jsonl \
  --repetitions 9
```

The measured advantage is for this completed prefix-sliced native F4 formulation. The full 24-variable Boolean F4 presentation has no completed comparison here. Faugère's [F4 paper](https://wstein.org/129-05/refs/faugere_f4.pdf) describes matrix reduction for Gröbner bases; a basis computation is only part of solution recovery. This experiment times the complete output for the specified finite panel, not a full ECDLP solve. [pcc:unverified]

#### Composed-resultant polynomial shapes

The composed path now has direct formal-Sylvester checks for its polynomial branches. The scalar terminal step is tested with quadratic, repeated-root quadratic, linear, constant, and identically zero formal-degree-two inputs, paired with zero, low-degree, and degree-eight prefixes. The quartic norm is tested with monomial, generic nonmonic, fourth-power, and squared split-factor quartics, including shared factors and prefixes with vanishing leading terms. These checks compare values, including zero resultants, rather than only root sets. [pcc:unverified]

An independent interpolation of the actual curve's composed quartic checked three target shapes against all 136 ordered factor-base pairs each. Of the 408 combinations, 406 used the degree-four norm, one made the final S3 quadratic linear, and one made the quartic cubic; both degeneracies used the formal-degree scalar fallback. All 408 values agreed with the formal composed resultant. Complete six-summand ordered roots for two target-at-base cases, the pair-sum case, and a seeded miss also agreed with the uncomposed resultant and signed group arithmetic. The tests keep the formal degrees when leading coefficients vanish. This covers every branch of this M31 implementation and the listed algebraic fixtures; it is not an exhaustive assertion about other curves or characteristic-two fields. [pcc:unverified]

After the build command above, run `S3_PRIME_FIELD=/tmp/m31-f4-build/m31-field.rs cargo test --release --locked --manifest-path research/frobenius_s3_cubic_projection_20261123/native-current-f4-bench/Cargo.toml composed_tests -- --nocapture` to replay the four focused tests and the shape census. [pcc:unverified]

#### Multi-target relation yield and basis processing

The continuation uses seeds 11781661 through 11781676, with one planted and one unplanted target per seed. Each target runs in a fresh process with the 16-abscissa base rebuilt and charged. Both arms recover the complete ordered output and agree with independent signed group arithmetic. Every planted target has 720 ordered roots, one distinct signed relation row, and the same 258,864-row basis shape. Each miss has no row and a constant refutation. All 32 direct inputs have a nonzero degree-24 Boolean coefficient. [pcc:unverified]

| Fixed M31 panel | Targets | Distinct signed rows | Incidence rank mod p | Structured search and export | Direct resultant | Structured basis check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Planted | 16 | 16 | 16 | 1.257 s | 22.191 s | 4.918 s |
| Unplanted | 16 | 0 | 0 | 1.013 s | 22.543 s | 0.001 s |
| Combined | 32 | 16 | 16 | 2.270 s | 44.733 s | 4.919 s |

The 16 planted incidence vectors have full rank in the 16 factor-base columns over the fixed field prime. Target equations differ, so this rank is a structural measurement of the signed base coefficients, not a complete ECDLP relation-matrix rank. The search-and-export wall ratio is 19.71×. Adding the independent basis parser and the small incidence rank calculation gives 7.19 s for the structured path and a 6.22× ratio against the direct resultant time. This additional parser cost audits the emitted basis. Gröbner matrix elimination and a complete ECDLP solve remain unmeasured. The 16 nonempty basis exports occupy about 40 MiB together. [pcc:unverified]

The [multi-target runner](m31_multi_target.py) and [raw records](m31-multi-target.jsonl) reproduce the panel, with [aggregate measurements](m31-multi-summary.jsonl) from the separate basis-check pass. The runner accepts the compiled `m31_larger` binary, an output directory for the basis files, and a record path.

## Reproduction

Run from the repository root with Python and SymPy installed.

```sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/profile.py 7 23 47
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/profile.py 23 --degree 2
c++ -std=c++20 -O3 research/frobenius_s3_cubic_projection_20261123/extension_rank.cpp -o /tmp/s3-extension-rank
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/unrestricted.py 7 23 47 71 79 --ranker /tmp/s3-extension-rank --verify
```

The following build uses the carryless-multiply instruction available on supported x86 CPUs for the larger quartic rank calculation.

```sh
c++ -std=c++20 -O3 -mpclmul research/frobenius_s3_cubic_projection_20261123/extension_rank.cpp -o /tmp/s3-extension-rank-fast
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/unrestricted.py 47 --ranker /tmp/s3-extension-rank-fast --degree 4
```

Reproduce the witness checks as follows. The degree-four runs need time to insert all their Macaulay rows. The `--closure` switch includes the bounded multiplication closure.

```sh
c++ -std=c++20 -O3 research/frobenius_s3_cubic_projection_20261123/selector_elimination.cpp -o /tmp/s3-selector-elimination
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/selector_elimination.py --ranker /tmp/s3-selector-elimination --degree 3 --closure
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/selector_elimination.py --ranker /tmp/s3-selector-elimination --degree 4
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/selector_elimination.py --ranker /tmp/s3-selector-elimination --degree 4 --chart
```

The same ranker measures quotient-coordinate closure. Use a C++20 compiler with 128-bit integer support for the 69-variable witness checks.

```sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/quotient.py degrees --ranker /tmp/s3-selector-elimination
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/quotient.py witnesses --ranker /tmp/s3-selector-elimination
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/quotient.py spans
```

The same build also runs the quadratic augmentation comparison. The degree-four closure command reproduces the capped experiment, whose partial ranks depend on hardware speed.

```sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/quadratic_multiples.py --ranker /tmp/s3-selector-elimination
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/selector_elimination.py --ranker /tmp/s3-selector-elimination --degree 4 --closure --limit 360
```

The quadratic comparison and capped closure records are in [quadratic-multiples.jsonl](quadratic-multiples.jsonl) and [selector-closure-d4-partial.jsonl](selector-closure-d4-partial.jsonl).

The quotient results are in [quotient-degrees.jsonl](quotient-degrees.jsonl), [quotient-witnesses.jsonl](quotient-witnesses.jsonl), and [quotient-spans.jsonl](quotient-spans.jsonl).

Use the same ranker to replay the coefficient compilation and degree comparison.

~~~sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/compiled_projection.py --ranker /tmp/s3-selector-elimination
~~~

The specialization and recovery records are in [compiled-projection.jsonl](compiled-projection.jsonl).

The elimination records are in [selector-closure-d3.jsonl](selector-closure-d3.jsonl), [selector-macaulay-d4.jsonl](selector-macaulay-d4.jsonl), and [selector-chart-d4.jsonl](selector-chart-d4.jsonl).

Reproduce the sparse resultant with Python and SymPy. Add `--dense-gcd` with python-flint installed to check exact root isolation through 23 bits.

```sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/subspace_resultant.py 7 23 47 71 79 --dense-gcd
```

The resultant results are in [subspace-resultant.jsonl](subspace-resultant.jsonl).

Run the three-summand comparison with the same dependencies.

~~~sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/three_summand_join.py 7 23 --dense-gcd --batch-gcd
~~~

The join results are in [three-summand-join.jsonl](three-summand-join.jsonl).

Measure the sparse product support with a standard C++20 build. A build using the optional carryless-multiply instruction can be cross-checked coefficient by coefficient with the portable build.

~~~sh
c++ -O3 -std=c++20 research/frobenius_s3_cubic_projection_20261123/sparse_product.cpp -o /tmp/s3-sparse-portable
c++ -O3 -std=c++20 -mpclmul research/frobenius_s3_cubic_projection_20261123/sparse_product.cpp -o /tmp/s3-sparse-product
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/batch_support.py 23 47 --multiplier /tmp/s3-sparse-product --control /tmp/s3-sparse-portable
~~~

The support results are in [batch-product-support.jsonl](batch-product-support.jsonl).

Replay the end-to-end comparison. The batch comparison also needs python-flint.

~~~sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/toy_solve.py 7 23 --method direct
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/toy_solve.py 7 23 --method batch
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/toy_solve.py 23 --method compiled --ranker /tmp/s3-selector-elimination
~~~

The rank and recovery records are in [toy-recovery.jsonl](toy-recovery.jsonl).

Replay the sum–product checks with Python and SymPy.

~~~sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/product_linearization.py
~~~

The coset and prime-degree results are in [product-linearization.jsonl](product-linearization.jsonl).

Run the native comparison with Rust and Python available. The shell runner extracts the pinned field kernel into a temporary build directory.

~~~sh
bash research/frobenius_s3_cubic_projection_20261123/run_native_coset.sh 24 11781661
bash research/frobenius_s3_cubic_projection_20261123/run_native_coset.sh 24 12675811
bash research/frobenius_s3_cubic_projection_20261123/run_native_coset.sh recovery
~~~

The native records are in [native-coset.jsonl](native-coset.jsonl) and [native-recovery.jsonl](native-recovery.jsonl).

Replay the coset solving-degree baselines with the C++ ranker built above.

~~~sh
SYMPY_GROUND_TYPES=python python3 research/frobenius_s3_cubic_projection_20261123/coset_degree.py --ranker /tmp/s3-selector-elimination
~~~

The solving-degree records are in [coset-degrees.jsonl](coset-degrees.jsonl).

Replay the native higher-summand certificates.

~~~sh
bash research/frobenius_s3_cubic_projection_20261123/run_native_coset.sh higher-degree
~~~

The witness records are in [higher-degree.jsonl](higher-degree.jsonl).

Run the charted resultant with a directory for the emitted bases, then verify their leading terms.

~~~sh
mkdir -p /tmp/s3-charted-bases
bash research/frobenius_s3_cubic_projection_20261123/run_native_coset.sh charted /tmp/s3-charted-bases > /tmp/s3-charted.jsonl
python3 research/frobenius_s3_cubic_projection_20261123/verify_chart_export.py /tmp/s3-charted.jsonl /tmp/s3-charted-bases
~~~

The chart construction, export, and reconstruction records are in [charted-resultant.jsonl](charted-resultant.jsonl).

Run the same degree comparison on M31.

~~~sh
mkdir -p /tmp/s3-m31-bases
bash research/frobenius_s3_cubic_projection_20261123/run_m31_charted.sh /tmp/s3-m31-bases > /tmp/s3-m31.jsonl
python3 research/frobenius_s3_cubic_projection_20261123/verify_chart_export.py /tmp/s3-m31.jsonl /tmp/s3-m31-bases
~~~

The M31 records are in [m31-charted.jsonl](m31-charted.jsonl).

Replay the cold single-target timing.

~~~sh
bash research/frobenius_s3_cubic_projection_20261123/run_m31_charted.sh single-target 11781661 9 planted
bash research/frobenius_s3_cubic_projection_20261123/run_m31_charted.sh single-target 11781661 9 unplanted
~~~

The per-trial times are in [m31-single-target.jsonl](m31-single-target.jsonl).

Build the native F4 comparison from a full repository checkout. The benchmark crate uses the repository's existing source-bound F4 build. Its lock file fixes the dependency versions.

~~~sh
manifest=research/frobenius_s3_cubic_projection_20261123/native-f4-bench/Cargo.toml
RAYON_NUM_THREADS=4 cargo run --release --locked --manifest-path "$manifest" -- f4-single 11781661 5 90 planted sliced-batched
RAYON_NUM_THREADS=4 cargo run --release --locked --manifest-path "$manifest" -- f4-single 11781661 5 90 unplanted sliced-batched
~~~

The matched measurements are in [m31-f4-matched.jsonl](m31-f4-matched.jsonl). The separate direct-input probe is in [m31-f4-direct-probe.jsonl](m31-f4-direct-probe.jsonl).

The multiplier records are in [cubic-ranks.jsonl](cubic-ranks.jsonl), [quadratic-ranks.jsonl](quadratic-ranks.jsonl), [unrestricted-ranks.jsonl](unrestricted-ranks.jsonl), and [unrestricted-quartic-ranks.jsonl](unrestricted-quartic-ranks.jsonl). The unrestricted verifier checks direct binary-coordinate ranks at 7 and 23 bits, and compares logarithm-table arithmetic against polynomial arithmetic for the extension blocks through 47 bits. The last-fall conventions and references used for the broader experiments are recorded in the [LFD research note](../lfd_lower_bound_20261111/NOTE.md), including the relationship between last fall degree, reduced basis degree, and solving degree under a degree-compatible term order. [Caminata and Gorla](https://arxiv.org/abs/2112.05579)
