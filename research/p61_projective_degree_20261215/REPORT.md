# Counting P-61 collisions with a binary form

15 December 2026 · [PR #8408](https://github.com/isogeny-labs/crypto/pull/8408) · [Plan](PLAN.md) · [Proof map](PROOF_MAP.md) · [pcc:unverified]

**The count survives a second derivation.** A single polynomial coefficient gives the same upper bound on nonmatching signed collisions as the [normalized cover in #8402](../p61_excluded_fibers_20261215/REPORT.md). We show how to get the coefficient, why it is nonzero and how to count the signs at its roots. The argument uses odd group order to separate the branch points of different labels. [pcc:unverified]

![Two parameter degree budgets from the fixed four-label controls. The exterior degree counts multiplicity.](orders.png)

[Full coefficients](controls.csv) · [Computation](controls.rs) · [Figure source](orders.svg) · [Earlier controls](../p61_excluded_fibers_20261215/geometry.csv) · [pcc:unverified]

**What can go wrong.** In the repeated-label control, the naive leading coefficient vanishes for every parameter. Removing the persistent factor first leaves a coefficient of degree 26 in the affine parameter. Two degrees are spent at zero. The other 24 are carried by just 12 distinct roots. Counting each root once would lose half the multiplicity. [pcc:unverified]

**Cost implication.** For the public P-61 interval and the previous combinatorial totals, the resulting mean residual is at most $197071h^7$. This meets one hypothesis in [#8407](../p61_interval_population_20261215/REPORT.md). This confirms the collision input to the previous bounds on counting calls. [pcc:unverified]

## A quadratic that works at infinity

Work with $E:y^2=L(x)=x^3+Ax+B$ nonsingular over a prime field of characteristic $p>3$. Use $x(O)=(1:0)$ on the projective line. Computations of roots take place over an algebraic closure. Take inputs $(u:v),(w:t)$ and output $(X:Z)$. Put $M=uw$, $N=vt$, $J=ut+vw$. Define [pcc:unverified]

$$
\begin{aligned}
K={}&(ut-vw)^2 X^2-2[(M+AN)J+2BN^2]XZ\\
    &+[(M-AN)^2-4BNJ]Z^2 .
\end{aligned}
$$

The [affine recurrence](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) in Kaarelson v2, section 5.2, Theorem S, uses Semaev's third polynomial. We need a statement about multiplicities on every projective fiber. Here is a direct check. [pcc:unverified]

**Two distinct finite inputs.** Write the points as $(x,c),(y,d)$. Put $D=(x-y)^2$, $T=(xy+A)(x+y)+2B$. The [ring identities](Quadratic.lean#L12) give
$$DK=(DX-(T-2cd)Z)(DX-(T+2cd)Z).$$
The two quotients are the chord coordinates of $P+Q$ and $P-Q$. Changing a lift just permutes the pair. A double root retains both occurrences. [pcc:unverified]

**Coincident inputs.** At $x=y$ the middle coefficient is $-4L(x)$ and the last is $L'(x)^2-8xL(x)$. If $L(x)\ne0$, these give the point at infinity and the tangent coordinate $L'(x)^2/(4L(x))-2x$. At a branch root the last coefficient is $L'(x)^2\ne0$. Both outputs are at infinity. [pcc:unverified]

**An infinite input.** For $(w:t)=(1:0)$ we get $(vX-uZ)^2$. This also covers two infinite inputs. In particular the three coefficients never vanish together at a valid input pair. The [formal checks](Quadratic.lean#L40) use only a field with $4\ne0$ and simplicity of the cubic's roots. [pcc:unverified]

## Keep all the signs in one form

For a nonzero label $t_i$ put $x(P_i)=s t_i$. Give each leaf a positive integer multiplicity $a_i$. The map $x(P)\mapsto x([a]P)$ is rational because negation fixes the output coordinate. Write it in coprime homogeneous coordinates of degree $e_a$, including the constant map when $a=0$. Such a pair has no common zero on the projective line. [pcc:unverified]

Substitute the coordinate maps of $[a]P$ and $P$ into $K$. It factors into the two linear forms for $[a-1]P$ and $[a+1]P$ over the rational function field. Both representations have coprime coefficients over the homogeneous parameter ring. For the left side use the nonvanishing just proved. For the right side reduce at any point, where a product of nonzero forms remains nonzero. By unique factorization the scalar between these two primitive forms is a nonzero constant. Thus [pcc:unverified]
$$e_{a-1}+e_{a+1}=2e_a+2,\qquad e_0=0,\quad e_1=1.$$
[Induction](Orders.lean#L7) gives $e_a=a^2$. This also proves nonconstancy when $p$ divides $a$. [pcc:unverified]

**Form the product.** Start with the linear form for $x([a_1]P_1)$. For each further leaf take the homogeneous resultant of the old form in $(u:v)$ with $K$ in those variables, using $x([a_i]P_i)$ for the other input. The elementary product rule follows by factoring the old form into linear forms and using multiplicativity of the resultant. Each factor contributes $K$ evaluated at its root, up to scalar. It follows fiber by fiber that the new form is nonzero and encodes exactly the two extensions of every previous sign pair. This includes all repeated and infinite roots. [pcc:unverified]

If $(d,b)$ are output and parameter degrees, the Sylvester determinant uses two old rows and $d$ quadratic rows. The degrees change to $(2d,2b+2da_i^2)$. After $k$ leaves there is one factor for each sign vector modulo global reversal. The [degree recurrence](Orders.lean#L24) gives [pcc:unverified]
$$d=2^{k-1},\qquad b=d\sum_i a_i^2.$$

## Which factors persist for every parameter?

Assume $AB\ne0$ and odd order for $E(\mathbb F_p)$. Use labels in $\mathbb F_p^*$, allowing repetitions. For every distinct label $t$, choose one square root of $L(st)$ and use the same reference lift at all its occurrences. For each sign vector $\epsilon$ write
$$c_t=\sum_{i:t_i=t}\epsilon_i a_i.$$
The generic sum is identically $O$ precisely when every $c_t=0$ as an integer. One direction follows from cancellation. Here is the other. [pcc:unverified]

The cubic $L$ has no field root, since a root would give a rational point of order two. It is therefore irreducible, as is every nonzero scaling. Two scaled cubics have the same monic normalization only if $A/t^2$ and $B/t^3$ agree. [The labels must then agree](Quadratic.lean#L64). Distinct label polynomials are coprime and separable and therefore have disjoint sets of simple roots even over the algebraic closure. [pcc:unverified]

Fix one label and a root $s_0$ of its polynomial. Embed the splitting field over the geometric parameter field in Laurent series with $s=s_0+v^2$. This is possible since every nonzero unit has a square root over the algebraically closed residue field in odd characteristic, lifted recursively. Only the chosen radical has the form $v$ times a unit in $v^2$. All others are units in $v^2$. Replacing $v$ by $-v$ reverses exactly the chosen label. If the sum is constant, subtract its transform. This gives $[2c_t]P_t=O$. For $c_t\ne0$, multiplication has positive coordinate degree by the preceding page, whereas $x(P_t)=st$ varies. This is impossible. [pcc:unverified]

Write $C$ for the number of balanced-by-label sign vectors and $U=2^k$. The exact power of $Z$ dividing the output form is $C/2$. Divide it out **before** evaluating at $(1:0)$. This gives a nonzero homogeneous parameter polynomial $G$ of degree $b$. Dividing by a fixed output monomial preserves nonvanishing of the form on every parameter fiber. A persistent factor meets every sampled parameter and cannot be charged as an isolated zero. [pcc:unverified]

## Local orders and the cost of a sign pair

In each of the local series fields below, split the remaining form into linear factors. Represent each root by coordinates integral in the local ring, at least one a unit. Their product is primitive since its reduction is a product of nonzero binary forms. The multiplier relating that product to the remaining form is therefore a unit. Orders of $G$ add over factors even when several roots coincide. The coordinate $1/x$ has order two at $O$ on the curve. A nonconstant sum specializing to $O$ thus contributes at least two in an unramified series parameter. [pcc:unverified]

**Sampled parameters.** For $s=u^{-2}$ with $u\in\mathbb F_p^*$, no leaf is a branch point. The signs of rational leaves remain distinct. A pair modulo simultaneous reversal accounts for two signed events at most, both paid by the order just found. Count only nonmatching events. Write $X_*$ for their total over distinct sampled $s$ for this tuple. At most two values of $u$ give any one $s$. [pcc:unverified]

**Infinity.** In $v^2=1/s$, all radicals are Laurent series with leading order $-3$. Each point, and hence each sum, specializes to $O$. Replacing $v$ by $-v$ reverses all leaves, so each sum coordinate is invariant. Its order in $v$ is twice its integer order in $1/s$. Each surviving pair spends at least one unit downstairs, a total of at least $(U-C)/2$. [pcc:unverified]

**Zero.** Orient every base radical over zero at the same $\sqrt B$. Of the $U$ signs let $B_0$ count those with $\sum\epsilon_i a_i=0$ and $E_0$ count those also satisfying $\sum\epsilon_i a_i t_i=0$ using integer representatives. Balanced signs specialize to $O$. By translation invariance, the differential $dx/(2y)$ pulls back under addition to the sum of the two differentials. Its constant coefficient on such a branch is $\sum\epsilon_i a_i t_i/(2\sqrt B)$. Vanishing forces the sum's local parameter to have order at least two. The order of $1/x$ is then at least four. Subtract the $C$ persistent signs from **both** counts. [pcc:unverified]

Adding these disjoint costs gives the [order bound](Orders.lean#L77) [pcc:unverified]
$$X_*+(U-C)/2+(B_0-C)+(E_0-C)\le b.$$

## What this supplies to the population proof

**Uniform family.** Start with two ordered seven-letter words and negate the second. Use nonzero labels, unit leaf weights and the opposite-free words of [#8357](../p61_interval_m7_20261215/REPORT.md). For an upper bound we can allow every sign assignment when counting nonmatching events. A balanced-by-label equality between two opposite-free words is a permutation, with at most $7! f^7$ possibilities for $f$ signed lifts. Charge these separately. [pcc:unverified]

Each of $h^{14}$ ordered label tuples has parameter degree $14\cdot2^{13}=114688$. We may drop the endpoint deductions. Let $R_u$ count nonmatching occurrences. Since $h=\lfloor p^{1/7}\rfloor$ and a prime is no seventh power, $h^7\le p-1$. The [family inequality](Ceiling.lean#L66) gives [pcc:unverified]
$$\frac{\sum_{u\ne0}R_u}{p-1}\le\frac{229376h^{14}}{p-1}\le 14\cdot4^7h^7.$$

**Tighter P-61 check.** Require the first two labels to be distinct within each half and forbid opposite pairs there. Compress equal labels in each half into one weighted leaf. Its weight is its multiplicity. Keep separate leaves across halves. For half $i$ let $s_i$ count signs and $g_i$ sum squared weights. For the pair, $U=s_i s_j$ and $2b=s_i s_j(g_i+g_j)$. Summing the doubled order bound over the grid yields [pcc:unverified]
$$2\sum X_*+F^2+2\sum B_0+2\sum E_0\le 2F G_1+5\sum C,$$
where $F=\sum s_i$ and $G_1=\sum s_i g_i$. The [five totals](../p61_excluded_fibers_20261215/fibers.csv) are inherited. At $p=2^{61}-1$, $h=420$, the [formal endpoint](Ceiling.lean#L90) gives [pcc:unverified]
$$\sum X_*\le523801157574885009535641136061160863411040.$$
After multiplying by two and dividing by $(p-1)h^7$, this ceiling lies strictly between 197070 and 197071. The actual count could be much lower. Both derivations fit the $28\cdot4^7h^7$ mean cap. The curve order 2305843010027268529 is supplied by the benchmark. [pcc:unverified]

## Checks, scope and offline reproduction

The [two polynomial checks](controls.rs#L118) use $A=B=1$ with labels $(1,2,1,2)$ modulo 7 and $(1,4,2,3)$ modulo 101. They compute the full Sylvester determinants with integer reduction. Each prefix has the expected degree and coefficient gcd one. A separate test checks all 24 position permutations per input. These examples concern polynomial identities. They require no group-order assumption. [pcc:unverified]

| Quantity | Repeated | Distinct |
|---|---:|---:|
| Persistent exponent of $Z$ | 2 | 0 |
| Affine degree of first surviving coefficient | 26 | 24 |
| Order at infinity | 6 | 8 |
| Order at zero | 2 | 8 |
| Remaining degree | 24 | 16 |
| Distinct exterior roots | 12 | 8 |

After stripping the zero factor and making the exterior polynomial monic, its gcd with its derivative is squarefree and squares back to the whole polynomial. The [full forms](controls.csv) list coefficients by increasing power of $Z$ separated by vertical bars, and then increasing power of $s$. The [negative test](controls.rs#L187) catches the identically zero premature evaluation. [pcc:unverified]

**Verification boundary.** Lean checks the quadratic identities, the recurrences and the resulting inequalities from local order lists. The local series, group law, resultant product formula and correspondence to curve events are written proofs. The [proof map](PROOF_MAP.md) distinguishes the two. This neither constructs a target solver nor estimates a runtime from polynomial degree. The [prior counting range](../p61_interval_population_20261215/REPORT.md) still depends on additional hypotheses. Actual setup, failed queries, witness checks, collection, matrix work and verification require a cold measurement alongside matched Pollard rho. The [Dickson question](https://github.com/isogeny-labs/crypto/pull/5289) remains open. [pcc:unverified]

With Lean 4.35.0, Rust (tested with 1.100.1), Bash, GNU tools and the [pinned inputs](sources.sha256), run these commands in this directory. No S3 or network is required. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

[Replay](replay.sh) · [Audit](audit.log) · [Axiom reports](axioms.log) · [Render](render.sh) · [pcc:unverified]
