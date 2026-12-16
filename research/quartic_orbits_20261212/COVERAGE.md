# Coverage and signed absence

These are finite computer-assisted arguments for the five frozen fields. The coordinate normalizations build on [L13](https://github.com/isogeny-labs/crypto/blob/c5c93666221a6bf1a1e1d1f76e3e5c0483350493/research/quartic_sign_census_20261211/COVERAGE.md). The orbit reductions below preserve existence. They need not identify all equivalent curves. [pcc:unverified]

## Target set

In the [reciprocal convention](README.md), expanding the six Weil roots bounds $|a|,|b|,|c|$ by $6\sqrt p,15p,20p^{3/2}$. The two orders are greater than two by $(\sqrt p-1)^6>2$, forcing odd $c$. Every proper integral monic factor would have absolute value at one at least $(\sqrt p-1)^{\deg}>1$, impossible since the order is prime. Irreducibility eliminates repeated roots and real endpoints. Conversely three distinct roots of
$$
 h(X)=X^3+aX^2+(b-3p)X+c-2pa
$$
in $(-2\sqrt p,2\sqrt p)$ give a Weil polynomial by $F(T)=T^3 h(T+p/T)$. Ordinarity is $p\nmid c$. The ordinary slopes give vanishing Honda–Tate invariants and a simple threefold.

[targets.rs](targets.rs) compares the discriminant and endpoint interval with a Sturm interval from [roots.rs](roots.rs) and tests the direct variations for every odd $c$ in the box. See [the exact root calculations](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/CHECKS.md#two-root-calculations). For absolute simplicity we use [the relative norm proof](https://github.com/isogeny-labs/crypto/blob/072e9d10d458792637fb07092e8e2055856492d3/research/quartic_parity_20261211/SIMPLE.md). A power dropping degree would generate an imaginary quadratic field $E$. The norm-one root of unity $\pi^3/N_{K/E}(\pi)$ either belongs to $E$ or generates $K$ over $E$. The first case forces the cubic exception and the second leaves only order seven. [powers.rs](powers.rs) checks $a=b=0$ and the explicit products of a primitive seventh root with a norm-$p$ integer of $\mathbf Q(\sqrt{-7})$ against a separate power-sum test for the third and seventh powers being elliptic cubes. The numbers dropped are 1, 0, 4, 2 and 6 in increasing field order. This includes the zero-trace boundary.

The three counts in degrees one through three must be
$$
 (p+1+a,\ p^2+1+2b-a^2,\ p^3+1+a^3-3ab+3c).
$$
These triangular Newton equations determine the sign even at $a=0$. We retain negative counts as immediate absences. For all other targets [lib.rs](lib.rs) indexes by first count, then pair, then triple, checking bounds and uniqueness. An empty prefix rules out all outstanding targets under it. Only a smooth exact match retires a key. All signs are searched concurrently, so an early orbit hit never removes its partner. The logs record the last first witness and the remaining compatible orbits separately.

## Marked atlas for positive first count

Send a rational point to $[0:1:0]$ with tangent $z=0$ and scale the equation to give $y^3z$. Translating $y$ by a linear combination of $x,z$ kills the $xzy^2,z^2y^2$ coefficients. This leaves
$$
 y^3z+A x^2y^2+yC_3(x,z)+D_4(x,z)=0.
$$
Subscripts on coefficients below mean powers of $x$, with the remaining degree in $z$. To normalize a leading nonzero tangent coefficient $s$, substitute $sz$ for $z$ and divide by $s$.

* Contact two has $A\ne0$. Normalize $A=1$. Substitute $x+kz$ for $x$ and $y-(2kx+k^2z)/3$ for $y$. The quadratic coefficient stays $x^2$ and $C_3$'s leading coefficient changes by $-4k/3$, so kill it. There are eight free entries.
* Contact three has $A=0$ and a nonzero leading cubic coefficient. Normalize it to one and use $x+kz$ to kill the next coefficient by the increment $3k$. There are seven free entries.
* At contact four both previous coefficients vanish. The leading quartic coefficient is nonzero, since otherwise the tangent is a component, impossible by smoothness and Bézout. Normalize it to one and use $x+kz$ to kill the next quartic coefficient by the increment $4k$. There are six free entries.

For $t\in\mathbf F_p^\times$ substitute $(t^{-u}x,t^{-v}y,z)$ and multiply by $t^{3v}$. Use $(u,v)=(1,2),(2,3),(3,4)$ respectively. The constraints above are fixed and the weights on the degree-three and degree-four binary blocks at index $i$ are $2v-ui$ and $3v-ui$. The forced zero at the leading cubic slot in contact four needs no weight.

Encode each block by the integer with coefficient $i$ at digit $i$ in base $p$. Take the least cubic code under scaling, then the least quartic under its cubic stabilizer. This selects exactly one pair per scaling orbit since every map between two representatives with the same cubic fixes that cubic. Count every stabilizer element, including on zero blocks. For full stabilizer size $s$ add $(p-1)/s$ to the mass. [marked.rs](marked.rs) checks the cubic mass and the full mass at every contact, cumulatively $p^8+p^7+p^6$. At 17 there are 188,039 representatives with nontrivial stabilizer.

Over each extension of size $q$, fix $[x:z]=[x:1]$. Writing $h=Ax^2/3$, the substitution $y=v-h$ gives
$$
 v^3+(C-3h^2)v+D+h(2h^2-C).
$$
Tabulate all root multiplicities as counts of distinct field elements for the $q^2$ coefficient pairs. In degree three split the quartic block into its two low and three high digits for evaluation. At $[1:0]$ count the remaining quadratic or lower polynomial directly, and include the marked point once. Conjugate directions have equal counts and receive their exact Frobenius orbit weights. [marked.txt](marked.txt) is cumulative within each field. The n2 and n3 columns count models reaching those extensions. The last_first column uses evaluated representatives and counts only orbits reached by marked forms.

## External atlas for first count zero

Send a rational point off the curve to $[0:1:0]$. Divide by the leading coefficient in $y$ and translate $y$ to remove its cubic term. The result is
$$
 y^4+Q(x,z)y^2+C_3(x,z)y+D_4(x,z)=0.
$$
Diagonalize $Q=ax^2+bz^2$. For a fixed nonsquare $e$, use $(a,b)=(0,0),(1,0),(e,0),(1,1),(1,e)$. Indeed the rank-one coefficient has two square classes. In rank two any diagonal form $u x^2+v z^2$ represents one because the sets of $u x^2$ and $1-v z^2$ each have size $(p+1)/2$. Take an orthogonal complement and scale.

[pointless.rs](pointless.rs) fixes $y$ and uses these subgroups on the column $(x,z)$.

* Rank zero uses all invertible diagonal matrices.
* Rank one uses $x\mapsto\pm x,\ z\mapsto r x+s z$ for any $r$ and $s\ne0$.
* Rank two uses columns $(u,v)$ and $t(-bv,u)$ where $u^2+bv^2=1$ and $t=\pm1$. The second column spans the orthogonal line and has norm $b$, so these give all isometries even for split forms.

Choose the least cubic per orbit by marking every image, computing its stabilizer explicitly. Verify the orbit-stabilizer product and total cubic mass $p^4$. For a direction with evaluated coefficients $m,n$ of $Q,C$, the allowed set for $D$ is
$$
 S(m,n)=\mathbf F_p\setminus\{-y^4-my^2-ny:y\in\mathbf F_p\}.
$$
First require $d_4\in S(a,c_3)$ at infinity. Fix $d_1,\ldots,d_4$. At each finite $x$ intersect the allowed bit mask shifted cyclically by $-\sum_{i>0}d_i x^i$. Exactly the surviving bits give $d_0$ with no rational point anywhere. This tests $p$ choices together. Pointlessness is invariant under the subgroup, so only now minimize the quartic code under the cubic stabilizer. For each cubic, summing stabilizer indices must recover the number passing the masks. A direct count rechecks zero at every retained representative. Count the extensions by enumerating $y$ for weighted directions.

In [pointless.txt](pointless.txt) passed counts survivors for cubic representatives before quartic minimization. The mass restores all cubic and quartic images within each shape. Summed across shapes, the numbers of representatives and restored models are respectively 860 and 11,193 at 5, 1,839 and 39,667 at 7, 5,088 and 225,064 at 11, 7,303 and 337,628 at 13, and 20,424 and 1,683,022 at 17. The counts include singular candidates. Pending is the number of zero-point targets remaining after each shape.

## Branch atlas and both hyperelliptic twists

The quotient by the hyperelliptic involution is a projective line over the finite field since a genus-zero curve there has a rational point. The eight branch points give the even-subset module modulo complements on two-torsion. For Frobenius cycles of lengths $d_i$, its polynomial is $\prod(T^{d_i}-1)/(T-1)^2$ modulo two. Since $F(1)$ is odd, the multiplicities of one before dividing must sum to two. Each is $2^{v_2(d_i)}$. Only two odd cycles summing to eight work. Expanding gives $3+5$ for parity 01 and $1+7$ for 11. See [the branch argument](https://github.com/isogeny-labs/crypto/blob/072e9d10d458792637fb07092e8e2055856492d3/research/quartic_parity_20261211/GEOMETRY.md).

For $3+5$ fix one irreducible cubic. The projectivity matching ordered triples of conjugate roots in Frobenius order is unique and hence rational. No quintic root can become rational. Run through all monic irreducible quintics. For $1+7$ send the rational branch to infinity. With a monic septic, translate to remove the sixth-degree coefficient if $p\ne7$. Then replace $x$ by $t x$ and divide by $t^7$ to make the nonzero constant one. The seventh power map is bijective on each of these five multiplicative groups. At 7 skip translation and keep all sixth-degree coefficients. The normalization is unique under the chosen changes, with mass factor $p(p-1)$ away from 7 and $p-1$ at 7. The latter may leave isomorphic duplicates.

[branches.rs](branches.rs) rejects a root of the variable factor over any extension of degrees one through three. This excludes all reducibles of degrees five and seven, and no irreducibles of those degrees. The restored totals equal $(p^d-p)/d$ by counting elements of exact prime degree. For each branch set the equation is unique up to a constant square class, since a rational function with even valuations on the line is a square times a constant by triviality of its degree-zero divisor class group. Count square fibers, adding one point at infinity for a septic or two for a monic octic. A nonsquare twist complements the counts to $2(p^j+1)$ for odd $j$ and preserves them for even $j$. This realizes the opposite sign. [branches.txt](branches.txt) records hits per partition before doubling.

## Independent verification

In characteristic at least five Euler's identity makes geometric singularity equivalent to a common geometric projective zero of the partial cubics. In its absence they form a homogeneous system of parameters and hence a regular sequence in the polynomial ring. The quotient has Hilbert series $(1+t+t^2)^3$, zero above degree six. Conversely evaluation at a common projective zero precludes spanning any such degree. The search checks rank 36 in degree seven over the base field. Controls include a smooth Fermat quartic, a rational singularity, a repeated branch root and $(x^2+ay^2)^2+z^4$ with $-a$ nonsquare and only nonrational singularities.

[verify.rs](verify.rs) imports no search code. It constructs finite fields by proving the nonzero elements form a single cycle under multiplication by the generator. It rebuilds the gradient matrix in degree eight (rank 45) and uses Sylvester rank for squarefreeness. It counts affine plane fibers by the degree of the gcd with $Y^q-Y$, which has simple roots exactly at the field elements. It scans infinity directly and compares the gcd to enumeration on every fiber for $q\le49$ and at $x=0$ always. For hyperelliptic curves it scans every affine abscissa and checks infinity including nonsquare leading terms.

The verifier reconstructs the signed sextic, checks both orders by substitution and trial division, and checks each realized order independently by
$$
 \binom{N_1+2}{3}+N_1(N_2-N_1)/2+(N_3-N_1)/3-pN_1.
$$
The first three terms count effective degree-three divisors by closed point degrees. By Riemann–Roch precisely the $N_1$ classes $K_C-P$ contribute $p$ extra divisors. The verifier also applies this identity to the hyperelliptic twist. No opposite plane equation is inferred from the order check.
