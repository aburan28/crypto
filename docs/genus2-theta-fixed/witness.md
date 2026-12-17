# Two principal polarizations on the same ordinary simple surface

[General theorem and replay](README.md) · [Earlier comparison](../genus2-theta-isogeny/README.md) · [Native checker](check.rs)

**The answer depends on the underlying surface.** Over $k=\mathbb F_{17}$ the Weil restriction in #8475 admits only geometrically split principal polarizations over $k$. A second ordinary $k$-simple surface over this same field admits both types. On the latter surface one can switch the rational theta count from **1 to 18** while keeping the abelian variety, group law and Frobenius fixed.

Write $K=k[u]/(u^2-3)$ and let $\sigma$ negate $u$. Write $R$ for restriction of scalars from $K$ to $k$. Both elliptic models use the equation $y^2=x^3+ax+b$. In the table $S$ is defined separately on each surface. The entries are representatives up to automorphisms over $k$.

| Surface | $(a,b)$ | Surface count over $k$ | Polarization relative to product | Theta type | Theta over $k$ | Theta over $K$ |
| --- | --- | ---: | --- | --- | ---: | ---: |
| $A_0=R(E_0)$ from #8475 | $(1,5+u)$ | 291 | $1$ | axes | 1 | 581 |
| same $A_0$ | | 291 | $23-4S$ | axes after changing coordinates | 1 | 581 |
| $A=R(E)$ | $(u,2+3u)$ | 321 | $1$ | axes | 1 | 641 |
| same $A$ | | 321 | $2+S$ | smooth genus two | 18 | 352 |

## The two real orders

Use the descended product polarization $\lambda_0$ for adjunction $\dagger$. Over $K$ the factors are $L,L^\sigma$ for the relevant elliptic curve $L$. Frobenius $\pi$ exchanges the factors. Its square acts by the respective $K$-Frobenius, with trace $t=290-\#L(K)$. Thus

$$
P_\pi(T)=T^4-tT^2+289,\qquad S=\pi+\pi^\dagger,\qquad S^2=34+t=D.
$$

Indeed $\pi^\dagger=17/\pi$ and $\pi^2+289/\pi^2=t$. See [Milne, Abelian Varieties, §19](https://www.jmilne.org/math/xnotes/AVs.pdf#page=41). The two traces are $-1,-31$, giving $D=33,3$. Both curves are ordinary since $17\nmid t$, hence so are the surfaces. Both polynomials are irreducible. There are no real roots. In a monic integer quadratic factorization the linear coefficients must be opposite. If zero, the discriminant in $T^2$ would be nonnegative. Otherwise the constant terms coincide and equal $\pm17$, forcing a square equal to $t\pm34$. Neither value works. An elliptic subvariety over $k$ would give a quadratic factor. This gives simplicity over $k$.

Write $S$ on the product as $\left(\begin{smallmatrix}0&s^\dagger\\s&0\end{smallmatrix}\right)$, so $\deg s=D$. The ring of symmetric integral $k$-endomorphisms is $\mathbb Z[S]$ in both cases. Here are the details.

1. The rational endomorphism algebra over $k$ contains the quartic field $\mathbb Q[\pi]$. Its dimension is at most four by the injection on Tate modules and the centralizer of a matrix with four distinct eigenvalues. See [Milne, Theorem 12.5 and Proposition 12.9](https://www.jmilne.org/math/xnotes/AVs.pdf#page=21). Adjunction is a nonidentity field involution fixing $S$, so its fixed field is $\mathbb Q(S)$.
2. All integral endomorphisms are algebraic integers. For $D=3$ the order is already maximal. For $33$ the only larger possibility contains $(1+S)/2$. Then $S=1$ on geometric two-torsion. Since $17$ is odd, this forces $\pi^2+\pi+1=0$ there, so $\pi^3=1$. This contradicts exchange of the two distinct axes by $\pi^3$.

Any principal polarization over $k$ has the form $\lambda_0 H$ with $H=x+yS$ a symmetric unit. Restricting its line bundle to an elliptic axis gives positive degree $x$. Its norm is $\pm1$, and reduction modulo three excludes $-1$. Thus $x^2-Dy^2=1$ and both real embeddings are positive. The smallest solutions with $y>0$ are respectively $\epsilon=23+4S$ and $2+S$, taking $S$ positive in the chosen embedding. Checking smaller $y$ suffices since $x+y\sqrt D$ increases with $y$. Dividing any positive norm-one unit by a suitable power of $\epsilon$ puts it in $[1,\epsilon)$, where only 1 is possible. Pullback by $\epsilon^n$ multiplies $H$ by $\epsilon^{2n}$. Hence at most two classes occur on each surface.

### Why the #8475 surface cannot work

For $D=33$ put $g=6+S$. Then $g^2=3\epsilon$ and $(6-S)g=3$. Its kernel is the kernel of $S$ on three-torsion, of order nine. In product coordinates this is the product of the order-three kernels of $s$ and $s^\dagger$. The first is defined over $K$ and the second is its conjugate. Quotienting the axes individually gives $h:A_0\to R(C)$, with $hh^\dagger=3$. Equality of kernels gives a $k$-isomorphism $i:R(C)\to A_0$ with $g=ih$. Consequently $ii^\dagger=\epsilon$ and $i^\dagger\epsilon^{-1}i=1$. This realizes the odd class as another descended product.

For distinctness, on $E_0[3]$ the only eigenvalue of $K$-Frobenius is 1. Two stable lines would give full rational three-torsion, impossible since $9\nmid291$. The flex with abscissa $7+4u$ therefore gives the unique stable line. [Vélu's formula](https://math.mit.edu/classes/18.783/2025/LectureNotes5.pdf#page=7) gives $C$ with coefficients $(5+3u,14+13u)$. Its $j=13+2u$ and its conjugate both differ from $j(E_0)=4+12u$. A polarized product isomorphism must carry each axis to an axis, since the two projection degrees on an elliptic factor of polarization degree one add to one. Thus the two classes are distinct, both split. This rules out a smooth theta for **any** principal polarization over $k$ on $A_0$.

On a restriction of scalars the rational points are $(P,P^\sigma)$, so the descended axes have only the origin over $k$. Over $K$ they have $2\#L(K)-1$ points. Translating a theta by a rational point preserves these counts. In fact two effective theta divisors for one principal polarization are related by a unique translation geometrically, hence by a rational translation if both descend. Their line bundles differ in $\operatorname{Pic}^0$, the polarization identifies the surface with its dual, and each bundle has a one-dimensional space of sections by [Milne, §12 and Theorem 13.3](https://www.jmilne.org/math/xnotes/AVs.pdf#page=25).

## A smooth theta on the 321-point surface

Now $s:E\to E^\sigma$ has degree three. Put

$$
H=2+S=\begin{pmatrix}2&s^\dagger\\s&2\end{pmatrix},\qquad
p=\begin{pmatrix}1&-s^\dagger\\0&2\end{pmatrix}.
$$

Here $H$ is over $k$, while $p$ is only needed over $K$. Direct multiplication gives $H^{-1}=2-S$ and $p^\dagger Hp=2$. The map $p$ is a degree-four étale isogeny **to the same product**. Its kernel is the graph of $s$ on $E[2]$, because $s^\dagger s=3$ acts as one there.

### A short obstruction to splitting

Once $\lambda_0 H$ is realized as a principal polarization, it cannot split even geometrically. Suppose an elliptic factor maps in by $(a,b)$ and the restricted polarization has degree one as a line bundle. Completing the square in two ways gives

$$
2=\deg(2a+s^\dagger b)+\deg b
 =\deg a+\deg(sa+2b).
$$

This follows by expanding the two adjoint products. Use zero for the degree of the zero homomorphism. If either component vanishes, the original restriction degree is even. If $\deg a=2$ then $sa=-2b$, forcing $6=4\deg b$, impossible. The same holds with the roles reversed. Both maps would have degree one, implying $E\simeq E^\sigma$ geometrically. But $j(E)=10+9u$ is outside $k$.

By [Weil's classification as stated by Howe, Nart and Ritzenthaler, Theorem 1.3](https://www.numdam.org/item/10.5802/aif.2430.pdf#page=3), eliminating the two geometric product cases leaves a polarized genus-two Jacobian over $k$. The geometric conclusion also agrees with [Howe, Leprévost and Poonen, Proposition 3](https://math.mit.edu/~poonen/papers/large.pdf). The following construction realizes the polarization and supplies its actual divisor.

### A curve upstairs and its quotient

Use $x:E\to\mathbb P^1$ and $x':E^\sigma\to\mathbb P^1$ including infinity. On the source of $p$ take the fibre product $Z$ cut out by

$$
x'(Y)=M(x(X)),\qquad M(z)=\frac{z+5u}{13uz+1}.
$$

The determinant of $M$ is 10. To verify invariance under the kernel of $p$, take $r$ a root of $z^3+uz+2+3u$. This cubic has no root in $K$ since $\#E(K)$ is odd. On two-torsion, $\pi^\dagger=\pi^{-1}$ and $F=\pi^2$ cycles the three nonzero points. Thus $1+F^{-1}=F$ there, and $S=\pi(1+F^{-1})=\pi^3$. The abscissa of $s(r,0)$ is $r'=r^{17^3}$.

On an elliptic curve with linear coefficient $a$, translation by $(r,0)$ induces on the $x$-line the matrix
$$
T_a(r)=\begin{pmatrix}r&2r^2+a\\1&-r\end{pmatrix}
$$
by the chord law. With the displayed coefficients of $M$ as its matrix, reduction modulo the cubic gives
$$
M T_u(r)=(12+2u+6ur+4r^2)\, T_{-u}(r')M .
$$
The same identity at the two conjugate roots follows by raising to powers of 289. This gives a small certificate for the choice of $M$. One can find the matrix by solving the intertwining equation for its four entries by trying both square roots of the determinant ratio. The Rust replay checks the identity in the cubic field.

The two branch sets are disjoint. In fact $M(\infty)$ is finite and $K$-rational, hence outside the second branch set. All four first branch points are translates of infinity by two-torsion, and the corresponding translations preserve the second branch set. The checker also substitutes all four values. It follows that $Z$ is smooth and geometrically connected. The two geometric quadratic function fields have distinct ramification and hence are linearly disjoint. The degree-four map to the line has eight branch values, each with two simple ramification points. Riemann–Hurwitz gives genus five.

The graph acts freely by translations and preserves $Z$. Thus its image $D_1=p(Z)$ is a smooth divisor over $K$, with $p^*D_1=Z$ by étale descent. The degree-four unramified quotient has genus two. The equation of $Z$ pulls back a divisor of bidegree $(1,1)$ on the two lines, so its line bundle is the exterior product of $\mathcal O_E(2[0])$ and $\mathcal O_{E^\sigma}(2[0])$. It is ample, so $D_1$ is ample by finite surjective pullback. Its polarization pulled back by $p$ is twice the product polarization. Since $p^\dagger Hp=2$, cancellation of isogenies in rational homomorphisms gives $\lambda_{D_1}=\lambda_0 H$. This is principal by the explicit inverse of $H$.

### Descent to the specified surface

The divisor $D_1$ is symmetric under negation because its defining preimage uses only abscissas. Its Galois conjugate under the original restriction-of-scalars descent is another symmetric divisor for $\lambda_0H$, since $H=2+\pi+\pi^\dagger$ is over $k$. Their unique translating point is in $A(K)$ and equals its own negative. But $\#A(K)=321^2$ is odd. The translation is zero, proving descent to **this** $A/k$. This argument avoids assuming that the triangular matrix $p$ descends.

The Frobenius trace of $A$ is zero and the trace of its square is $2t=-62$. The [Jacobian point-count formula, Milne, Theorem 11.1](https://www.jmilne.org/math/xnotes/JVs.pdf#page=35) gives $18$ and $352$ for the curve over $k$ and $K$. The symmetric divisor misses the origin. If both representatives should contain the origin, translate $D_1$ by the negative of any of its 18 rational points. This preserves the polarization and the count.

## Independent finite check

For $(P,Q^\sigma)\in A(K)$ record just $(P,Q)\in E(K)^2$. The nontrivial descent action swaps these entries. On this finite set $\pi$ acts by swap, and $\pi^\dagger=[17]\pi^{-1}$, so the two off-diagonal maps of $S$ act by 18 in these coordinates. In particular $p$ acts by $(X,Y)\mapsto(X-18Y,2Y)$. This is bijective on $K$-points since the groups have odd order. The rational pair $(P,P)$ lifts uniquely to $(10P,161P)$ using $322P=P$.

[The checker](check.rs) evaluates the upstairs equation on all 103,041 pairs, maps the solutions down, tests invariance under swap, and counts fixed points. It checks the rational subset again by the inverse lift. Testing these pairs alone cannot establish divisor descent. The geometric argument above supplies that step.

The point table consists of 321 successive multiples of one point, checked as a set against exhaustive solution of the elliptic equation. The [transcript](counts.txt) records the nine abscissas on the first axis in the basis $(1,u)$. The older degree-three quotient and its field arithmetic are also checked in [the #8475 replay](../genus2-theta-isogeny/check.rs).
