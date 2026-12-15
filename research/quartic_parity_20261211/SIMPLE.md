# Absolute simplicity without the inert-two assumption

Use the [family in the main statement](README.md) with $p\ge5$ prime. The following classification is for ordinary polynomials satisfying the Weil conditions with a prime value at one. It applies in particular when both orders are prime. [pcc:unverified]

**Criterion.** Write $K=\mathbf Q(\pi)$ for a root of $F$. The simple threefold loses absolute simplicity if and only if one of these alternatives occurs.

1. $a=b=0$. The degree drops on cubing $\pi$.
2. $\pi=\alpha w$ for a primitive seventh root of unity $w$ and an algebraic integer $\alpha$ in $\mathbf Q(\sqrt{-7})$ of norm $p$. The degree drops on taking the seventh power. Here $a,b$ are both odd.

These alternatives are disjoint and include trace zero. The second case contributes at most a bounded number of polynomials per field.

## Irreducibility and extensions

Every nonconstant monic integral factor has absolute value at one at least $(\sqrt p-1)^{\deg}>1$, since each root has absolute value $\sqrt p$. Thus $F(1)$ prime forces irreducibility by Gauss's lemma. This also excludes repeated roots and real endpoints. No reduction modulo two is needed. The $p$-unit middle coefficient and reciprocal form give Newton slopes 0 and 1 with multiplicities three. In the Honda–Tate classification the local invariants at $p$ vanish modulo one because the normalized valuations are integers. There is no real place, and the other finite invariants vanish. The exponent is one and the ordinary simple isogeny class has dimension three.

For every $n\ge1$, the characteristic polynomial over the degree-$n$ extension has the six conjugate powers as roots with multiplicity. If $\mathbf Q(\pi^n)=K$ it is irreducible. If the degree drops, put $E=\mathbf Q(\pi^n)$. Conjugation acts on $E$ by $\pi^n\mapsto p^n/\pi^n$. It is nontrivial since $\pi^{2n}=p^n$ contradicts the ordinary valuations. Thus $[E:\mathbf Q]$ is even and a proper divisor of six, so $E$ is imaginary quadratic. The new polynomial is a cube of an irreducible quadratic. The valuations after extension still give normalized slopes zero and one, so Honda–Tate gives an ordinary elliptic class with exponent one. The threefold becomes isogenous to its cube. Any proper geometric abelian subvariety would be defined over a finite extension, so this tests absolute simplicity in both directions.

## A relative norm argument

Suppose the degree drops. Let $\delta=N_{K/E}(\pi)$ and
$$
 \xi=\pi^3/\delta .
$$
Since $\delta^n=N_{K/E}(\pi^n)=\pi^{3n}$, $\xi$ is a root of unity in $K$. Its relative norm is one.

If $\xi\in E$, then $\pi^3\in E$. The relative minimal polynomial has degree three and is $T^3-\pi^3$. Taking its norm gives $a=b=0$. Conversely in this case $F(T)=T^6+cT^3+p^3$ gives the claimed degree drop directly.

If $\xi\notin E$, then $E(\xi)=K$ because $[K:E]=3$. The degree of $\mathbf Q(\xi)$ divides six, cannot be one and cannot be two since a compositum of two quadratic fields has degree at most four. Euler's totient is even beyond order two. Thus $K=\mathbf Q(\xi)$ is cyclotomic of degree six, with order one of $7,9,14,18$ for $\xi$ (solve $\varphi(m)=6$). Even orders are impossible because the order-two component $-1$ has relative norm $-1$ in degree three and the odd component cannot cancel it. At order nine the subgroup over the quadratic field consists of exponents $1,4,7$ and the norm is $\xi^{12}\ne1$.

This leaves order seven, with quadratic subfield $E=\mathbf Q(\sqrt{-7})$. Choose $w$ in the seventh roots with $w^3=\xi$. Then $\alpha=\pi/w$ has cube in $E$. If $\alpha\notin E$, the cyclic extension $K/E$ gives a distinct conjugate with the same cube. Their ratio would put a primitive third root in $K$, contradicting uniqueness of its quadratic subfield. Hence $\alpha\in E$, integral of norm $p$. Conversely such a product has seventh power in $E$, as claimed. This proof needs no nonzero relative trace or assumption that $K$ was initially Galois.

## Exact enumeration of the second alternative

Choose $S=w+w^2+w^4$ with $S^2+S+2=0$ and $\mathcal O_E=\mathbf Z[S]$. The conjugate is $-1-S$. These identities follow by grouping the six nontrivial seventh roots according to quadratic residues. Write $\alpha=x+yS$. Its norm equation is
$$
 x^2-xy+2y^2=p,\qquad (2x-y)^2+7y^2=4p.
$$
There are at most two ideals of norm $p$ and the only units are $\pm1$. Thus at most four possible generators for a fixed choice of $S$. Every primitive $w$ is conjugate to the chosen one, which merely changes $\alpha$ by a field automorphism. For odd $p$ the norm forces $x$ odd and $y$ even, hence $\alpha\equiv1\bmod2$. Reducing the six conjugates of $\pi$ at a prime above two then gives the six distinct primitive seventh roots, so $F\bmod2=\Phi_7$ and $a,b,c$ are odd.

In [powers.rs](powers.rs) the first three power sums are the quadratic traces of $\alpha S,\alpha^2 S,\alpha^3\overline S$, because 1 and 2 are squares modulo seven and 3 is a nonsquare. Newton identities recover $a,b,c$. For example the [supplementary check](extra.txt) finds
$$
 p=149,\qquad (a,b,c)=(25,513,6189),\qquad (r,t)=(3946139,2823661).
$$
Both orders are prime, yet the class splits over degree seven. Discarding only the cubic family would overcount the absolutely simple population.

As an independent test write $s_j=\sum_i\pi_i^j$. Over extension degree $n=3,7$, the polynomial is a cube of a quadratic precisely when, for some integer $w_0$,
$$
 (s_n,s_{2n},s_{3n})
 =(3w_0,3(w_0^2-2p^n),3(w_0^3-3p^n w_0)).
$$
The first three sums determine the reciprocal sextic by Newton identities. The verifier obtains all sums through 21 directly from $F$ and checks both alternatives, as specified in the protocol.
