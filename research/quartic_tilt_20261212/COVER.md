# Root boxes with cost proportional to the eighth-ninths power

**Lemma.** In the original Weil region, among separable sextics with $W\le\tau$, the number with no hit through $p^\eta$ satisfies
$$
 \boxed{O_\eta\!\left(p^2\tau^{8/9}\log p\,(1+\log(1/\tau))^4\right)}
 \qquad (p^{-1/12}\le\tau\le1).
$$
Here $\eta>0$ is fixed and a bounded number of primes can be deleted. The proof uses [the tilted sieve](BOX.md). [pcc:unverified]

## 1. Scales and the mesh

Normalize the cubic as $H(X)=p^{-3/2}h(\sqrt p X)$ with ordered roots $x<y<z$ in $(-2,2)$. Reflect in zero if necessary to have $y-x\le z-y$. This negates the signed odd coefficients and preserves both mass and the hit test.

Use dyadic upper bounds $g,s,L,R$ for the near gap $y-x$, span $z-x$, and distances $x+2,2-z$ respectively. For each, first take the maximum with $\rho=\tau^2$, then round up to a power of two. We have $g\le s$ and $\max(L,R,s)\asymp1$. Define
$$
 A=\max(L,g),\quad B=\max(R,s),\quad C=\max(L,s),\quad
 M=\min(A,B),\quad d=\min(L,g),\quad e=\min(R,s).
$$
These letters denote scales only. Use the enlarged weight
$$
 W_* =g s^2 B\sqrt{L A C R}.
$$
It satisfies $W_*\ll\tau$. Indeed with no flooring, the three gaps have product comparable to $gs^2$. The three distances to the left endpoint are comparable to $L,A,C$, those to the right to $B,B,R$, since $z-y\ge(z-x)/2$. If a gap or span was floored, one factor outside the square root is $O(\rho)$. If an endpoint distance was floored, one inside is $O(\rho)$. All remaining factors are bounded. This includes simultaneous truncations and arbitrarily close roots.

Use a first center $v=j/\sqrt p$. If $L<g$ take the rounded left endpoint. Otherwise use an integral mesh with step $\lfloor g\sqrt p/8\rfloor$ in $j$, choosing a point immediately below $x$. It suffices to keep points in or one step below the intersection
$$
 [-2,-2+L]\ \cap\ [2-R-s,2].
$$
Its length is $O(M)$ when $L\ge g$. Since $M\ge g$, either branch needs $O(M/g)$ centers. The distances from $v$ to the three roots are $O(d),O(g),O(s)$, so
$$
 |H(v)|\ll dgs,\qquad |H'(v)|\ll gs .
$$
If $R<g$ use also $w=\lfloor2\sqrt p\rfloor/\sqrt p$. Then
$$
 |H(w)|\ll Rs^2,\qquad w-v\asymp s.
$$
For the lower separation, if $s$ exceeds the smallest dyadic floor then $z-x>s/2$ and $v\le x+O(p^{-1/2})$. The alternative $s$ equal to the smallest dyadic floor is impossible for $R<g\le s$. The upper separation follows by the triangle inequality. Rounding errors in the centers are at most $p^{-1/2}=o(\rho)$ and absorbed in the distances themselves. Thus there is no reliance on a gap-dependent Lipschitz constant.

## 2. Cost per mesh point

Use normalized coefficient widths, multiplied by $(\sqrt p,p,p^{3/2})$ for the actual integer box in [the lemma](BOX.md). A trace width here is an interval length, often around a nonzero offset fixed by the mesh. We will use
$$
 Q=c p\sqrt{d g s e}
$$
for a sufficiently small fixed $c$. All four factors are at least $\rho$, so $Q\gg p\tau^4\ge p^{2/3}$ and $Q\le p$ after fixing $c$.

**When $R\ge g$.** Here $e\ge g$. Use ordinary translation to $v$, with widths
$$
 (e,\ gs,\ dgs).
$$
The trace is $3v-x-y-z$. If $R\ge s$ it is $O(s)$. Otherwise $z$ is within $R$ of 2 and the trace is within $O(g+R)=O(e)$ of $v-2$. This shortening of the trace interval matters even though no second value is used in this case.

Since $de\le gs$, the middle width times $p$ is at least $Q$, and the last width times $p^{3/2}$ is at least $Q$ by $p\,dgs/e\gg p\rho^3$. The first width times $\sqrt p$ exceeds one. The two terms in the determinant test are bounded after multiplication by $Q^2$, with a factor $c^2$ available. The cost per center, divided by $p^2\log p$, is
$$
 O\left(\frac{e(gs)(dgs)}{\sqrt{d g s e}}\right)
 =O(gs\sqrt{d g s e}).
$$

**When $R<g$.** Here $e=R$. Let $D_1\le D_2$ be the ordered sizes $dgs,Rs^2$. Use the center with the smaller bound first, breaking ties either way. The integer displacement to the other center is $n$, with $|n|\asymp s\sqrt p$. Translate to the first center and use the divided difference shear $a=n,b=0$ in the box lemma. The widths are
$$
 (g,\ D_2/s,\ D_1).
$$
Indeed $x+y+z=2v+w+O(g)$ regardless of the order of centers. This fixes the trace offset even when the translation begins at $w$. The middle width follows from the difference of the two values divided by the displacement, after subtracting its square.

Now $D_1D_2=d g s^3 e$ and $D_2\le gs^2$. Thus $Q=c p\sqrt{D_1D_2}/s$. The three normalized determinant terms, after removing the factor $p^{-2}$, are bounded by constant multiples of
$$
 \frac1{gD_1},\qquad \frac{s^2}{D_2D_1},\qquad \frac{s^2}{D_2^2}.
$$
All are $O(s^2/(D_1D_2))$. Taking $c$ small suffices. The second width times $p$ is at least $Q$ by ordering. The last width times $p^{3/2}$ is at least $Q$ since $p s^2 D_1/D_2\ge pD_1/g\gg p\rho^3$. The trace width is again admissible. In the same cost units the answer per center is
$$
 O\left(\frac{g(D_2/s)D_1}{\sqrt{D_1D_2}/s}\right)
 =O(gs\sqrt{d g s e}).
$$

## 3. Cancellation of scales

In either case the total per dyadic tuple in the same units is at most a constant times
$$
 K=M s\sqrt{d g s e}.
$$
Using $d=Lg/A$ and $e=Rs/B$ gives the exact identity
$$
 \frac{K}{W_*}
 =\frac{M}{A B\sqrt{BC}}
 =\frac1{\max(A,B)\sqrt{BC}}.
$$
Both $\max(A,B)$ and $\max(B,C)$ are comparable to one. Put $b=\min(B,C)$. Then $K\ll W_*/\sqrt b$. Also $W_*\ll b^{9/2}$. If $b=B$, then $R,s,g\le b$, giving the bound from $gs^2 B\sqrt R$. If $b=C$, then $L,s,g,A\le b$, giving it from $gs^2\sqrt{LAC}$. Consequently
$$
 K\ll W_*^{8/9}\ll\tau^{8/9}.
$$
There are $O((1+\log(1/\tau))^4)$ tuples. Summing proves the lemma. ∎

## 4. An obstruction for this covering method

Take a small real $t$ and vary the three roots in three disjoint intervals of length comparable to $t$ centered at $-2+it$ for $i=1,2,3$. The gaps and the distances to the near endpoint are comparable to $t$. Thus $W\asymp t^{9/2}$ and the **normalized coefficient volume** is comparable to $t^6$ by the Vandermonde Jacobian. With $\tau$ a sufficiently large constant times $t^{9/2}$ the full patch lies in the sublevel set. The scales above give $K\asymp t^4$.

There is a more general reason for this cost. Consider any continuous box covering with actual coefficient volumes $V_i$, priced by $V_i/Q_i$ before logarithms as in the sieve. If the entire dual box is required to have determinant $|XZ-Y^2|\ll Q_i^{-2}$, then $V_i\gg Q_i^3$. For the specific integral shears this follows from $L_1L_3\ge Q_i^2$ and $L_2\ge Q_i$. More generally write the dual box as $T[-1,1]^3$ with $|\det T|\asymp V_i^{-1}$. The symmetric matrix $D$ of the determinant form is nonsingular. Evaluating at coordinate vectors and their pairwise sums bounds every entry of $T^tDT$ by $O(Q_i^{-2})$. Taking its determinant gives $|\det T|^2\ll Q_i^{-6}$ as claimed.

Converting the patch back to ordinary coefficients multiplies volume by $p^3$. Hence the sum of these prices is at least
$$
 \sum_i V_i/Q_i\gg\sum_i V_i^{2/3}
 \ge(\sum_i V_i)^{2/3}\gg p^2 t^4\asymp p^2\tau^{8/9}.
$$
This limits the uniform power for this continuous covering and absolute dual-window bound. It gives no lower bound on missed integer points or on failed polarized counts. A method exploiting actual discrete support or cancellation may avoid this price.
