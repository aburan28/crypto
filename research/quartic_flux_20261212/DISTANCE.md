# A Cartan distance adapted to the boundary term

Write $x=(2s,2t)$ with $s\ge t\ge0$ for the two disk distances, $d=|x|$ for Riemannian distance and $p_0=(2,1)$ for the Cartan density vector. In this section $B$ and $C=B(p_0)$ are the [directional flux cost and constant](FLUX.md). Define
$$
 \mathcal D=\{g_1\ge g_2\ge0:\ B(g)\le C\},\qquad
 F(x)=\max_{g\in\mathcal D}g\cdot x .
$$
Use $F$ on two points by taking the Cartan coordinates of their relative position. We prove the properties needed for integration and congruence packing. [pcc:unverified]

## Why this distance

The direct interpolation $F_e=(1-e)p_0\cdot x+e\sqrt5\,d$ with $e=1/10$ already improves the rate. Indeed the interval $[-1/3,1]$ for the trace-free coefficients $1-2a_j^2$ gives cost at most $(2\sqrt{10}+3)/3$ at $p_0$ by centering the interval at $1/3$. The Euclidean term costs at most $\sqrt{10}$. Their convex combination is below 3.12. Instead, the exact cost gives an entire set of gradients that can be used with the smaller constant $C$.

For fixed $g$ the length $g\cdot x$ of a group element $A$ is
$$
 2(g_1-g_2)\log\|A\|+2g_2\log\|\wedge^2 A\|
$$
in the standard Euclidean frame. This follows from the symplectic singular values. The coefficients are nonnegative, so the length is subadditive by the operator norm inequalities, invariant under both compact actions and unchanged on inversion. The maximum retains these properties and induces an invariant distance. Ordinary radial geodesics have exactly proportional $F$-lengths along their subsegments by homogeneity and translation along the same flat.

Cauchy gives $B(g)\le\sqrt2|g|$ in the chamber. Also $B(g)\ge\sqrt{2/3}|g|$. Taking the vector parallel to $x$ of length $C/\sqrt2$ and using $p_0\in\mathcal D$ show
$$
 F\ge p_0\cdot x,\qquad
 \sqrt{3/2}\, C d\ge F\ge (C/\sqrt2)d > (21/10)d
$$
off the origin. Thus $F$ is proper and Lipschitz.

## The optimizer and the wall

Completing the square gives
$$
 B(g)\le C\quad\Longleftrightarrow\quad
 \left|g+\tfrac C2(1,1)\right|^2\le2C^2
$$
for nonnegative $g$. Indeed $|g|^2+C(g_1+g_2)\le 3C^2/2$ also ensures the required sign before squaring. The maximizer on the full disk is $\sqrt2 C x/d-C(1,1)/2$. Its smaller component becomes negative at $x_1^2>7 x_2^2$. In that case the constrained maximum occurs on the axis $g_2=0$ at the positive endpoint, by convexity or by differentiating the circular arc. Consequently
$$
 F(x)=
 \begin{cases}
 C(\sqrt2 d-(x_1+x_2)/2),& x_1^2\le7x_2^2,\\
 C(\sqrt7-1)x_1/2,& x_1^2>7x_2^2.
 \end{cases}
$$
At a regular point the radial plane is perpendicular to the isotropy orbit by polar decomposition. Differentiating in the two orthonormal disk directions gives the maximizing $g$, also at the join where the two derivatives agree. Thus the gradient has the cost required for [coarea](FLUX.md) and norm at least $F/d$ by homogeneity. Singular Cartan walls have measure zero. In particular no differentiability of the smaller singular-value coordinate at its wall is required.

## Volume and the log power

On the unit quarter chamber the support exceeds $p_0\cdot x$ except in the direction
$$
 n=p_0+(C/2)(1,1).
$$
Indeed $p_0$ lies strictly between the chamber walls on the circular arc of the gradient body and has this unique outward normal ray. The direction $n$ is in the first branch of the formula. In its neighborhood the gap is exactly
$$
 F(x)-p_0\cdot x=\sqrt2 C d(1-\cos\theta)
$$
for the angle $\theta$ to $n$, since $|n|=\sqrt2 C$. Hence everywhere in the chamber $p_0\cdot x/F(x)\le1-c\theta^2$ for some effective absolute $c>0$. Away from that neighborhood use strict positivity and compactness, or minimize the explicit algebraic ratio of the gap to squared chordal distance on the unit arc.

The invariant volume density on the chamber is at most a constant times $\exp(p_0\cdot x)$. In polar coordinates with radial parameter $u=F$ the Jacobian is $O(u)$ since the norm is comparable to $d$. The angular integral of $\exp(-cu\theta^2)$ is $O((1+u)^{-1/2})$. Integrating in $u$ gives
$$
 \operatorname{vol}\{F\le T\}\ll (1+T)^{1/2} e^T .
$$
The pure linear chamber expression would have a full interval of maximizing directions, losing this square-root improvement.

The directional constant is optimal within the following limited calculation. A homogeneous support distance dominating $p_0\cdot x$ on the chamber with gradients of cost at most $C'$ is at most $(C'/C)F$, by the definition of $F$ and Euler's identity at regular points, followed by continuity. Evaluation on $n$ forces $C'\ge C$. This comparison uses the limiting tangent-space flux envelope and does not preclude improvements using more information on global harmonic forms. ∎
