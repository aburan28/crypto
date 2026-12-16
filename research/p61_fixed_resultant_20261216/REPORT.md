# Keeping the roots at infinity

**The thirteen-label polynomial now has a checked construction.** It has degree at most 4,096 in the output and at most 53,248 in the parameter. After translating the output by the last abscissa, it remains a nonzero polynomial under every specialization to a field. [Lean proves these facts](StablePrefix.lean) for the short Weierstrass model under ellipticity and $4\ne0$. [pcc:unverified]

The [earlier count](../p61_split_order_20261216/REPORT.md) also needs the linear factors to match the signed group sums, including repetitions. [The new theorem](MatchRoots.lean) isolates this remaining condition for a specified polynomial. It leaves the count conditional. [pcc:unverified]

**Why retain the degree?** Suppose a homogeneous form of degree three has a double root at one and another root at infinity. In the affine chart it becomes $(U-1)^2$. A quadratic $g$ contributes $g(1)$ twice and its leading coefficient once. Reducing the determinant size to the affine degree silently removes the last contribution. [pcc:unverified]

![The same affine polynomials give different answers when the declared degree changes.](degrees.png)

In the [small-field comparison](controls.csv), retaining both declared degrees matched every product in 109,060 cases. Using the actual degree of the first polynomial instead changed 22,330 answers, including 6,272 cases with vanishing quadratic coefficient. [pcc:unverified]

## The polynomial and its two degrees

**Start with one label.** Let $X$ be the parameter. For the first label $z$, use $U-zX$. At each further label take $x=tX$, introduce a new output $Y$, and eliminate $U$ with the [quadratic](Triangle.lean) [pcc:unverified]

$$\begin{aligned}
g(U)={}&(x-Y)^2U^2-2[(xY+A)(x+Y)+2B]U\\
       &+(xY-A)^2-4B(x+Y).
\end{aligned}$$

If the previous form $f$ has declared degree $d$, take the [resultant](FormStep.lean) of $f$ and $g$ in $U$ with degrees $d$ and $2$. Its coefficient map commutes with specialization because the determinant size stays fixed. [pcc:unverified]

**The product rule.** Over an algebraic closure, write $f=c\prod_{i=1}^r(U-z_i)$ with $c\ne0$. The other $d-r$ roots are at infinity. [The fixed-degree identity](FixedProduct.lean) gives [pcc:unverified]

$$ {\rm Res}_{d,2}(f,g)=c^2\,g_2^{d-r}\prod_{i=1}^r g(z_i). $$

Here $g_2=(Y-x)^2$. For a finite root $z_i$, the factor in $Y$ has leading coefficient $(z_i-x)^2$. If $z_i=x$, its linear coefficient is $-4(x^3+Ax+B)$. If that also vanishes, the constant term is $(3x^2+A)^2$, nonzero by [simplicity of the cubic root](TriangleRegular.lean). These cases prove [nonvanishing at each step](ProductStep.lean), including when the degree drops again. [pcc:unverified]

**Degree accounting.** With parameter budget $b$, the determinant uses two copies of the old form and $d$ copies of the quadratic, each of the latter having degree at most two in both $X$ and $Y$. [Every determinant term](ResultantWidth.lean) therefore obeys [pcc:unverified]

$$(d,b)\longmapsto(2d,\,2b+2d).$$

Starting at $(1,1)$, the [induction](ChainDegree.lean) gives $(2^n,(n+1)2^n)$ after $n$ additional labels. At $n=12$ this is $(4{,}096,53{,}248)$. These are upper bounds before the final translation. In particular no leading coefficient needs to stay nonzero. [pcc:unverified]

## What the construction settles

**Connecting the count.** The [coefficient-list lemma](PrefixList.lean) converts the polynomial into the input format for the previous proof. Replacing $Y$ by $t_{14}X+T$ preserves nonvanishing because the translation has an inverse. For a first nonzero coefficient at exponent $k$ in $T$, the previous [width argument](../p61_last_coordinate_20261215/Width.lean) bounds its degree by $57{,}344-k$. [pcc:unverified]

**The remaining obligation.** For each field map admitting the signed points, the shifted polynomial must equal a scalar times a product with one factor for each of the 4,096 relative sign indices. The factor is $T+t_{14}X-x(Q)$ at a finite prefix sum $Q$ and one at infinity. One still has to identify the quadratic factors with the two sign extensions and verify the indexing, including shared abscissae. If [this identity](MatchRoots.lean) holds, the projected residual count per tuple is at most 114,688. The exact seven-sum query and the P-61 phase costs remain open. [pcc:unverified]

**Independent finite checks.** The [Rust program](controls.rs) enumerates multisets of $d=0,\ldots,4$ projective roots with repetition, every nonzero scalar and every coefficient triple for $g$. It computes determinants by elimination and compares with the product. The negative control changes only the declared degree of $f$. [pcc:unverified]

| Field size | Cases | Include infinity | Repeated root | Wrong degree errors |
|---:|---:|---:|---:|---:|
| 2 | 280 | 160 | 216 | 44 |
| 3 | 3,780 | 1,890 | 2,916 | 646 |
| 5 | 105,000 | 42,000 | 76,500 | 21,640 |
| Total | 109,060 | 44,050 | 79,632 | 22,330 |

The categories overlap. The determinant identity holds in characteristic two as well. The separate elliptic nonvanishing theorem requires $4\ne0$. [pcc:unverified]

**Replay.** Preserve sibling directories. Use GNU/Linux, Git, Rust and Lean 4.35.0 with public packages. No S3 access is needed. See the [proof map](PROOF_MAP.md). [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
