# The elliptic square with both diagonals deleted

Continue with the pair parent in [RESTRICTION.md](RESTRICTION.md). We bound the image in open degree two by $O(DS^3P^6)$. The auxiliary system has arbitrary algebraic angular factor. [pcc:unverified]

## Filling only branch sections

Use the [two-attachment cover](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/PARENT.md). Over the Legendre base $C=M_{0,4}$ lift the ordered attachments to $x,y$ on the elliptic curve $E$. Put
$$
 Z=E\times_C E,\qquad Z'=Z\setminus\{x=\pm y\},\qquad
 Z^\circ=Z'\setminus\{x\ \text{or}\ y\in E[2]\}.
$$
The degree-four cover $Z^\circ\to D_0^\circ$ gives injective restriction by transfer. Lifting the points marks the two banks at each node using the chosen Legendre curve. Work modulo the common deck sign, invisible on the tensor. Equivalently orient both vanishing directions by these bank choices and use the representative fixing them. The capped homology is the specified Legendre homology. Any remaining change of the global Legendre sign can be killed by the fixed base sign cover as in the cited calculation. All fiber motions here keep the marked elliptic curve fixed.

Write $a,b$ for the old directions, $W$ for the residual symplectic plane. The two old unipotents on the algebraic factor act independently of their finite parts when taking invariants. Indeed finite character splitting leaves only the trivial character at each, followed by both algebraic kernels. Thus the coefficient on the cover is the tensor of the old orbit module and the space $R$ of old algebraic invariants, $\dim R\le D$. It extends as a local system to $Z'$ because branch collisions have squared odd monodromy, trivial on both factors. No extension across the diagonals is assumed.

The image in $H^2(Z^\circ,U)$ from the proper parent factors through $H^2(Z',U)$, using $U$ also for its pullback and extension. In detail the rational map to the parent is regular outside codimension at least two by properness. At a generic branch collision it just inserts a three-pointed bubble, giving one new odd edge. Delete codimension at least two so only these smooth added sections occur. There $A$ on the parent has only degree zero by independence of the two old directions and finite odd sign. Its pullback maps to the ordinary direct image from $Z^\circ$ by adjunction, hence to the lisse extension by local connectedness. The induced map realizes the factorization on the reduced domain. Deleting codimension at least two does not change degree two for a local system on smooth $Z'$, by stratified support purity. This proves the assertion for the image.

## Filter on the total space

Transport on $R$ factors through the stabilizer fixing the two directions modulo old twists. Its radical acts unipotently. Filter by successive radical invariants in the quotients, which exhaust by unipotence and are stable under transport by normality. Each graded factor comes from the base since the fiber acts through the radical. This follows also by the exact sequence of fundamental groups for the topological bundle, locally trivial by real torus markings. In particular the sum of graded ranks is at most $D$. **Take the long exact cohomology sequences on the total space first.** We need only bound $H^2(Z',V\otimes R_i)$ for an individual base factor $R_i$ of rank $r$, where $V$ is the finite old orbit system. This avoids taking invariants of an unspecified subquotient of fiber cohomology.

Recall the finite calculation from [#7964](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/PARENT.md). The fiber maps onto the product of the Heisenberg groups
$$
 H_q=\{(u,v,z):u,v\in W,\ z\in\mathbf F_q\},\qquad
 (u,v,z)(u',v',z')=(u+u',v+v',z+z'+[v,u']).
$$
Motion of an attachment around two branch marks gives the two independent elliptic cycles times $\pm2$ in its own translation coordinate. Equivalently modulo the center the translation is the change of the relative chain joining opposite lifts, twice the homology of the moving lift up to orientation. This follows by sweeping its two ends along the two opposite paths. Thus on either lifted diagonal the translation pair for a primitive elliptic cycle $c$ is $(2c,\pm 2c)$ up to sign choices. Commutators supply the center. Meridians of each diagonal give opposite generators in the product center by the unbranched pants relation. The base projects onto the product of $G_q=\mathrm{SL}(W)$ by the two adjacent twists and Chinese remaindering. Fixed powers of two suffice for the sign choices.

Write $F$ for a fiber of $Z'$. Since the base has cohomological dimension one, Leray in degree two costs at most a constant times
$$
 r\dim H^1(F,V)+\dim (H^2(F,V)\otimes R_i)^{\pi_1(C)}
$$
with any base cover understood. Split by characters of the product center, preserved under all transport.

## Fiber degree one

For any nontrivial central character the map $(x,y)\mapsto(x+y,x-y)$ gives an étale cover of degree four of the product of two once-punctured elliptic curves. On the direct image a puncture in either factor has no invariant vectors since its lifts are the corresponding diagonal meridians. The finite image on this graded calculation splits into external products, each with neither factor having invariants. Künneth gives zero in degree one.

For the trivial character the finite system extends over the whole compact fiber $E^2$ and factors through the two translations. Its first cohomology there costs at most four times the dimension of the translation invariants by the torus complex. On deleting the diagonals one must also count degree-zero residues on **both** diagonals, with the four intersections omitted. This is the Gysin sequence after deleting those points, which does not change first cohomology. The trivialized Tate line is irrelevant for dimensions.

Here is a simultaneous count including resonances. Before taking old orbits we impose both diagonal shears, the cross center (trivial character) and just **one** primitive loop in the indicated diagonal. In a basis of the isotropic three-space formed by the two directions and $c$, change the first two coordinates to put the nonzero translation direction first. The resulting four independent shear parameters have matrices
$$
 \begin{pmatrix} x&z&t\\z&y&0\\t&0&0\end{pmatrix}.
$$
Indeed the full symmetric two-space is already allowed, and the remaining translation contributes the indicated cross term with $c$. Their determinant is $-yt^2$, and rank one requires $t=0$ and $xy=z^2$. Independent prime parameters follow by powers. As in [the four-shear calculation](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/FACES.md), averaging $n_{6-j}^e$ at rank $j$, $n_k=(q^k-1)/(q-1)$, gives $O(q^2)$ singles and $O(q^6)$ pairs. This counts orbits on the entire label set, so includes proportional, zero and exceptional columns, even where the translation kills a chosen linear combination. Full translation invariants cost no more. This proves $\dim H^1(F,V)\ll S^2 P^6$.

## Base invariants of fiber degree two

Apply [the multiplicity calculation](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/LABELS.md) to **every** central sector on the same punctured fiber, including the globally trivial one. Here are details to specify why base coefficients cause no loss beyond $r$.

* At singles the old orbit rank costs $O(q^3)$. At repeated primes with at least one zero dual column the old rank costs $O(q^6)$. For nonzero proportional columns normalize them equally. Their elliptic difference is fixed by fiber motion. The zero difference costs $O(q^5)$ and the nonzero differences form one base orbit of $q^2-1$ choices, reducing the $O(q^7)$ rank to $O(q^5)$ on a representative.
* Independent dual columns at a repeated prime give $O(q^3)$ regular sets for $H_q$ by fixing directions and pairing. With trivial local center use translation Fourier indices, forming $O(q)$ base orbits by rank, ratio and determinant. With nontrivial character $\psi$ the regular summand is $V_\psi\otimes V_\psi^*$ for $V_\psi=\mathbf C[W]$, with the first factor acted on by shifts and multipliers and the second pulled back from the elliptic quotient. Both elliptic actions are permutations of $W$, by the explicit linear model of the cited calculation.
* Take joint orbits of the differences and Fourier indices first. Section values inject by evaluation at representatives into stabilizer invariants. The stabilizer still surjects jointly at all the other primes. For the nontrivial independent factors the multiplicity spaces $V_\psi^*$ pull out of fiber cohomology. Their tensor has two orbits per factor. On each orbit a single vector in the remaining cohomology tensored with $R_i$ determines an invariant, whatever its base action. That space costs at most a fixed cellular constant times $r$ times the remaining rank. This gives $O(q^3)(O(q)+2(q-1)q^2)=O(q^6)$ locally at each independent prime. All disjoint character ranks are summed only once.

The result is $O(r S^3 P^6)$. Summing the graded ranks and adding (1) of [RESTRICTION.md](RESTRICTION.md) proves $\dim H^2(D_0,A)\ll D S^3P^6$. ∎
