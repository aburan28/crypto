# Comparison on a fixed open scheme with varying coefficients

Here is the specialization argument used in [the residue proof](RESIDUES.md) and [the trace formula](TRACE.md). The coefficient prime is five. All claims concern sufficiently large residue characteristic $p\ne5$. [pcc:unverified]

## A relative pair

Let $S$ be a strictly henselian trait of mixed characteristic $(0,p)$ with algebraically closed residue field, obtained by strict henselization at a prime of a number field. Let $U$ be the complement of a relative strict normal crossing divisor in a smooth proper $S$-scheme $\bar U$. Consider a lisse sheaf $\mathcal V$ over a finite extension of $\mathbf Q_5$ on $U$. Assume it has a stable lattice for which all finite reductions have monodromy of order prime to $p$ on $U$. The ranks and monodromy orders may vary. For every such sheaf ordinary cohomology of the two geometric fibers identifies by restriction from the total space, compatibly with pullback by maps between the opens. The compactifications need not be functorial.

We spell out the comparison since an abstract identification of two cohomology dimensions would not suffice for the simultaneous kernel of the test maps. The general inputs are smooth and proper base change, purity for smooth pairs, tame Abhyankar lemma and purity of the branch locus, and proper direct image for nearby cycles (SGA 1, SGA 4 and SGA 7).

Write $j:U\hookrightarrow\bar U$ and first take finite lattice coefficients $\mathcal F$. For $K=Rj_*\mathcal F$ we need
$$
 K|_{\bar U_s}\simeq Rj_{s*}\mathcal F_s,\qquad
 K|_{\bar U_s}\simeq R\Psi(K_{\bar\eta}).
$$
Here $s,\bar\eta$ are the special and geometric generic points. These are the natural base change and specialization maps. Restriction over the geometric generic point commutes with the open direct image by localization and extension of the ground field.

* For constant coefficients, delete the relative smooth boundary components successively. The localization triangle for deleting a component has support term the constant sheaf on that component twisted by $(-1)$ and shifted by $[-2]$, pushed forward by the closed immersion. After earlier deletions it is the same computation on the component with its previous intersections removed. Induction therefore reduces both maps to the corresponding maps for constant sheaves on smooth relative intersections with proper closed pushforward. Purity here is compatible with fiber restriction by transversality. Smooth base change and nearby cycles for a smooth morphism prove both maps.
* Étale locally at a geometric special point take roots of the relative boundary coordinates of order the monodromy group order, which is invertible on $S$. This finite chart is still smooth over $S$ with relative coordinate boundary. On the open it is a finite étale torsor with group a product of groups of roots of unity. The pullback of the sheaf is locally constant across the boundary: normalization of its trivializing cover becomes unramified in codimension one by tame Abhyankar, and étale by purity on the regular chart. Locally one may work in the strict henselization, where the cover splits, and descend the finite data to étale neighborhoods. Thus the two comparisons hold upstairs, and for the pushforward of the pulled-back sheaf by finite proper base change.
* To descend without division by the degree, use the augmented Čech resolution on the open for this torsor. Every iterated fiber product there is a disjoint union of copies of the open chart. Use those copies of the smooth finite chart for the termwise proper pushforwards. The resolution is exact on stalks. The resulting direct-image and nearby-cycle spectral sequences are first quadrant, so termwise comparison gives the two assertions in every fixed degree. This also works when five divides the chart degree.

Proper base change over the strictly local base gives the total-space comparison with the special fiber. The second map and proper comparison with nearby cycles give the generic one. Since these are restriction isomorphisms from the total open, they commute with pullback on opens. Pass to the inverse limit on finite reductions and invert five. The cohomology systems at finite levels have finite terms and satisfy Mittag-Leffler. Use the usual complex comparison theorem after embedding the algebraic generic field in $\mathbf C$.

## Applications and uniformity

For $X=M_{0,8}$ use the smooth proper model $\overline M_{0,8}$ of stable marked rational curves, whose boundary has relative normal crossings by the node smoothing parameters. The auxiliary punctured lines have compactification $\mathbf P^1$ with disjoint missing sections after a fixed finite extension and finitely many exclusions. Their versions with zero filled in have the same property. The maps into $X$ and the coefficient systems come from the models over $S$. No assertion of simultaneous tame comparison for arbitrary wild levels is being made.

The finite factors come from projective lines or isotropic flags in genus-three torsion at primes $5<q\le p^{1/22}$, with all representations taken through the corresponding similitude groups. Each group order
$$
 (q-1)q^9\prod_{i=1}^3(q^{2i}-1)
$$
is prime to $p$ because each displayed factor is smaller than $p$. The order of a product need not be small. For the five-adic algebraic factor use the integral symplectic similitude image on the cohomology of the curve, with a stable lattice in the chosen representation by compactness. All finite images factor through some reduction of the group at five, whose successive kernels are five-groups. For $p$ sufficiently large these images have order prime to $p$. This remains true on the mixed-characteristic open since the systems are built from the same torsion and cohomology there. The sign ambiguity is immaterial for the central-even systems used here.

In particular there is an absolute $C$ with
$$
 \sum_i\dim H^i(X_{\overline{\mathbf F}_p},\mathcal V)\le C\,\mathrm{rank}(\mathcal V).
$$
Indeed $X(\mathbf C)$ has the homotopy type of a **fixed** finite CW complex, for example by triangulation of the compactified pair. The number of cellular cochains bounds the sum of Betti numbers with any local coefficients. Apply comparison. The same bound holds for compact support by duality, and for every ordering twist by geometric isomorphism. This argument gives no factor involving the degree of a varying torsion cover.
