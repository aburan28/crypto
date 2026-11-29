# Geometry of a fixed-sum S3 pair in the projective PDP chain

Producer derivation and public-toy check, 2026-11-29. [pcc:unverified]

## Fixed-sum pair curve

Let `k` have characteristic other than 2 or 3, let `E: y²=f(x)=x³+ax+b` be nonsingular, and fix `Q=(t,w)∈E(k)` with `w≠0`. Bihomogenize `S3(x,z,t)` to bidegree `(2,2)` in `P¹×P¹`, and call its zero curve `C_Q`. The group-law morphism

`φ_Q:E→C_Q,   P↦(x(P),x(Q−P))`

is birational. On the finite chart with `x≠t`, the inverse recovers the *signed* ordinate directly from the two abscissas:

`y(P) = ((z+t+x)(t−x)² − f(x) − f(t))/(2w)`.

Indeed, the slope of the line through `Q` and `−P` is `(w+y(P))/(t−x)`, and its third-intersection abscissa gives `z=(w+y(P))²/(t−x)²−t−x`. Subtract `y(P)²=f(x)` and `w²=f(t)` to obtain the inverse formula. The `S3` defining property makes the image all of `C_Q` over an algebraic closure. For a generic first coordinate, `x:E→P¹` has degree two and its two preimages map to different second coordinates because `Q` is not 2-torsion. Consequently `C_Q` is geometrically integral of bidegree `(2,2)` and its normalization is `E`. Its arithmetic genus is `(2−1)(2−1)=1`, equal to the genus of its normalization, so it has no singularities over the algebraic closure. Thus this fixed-sum auxiliary curve is a smooth genus-one model, not a rational curve. The proof does not depend on the small-field check below. [pcc:unverified]

This gives a smoother projective-chain *model*: carry the intermediate point `P∈E` and project it to the two pair abscissas as needed. It also shows why a single rational `P¹` parameter cannot birationally cover the generic fixed-sum pair curve. It does not preclude a different efficient relation algorithm on the genus-one model. [pcc:unverified]

## Exceptional targets

At `Q=O`, the leading coefficient of `S3(x,z,t)` as `t→∞` is `(x−z)²`; its projective zero locus is the doubled diagonal. At a nonzero 2-torsion target `T=(r,0)`, where `f(r)=0`, direct substitution yields

`S3(x,z,r) = ((x−r)(z−r)−f'(r))²`.

The symbolic difference before imposing `f(r)=0` is exactly `−4(r+x+z)f(r)`, so the factorization applies to every nonsingular short-Weierstrass curve with a rational 2-torsion point.

The reduced locus is the graph of translation by `T` on Kummer abscissas, a `(1,1)` rational curve. The map from `E` to that graph is generically two-to-one. A rational point on the graph need not lift to an `F_p` point of `E`; the summation-polynomial zero condition is geometric, while a PDP relation needs rational signed points. These exceptional rational graphs therefore do not supply a generic-target rational parameter. [pcc:unverified]

## Deterministic check and cold cost

`PROTOCOL.md` froze two public toy curves and exhaustive checks before execution. `verify.py` uses no random streams. On `E/F_769: y²=x³+2x+5`, the first eligible point is `Q=(0,92)` and `|E(F_769)|=751`. All 751 projective `S3` zero pairs match the 751 distinct images of `P↦(x(P),x(Q−P))`, including the two infinity boundary points; the checker found zero rational singular pairs. On `E/F_101: y²=x³+2x+3` with `T=(-1,0)`, it checked the squared graph polynomial at all 10,404 projective coordinate pairs. Its zero set has 102 rational pairs, but only 49 have rational elliptic preimages (two one-preimage pairs and 47 two-preimage pairs). The other 53 are rational graph points with no rational lift. The first run deliberately failed an equality assertion on this distinction; its exit and stderr are preserved. `result.json` is the corrected comparison. These are self-checks, not independent verification. [pcc:unverified]

For a factor base with `B≈p^(1/4)` abscissas in an `m=4` decomposition, explicitly materializing all ordered pair sums for a cold target costs `Θ(B²)=Θ(p^(1/2))` group operations and comparable storage (or repeated work if streamed). Scanning all `E(F_p)` points through the smooth `P` parameter costs `Θ(p)`. These costs apply to those direct algorithms; the genus statement is not a lower bound on every possible implicit solver. Carrying `P` also adds elliptic-coordinate constraints if fed back to F4. No uncensored relation rank or `p^{o(1)}` per-attempt bound follows. The next candidate must give an explicit implicit-solve algorithm and price it cold before a rank panel. [pcc:unverified]

Sources: Semaev 2004, https://eprint.iacr.org/2004/031 (metadata; PDF unavailable here); Petit–Kosters–Messeng 2016 §§2–3, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf; Stacks Project §53.8, https://stacks.math.columbia.edu/tag/0BY6; the prior pair-lift and cap reports in this repository. KB review was unavailable: `scripts/research-kb status` reported no executable, and no KB MCP tool was loaded. No novelty claim is made. [pcc:unverified]
