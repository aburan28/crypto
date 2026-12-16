# One closure per block, including feedback

Use the [supplied family and parameters](COSTS.md). The group has prime order r. There are q=2 fixed distinct nonzero targets with both signs or q=3 with positive signs only. Write s=(i,σ), T_s=σT_i, H_s=σe_i in the tag columns. A literal row has m distinct physical point entries, each of coefficient one, and H_s. It annihilates point labels together with **negative** tag labels. Use j=m−1 and ℓ=2j. Let A,B be the two consecutive groups of j shared affine pools. A full word W has one address per pool, sum p(W)=U+V and formal incidence F(W). Use the same notation for a half. Fresh words sample each occupied address independently and uniformly, with replacement between words. Let P_C denote m−3 distinct padding occurrences of sum C.

## Control

Draw m−1 fresh words. For a uniform independent s find the lexicographically first raw word of sum

    u = T_s + m(T₁+C) − Σ p(W).

This costs one entire search. Append that word. For each pair of half sums form y=T₁−U, z=T₁−V, x=U+V−T₁−C. Emit both leaves y+U=T₁, z+V=T₁, the center x+y+z+C=T₁ and finally Σ x=T_s. Use separate endpoint occurrences per position, with the last x common to different matches of that request. Use fresh private joins per different bundle. Check all physical distinctness within each row, including the validation row. Discard the block on a missing or invalid first answer. Do this also in the constructions below.

With the validation row at +1, centers at −1 and leaves at +1, the reduced row is

    Σ F(W) − m P_C + H_s + m e₁.                                  (1)

The elimination removes two pivots per bundle and one per endpoint. For several alternatives at the final x in a block, subtract the first reduced row from the others. The differences span exactly the other bundle choices after canceling that endpoint, even if its physical value is reused. Regrouping a fixed total incidence with unchanged tag contributes nothing to (1).

## Anchor

Take m≥6. Draw a single A half with sum U* and put y=T₁−U*. Use the **same column Y** for y everywhere. For every further half H from either side, put

    z(H)=T₁−p(H),          x(H)=p(H)−y−C.

Thus these are the requested join formulas with U=U*, V=p(H). Ensure the optional leaf y+U*=T₁ and the pair y,padding have distinct entries in their respective lists. Choose m−h fixed B halves for h=6 by independent draws. Check each z(H)+p(H)=T₁ and x(H)+y+z(H)+C=T₁, and require their x values to be distinct. Keep just their endpoint columns D in every validation, of sum X_D. The other h endpoints will be the two halves of each of h/2 full words. For h=6 take two fresh full words. Append the first raw full word of sum

    u = T_s + h(y+C) − X_D − Σ p(W).                             (2)

Here and below the sum on the right includes all chosen full words before closing. For the h variable halves emit their centers and z leaves. Emit the validation on those h endpoints and D. This uses exactly 13 rows. The algebraic full validation law is Σ_i(U_i+V_i)=T_s+m(T₁+C), including the fixed halves. The physical repeated y occurs only once per center. Splitting A halves into the z role does not change their indexed pool addresses.

## Paired feedback

Take m≥10 and h=10, with the same anchor and filler procedure. Work in independent pairs of attempts conditional on those data. Begin a pair with a fresh guest full word G whose two halves pass both row checks, have distinct x values and avoid D in x. In each attempt include a guest and **three** fresh full words, then close by (2) with an independent s. If the first attempt survived, use its closing word as the second guest, including the very same two x and z columns, centers and leaves. Otherwise use G again. Give identical halves in one pair a single endpoint, z column, center and leaf keyed by the half's address string with its side. Across pairs use separate auxiliary columns. Within a surviving block a duplicate endpoint would already be a physical failure. There are at most 21 rows per attempt. Every guest is valid before the new independent words are drawn. Neither conditioning on acceptance of the pair nor substituting a new draw for a rejected first block is allowed.

The two prospective closing demands in the second attempt are u₂⁰ and u₂¹=u₂⁰+p(G)−u₁. Here u₂⁰ uses G. This formula permits analyzing all branches together even if the first word is missing or tied. The algorithm pays for one branch. For the larger population one may include **both** branches and all valid choices of guest from the first demand. These are actual tests with the supplied guest, even if the control policy would not run them.

## Elimination, deletion and projection

In both shared designs subtract the variable centers and add their z leaves to the validation. The result is

    D + Σ F(W) − h(P_C + Y) + H_s.                               (3)

D denotes its column sum here. Each distinct variable half within its indexing scope supplies two private pivots by the leaf and center, independent of the number of validations using them. Hence the literal point and augmented ranks equal their reduced counterparts plus twice the number of such halves. For a multiplier λ on validations, each center takes minus the sum of λ over its uses and each leaf the positive sum. This proves exactness even if validation rows or auxiliary equations are repeated. Conversely eliminating private pivots leaves only the listed rows. One can also keep private copies of the same definitions for every use with the same reduced system. Giving one column two **different** definitions adds their difference as a new constraint.

Every point cancellation in (3) has Σ λ=0 by Y. Reinstating the defining leaf for Y or the omitted unique filler bundles cannot add a projection. To see this even if the new leaf uses already occupied pool addresses, first eliminate the filler definitions. With all filler definitions present the expression becomes Σ F(W)+Σ F(H_fixed)−m(P_C+Y)+H_s. Eliminating Y by its leaf adds mF(U*)+m e₁ in place of −mY. A B slot then has constant positive total h/2+m−h<r per row, so Σ λ=0 again. All common terms vanish. The same conclusion for any subset follows by monotonicity. Removing Y's defining row is safe, while removing the Y **column** without imposing the correct cancellation is a different operation. In (1) the slot total m also forces Σ λ=0.

Writing M for point columns, H for tags, g=rank[M|H]−rank M measures exactly the image of Hᵀ on ker Mᵀ. Coordinates of actual points in any abstract generator basis realize the true tags T. For positive signs the constant label 1/m also realizes all ones. These give the feasible space Y₀ of dimension q−1 used as a lower bound on feasibility, so g≤1 even after identifying equal physical values. A projection is acquired exactly when the indicated sums of **indexed** incidences cancel and Σ λ H_s≠0. The extra term in (1) cancels. A nonzero image has nonzero first coordinate since both signed targets are nonzero or the three positive targets are distinct. Normalize it to one. This criterion makes no demand on full point rank.

[Acquisition](PROOF.md) proves g=1 even after any d attempted blocks are lost. A deleted original row costs at most one block in the control or anchor, two in paired feedback, so floor(d/2) arbitrary indexed row deletions are safe. This counts the shared row once and keeps the generation history unchanged. Physical merging of columns preserves success since it weakens the cancellation requirements and keeps true feasibility. Deleting all physical duplicates of a row under one deletion charge would need a new multiplicity check. The [support proof](SUPPORT.md) specifies what transfers to merged columns.
