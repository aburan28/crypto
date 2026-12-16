# Literal unit rows, sparse columns and bounded retries

Take the [construction](DESIGN.md). For calculation write rows on the augmented columns [M | H]. The corresponding equations annihilate (point labels, negative tag labels). All point columns of every emitted row have coefficient one on their support. The following differences are for linear algebra only.

For an endpoint x and matched shared tuple I define L(x,I) as its base row for h=1. For h=2 define L as its central row minus both leaves, so the private joins cancel. If F_I denotes the formal sum of the shared columns in I and P_C the formal sum of padding columns, then

    h=1       L = x + F_I + e₁,
    h=2       L = x + P_C − F_I − e₁.

Here x denotes the occurrence column, and e₁ the first tag column. The central row has m entries because there are m−3 padding points in addition to x,y,z. The validation row is V_s=Σ x_j+σe_i. Hence a complete block gives the reduced equation

    R_s = V_s−Σ_j L(x_j,I_j)
        = −Σ F_I + σe_i − m e₁                       for h=1,
        =  Σ F_I − m P_C + σe_i + m e₁               for h=2.

Every L has one private endpoint after eliminating the joins. The private part of a selected full block therefore contributes m(2h−1) to both point and augmented rank. The residual R_s is a row on just the common columns and tags. Choosing its multiplier multiplies the validation row by that value and the L rows by its negative. In h=2 the two leaves consequently have the same multiplier as the validation row. All private cancellations are identities on original occurrences, including when physical points coincide across equations.

## Several raw alternatives per endpoint

The theorem already uses the first raw tuple per endpoint. Here is an optional post-measurement extension. Visit at most the first B raw tuples per endpoint in the same order, discarding invalid ones only after counting their position. Use B=4 in the extra public diagnostic. To enumerate a bounded number, walk the binary trie in order, testing child nonemptiness on descent. Before B leaves the visited nodes, including failed children and backtracking, cost O(1+Bℓ ceil(log₂ w)) decisions per endpoint. Stop on exhaustion or the cap. This includes empty sets. It gives exactly the requested prefix of the raw enumeration, independent of the number of hidden extensions.

Keep the physically valid validation row, even on an incomplete block. For each valid I retain its base row or three-row bundle. In h=2 use **separate** private join occurrences for each endpoint and each alternative. The endpoint occurrence is unchanged. With I₀ the first valid alternative, include L(x,I)−L(x,I₀) for all other alternatives. These differences have only shared columns. When every endpoint is covered also include R_s using its first valid choices. If any endpoint is uncovered the validation equation has an unused private pivot and gives no additional common constraint.

For c covered endpoints with a total of H valid alternatives in one valid validation tuple, the number of eliminated private pivots is exactly

    2(h−1)H + c + 1{c<m}.

The two leaf pivots for each pair of joins, one endpoint pivot at every covered x and the possible last validation pivot are independent. After subtracting them the displayed reduced rows are all that remain. This proves the full and capped rank formulas even when point rank is deficient and some rows have no alternatives. A wider population changes the raw point rank partly by introducing private columns. The decision statistic remains the difference of augmented and point rank.

For fixed B there are O(mB) original rows and O(mB) reduced rows per block. Each reduced row has O(mℓ) nonzeros. Back substitution through the displayed identities is polynomial in b per row, including coalescing the multipliers on a reused reference row. A capped system includes all the original first-match complete blocks. The statistical proof guarantees no decrease in success. It makes no prediction that B=4 will recover every useful direction in small examples.

## Verification

Normalize the first tag coordinate to one as in [the solver](SOLVE.md). Reconstruct the signed combination on literal rows. Check the public code and interval image of each anchor, all tuple addresses, tags, signs, auxiliary derivations, physical distinctness and actual point sums. Check zero total on every occurrence column, then every merged physical column, and a nonzero tag vector. Grouping equal rows with a common tag adds their multipliers. The projection has dimension exactly one by [the tag bound](PROOF.md). This provides an exact stop without testing whether a point matrix has maximal rank.
