# Unit rows with two shared endpoint arrays

Use the [ordinary supplied family](COSTS.md) of prime full group order r comparable to the prime field size p. Let b=ceil(log₂ r). Coordinates in the additive field F_r are used only for analysis. Fix q=2 distinct nonzero targets with signs ±, or q=3 distinct nonzero positive targets. Write s=(i,σ), T_s=σT_i, z_s=σz_i for the corresponding points and proposed labels. There are a=4 or 3 signed choices, including the base (1,+). The statement is uniform for every fixed admissible target tuple before sampling. It does not require a random assignment of group points to codes.

Put k=m−2≥1. All rows consist of precisely m physically distinct points, each with coefficient **one**, whose sum is T_s. A column is a pool occurrence. Include a signed tag σe_i per row. The tag dimension is

    g = rank[M | H] − rank M = q − dim{z : M c=H z for some c},

for the point matrix M and tag matrix H over F_r, by taking the tag map modulo the point column space. True point labels make T feasible. For positive targets the constant 1/m also realizes constant tag one. Thus g≤1, even after deleting rows. Write Y₀=span(T) for signed targets, Y₀=span(T,1) for positives. Reaching g=1 means exactly the feasible tags are Y₀. It need not imply that the point columns are independent.

## Shared positions

Use 1≤k with k+1≤b/(40 log₂ b), and choose an integer t in [128(k+1),b²]. Let P be a prime larger than max(2p,r) with P/r bounded and let ρ=r/P. Each pool takes its own independent uniform affine permutation over F_P and retains images below a fixed integer width. Use the usual compressed point code 2x plus the ordinate parity and 2p for infinity, or any specified injection for the probability theorem.

    A = r^(1/(k+1)),   w=ceil(P A/r),   N=ρ w,
    M₀ = t N^k,        δ=M₀/r,         R=ceil(1/δ).

The first shared position can use any of t independent width-w pools. Every other shared position has one width-w pool. An address of a raw tuple contains the first pool index and all k affine images. There are t+k−1 pools and no permutations of the positions. Call the sum of a tuple u. Order raw tuples by the first pool index and then lexicographically by the fixed-width images. Use exactly the first raw representative for each u in the selected population. A physical repetition is rejected **after** this choice. Write S for those u whose representative is internally distinct. In the proof h(u) on S is the sum of the putative labels on that representative. The table of h is never constructed.

Here A≥b^39 eventually, A≤N<A+1, N^k=(1+o(1)) A^k and δ=(1+o(1))t/A. In particular δ tends to zero, R tends to infinity, and 1≤δR≤2 eventually. The [shared-sum lemma](SPREAD.md) supplies both |S| close to M₀ and a spectral gap for its differences.

## Endpoints, bridges and the schedule

Choose

    B=64R,                   D₀=ceil(2(t+k)N)+2B+q,
    n=R ceil(2^60 D₀/R),     J=ceil(2(n+B)/ρ),     d=floor(n/2^60).

The large constants simplify the proof and have no practical interpretation. On **each** of two sides use J independent width-one pools. Each has an occupied image with probability ρ, in which case its inverse gives a uniform group point. This holds for every injection because the inverse image of zero is uniform on F_P. On each side use the first B successes as bridges and the next n as validation points. Abort on a shortage. Conditional on the success pattern these points are independent uniform with replacement. The shortage probability is exp(−Ω(n+B)) by the binomial lower tail. The inverse images, rejections and all unused draws are included in the cost.

Every pair straddles the left and right sides. Each requested pattern asks for a tuple of shared entries summing to T_s−x−y for the assigned pair of endpoint occurrences x,y.

1. For each validation point on either side allow all B bridge points on the opposite side and the base target. Select the first bridge in order giving a physically valid row on the first raw representative, if one exists. Keep just that row. A validation point with such a row is called covered. A bridge may serve arbitrarily many validation points.
2. Partition the n validation points on each side into groups of R in their original order. Between groups of the same index use every cross-pair and every signed choice s. Keep the first raw representative for each pattern if present and physically valid. This step may include uncovered vertices. The proof uses only edges between covered vertices.

The full population allows every physically valid tuple on each of these attempted patterns. The schedule uses 2nB+a nR pair and target requests before skipping later bridges, with t candidate first pools per request. There are no additional rows and no coefficients besides one on point columns. The same validation occurrence participates in all its incident equations. The two bridge arrays have independent labels. Coincidences between physical points in different rows are allowed.

## Theorem

With probability 1−o(1) the selected population has **g=1 after any deletion of d rows**, with the same conclusion for the full population. More strongly, deleting any d validation vertices and their incident selected rows preserves g=1. The full raw volume is O(n) with high probability, so d is at least a constant fraction of either population up to a change of absolute constant. In particular, after any incomplete rank history every surviving labeling with wrong tags contradicts more than d selected rows in the original instance. All fractional statements count indexed rows. Merging equal physical point columns preserves success because any feasible labeling afterwards also works before merging.

The number of independent filters is t+k−1+2J, and the total expected size of **all** draws is

    V=(t+k−1)N+2ρJ=Θ(t A).

The width-one filters cannot be reused as one large interval with the same proof. Taking t=128(k+1) gives O(m r^(1/(m−1))) including the validation cost, so at fixed m the multiplicative constant is independent of b. At t=b² one trades a polynomial increase in list size for a smaller fraction of possible pair requests. At every allowed t the pair count is Θ(nR)=Θ(A²)=Θ(V²/t²). The [cycle argument](CYCLES.md) proves a necessary scale for schedules fixed independently of endpoints and targets. The [ledger](COSTS.md) prices the actual searches. No unconditional time improvement follows from the list exponent.

The proof proceeds through [spread](SPREAD.md), [functional equation](RIGIDITY.md), [bridge coverage and matching](PAIRS.md), [postselection and robustness](RANK.md).
