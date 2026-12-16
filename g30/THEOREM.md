# A shared sum table in the proof and independent points for validation

Let b=ceil(log₂ r). Use a supplied ordinary prime-field curve of prime order r comparable to p from the [cost note](COSTS.md). In the proof alone identify its group with the additive field F_r. Fix two distinct nonzero targets with both signs, or three distinct nonzero targets with positive sign. Write s=(i,σ), T_s=σT_i and z_s=σz_i for putative target labels. The base s=0 denotes (1,+). There are a=4 or 3 slices. Put

    Y₀ = span(T) for signed targets,     Y₀ = span(T,1) for positive targets.

In particular Y₀ has dimension q−1 where q is the number of targets. No assumptions on the ratios of the targets are needed. Fix all targets before the random pools. All entries and all rank calculations are over F_r.

## Two constructions

Use k shared pools with expected size N each and width-one validation pools, all independently seeded. The rows use m distinct physical points. Each column indexes a pool occurrence including its image. Two occurrences of the same point may be given different labels. The signed tag of a row is σe_i. Define M to be its matrix of point coefficients and H its matrix of tags. The desired dimension is

    g = rank[M | H] − rank M = q − dim{z : Mc=Hz for some c}.

This follows by mapping the tag space into the quotient by the column space of M. True point coordinates realize T. Within each construction all rows have the same nonzero coefficient total on their point columns, so constants realize the all-ones vector on positive tags. Thus g≤1 even after deletions or after merging identical physical columns.

In each pattern A denotes the sum of one occurrence from each of the k shared pools. Their order is fixed. A validation block uses its own fresh endpoint occurrences.

* **U, all coefficients one, m=k+2.** Choose one common reference occurrence C from a separate set of width-one pools. A block needs two independent endpoints x,y. Use the two base patterns A+x+C=T₁ and A+y+C=T₁, and all a patterns A+x+y=T_s. The reference occurrence is identical across blocks.
* **W, positive integer weights, m=k+1.** A block needs just one endpoint x. Use all a patterns (m+1)(A+x)=T_s and one dilation pattern m(A+2x)=T₁. The common total is m(m+1). All weights are ≤2m. This modification is essential to the second proof. It preserves the same number of point positions, the original targets and the two choices of tag space.

Use no patterns on a block missing an endpoint. For every remaining pattern the full population consists of every matching tuple with distinct physical points in that row. For the **selected** population take only the lexicographically first raw tuple of shared images if any, rejecting it on a physical repetition without searching for a replacement. This ordering is common to every occurrence of a particular residual sum. Do not reject repeated physical points across different rows. A new validation address gives a separate occurrence even when its point was seen earlier.

## Parameters and statement

Allow 2≤k≤b/(20 log₂ b), including all fixed k≥2 eventually. Use a prime P>max(2p,r) comparable to r, and any prescribed injection of the group into F_P, in particular the finite code 2x+(y mod 2) and infinity 2p. A pool applies a uniform affine permutation to these codes and accepts images below its width. Let

    N* = (r b⁶)^(1/k),    w=ceil(P N*/r),    N=rw/P,    μ=N^k/r,    ρ=r/P.

Shared pools have width w. A width-one pool has at most one occurrence. The inverse of image zero is uniform on F_P. Hence it succeeds with probability ρ and, conditional on success, the point is exactly uniform. These are unconditional independent filter draws. No random permutation of the original codes or sampling of uniform group indices is required.

In U take b independent width-one pools and use the first occupied one for C. Abort if none. In W omit these pools. Set t=2 in U and t=1 in W. With d₀=ceil(2kN)+1+q use

    γ = ρ²/128 in U,    γ = ρ²/(128b) in W,
    L = ceil(32(d₀+b)/γ),          h = floor(γ² L/128).

L counts **attempted** blocks, including the ones with empty filters. The pool count is K=k+tL+b·1_U. All widths and incidence rules are specified before sampling except for picking the common reference. At most (a+t)L patterns are active. The whole expected occurrence count, including unused pools, is

    U_total = kN + ρ(tL+b·1_U).

A large number of independent validation seeds is deliberately paid for here. Most of them are not part of any single decision.

**Claim.** With probability 1−O(b^−3) the selected rows have g=1 even after deleting any h whole blocks. Equivalently every labeling with z outside Y₀ violates a selected row in more than h different blocks. In particular deleting h arbitrary individual rows is safe. The same holds for the full population. The lost fraction h divided by the full raw row count is at least inverse polynomial with high probability. Rank independence of the point columns is unnecessary. Merging coincident physical columns preserves success. The statement concerns all assignments on each good instance, uniformly for each initially fixed admissible target tuple.

The proof is split into [coverage and conditional sampling](SAMPLE.md), [the two functional equations](IDENTITY.md) and [adaptive rank and deletion](RANK.md). The lexicographic table is a proof device. The implementation constructs no table indexed by all group elements.

## Density comparison

Here N*≤N<N*+1, N*≥b^19 eventually and μ lies between b⁶ and 2b⁶. These follow from k log b≤b/20 in base two and (1+1/N*)^k≤exp(k/N*). In particular

    U_total = O(k (r b⁶)^(1/k)) in U,
    U_total = O(b k (r b⁶)^(1/k)) in W.

For U this gives the exponent 1/(m−2) at fixed m≥4 and beats 2/m at every fixed m≥5. For W the exponent is 1/(m−1) for every fixed m≥3. Both give r^((1+o(1))/(m−1)) at m→∞ with m log b=o(b), hence ≤r^((2−δ)/m) there for example with δ=1/2 eventually. The constants in the probability and complexity estimates are uniform for P/r bounded. The stronger density comparison is made only in the stated smaller growth range.

These are sufficient sizes in two changed incidence designs. W attains the exponent suggested by uniform injection, with polynomial bit-length overhead. It does not settle the exact threshold for one homogeneous filter per role, the original plane, or unit coefficients at fixed m. The [cost and comparison](COSTS.md) explain why the number of live point positions still matters.
