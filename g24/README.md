# G24 · How many rows make one useful dependency?

**The minimum support depends on the ordering of the points.** At the G22 density, uniform injection needs linearly many rows with high probability. A different prescribed, balanced arithmetic ordering admits a projection at that same order of list size on a positive fraction of target tuples. At a higher density it admits logarithmic certificates in a range where the uniform sample still requires polynomially many rows. These are local mathematical results pending independent review.

**The arithmetic ordering exposes the group index.** On a curve this is an expensive word-to-point check, and recovering an individual word from a point is itself a discrete logarithm. This example establishes a distinction between incidence models. It gives no new end-to-end speedup. For ordinary compressed curve codes the logarithmic lower bound for bounded integer weights transfers, while the upper bound at the smaller list scale remains open.

[Parent and falsifiers](TESTS.md) · [Support lower bounds](LOWER.md) · [Arithmetic ordering and proof](LATTICE.md) · [Short certificates](SHORT.md) · [Access and cold costs](COSTS.md) · [Replay](replay.sh)

## Main results

Use prime order r, fixed m≥3 nonzero entries per row, and a bounded family of coefficient multisets with effective count F as in [G22](../g22/RANK.md). Use two independent uniform tags for variable totals or three for a common nonzero total. Write d★ for the minimum number of rows whose combination cancels every point column and has nonzero tag projection over F_r. It is infinite if no such combination exists. Let S=(r/F)^(1/(m−1)). The support may be selected after inspecting every equation.

| List and hypotheses | Result |
|---|---|
| Any prescribed weights from a bounded family | With high probability d★=Ω(log r/log log r), even for a list chosen after seeing the targets. |
| Any list, bounded integer weights | With high probability d★=Ω(log r). With weights ±1, useful circuits in which every point occurs twice fail for any o(√r) row budget. At logarithmic size they need Ω(log r) points occurring at least three times. |
| Uniform injection, n a sufficiently large constant times S | With G22's upper sampling hypotheses d★=Θ(n) with high probability. The support lower bound allows arbitrary bucket restrictions. |
| Uniform injection, n≈r^a, 1/(m−1)<a<2/m | With high probability d★=Ω_m(r^((2−ma)/(m−2))). This counts all possible supports and permits arbitrary cross-row reuse. |
| Prescribed arithmetic ordering, K=m, all-positive or both uniform signs | At a sufficiently large multiple of S, a constant probability of exactly one projected dimension. The failure probability is also bounded away from zero even for the full list. |
| Same ordering, m≥4, L^(m−2)/r→∞ and L=o(r) | Conditional on a fixed positive-probability event on the targets, d★=Θ_m(log r) with high probability. For m≥5 this includes exponents strictly below 2/m. |

For example, at m=5, L≈r^(3/8), the uniform lower bound is Ω(r^(1/24)), whereas the arithmetic construction gives Θ(log r) on the stated event. Conditioning the uniform experiment on that same target event preserves its high-probability lower bound. This is a separation in support complexity with the same m, weights and order of list size. The uniform theorem about existence at S requires more than m color classes or unrestricted positions. The example does not appeal to that theorem for exactly m colors.

## Why the two arguments differ

A minimal useful combination has only one dependency up to scaling. Every participating column occurs at least twice. The possible small integer minors of its point matrix restrict the directions that can annihilate random targets, regardless of the sampling law. With a uniform injection, a stronger calculation counts the possible patterns and conditions only the occupied columns to be distinct. A neutral dependency gives no nonzero equation on the targets and is excluded by the augmented rank test.

In the arithmetic order the points in a bucket live in a rectangle cut out by an affine congruence. Several rows can share columns in a controlled manner. A short basis in a lattice of integer sum differences allows a cube of observed equations to isolate a high difference of one slot's labels. Long paths using these short steps force polynomial behavior in the interior. Interpolation on a full sum slice leaves only one common slope and slot constants. This gives the exact tag rank. With extra density, arbitrary short displacements can each be enforced by one cube. A binary expansion then certifies specified evaluations with logarithmically many rows.

The construction relies on many correlated queries in the same bucket. The [G23 single graph](../g23/THEOREM.md) asked for different buckets on all internal edges. Its first-moment obstruction at exponent 2/m does not apply here. The [G21 triple example](../g21/AUDIT.md) warned against assigning independent probabilities to three hash outputs. Here that correlation supplies structure. The lattice bound uses [Minkowski's second theorem](https://mathweb.ucsd.edu/~jverstra/minkowski.pdf). The [sparse random matrix full-rank literature](https://arxiv.org/abs/2112.14090) uses a different model. No independent nonzero-entry or random-row theorem is needed here.

## Audit of the strongest claims

* **Target order of quantifiers.** The weighted row types are fixed before drawing targets. The cofactor argument unions over directions that could occur, without fixing an adaptive list. Fixed exceptional tag tuples can yield much shorter circuits. The lattice theorem uses an interior condition on the target indices only in its proof and explicitly exhibits a positive-probability obstruction outside it.
* **All lattice directions.** A set of short independent vectors need not span the integer lattice. The short-basis proof lifts a projected integral basis. The paths use the surjective projection of a full lattice on m−1 slots onto a chosen slot. The number of steps may be large at S. The logarithmic claim requires the stronger event with two slots omitted.
* **Actual field.** Each slot lattice has determinant r. Treating its two ambient coordinates as independent mod r would lose a dimension. The proof reduces abstract basis coordinates and uses the primitive integer sum functional to preserve the full affine hyperplane. The tag slope is measured after accounting for the code shift.
* **Certificate versus discovery.** The binary proof selects rows at specified integer sums. Incorporating those sums as a free input would assume the target indices. Every cold bound in [the cost comparison](COSTS.md) pays for witness enumeration or a pinned decision procedure. In [the original APS setting](../G1.md) an individual known-label relation with a usable denominator already suffices. Requiring cancellation of unknown columns measures a different task.
* **Unproved transfers.** The ordinary compressed ordering might have completely different short-support behavior. Neither the integer lattice proof nor the uniform-injection count applies to it automatically. The special ordering has K=m and specific weights. A change of K, family, signed slots or order needs a new argument. There is no growing-m claim.

## Reproducible checks

Run `exp compute -- bash g24/replay.sh` in the repository root. Python, NumPy and SymPy are used. Five programs regenerate the saved outputs. They use only abstract fields and public toy curves. Their finite measurements illustrate separate proof steps.

* [Circuits](algebra24.py) · [results](algebra24.txt). All 1,200 order-five assignment and distinct tag cases agree with exhaustive coefficient enumeration. On 150 order-seven tuples a separate minimum subset search and integer minors check actual useful supports, including two-, four- and five-row cases. An independent four-row trade has probability 1/2401 with independent columns and 1/3430 under injection. The three-point hash probability exceeds its independent prediction by a factor 10201/2662.
* [Boundaries](boundary24.py) · [results](boundary24.txt). At order thirteen, aggregate all 3,796,416 seeds per target choice through 4,116 weighted masks. The projection probabilities are 47365/59319 and 40798/59319. At order 101 the low and high boundary examples have no projection in all 60 full-list cases, with neutral dependencies in 52.
* [Integer lattices](lattice24.py) · [results](lattice24.txt). At m=3,4,5 exact reductions check the scaled lattices' unscaled indices and 38 projected generator sets via the gcd of their minors. On real retained rows the polynomial coefficient matrices modulo r leave precisely m+1 free parameters after first-slice differencing. All 27 tested cubes stay inside the rectangles, satisfy the exact affine congruences and give the prescribed difference including signs. The larger orders are synthetic modular arithmetic checks. They test the specific movements and ranks, without claiming that the proof's sufficient worst-case constants apply at these sizes.
* [Binary propagation](ladder24.py) · [results](ladder24.txt). At difference orders 2 through 5 the ray constraints have the exact ranks 1,3,6,10 needed to enforce the total degree bound. All 308,890 checked recurrences agree on every admissible monomial, including negative digits, reverse extensions and prefixes up to 41-bit signed magnitudes.
* [Public measurements](panel24.py) · [rank and support routines](support24.py) · [results](panel24.txt). The 384 cells keep every miss and all individual support bounds. Each reported finite upper bound is the size of a checked dependency obtained during elimination. Each lower bound uses the minimum centered ℓ₁ norm of a nonzero tag direction and the cofactor estimate. A zero upper entry denotes absence, and the lower column is then unused. Exact minima are asserted only for the smaller exhaustive tests.

## Two fresh public curves

The ecdb metadata request returned HTTP 503. The predeclared rule in [the test criteria](TESTS.md) gave (p,a,c,r)=(1103,7,15,1069) and (1453,7,11,1489). The [local fixture](../cycle2/network.py) enumerates each nonsingular curve, checks both primes and verifies its generator cycle. The traces are 35 and −35, nonzero modulo p. The program uses the public cycle to enumerate matching pairs and checks each admitted sum by curve additions. Selected ranks are recomputed by scalar elimination. This procedure is for measurement only.

At K=3, cutoff near √(15r) in expected list size, with twelve builds per curve, the table counts builds giving a nonzero projection. Each entry gives **uniform / near** counts. Uniform draws are distinct and nonzero. Near draws use three times distinct nonzero integers of magnitude at most floor(r/16), a broader diagnostic interval than the theorem's interior condition. All layouts share the targets. Centered, paired and shuffled use identical retained words over hash prime r. The paired assignment packs inverse points together. The fixed shuffle is chosen once per curve. Ordinary compressed codes use a separate prime above 2p and independent affine pairs.

| p | tags | centered arithmetic | inverse pairs | shuffled | compressed |
|---|---:|---:|---:|---:|---:|
| 1103 | 2 | 4 / 9 | 9 / 6 | 12 / 12 | 12 / 12 |
| 1103 | 3 | 5 / 8 | 9 / 7 | 12 / 12 | 12 / 12 |
| 1453 | 2 | 8 / 10 | 8 / 10 | 12 / 12 | 12 / 12 |
| 1453 | 3 | 7 / 10 | 7 / 9 | 12 / 12 | 12 / 12 |

For the first curve with two nearby tags, the centered layout emitted 7,854 rows over twelve builds and projected in nine. The compressed one emitted 3,565 and projected in all twelve. The row count alone misses the effect of the encoding. The compressed results do not prove an asymptotic threshold.

## Ranked successors

1. **G25 will remove the global index requirement.** Start with unknown anchors selected by ordinary compressed-word affine predicates and add short known shifts. Study whether within-anchor identities constrain the evaluations of the anchors themselves. Price point collisions, verification and the number of genuinely different anchor equations. Seek a projection below the G23 exponent with linear bit edges, or a quantitative obstruction to transferring the arithmetic proof. This targets the access assumption that prevents using the positive result on ordinary coordinates.
2. **Find the support transition inside the arithmetic model.** Between S and r^(1/(m−2)), the path proof has no useful length guarantee. Analyze the projected lattice paths and the minimum number of high-degree columns needed for their combinations. A sharp support transition here would settle how much of the binary construction is necessary but would still leave the encoding problem.

The first direction is prioritized because even a shortest possible certificate on the present ordering requires acquiring group indices.
