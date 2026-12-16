# Reproduction and scope of the checks

The [initial protocol](MODEL.md) was [committed before measurement](https://github.com/isogeny-labs/crypto/commit/6cad4adb263577494b968075eda91691cb820594). The [overlapping tuple supplement](TUPLES.md) was hashed locally after the initial tests and before computing the tuple rows. Its digest establishes consistency, without an independent timestamp. The tests use deterministic integer arithmetic. They do not verify the asymptotic proof, geometric monodromy, effective analytic comparison or existence of an explicit threshold. [pcc:unverified]

Run `sh replay.sh` from this directory on a 64-bit machine with rustc, a POSIX shell, sha256sum and diff. For the entire chain also use awk, sed and cmp, with these pinned sibling directories.

* [quartic_residue_20261212](https://github.com/isogeny-labs/crypto/tree/2d139a3c1812becdd8554941a64e509a74ab27a2/research/quartic_residue_20261212)
* [quartic_angles_20261212](https://github.com/isogeny-labs/crypto/tree/866ae9ff51b2e15e4f813047d0feb75b412079fd/research/quartic_angles_20261212)
* [quartic_tilt_20261212](https://github.com/isogeny-labs/crypto/tree/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212)
* [quartic_lines_20261212](https://github.com/isogeny-labs/crypto/tree/5eabbe87e6cb523d7658cb72afa60e6d7deb41f9/research/quartic_lines_20261212)
* [quartic_sieve_20261212](https://github.com/isogeny-labs/crypto/tree/bc966e44f991ceff5504cb4a8fadc78ff56439d7/research/quartic_sieve_20261212)
* [quartic_density_20261212](https://github.com/isogeny-labs/crypto/tree/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212)
* [quartic_polarized_20261212](https://github.com/isogeny-labs/crypto/tree/3a9e02cb7c75aac5c034835ef2ef1841d0dc92e8/research/quartic_polarized_20261212)

~~~sh
sh replay.sh ../quartic_residue_20261212 ../quartic_angles_20261212 \
  ../quartic_tilt_20261212 ../quartic_lines_20261212 \
  ../quartic_sieve_20261212 ../quartic_density_20261212 ../quartic_polarized_20261212
~~~

The isolated eight-package replay passed with rustc 1.100.0, warnings denied and overflow checking enabled. The scripts check digests and compare output transcripts byte for byte.

## Local probabilities

[local.rs](local.rs) enumerates every cubic at each tested multiplier. A direct sextic derivative gcd agrees with the cubic discriminant and forbidden-root condition. For each irreducible factor a norm down to the prime field tests the square class. A second calculation counts plus and minus values over fields of degrees one through three using the sum of quadratic characters of $u^2-4m$. Remove the degree-one elements in degrees two and three before dividing by the degree. At degree two all nonzero degree-one values have become squares. At degree three their signs are unchanged. Independent selections of distinct cycles reproduce the full distribution in each row.

[local.txt](local.txt) gives the centralizer-weighted probabilities and local means. At all 50 multipliers the unweighted cubic fraction disagreed with the exact group probability. The fully split regular probability was positive in 41 rows. The maximum of $q^2|\mathbf E U_q-1|$ in this grid was $310610077061/35258728960$. The general bound in [LOCAL.md](LOCAL.md) is proved by cancellation, independently of this value. The finite check uses the centralizer formula and does not enumerate the symplectic groups themselves.

## Fractional sieve

[selberg.rs](selberg.rs) uses rational nominal densities $3/q$ for a separate four-label model. With $P$ the product of $q-3$ over those labels, the weights are represented with common denominator $PG$. The code checks normalization, coefficient bounds, zero gradient at every free coordinate and the reciprocal minimum. Independent Bernoulli enumeration and the lcm sum agree on 1,024 panel and level combinations. The majorant becomes exact on all 256 panels at full level. A first-order truncation is negative with two certain removals.

[selberg.txt](selberg.txt) also records mixed expectations. Here a line variable is a fair bit, the line score is the squared sum of $1-X$ plus the sum of individual squares, and the auxiliary score uses twice the centered sum of four bits. These synthetic means differ from the actual symplectic ones. Reusing a random band twice gives 589 compared with 484 for two independent copies. The exponent rows use denominator 2,226,400,000,000. They give the individual band exponents, cutoff margins, bad-pencil slack, nine times the boundary slack, and logarithmic budgets. The test of an equal five-band split concerns the geometric mean of the sizes. The distinct dyadic ranges are checked separately below.

## Overlapping tuples

[tuples.rs](tuples.rs) enumerates the three five-element tuples with index sum 15 in seven bins and checks all 16,384 assignments. Each coordinate is zero or two with equal probability, so its mean is one and its second moment is two. At correction size $j$ the predicted mean is $3\binom5j 2^{5-j}4^j$. The code computes the total from the overlapping sums directly. The [transcript](tuples.txt) gives the six matching means, the restored sparse cases and dyadic index ranges. In 207 of the 2,346 sparse cases the uncorrected centered sum was zero. The full restoration identity held in every case. The finite index sums give respectively 24, 500 and 6,561 tuples with every index inside the stipulated range. Their asymptotic count is a separate interval-length argument.
