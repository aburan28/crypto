# Exact checks and source record

The [frozen design](https://github.com/isogeny-labs/crypto/blob/4fc8b12d264fd4cbe15bd132ef85ad6ae3fa1217/research/quartic_torelli_20261212/MODEL.md) was committed before computation. All new controls use deterministic integer arithmetic. [pcc:unverified]

Run `sh replay.sh` from this directory with rustc, a POSIX shell, sha256sum and diff. The full regression also uses awk, sed and cmp. Use [#7939 at 393ffd52](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/CHECKS.md) and the nine pinned sibling directories in its replay chain. Separate checkouts may be needed while PRs are open.

~~~sh
sh replay.sh ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~

The eleven-directory replay passed from an isolated copy on 64-bit Linux with rustc 1.100.0. The new script checks both manifests, builds with warnings denied and overflow checks enabled in a fresh temporary directory, and compares the transcripts exactly.

## What was checked

**Braid action.** [braid.rs](braid.rs) forms the six integral transvections for the alternating chain and compares with the seven-dimensional Burau blocks on consecutive coordinate sums. It checks symplecticity, braid relations, every consecutive cluster and the full center. The [twist ranks](braid.txt) are computed by integer row elimination with content removal and independently by reduction modulo 101. Before squaring, cluster sizes three, five and seven have deviation ranks two, four and six. Their squares act trivially. At even sizes two, four and six, squaring leaves deviation rank one.

For each odd cluster the squared meridian has pairwise linking number two on each internal pair. The 57 rows span dimension 21 over the rationals and modulo 101. Quotient by the constant central vector gives dimension 20. The center alone gives dimensions one and zero. All rows vanish modulo two. This is a trivial-coefficient check. It does not establish the integral generation theorem or the cohomology result with a general coefficient system.

**Ordering twists.** [branches.rs](branches.rs) sieves all monic polynomials of degrees eight and seven by enumerating products with every irreducible of degree at most half the degree. Square multiples are marked. Any positive residual degree on a squarefree polynomial is a single larger irreducible. Degree seven includes the point at infinity. Independently, for each permutation of the eight labels compute the number of ordered distinct projective points on the fixed split line satisfying its Frobenius rule. With $E_d=p^d+1-\sum_{e\mid d,\ e<d}E_e$ and $m_d$ cycles of length $d$, this is
$$
 \prod_d\prod_{j=0}^{m_d-1}(E_d-jd).
$$
Each cycle chooses a point of exact degree $d$ outside the earlier cycles. Multiply by the permutation count for the partition and divide by $8!$ to recover the unordered count **before** projective equivalence. All [66 rows](branches.txt) agreed, including zero cells.

| Field size | Squarefree divisors | Completely split |
|---:|---:|---:|
| 3 | 5,832 | 0 |
| 5 | 375,000 | 0 |
| 7 | 5,647,152 | 1 |

This checks label accounting on a fixed line. The passage to projective orbits and the two twists is justified separately in [TRACE.md](TRACE.md). The small fields are not assumed to lie in the asymptotic range.

**Budgets.** [budget.rs](budget.rs) enumerates index choices and independently checks their product counts. The two index sums give 19,683 and 1,953,125 tuples. The [rational margins](budget.txt) use denominator 7,623,000,000,000,000. The ten entries for each target are the volume term, removed slices, vertical-length and interval errors, short and long hit bounds, two-center saving, lower margin of $Q$ above the square-root scale, mesh allowance and the last-width allowance. The ten-bin ceiling fits the short cutoff by $1/110000$ in power before logarithms. Nine equal factors fail. The old uniform moment fails at the stronger tiny-mass cutoff, and the square-root trace error overspends at product power $1/11$.

## Source record and limitations

The [input review](INPUTS.md) pins the previous mathematical packages. The following texts were consulted directly for the new argument.

* [Brendle, Margalit and Putman, arXiv 1211.4018v4](https://arxiv.org/pdf/1211.4018), Theorem C, the lifting discussion and Proposition 2.1. They specify the disk with seven marked points, the central full twist and the symplectic quotient by odd squares.
* [Hain, arXiv alg-geom/9512001v2](https://arxiv.org/pdf/alg-geom/9512001), Theorem 3.2. We use only degree one for finite-index subgroups of the integral symplectic group in genus three. The nontrivial algebraic case also follows from Raghunathan's degree-one vanishing theorem.

The internal KB was unavailable. The standard comparison, purity, weight and compactification theorems cited in the package are mathematical inputs. Their original proofs were not independently reverified. The programs do not prove the specialization isomorphisms, weight bounds, boundary estimates or the asymptotic theorem. No priority claim is made.
