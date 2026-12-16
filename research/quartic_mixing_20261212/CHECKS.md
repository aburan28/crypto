# Audit and reproducibility

This is a proposed mathematical proof. The finite checks exercise the algebra and budget. They cannot establish the continuous estimates, asymptotics or geometric inputs. [pcc:unverified]

## Audit of the preceding argument

* [Stress identity](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/STRESS.md). In the normal-frame derivative the first contraction vanishes by coclosure. The second gives half the derivative of squared norm after antisymmetrizing by closure. The four pieces are separated after the unitary projection on the quotient. The compression has trace $2z/3$ and determinant $\det(T_2)/3$. Expanding at $(2,1)$ gives $4w^2-5w-25$ for the numerator of the optimal determinant, $w=C(C-2)$. The pure determinant gains $q^2$ in the fourfold normalization.
* [Radial field](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/FIELD.md). The root logs are $X,Y,(X+Y)/2,(X-Y)/2$. The last two angular coefficients for the reference multiplier sum to one, as do the radial and angular derivatives on each disk. The cutoff is supported away from the walls. At angular transitions there is strict slack and at limiting equality the only error is exponentially integrable. Thus no extra logarithm enters point evaluation.
* [Cusp packing and averaging](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md). The common truncation still fits since $T\asymp\log Y$, the retained radical is at most $Y^2$ and $N\le Y$. Comparing lifts costs displacement $2T$ at the original center. The small-ball difference argument also doubles its own radius. In the new packing bound only the rank-one term uses the axis restriction. The dyadic average pays $ab=c(a,b)$ even when a prime is repeated in both levels.
* [Class endpoint](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/COUNT.md). The old radius correction balanced the all-return term with identity. The new nonidentity costs have strict power margins. At the enlarged radius the old join $1/100$ leaves only $1/7+2/900$, below the new target. At $21/2000$ the transition works with the slightly improved weight-eight bound. The two original certification lists and all small-mass conventions are preserved.

The main questions for review are the dual action and absence of an invariant spectral atom, normalization of the periodized bump at each subgroup, level uniformity of the cusp integral, and the two independent member estimates at a fixed matrix. The internal knowledge base was unavailable.

## Independent finite checks

The [design](MODEL.md) was frozen at 8ad65bd6 before measuring. The tests use integer arithmetic.

* [frames.rs](frames.rs) builds symplectic frames over two fields and explicitly acts on every nonzero four-vector and every projective point in six dimensions. It compares Gaussian rank to fixed-vector counts, checks the transitive first moment and estimates the low-rank population from the cover. [The transcript](frames.txt) covers all 720 and 51,840 elements. Omitting the scalar exception fails at $-I$ over the field of three elements. The rank-drop example uses a symmetric upper shear, with ranks zero, one and two at three distinct primes.
* [radial.rs](radial.rs) conjugates symmetric matrices with denominators cleared, checking duality against an independent test matrix. It checks rotation of the norm and determinant, the weight ratio and the simultaneous zero-diagonal obstruction. [The transcript](radial.txt) includes 46,170 trace pairings and 9,696 failures when the second Cartan sign is left unchanged on the equal-parameter tests. For a cusp control the two-by-two block $\operatorname{diag}(h,h^{-1})$ conjugates integral shears to size $k/h^2$ under inverse conjugation. Counting positive shifts with squared matrix norm at most three gives 1,024 at $h=32$. The control was strengthened to explicit matrix products before the clean replay.
* [budget.rs](budget.rs) brackets $C$ by the preceding quartic and takes outward bounds for $v\delta$ at denominator $10^9$. It checks split and net exponents, both radii, the failure at 2.026, both prime lists and the affine shell endpoints after clearing denominators. [The transcript](budget.txt) gives at least 309 parts per million in the large-level calculation and 69 at the near transition. All comparisons varying with $v\delta$ in the class calculation reduce to affine inequalities after multiplying by the positive denominator.

## Replay

Run `sh replay.sh` in this directory for the three native checks. This verifies both manifests, builds Rust with warnings denied and overflow checks, and compares deterministic transcripts. For the full replay use [#7978](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/CHECKS.md) and the pinned predecessors side by side, using separate checkouts as needed. The isolated run matched all 24 summaries with rustc 1.100.0. Tools include a POSIX shell, sha256sum, diff, cmp, sed and awk.

~~~sh
sh replay.sh ../quartic_stress_20261212 ../quartic_flux_20261212 ../quartic_average_20261212 ../quartic_endpoint_20261212 ../quartic_extreme_20261212 ../quartic_eight_20261212 \
  ../quartic_angular_20261212 ../quartic_siegel_20261212 ../quartic_middle_20261212 ../quartic_inertia_20261212 ../quartic_faces_20261212 \
  ../quartic_lefschetz_20261212 ../quartic_torelli_20261212 \
  ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~
