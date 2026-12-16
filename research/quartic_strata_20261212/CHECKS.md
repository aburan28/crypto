# Evidence and limitations

[MODEL.md](MODEL.md) and its hash were frozen at 5d71d553815ab819d12e9087eedac8e60e95b569 before measurement. The checks exercise finite examples and the arithmetic of the estimates. They leave the geometric and harmonic arguments, including the inherited inputs, for independent review. [pcc:unverified]

* [ledger.rs](ledger.rs) uses reduced rationals, both outward bounds on the algebraic root and the interval argument in [COUNT.md](COUNT.md). The [transcript](ledger.txt) rounds margins down to millionths. At 10, 9 and 8.7 the smallest strict savings over the affine bound among shell, incidence and mesh comparisons were 120, 210 and 213 millionths. The equalities at the top are separate. At nine the coarse modulus and a single unrestricted strip at the paired cutoff both fall short. At 8.7 the old weight-eight radius fails the chosen transition. At eight the deep comparison and the coarse width test fail by 4888 and 3078 millionths respectively.
* [pairs.rs](pairs.rs) multiplies the nine squared-chord Laurent factors and computes exact kernel autocorrelations. It checks positivity and the two-chord integral bound on 72 ordered pairs at three length pairs, as well as distinct shifted frequencies for a fixed Weyl shift and two or four perpendicular factors. The [finite grids](pairs.txt) show uniform fibers for each pair modulo 9, 11 and 17. On the even grid of order eight, 48 pairs have nonuniform fibers. Continuous torus pushforward uses the rank of the character map. The initial check incorrectly demanded divisibility by 48 of every individual numerator. The corrected calculation keeps that denominator and checks divisibility after the invariant sum. At lengths three and two every individual numerator fails divisibility.
* [circles.rs](circles.rs) uses ordered angles on a grid of denominator 256. Integer distances and their products model chord sizes up to constants. These dimensionless cutoffs test the partition implication independently of asymptotic powers. The [first grid](circles.txt) gave no positive isolated examples. Retaining it and adding a second window gave 30. Both windows check the span and endpoint implications, and the dyadic sums distinguish the two kernel tail powers.
* [shapes.rs](shapes.rs) uses integral logarithms of dyadic scales, testing 224430 ordinary and 92554 sheared shapes after the mass cut at three representative depths. These examples include floor activation and endpoint clusters. The [comparisons](shapes.txt) exercise all determinant terms, horizontal widths, center volume, cancellation and the isolated modulus inequality. At a single short gap of exponent .2 with unit other scales the actual modulus clears .133 at nine and the square-root substitution fails.

## Replay

Run `sh replay.sh` here to verify both manifests, compile with warnings denied and overflow checking, and compare four output files. A clean temporary tree with rustc 1.100.0 matched 41 summaries including [#8014](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/CHECKS.md). For the recursive replay place pinned predecessor directories alongside this directory using separate checkouts as necessary. Use a POSIX shell with sha256sum, cmp, diff, sed and awk.

~~~sh
sh replay.sh ../quartic_cofactor_20261212 ../quartic_prefix_20261212 ../quartic_layers_20261212 ../quartic_slots_20261212 ../quartic_shortlist_20261212 ../quartic_cyclic_20261212 ../quartic_sublevels_20261212 ../quartic_dual_20261212 ../quartic_heat_20261212 ../quartic_tangents_20261212 ../quartic_contact_20261212 ../quartic_wall_20261212 ../quartic_strips_20261212 ../quartic_ranks_20261212 ../quartic_unfold_20261212 ../quartic_axis_20261212 ../quartic_mixing_20261212 ../quartic_stress_20261212 ../quartic_flux_20261212 ../quartic_average_20261212 ../quartic_endpoint_20261212 ../quartic_extreme_20261212 ../quartic_eight_20261212 \
  ../quartic_angular_20261212 ../quartic_siegel_20261212 ../quartic_middle_20261212 ../quartic_inertia_20261212 ../quartic_faces_20261212 \
  ../quartic_lefschetz_20261212 ../quartic_torelli_20261212 \
  ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~
