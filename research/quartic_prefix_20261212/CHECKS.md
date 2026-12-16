# Exact controls and scope

[The initial protocol](MODEL.md) was frozen at d7960f196c0c48e2d152264b061c686f73345a2a before new measurements. The exploratory calculation suggested a stronger spherical exponent and localization. [Additional controls](EXTEND.md) were frozen at 49a4e86942f674a478551d99c518d63f6b1835ea before the exact tests of those refinements. These are finite synthetic controls. The analytic, geometric and asymptotic arguments remain for independent review. [pcc:unverified]

* [prefix.rs](prefix.rs) enumerates all nonempty subsets of two ten-prime bands. It counts squarefree products in a crossing interval, checks exact binomial bounds, sums reciprocal cubes rounded down in units of two to the minus hundredth power and checks the first-power sum. In [each family](prefix.txt) it also enumerates 44,100 weighted pairs. Direct and regrouped totals agree with 9,360 repeated keys. On the disjoint pairs both one-sided events of including the first prime have positive mass by symmetry, while their joint mass is zero. This illustrates why the independence step must discard the gcd restriction.
* [metric.rs](metric.rs) checks the positive linear combination and the relaxed chamber grid with seven equality rays. Its [outward calculations](metric.txt) enclose the crossover, test prefix perturbations on both sides, and exhibit the failed dense calculation at 14, older sparse one at 13 and refined one at 11. It uses the [prior root interval](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/endpoint.txt) with rational enclosures for the nested square roots. The crossing is for this pair of upper bounds.
* [walls.rs](walls.rs) checks all nine linear factors in signed integer cubes and nearby witnesses, including the slab bound on squared wall products. An initial radius-seven grid had no point away from every wall. The [larger grids](walls.txt) exercise both branches. Eleven exact convolutions check the normalized kernel coefficients and bandwidth. Twenty dyadic checks distinguish powers that dominate cubic neighborhood growth from a power that fails. The integer model checks distance geometry. The circle and Haar estimates use the written argument.
* [ledger.rs](ledger.rs) checks the remaining ranks and both shell schedules. The [endpoint results](ledger.txt) cover the nonbinding terms on the larger interval beginning at 11.98. The precise lower endpoint for the full result comes from [PREFIX.md](PREFIX.md). Direct cross multiplication in a preliminary rational comparator overflowed. The final checker compares Euclidean quotients recursively and retains overflow checks. It rejects the earlier fixed width at 13 and the single central kernel at the new width.

## Native replay

Run `sh replay.sh` here to check the manifests, compile with warnings denied and overflow checks enabled and compare all four transcripts. The isolated chain with rustc 1.100.0 matched 39 summaries through [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/CHECKS.md). For that chain place the pinned predecessor directories next to this one, with separate checkouts as needed. Use a POSIX shell, sha256sum, cmp, diff, sed and awk.

~~~sh
sh replay.sh ../quartic_layers_20261212 ../quartic_slots_20261212 ../quartic_shortlist_20261212 ../quartic_cyclic_20261212 ../quartic_sublevels_20261212 ../quartic_dual_20261212 ../quartic_heat_20261212 ../quartic_tangents_20261212 ../quartic_contact_20261212 ../quartic_wall_20261212 ../quartic_strips_20261212 ../quartic_ranks_20261212 ../quartic_unfold_20261212 ../quartic_axis_20261212 ../quartic_mixing_20261212 ../quartic_stress_20261212 ../quartic_flux_20261212 ../quartic_average_20261212 ../quartic_endpoint_20261212 ../quartic_extreme_20261212 ../quartic_eight_20261212 \
  ../quartic_angular_20261212 ../quartic_siegel_20261212 ../quartic_middle_20261212 ../quartic_inertia_20261212 ../quartic_faces_20261212 \
  ../quartic_lefschetz_20261212 ../quartic_torelli_20261212 \
  ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~
