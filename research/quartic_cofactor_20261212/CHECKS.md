# Evidence and limitations

[MODEL.md](MODEL.md) and its digest were committed at 5bd31bc0a51ce475622727d71c81035d10b00444 before measurement. The controls below use finite synthetic examples. The analytical bounds and the geometric comparison remain for independent review. [pcc:unverified]

* [minors.rs](minors.rs) constructs 243 integral symplectic conjugates at ranks three and four. It computes third minors directly, checks both kernel identities and compares modular ranks to local valuations. [All five local ranks occur](minors.txt). The 331,776 mask pairs include 130,572 failures of the product inequality when the shared-prime correction is omitted.
* [charts.rs](charts.rs) uses bounded shears and exact diagonal stretches to test the primitive vector scale. The chart example has unipotent shear growing as the square of the first stretch while its conjugated shear stays one. The [dyadic sums](charts.txt) check the small volume and the cancellation against the local bump bound separately. The last controls test the size-dependent one-factor inequality on a finite interval of comparable factors.
* [tubes.rs](tubes.rs) enumerates all 48 Weyl shifts and nine roots with three line and transverse widths. It checks the coordinate encoding and the two or four perpendicular dimension factors. Counts in [the transcript](tubes.txt) are summed over individual roots, with odd parity removed. A possible index need not have a nonzero coefficient.
* [witness.rs](witness.rs) checks the three neighborhood comparisons and weighted wall slices on signed integer grids. [Removing the cutoff](witness.txt) gives 379,296 failed single-wall comparisons. Convolution checks the degree and coefficient sums for twelfth and twenty-fourth powers. The grid models linear distances. The continuous chord and measure bounds are in [STRIPS.md](STRIPS.md).
* [ledger.rs](ledger.rs) checks both ends of the earlier root enclosure and the real interval by the bounds in [COUNT.md](COUNT.md). [The strict exponent margins](ledger.txt) include both projections on thin centers, both strip scales, incidence, the box test and the shifted angular transition. The older shift still works on the stronger nonconstant cofactor inequality alone. It fails the thin-region range check when the trace level is replaced by its global bound. The ledger tests this latter failure. The earlier mesh parameters at 11 fall short at 10, and at 9 the current transition falls short even with cluster width exponent zero.

## Replay

Run `sh replay.sh` here to verify both manifests, compile with warnings denied and overflow checks enabled and compare the five transcripts. The clean isolated chain with rustc 1.100.0 matched 40 summaries through [#8012](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/CHECKS.md). For the full replay place the pinned predecessor directories alongside this one using separate checkouts as needed. Use a POSIX shell with sha256sum, cmp, diff, sed and awk.

~~~sh
sh replay.sh ../quartic_prefix_20261212 ../quartic_layers_20261212 ../quartic_slots_20261212 ../quartic_shortlist_20261212 ../quartic_cyclic_20261212 ../quartic_sublevels_20261212 ../quartic_dual_20261212 ../quartic_heat_20261212 ../quartic_tangents_20261212 ../quartic_contact_20261212 ../quartic_wall_20261212 ../quartic_strips_20261212 ../quartic_ranks_20261212 ../quartic_unfold_20261212 ../quartic_axis_20261212 ../quartic_mixing_20261212 ../quartic_stress_20261212 ../quartic_flux_20261212 ../quartic_average_20261212 ../quartic_endpoint_20261212 ../quartic_extreme_20261212 ../quartic_eight_20261212 \
  ../quartic_angular_20261212 ../quartic_siegel_20261212 ../quartic_middle_20261212 ../quartic_inertia_20261212 ../quartic_faces_20261212 \
  ../quartic_lefschetz_20261212 ../quartic_torelli_20261212 \
  ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~
