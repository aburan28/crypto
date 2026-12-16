# Exact controls and limitations

[MODEL.md](MODEL.md) and its hash were committed at 21d8fe5c7de0ef906718c1e30763647a5f2bca55 before new measurements. The following checks cover finite arithmetic. The prime estimates, geometric inputs, uniformity of harmonic estimates and asymptotic deductions remain mathematical claims for review. [pcc:unverified]

* [family.rs](family.rs) enumerates distinct prime paths around three integer product centers in a finite analogue of the steering rule. It factors the resulting products again, checks multiplicity, reciprocal bounds with integer rounding and all divisor counts. For five factors [49,224 paths give 11,077 products](family.txt). A separate scaled exponent grid checks 150,150 transitions including the auxiliary endpoint and rejects one-sided choices. The grid uses a fixed allowance for the last dyadic interval.
* [moments.rs](moments.rs) uses a separate subset enumeration, eight core primes and three small auxiliary primes. It checks mixed retention with core values above six, signed deviations, the diagonal weight identity, pairwise first and rounded root moments, all [255 shared-level identities](moments.txt) and 6,560 sign splits. These small primes test algebra only.
* [balance.rs](balance.rs) uses reduced rationals with the [earlier enclosures](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/endpoint.txt). The [ledger](balance.txt) checks all four corners for the two cutoffs, the shell endpoints for both old lists, mesh, incidence, rank and range margins. The smallest of the six rank margins after auxiliary loss exceeds .1008. The prefix grid covers every integer partial sum below the crossing with three possible steps for each integer count from 55 to 500. Any three factors are too small there. Coefficient 1.38 exceeds the original .99 log budget in this calculation. So does charging a second factorial rate at 1.39. Neither is an impossibility theorem.
* [window.rs](window.rs) enumerates cyclic numerator differences including shared eleven, checks the lifted determinant, equal-denominator diagonal and lift bounds, and [rejects fixed counts](window.txt) at a sample log scale. Setting the last shear to the product of the two moduli permits zero first and middle residues with last difference one in numerator units, so modular vanishing alone cannot force the integer determinant to vanish.

## Replay

Run `sh replay.sh` here for the four new checks. It verifies both manifests, compiles with warnings denied and overflow checks enabled and compares exact transcripts. The isolated replay with rustc 1.100.0 matched all 36 summaries through [#8003](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/CHECKS.md). For that replay put the pinned predecessors in adjacent directories using separate checkouts where needed. Use a POSIX shell with sha256sum, cmp, diff, sed and awk.

~~~sh
sh replay.sh ../quartic_cyclic_20261212 ../quartic_sublevels_20261212 ../quartic_dual_20261212 ../quartic_heat_20261212 ../quartic_tangents_20261212 ../quartic_contact_20261212 ../quartic_wall_20261212 ../quartic_strips_20261212 ../quartic_ranks_20261212 ../quartic_unfold_20261212 ../quartic_axis_20261212 ../quartic_mixing_20261212 ../quartic_stress_20261212 ../quartic_flux_20261212 ../quartic_average_20261212 ../quartic_endpoint_20261212 ../quartic_extreme_20261212 ../quartic_eight_20261212 \
  ../quartic_angular_20261212 ../quartic_siegel_20261212 ../quartic_middle_20261212 ../quartic_inertia_20261212 ../quartic_faces_20261212 \
  ../quartic_lefschetz_20261212 ../quartic_torelli_20261212 \
  ../quartic_rotations_20261212 ../quartic_flags_20261212 \
  ../quartic_selberg_20261212 ../quartic_residue_20261212 \
  ../quartic_angles_20261212 ../quartic_tilt_20261212 \
  ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~
