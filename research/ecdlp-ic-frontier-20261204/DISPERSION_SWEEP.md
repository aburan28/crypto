# Dispersion sweep: does any coordinate base break |P±Q| ~ w^2 ?

2026-12-04. Curve y^2 = x^3 - 3x + 1 over p = largest prime below 2^bits.
Base size w = 2000; signed pair sums P_i ± P_j (T = 3,998,000). E = sum of squared
multiplicities of the pair-sum set; E0 = T^2/p + T is the random baseline.

| base definition | bits=31 E/E0 | bits=36 E/E0 | bits=42 E/E0 |
|:--|--:|--:|--:|
| smallest x | 1.002 | 1.000 | 1.000 |
| x quadratic residue | 1.002 | 1.000 | 1.000 |
| x a square (x=t^2) | 1.002 | 1.000 | 1.000 |
| x in an interval | 1.002 | 1.000 | 1.000 |
| x = 0 mod 16 | 1.002 | 1.000 | 1.000 |
| anchor [t]G (positive control) | 1330.0 | 1332.4 | 1332.5 |

At w=500 the coordinate bases are all at 1.000 as well; the anchor control is 332x.

Conclusion: every coordinate-defined base tested is uniformly dispersed at 31, 36
and 42 bits. The only base with large additive energy is the known-log anchor grid
[t]G, which is exactly the base with no poly(b) membership predicate (testing
membership requires the discrete log). So the dispersion evasion of the
collision-conservation barrier is not available at these sizes: no coordinate base
shows |P±Q| << w^2, and the structured base cannot be queried.

## Extended: rational/polynomial parameterizations and multiplicative subgroups

w = 2000 (31 bits) unless noted; same E/E0 normalization.

| base | E/E0 |
|:--|--:|
| x = t + 1/t | 1.002 |
| x = t - 1/t | 1.002 |
| x = t^2 + t | 1.002 |
| x = t^3 | 1.002 |
| x = (t^2+1)/(t^2-1) | 1.002 |
| x in multiplicative subgroup H, ord 462 (w=225) | 1.000 |

That is 11 queryable constructions total, all uniformly dispersed. The only
base with excess energy remains the known-log anchor grid [t]G (1330x), whose
membership test is the DLP. The dispersion evasion is closed.
