# G37 finite evidence

Run `exp compute -- bash g37/replay.sh` at the repository root. It runs six Python 3 programs serially with NumPy and assertions enabled, comparing each complete output with its saved text. See [the declared cases](TESTS.md). These tests check finite identities, failure modes and projection. They do not measure an external contractor.

## Projective arithmetic and intermediate tensors

[Program](projective37.py) · [output](projective37.txt). On y²=x³+2x+1 over F₅ and F₇ of orders seven and five, every pair with every nonzero individual projective scale gives the correct point and Fermat result. There are 784 and 900 tests, including 112 and 180 doubles and the same counts of opposites, with 208 and 324 inputs involving the identity. Compare to independent affine arithmetic. Over F₅ on y²=x³+x, pairing the identity with (0,0) produces the zero triple as expected for a two-torsion difference.

[Rank code](rank37.py) · [records](rank37.txt). On each of the two larger fixtures below, evaluate the projective root on two sets of 210 points with varying input scales. For exponents 1,2,4,8,16,32 the modular ranks on both curves are 4,10,24,48,96,192, at least 3e+1. Another ancestor with a varying outside input gives ranks 9,72,144 at exponents 1,8,16. On a separate blank 64 by 64 rectangle the eighth power has rank 48, the final power rank one, the indicator rank zero. The normalized reciprocal on 210 points per side has full rank at all six tested exponents. This particular choice of columns does not prove any general maximum rank statement.

[Cut code](cuts37.py) · [records](cuts37.txt). Check the matching of two large intersections on 89,740 binary-tree and balanced-partition pairs with three through eight slots. A separate diagnostic draws six affine slots conditioned on size four, including a larger first pool and a further half-width mask. Its seed is 3710000+p. This is solely a rank test. On the full 4⁶ grid check all ten distinct three-against-three cuts with a fixed addition tree. At exponent eight the ranks range from 56 to 64 on both fixtures. The final indicators have ranks two on the first curve and seven through nine on the second. Independent affine subtraction confirms each indicator bit.

## Scalar sequences after summation

[Window checks](hankel37.py) · [records](hankel37.txt). Enumerate all nonempty proper supports with weights ±1 in F₅ and F₇ and all allowed minor sizes. Compute the numerator polynomial by subsets and independently form the numerical moment matrix by direct summation. The 210 and 2,058 weighted supports produce 490 and 6,174 nonzero polynomials. At 920 and 15,932 admissible center tests the determinant and denominator agree. Recurrences shorter than the size occur in 170 and 2,128 cases. The order deficit is at least two in 10 and 98 cases. Check the squared multiplicity bound in every short case by repeated polynomial division. Of the 2,296 singular tests over F₇, 168 do not give a shorter forward recurrence. Full-field unit weights make the second determinant vanish identically, outside the degree premise.

Over F₁₇ use every nonzero atom with weight one at center zero. All first fifteen positive powers sum to zero. The sixteenth sums to −1. A separate signed example over F₇ cancels a bucket and recovers the exact recurrence order five. On the actual affine grids of the [cut comparison](cuts37.txt), group by abscissa before computing the first 23 powers for all 292 and 494 admissible centers. For counts, just one and two 12 by 12 Hankel matrices respectively have deficient rank, always 11. The first slot's digit aggregate has rank 12 at every center. The input grids and center lists are deliberately small.

[Section checks](sections37.py) · [records](sections37.txt). Test 912 rational coefficient extractions at the Fermat index by parity and 11,228 sections for varying strides over F₅, F₇ and F₁₁. Compare grouped bases against direct powers and independently solve the recurrence equations. There are 107 cases of cancellation within a fiber. On all nonzero field elements with unit weights the binary denominator degrees for 601 drop from 300 to 150 to 75 and remain there through ten stages. For 947 they stay at 473 through ten stages.

## Held-out curves and literal certificates

[Panels](panel37.py) · [projective grid](projective37.py) · [all 32 records](panel37.txt). After the ecdb metadata request returned HTTP 503, local enumeration under the declared rule gave y²=x³+59x+c for (p,c,r)=(601,1,619) and (947,18,907), with seeds 3700601 and 3700947. Use arities m=3,4, h=1,2 and either two signed or three positive targets. The two target settings share pools, bank and residual cache for each parameter choice. Use the two nominal means 1/2 and 4 with the upward-rounded width, and max(1,realized mean) for the thinning scale. Use one field digit per slot in these tiny tests.

Each panel attempts six times the common column count in blocks. Of 7,380 attempts, 37 fail validation-row distinctness. There are 24,648 remaining residual requests including 19,793 raw hits, 16,314 with alternatives and 4,198 with a repeated first entry among alternatives. Evaluate the entire broadcast-coordinate grid before applying masks. The 9,485 newly evaluated residuals across the cache instances use 17,850,843 grid entries. Sum across all but the first axis, including every digit, and apply 32 shared masks plus an independent one for each request. Compare with Cartesian enumeration by ordinary affine point addition. This uses no supplied group logarithm.

All **813,384 coefficient pairs** agreed, including 674,618 empty, 115,415 singleton and 23,351 multiple layers. Counts did not wrap in these panels. Verified singleton addresses agreed with the raw words. One multiple layer also decoded to a genuine word when the count was ignored. It did not change the final bank choice. The bank recovered 18,581 addresses, including 10,053 different from the original first word. There were 426 physically invalid bundles including 133 original first and 99 bank choices.

| Policy | Complete blocks | Projected at 1/2 | Projected at 4 | Verified combinations | Active endpoints summed | Literal rows checked |
|---|---:|---:|---:|---:|---:|---:|
| Shared bank | 4,052 | 4/16 | 15/16 | 19 | 2,438 | 4,753 |
| Sum only | 4,052 | 4/16 | 15/16 | 19 | 2,438 | 4,753 |
| Independent mask per endpoint | 26 | 0/16 | 0/16 | 0 | 0 | 0 |
| Original first | 4,831 | 4/16 | 16/16 | 20 | 2,568 | 5,070 |
| All valid alternatives | 4,923 | 10/16 | 16/16 | 26 | 607 | 2,211 |

The rank columns are reduced point rank and augmented minus point rank. Every positive difference was one. Solve each normalized system on a basis with the sparse solver, expand the multipliers, and check affine images, points, signs, distinctness, literal group equations, occurrence and physical cancellation and first tag one. The full system retains alternative differences even in incomplete blocks. The two shared-bank policies give the same observations on this sample. The short horizon omits both the asymptotic constants and the large retry allowance for independent masks. These tests therefore distinguish three things that can diverge even at perfect numerical accuracy, namely address recovery, acquisition of rank and verification of a useful combination.
