# Verification record

From the repository root run `exp compute -- bash g34/replay.sh`. Python 3 and NumPy are used with assertions on, one process at a time. The driver compares each result with its committed text. The four G33 replays passed on entry. See [the initial tests](TESTS.md). The moment experiment was added after deriving the low-rank alternative.

## Products and exceptional inputs

[Source](product34.py) · [results](product34.txt). Over (p,a,c,r)=(5,2,1,7) and (7,2,1,5) test all ordered input lists of lengths zero through two on each side, including repetition, and every target. Every one of 27,548 exact values from the polynomial rectangles equals a direct product using the group law. There are 11,316 zeros. An abscissa-only rule with infinity separated would give another 5,832 false hits from opposite points. Testing all points against all points gives zero everywhere. This is a check against treating a detector alone as a recovery algorithm. Two larger fixtures add infinity, repeated entries, opposites, tangencies and unrelated pairs on 24 targets each. The ring implementation reduces Y² explicitly. It uses schoolbook operations.

## Shift ranks and sharp tests

[Source](rank34.py) · [results](rank34.txt).

* Check the direction and sumset inequalities on 1,532 choices of a prime below 116 and a nontrivial generator candidate. Different choices can generate the same subgroup. Then exhaust every nonconstant table and every nonempty shift subset at (p,r)=(2,5),(2,7),(3,5), giving 24,372 restrictions. Check actual ranks against the best attained sumset size and the power inequalities. In F₈ a root of X³+X+1 gives dimension two on exponents 0,1,3 and three on their negatives. This tests the sign exception directly.
* On the two held-out curves, use 60 distinct shifts from sums of two fixed nonconsecutive point subsets. The multiplicative orders are 209 and 236 respectively. Product values of 1, 4 and 12 factors give rank 60 on each fixture. Setting two designated entries in each column to zero still gives 60. This tests two fixed changes per column. The theorem for arbitrary errors follows from the pole argument.
* Test 26,281 nonzero fillings over F₃ for all nonempty supports on five group points and three shifts. Every row polynomial recovers the indicator. Every rank satisfies the binomial bound. A difference matrix over F₁₇ gives rank two with a rank-13 zero indicator.
* Of 1,023 close consecutive pairs of odd primes in the small diagnostic below 8,200, 1,010 had order at least √r. The proof uses a weaker logarithmically reduced cutoff and does not extrapolate this fraction.

### Additional positive-slope check

The four-dilate improvement was added during the final audit. Run the independent [positive-slope check](slopes34.py) with `exp compute -- python3 -S -B g34/slopes34.py | diff -u g34/slopes34.txt -`. For [seven prime pairs](slopes34.txt) it checks the two energy counts, the finite slope inequality and scaling by 1+h, using the test set of exponents i² for 0≤i≤floor(√r). This set differs from the 60 curve shifts above. The order-209 and order-236 cases give 418 and 708 slopes respectively. Their maximum two-set sum sizes are 297 and 490. This tests the application of the energy estimate. Its asymptotic input is the cited theorem.

## Held-out curve panels

[Panels](panel34.py) · [independent product-tree selection](recover34.py) · [raw records](panel34.txt). After the ecdb metadata request returned HTTP 503, local enumeration following the declared rule gave y²=x³+43x+c with (p,c,r)=(401,6,419) and (701,27,709). Seeds are 3400000+p. Test m=3,4, h=1,2 and q=2 signed or 3 positive, rounding the affine width upward for nominal μ=1/2 or 4. The two q settings within a design share pools and targets. Each panel uses six times the realized common column count in attempted blocks. The parameters are well below the theorem's asymptotic regime.

The root polynomial uses a quadratic-extension key for each ordered right word. Evaluate it on every translated left argument and descend its tree for the first right index at the first vanishing left position. Compare that result with a point dictionary and with separate full ordered enumeration on every query. The experimental dictionary is a first-insertion map. The large-input upper comparison can use sorted keys. For four queries in each panel independently check one root norm by the rectangle algorithm and by direct multiplication. There are 128 such value checks. This is exact finite validation and gives no timing for fast polynomial multiplication or Boolean contraction.

| h | nominal μ | requests | detected | recovered | multiple | false from first coordinate | rejected first | complete first blocks | first g | full g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1/2 | 4,486 | 1,933 | 1,933 | 533 | 1,068 | 6 | 96 | 0 | 6 |
| 1 | 4 | 9,786 | 9,363 | 9,363 | 8,171 | 382 | 63 | 2,590 | 8 | 8 |
| 2 | 1/2 | 2,814 | 786 | 786 | 152 | 565 | 3 | 13 | 0 | 0 |
| 2 | 4 | 3,973 | 3,374 | 3,374 | 2,769 | 356 | 160 | 683 | 6 | 8 |

The two g columns count panels with projection out of eight. An extra first-coordinate hit means that using only the first component of the point key, zero also at infinity, would turn a blank into a hit. The root and prefix checks use both components. Of 6,324 attempts, 45 already repeat a validation point. All 21,059 residual decisions agree with the reference, including 5,603 blanks and 11,625 multiple matches. The 15,456 recoveries include 232 physically invalid first answers. There were 900 rejected bundles over all alternatives, 13,290 stored node coefficients summed over panels, and 86,787 individual prefix choices.

The first policy uses complete valid first blocks. Full includes incomplete blocks and every valid alternative with separate private joins. The respective numbers of complete blocks are 3,382 and 3,530. Rank columns in the output are reduced point ranks. All 14 first and 22 full projections are separately verified by modular elimination, checked sparse solution on a basis and expansion to the actual unit rows. Verification tests affine addresses, point equations, signs, physical distinctness, both forms of cancellation and first tag one. First combinations use 60–258 active endpoints and 150–344 rows. Full combinations use 12–51 active endpoints and 46–116 rows. These are measured supports, with no minimum claimed.

## Moment reconstruction

[Source](moments34.py) · [results](moments34.txt). Take all pairs of length-three lists over the cyclic groups of orders three and five, allowing repeated values, with the two address digits as a quadratic-field element over F₅ or F₇. Evaluate counts and power sums explicitly and reconstruct roots by Newton identities and direct field enumeration at cap four. The cap is an experimental choice. All 78,508 thin cells, including empty ones, recover the exact distinct address sets. Of 1,804 heavy cases, 304 wrap to a count at most four and cannot be recovered that way. The test uses no supplied logarithms on a public instance and makes no claim about calculating the moments quickly.
