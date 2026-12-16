# Reproduction and limitations

[Initial freeze](https://github.com/isogeny-labs/crypto/commit/328b55d1ad5bd3b578d3b8e3aedc67c8483647ac) · [Supplementary slice design](SLICE.md) · [Theorem](README.md)

Run in this directory on a 64-bit machine with rustc, awk, sed, diff, cmp and sha256sum. No external crates or network are needed.

~~~sh
sh replay.sh
# With both earlier packages at the revisions below
sh replay.sh ../quartic_density_20261212 ../quartic_polarized_20261212
~~~

The default checks the committed signed totals and local arithmetic. With both paths it runs [#7915 at 18f1c468](https://github.com/isogeny-labs/crypto/tree/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212), including the [#7908 comparison at 3a9e02cb](https://github.com/isogeny-labs/crypto/tree/3a9e02cb7c75aac5c034835ef2ef1841d0dc92e8/research/quartic_polarized_20261212), then extracts and compares the signed totals and the reused interval and determinant routines. The complete clean replay passed with rustc 1.100.0, overflow checks enabled and warnings denied. The synthetic controls do not establish the geometric monodromy, the incidence estimate, or a numerical validity threshold. [pcc:unverified]

## Coefficient checks

[boxes.rs](boxes.rs) compares the inclusive integer root interval to a Sturm calculation in every column for both signs. Signed means strict triples before exclusion of reducible and nonordinary cases. The discriminant and endpoint product are checked against the ordinary and weighted Hankel determinants. For every $s$ in the protocol use $W\le s^{-6}$ by the integer comparison $D\le p^6/s^{12}$. With $t=1/s$, net centers require $|h'(j)|\le20pt$ and $|h(j)|\le12p^{3/2}t^2$. Endpoint centers use a full derivative range and constant 200 for the value. This finite guard covers even the extra test scales $s^2>\sqrt p$ where rounding a center costs up to $8t^2$ in normalized coordinates. The theorem uses only $s^2\le\sqrt p$. Endpoint and net memberships are counted separately even at identical centers. The deliberately narrow control uses coefficients 1 and 1/4 at every center.

[boxes.txt](boxes.txt) lists the thin population, total memberships, peak multiplicity and narrower-control misses. At 101, $s=2$ covers 2,082 triples and the narrow version misses 182. Zero thin populations are reported, including $s=8$ at 101.

The initial moment check used Hölder with a coarse bound for the three lines separately, yielding gain $1/24$. That gain and the original rounding term do not suffice for the subquadratic proof at the selected cutoffs. The [supplement](SLICE.md) was hashed before [slice.rs](slice.rs) was run. The sharper proof integrates the angular and radial parts of the line product. The exponent check uses denominator 120,000. The six costs in [slice.txt](slice.txt) are the three small-mass terms, the incidence estimate, the no-hit interior and the no-hit boundary. Each numerator is strictly below 239,850, leaving room for the indicated logarithms.

The second calculation interpolates $D$ from values at five consecutive integer constants using a depressed cubic formula, independently of the trace matrices. After an intermediate overflow in a trial build the interpolation uses 128-bit signed arithmetic and checked conversion. The leading coefficient is checked as $27$ via the fourth difference. For each strict column the sublevel set has at most five runs by polynomial degree, and four root disks imply a bound of $4+8(p^6/(27s^{12}))^{1/4}$ on its integer population. Both checks include empty columns. At 101 and $s=4$ all 16 thin triples belong to different columns.

## Sieve and rotation checks

[products.rs](products.rs) compares the exact second moment to additive orthogonality for every nonzero field residue at 5 and 13. It checks the cone coordinate shear on every slope, translation and nonzero frequency. In each finite product block the ordered gcd sum without the diagonal is computed by direct pairs and by the totient expansion. The full sum is separately checked with the diagonal restored. For the first two blocks take middle height $Q$ twice the block upper endpoint, with widths $(32,Q,Q^2/32)$. One calculation uses cone slopes directly, the other solves the last and middle congruences and recovers each first coordinate. [products.txt](products.txt) gives 2,500 and 43,184 ordered off-diagonal neighbors in these blocks. These are finite mixed two- and three-factor stress cases. The asymptotic proof uses separate fixed-factor lists.

For rotations, in increasing auxiliary-prime order the program checks pairwise distinctness up to $2\ell^2<p$. At 100,003 all twelve parameters are inside the safe range. The outside-range negative control uses the additional small modulus 5 to force a collision, since the four larger fields alone did not produce one. There are seven repeated parameters in that control. The threshold 16 used for the finite low-order diagnostic is unrelated to the unspecified jet order in the proof.

## Pencil checks

In [pencils.rs](pencils.rs), the first Morse test requires $f'$ squarefree and powers of $f$ through degree six to span the rank-seven critical algebra modulo $f'$. This separates the seven geometric critical points exactly when the critical values are distinct. The other test interpolates the degree-seven resultant in the constant parameter from eight Sylvester determinants and tests squarefreeness. Singular fibers are rejected by a derivative gcd checked against the resultant.

Affine point counts are computed once by polynomial-basis multiplication and a direct abscissa scan, and again by a primitive-generator field and weighted Frobenius orbits, using the independent field implementation adapted from #7908. Both include two points at infinity for a monic octic. Newton identities with checked divisibility reconstruct the sextic. Testing for six distinct non-self-paired roots agrees with testing for three reciprocal pairs via the cubic. The fully split proportion has numerator the number of three-element selections from the reciprocal pairs, divided by $(\ell-1)^3$. Both direct selections and the binomial formula are checked.

In [pencils.txt](pencils.txt), indices 0 to 3 denote $x^8+x$, $x^8+x^2$, $x^8+x^3+x$ and $x^8$. Vectors use auxiliary primes 5, 13, 17, 29, 37 and 41, with the characteristic skipped and encoded by zero. There were 272 smooth translates on Morse pencils and 265 on the controls, with 35 singular fibers excluded. Across allowed prime and fiber pairs the successful incidence counts were 39 and 82 respectively. The small, intentionally structured sample cannot estimate a limiting proportion.
