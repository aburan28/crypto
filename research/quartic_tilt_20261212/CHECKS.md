# Exact checks and replay

The [initial protocol](MODEL.md) was [published before enumeration](https://github.com/isogeny-labs/crypto/commit/5cb705bde63a2e582050eb0de6c9f00cb810a9cc). The [extra width block](SHARED.md) was hashed locally before the first cone calculation. The original widths force a zero common-factor off-diagonal count since they exceed every lcm of distinct moduli with a common prime. We kept those rows and added a smaller last width with a nonzero case. The local digest is a consistency check, without an independent timestamp. [pcc:unverified]

## Running the checks

Run `sh replay.sh` from this directory with 64-bit Rust, a POSIX shell, sha256sum and diff. For the full regression also use awk, sed and cmp. Copy these four pinned directories beside this one.

* [quartic_lines_20261212](https://github.com/isogeny-labs/crypto/tree/5eabbe87e6cb523d7658cb72afa60e6d7deb41f9/research/quartic_lines_20261212)
* [quartic_sieve_20261212](https://github.com/isogeny-labs/crypto/tree/bc966e44f991ceff5504cb4a8fadc78ff56439d7/research/quartic_sieve_20261212)
* [quartic_density_20261212](https://github.com/isogeny-labs/crypto/tree/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212)
* [quartic_polarized_20261212](https://github.com/isogeny-labs/crypto/tree/3a9e02cb7c75aac5c034835ef2ef1841d0dc92e8/research/quartic_polarized_20261212)

~~~sh
sh replay.sh ../quartic_lines_20261212 ../quartic_sieve_20261212 \
  ../quartic_density_20261212 ../quartic_polarized_20261212
~~~

The isolated five-directory replay passed with rustc 1.100.0, overflow checks enabled and warnings denied. No network or external crates are required. The finite calculations do not verify the geometric and analytic inputs, the asymptotic estimates or a useful threshold in $p$.

## Cone support

[cone.rs](cone.rs) compares a direct slope calculation to a separate reconstruction by differences in the last and middle cyclic groups. The latter solves for every lift and verifies the kernel multiplicity. It reconstructs each first residue by modular inversion. Direct differences use denominator $qr$, so their numerators are multiplied by the gcd relative to the proof and their lifted determinant is divisible by $qr$.

In [cone.txt](cone.txt), off and shared count ordered pairs with different denominators, the latter also requiring a common prime. The naive column counts failures of the unmodified determinant in sheared coordinates. The nonzero column counts failures after lifting the first coordinate. All safe rows satisfy the lifted equation. At widths $(64,512,1024)$ and shear $(8,0)$ the unmodified test would have discarded 80 of 100 off-diagonal pairs. The supplemental rows give 36, 12 and 12 shared off-diagonal pairs. The unsafe window gives 800,076 nonzero lifted determinants. The moduli are synthetic tests of the full cone and need not be eligible prime products.

## Root assignments

[roots.rs](roots.rs) checks signed triples on rational grids. Its variable $h$ denotes the span $s$ of [COVER.md](COVER.md). Coefficients at both centers are computed by expansion and by multiplying shifted linear factors. It checks the divided difference, integral shear substitutions and the product formula for the squared mass against the discriminant and endpoint evaluations. The grid permits exact endpoints. The proof separately budgets for rounding with nonsquare $p$.

[roots.txt](roots.txt) counts 3,104,221 triples including 10,531 with trace zero. The first three branch counts use the gap mesh. The last three start at the left endpoint. Within each triple of columns the order is single center, two centers with the smaller width on the left, two centers with it on the right. All assignments passed the full width tests and all failed the 1/16 control. This checks the specific assignment only. No search over alternative centers is implied.

For denominator $m$, the integer proxies $k,w$ are $m^8K^2$ and $m^{12}W^2$. To certify $k^9 m^{24}\le 64^{18} w^8$ without machine overflow the code takes the next higher power of two above $k$ and the highest power of two at most $w$. Even this stronger comparison passes on every grid triple. The endpoint family has $K^2m^8=16$ and $W^2m^9=24\prod_{i=1}^3(4-i/m)$. The direct test $K\le W$ fails for the reported powers of two starting at 128. The obstruction for arbitrary continuous covers is proved by volume, independently of these grids.

## Exponents

[ledger.rs](ledger.rs) checks the seven terms of the [proof](README.md) in order with the three small-mass terms first and the two hit terms next. [ledger.txt](ledger.txt) gives the positive margins after allowing the selected class-number loss. The old column is the earlier balanced saving, while single is the low-mass hit exponent with only the longer cutoff. Both use the common denominator. A preliminary calculation truncated the old saving by integer division. The final common denominator includes a further factor of three and the code checks exact divisibility. Neither the new bounds nor the test thresholds were changed.
