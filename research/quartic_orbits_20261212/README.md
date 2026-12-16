# Every target sign orbit through 17 has a plane quartic

[Protocol](MODEL.md) · [Counts by parity](summary.txt) · [Coverage proof](COVERAGE.md) · [Mixed-orbit criterion](MIXED.md) · [Examples](examples.txt) · [Independent recount](verified.txt)

**All 3,781 ordinary absolutely simple two-prime genus-three sign orbits over 11, 13 and 17 have a smooth plane-quartic Jacobian over their ground field.** Both signs occur in 3,713 orbits. The remaining 68 have just one plane sign. The tables also reproduce the full 618 signed rows of [the earlier study](https://github.com/isogeny-labs/crypto/pull/7857) at 5 and 7 by target and presence flags. [pcc:unverified]

| Field | Orbits | Any plane | Both plane signs | Signed plane | Hyperelliptic orbits | Signed with both types |
|---:|---:|---:|---:|---:|---:|---:|
|5|123|123|80|203|44|73|
|7|186|186|156|342|65|124|
|11|767|767|740|1507|360|712|
|13|892|892|873|1765|421|838|
|17|2122|2122|2100|4222|1044|2085|

A hyperelliptic realization always supplies both signs by twisting. Thus all 1,825 hyperelliptic orbits in the three new fields also contain a plane quartic. Of their 3,650 signed polynomials, **15 admit a hyperelliptic curve but no plane quartic**. This disproves the same-sign strengthening. It leaves the general orbit conjecture open. The separate [short-return criterion](MIXED.md) forces plane existence in 168 of these new orbits and 22 control orbits using only the branch census and number fields.

## Example where the sign matters

Over $\mathbf F_{17}$, orbit 1636 has $(a,b,c)=(7,-15,-223)$ and order 6451 on the plus sign. The curve
$$
 y^2=3+12x+6x^2+7x^3+14x^4+3x^7
$$
has this sign. The first count is 25, and exhaustion of all three marked contact cases excludes this sign for plane quartics. Its opposite $(-7,-15,223)$ has order 2837 and is realized both by the hyperelliptic twist and by
$$
 5z^4+15xz^3+10x^2z^2+y^3z+8x^3z+x^2y^2+3x^4=0.
$$
The [example transcript](examples.txt) also gives orbit 70 at 11 with both types at both signs. By the finite-field isogeny theorem identical polynomials mean isogeny over that field. Torelli separates the canonical polarizations of curves of different types even geometrically. These counts say nothing about isomorphism after forgetting polarization or about the number of distinct polarizations.

## Reading the equations

Use
$$
 F(T)=T^6+aT^5+bT^4+cT^3+pbT^2+p^2aT+p^3.
$$
Each pair of rows gives $F(T)$ and $F(-T)$ with the respective orders at one. The plus convention is $a>0$ or $a=0,c>0$. Orbit IDs are local to a field. Each file is indexed by parity of $a,b$ in that order.

| Field | 00 | 01 | 10 | 11 |
|---:|---|---|---|---|
|5|[00](p5_00.csv)|[01](p5_01.csv)|[10](p5_10.csv)|[11](p5_11.csv)|
|7|[00](p7_00.csv)|[01](p7_01.csv)|[10](p7_10.csv)|[11](p7_11.csv)|
|11|[00](p11_00.csv)|[01](p11_01.csv)|[10](p11_10.csv)|[11](p11_11.csv)|
|13|[00](p13_00.csv)|[01](p13_01.csv)|[10](p13_10.csv)|[11](p13_11.csv)|
|17|[00](p17_00.csv)|[01](p17_01.csv)|[10](p17_10.csv)|[11](p17_11.csv)|

Read the last two columns as strings. Digits 0 through 9 and a through g denote 0 through 16. In the plane string digit $d(d+1)/2+i$ starting at zero is the coefficient of $x^iy^{d-i}z^{4-d}$ for $0\le i\le d\le4$. In the hyper string digit $i$ is the coefficient of $x^i$ on the right of $y^2=f(x)$. A dash in either model column means proved absent for that sign and type by obstruction or [exhaustion](COVERAGE.md). There are no unresolved flags in these tables.

## Reproduce

Run from this directory on a 64-bit system with Rust, sha256sum and diff. No crates or network are needed.

~~~sh
sh replay.sh
rustc --edition=2021 -O -D warnings -C overflow-checks=yes show.rs -o /tmp/quartic-show
/tmp/quartic-show 17 1636 -
~~~

The [freeze](https://github.com/isogeny-labs/crypto/commit/3ed180e5f585ae95ab6634c1cf0113cafc52c191) precedes the census. [control.csv](control.csv) is the earlier [signed table](https://github.com/isogeny-labs/crypto/blob/c5c93666221a6bf1a1e1d1f76e3e5c0483350493/research/quartic_sign_census_20261211/signs.csv). The replay checks hashes, compiles in isolation, generates the three searches from scratch, applies the supplementary criterion, assembles the signs, compares both flags to the controls, and independently verifies every equation. All outputs matched on rustc 1.100.0 with overflow checks and warnings denied. [pcc:unverified]

At 17 the [marked search](marked.txt) reduced 7,410,233,683 forms to 463,233,665 representatives. Every orbit had a first witness by representative 33,714,678. Only 877,782 representatives needed degree-three counting. The [external search](pointless.txt) checked all shapes for zero rational points. Across the three new fields the missing signs split into 5 negative first counts, 7 zero counts and 56 positive counts. The [branch search](branches.txt) checks the exact irreducible masses for both partitions. Neither the timings nor the finite coverage establish any asymptotic result.
