# Exact census and independent checks

[Protocol frozen at 228a1e2f](https://github.com/isogeny-labs/crypto/commit/228a1e2f4e04a1c6ceaea3ee92d77b318926f08c) · [Verifier](check.rs) · [Root predicates](roots.rs) · [Transcript](finite.txt)

## Six complete fields

The lattice column counts all triples in the region with the prescribed parity before testing prime orders or ordinarity. Rejected counts pairs of primes removed by $p\mid c$. The denominator in the last column is the [field prediction](README.md#theorem), using no fitted parameters. [pcc:unverified]

| Field | Lattice | Both prime | Rejected | Retained | L8 full | Same bin | Retained / predicted |
|---:|---:|---:|---:|---:|---:|---:|---:|
|17|5,952|465|27|438|0|0|0.754761|
|43|102,698|3,496|93|3,403|0|0|0.870827|
|101|1,377,964|45,736|441|45,295|0|0|0.929495|
|257|23,240,940|514,865|2,029|512,836|2|0|0.958352|
|521|195,863,686|3,454,419|6,570|3,447,849|4,359|2,127|0.971578|
|1153|2,141,619,931|19,187,722|16,609|19,171,113|42,374|21,094|0.981781|

Each retained ordered pair was distinct at each tested field after sorting, although a single prime order could recur. At 1153 the largest multiplicities were 19 on the first side and 18 on the second. The lattice count there was 0.982397 times its volume prediction. The last three fields reproduce [L10](https://github.com/isogeny-labs/crypto/blob/71e637d1ef644361391c07677342d926e98af4c8/research/quartic_strip_20261211/finite.txt) exactly after reapplying its closed order interval, rounded even coefficient with ties down, coefficient bounds and complete-bin rule. These small fields need not exhibit the limiting factor $16384/45$. For example L8 has only 62 admissible first-order positions at 257.

## Dyadic blocks

The field column counts all primes whose closed Weil interval meets the half-open block, including primes producing zero pairs. For $P=R^{1/3}\ge64$ it suffices to enumerate $P/2\le p\le2P$. Outside, either $\sqrt p+1<\sqrt P$ or $\sqrt p-1>2^{1/6}\sqrt P$. To check intersection the code compares
$$
 (p+1)^3+12p(p+1)\ \pm\ (6(p+1)^2+8p)\sqrt p
$$
with each endpoint by signed squaring. Both orders are tested individually.

| $R$ | Fields | Interior | Other central | Outside | Lost | Retained | Retained / central prediction |
|---:|---:|---:|---:|---:|---:|---:|---:|
|262,144|10|27,937|10,795|0|19,814|38,732|0.602973|
|2,097,152|15|316,775|181,223|0|115,585|497,998|0.765729|
|16,777,216|24|2,979,352|3,144,254|0|1,472,314|6,123,606|0.774756|

Interior uses $5R/4\le p^3\le7R/4$. Other central covers the remaining $R\le p^3<2R$. Outside covers the other fields. These three columns sum to retained. Lost counts central-field pairs failing at least one order endpoint. The denominator is the sum of $M_p$ on the central field range before any endpoint cut. At these sizes the losses are substantial. Zero observed gains outside the central range do not prove impossibility. No claim about the size of an asymptotic remainder follows from three blocks.

## Two root calculations

Put $d=b-3p$, $e=c-2pa$, $H=a^2-3d$, $J=2a^3-9ad+27e$. For each fixed even $a,b$, the first method solves directly for an interval of odd $c$.

* A positive cubic discriminant is $J^2<4H^3$ with $H>0$. The derivative's vertex must be inside the interval ($a^2<36p$) and its two endpoint values $b+9p\pm4a\sqrt p$ must be positive. This puts both turning points inside. With three real simple roots, the required outer signs are then necessary and sufficient.
* The outer signs are $b+p>0$ and $(c+2pa)^2<4p(b+p)^2$. Strict integer square bounds use the floor root after subtracting one. Intersect with $c^2\le400p^3$, then trim to odd endpoints.

Independently, set $K=ad-9e$. Up to positive rescaling the Sturm sequence is
$$
 h,\quad h',\quad 2Hz+K,\quad 4aHK-3K^2-4dH^2 .
$$
For three simple interior roots the variations must be 3 on the left and 0 on the right. Monicity forces signs $(-,+,-,+)$ and $(+,+,+,+)$ respectively. Conversely those signs imply exactly three interior roots. The linear endpoint constraints on $c$ are monotone, and the final constant is a concave quadratic in $c$. Integer bisections locate the common interval, including a possible singleton. This method uses no discriminant interval from the first. The programs compare all odd intervals, including empties, and count variations directly for every prime pair, the extreme admissible odd values and their outside neighbors. At 17 every odd candidate in the entire coefficient box is checked by direct variations.

Controls include a triple root, endpoint and exterior roots, trace zero, parity errors, a forbidden multiple of $p$, downward rounding ties and half-open block boundaries. The coefficient Jacobian is checked by exact differences and the order Jacobian by unit increments. Small-field residue grids exhaust the parity equivalence. The unit involution and totient normalization are checked at every field.

## Traversals and limits

One traversal scans odd coefficients, the other walks the sorted primes in the second order interval backwards and reconstructs the first order by the sum. Lists are compared pair for pair at each $a,b$ **before** the ordinarity exclusion. The traversals share a sieve covering the order bounds. Trial division independently checks both orders at every 100,003rd raw pair starting at index zero per field. All membership decisions use integers. Floating point is used only for reported predictions and ratios.

| Statement | Check | Formal status |
|---|---|---|
| Positive coefficient volume | Ordered-root integration and exact grid differences | Written argument with native arithmetic checks |
| Local and block estimates | [Mesh and variance proof](COUNT.md) and finite census | Written proof, no Lean declaration |
| Sign and geometry transfer | [Hypothesis check and L8 dependency](README.md#what-the-theorem-implies-geometrically) | Written argument, no Lean declaration |

The native replay does not certify the analytic estimates, external theorems or geometric argument. No Lean compiler was available on the execution path.

## Replay

From a clean copy of this directory on a 64-bit host with native rustc (tested with 1.100.0, 0ef1bc386) and several GiB of memory, run the following commands. No crates, seeds, downloads or prior data are needed.

```sh
set -eu
sha256sum -c FROZEN.sha256
sha256sum -c SHA256SUMS
rustc --edition=2021 -O -D warnings -C overflow-checks=yes check.rs -o check
./check > replay.txt
diff -u finite.txt replay.txt
```
