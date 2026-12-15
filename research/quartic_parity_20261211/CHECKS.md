# Frozen arithmetic and geometric checks

[Protocol](MODEL.md) fixed at [3eaa7b32](https://github.com/isogeny-labs/crypto/commit/3eaa7b32850d4ea06d5fe7a1268401542b227b1e) before enumeration. [Full output](check.txt) · [Branch matrices](branch.txt) · [Curve witnesses](witness.txt) · [Additional controls](extra.txt)

## Results

Each row uses one canonical representative per ordinary absolutely simple sign orbit. The certified column counts the cases 00 and 10, where parity rules out a hyperelliptic representative. The L11 column repeats the earlier positive-$a$, even-even census **before** the degree-drop filter as an independent nesting check. [pcc:unverified]

| Field | L11 | All four | Certified | All / $M_p$ | Certified / $M_p$ |
|---:|---:|---:|---:|---:|---:|
|17|438|2,122|1,049|3.656630|1.807636|
|43|3,403|15,064|7,483|3.854874|1.914898|
|101|45,295|192,516|96,318|3.950605|1.976534|
|257|512,836|2,132,498|1,065,811|3.985064|1.991713|
|521|3,447,849|14,166,958|7,083,621|3.992143|1.996111|
|1153|19,171,113|78,045,921|39,022,779|3.996845|1.998413|

| Both orders in $[R,2R)$ | L11 | All four | Certified | All / $M$ | Certified / $M$ |
|---:|---:|---:|---:|---:|---:|
|262,144|38,732|172,769|86,382|2.689639|1.344781|
|2,097,152|497,998|2,117,826|1,058,646|3.256401|1.627790|
|16,777,216|6,123,606|25,599,255|12,800,828|3.238806|1.619555|

The single-field denominator is the [local prediction](README.md#theorem-and-common-exceptional-fields) for one parity. For blocks $M=\sum_{R\le p^3<2R}M_p$ uses the central fields **without** a loss correction at either endpoint. The exact numerators enforce both order cuts, including any gains from outside fields. In these small blocks endpoint effects are substantial. The tables are finite censuses, with no estimate of an effective asymptotic threshold.

In [check.txt](check.txt) the first and second bits label $a,b$ modulo two. Raw counts include primes with $p\mid c$, bad counts remove them, ordinary includes trace zero and both possible degree drops, and zero is the trace-zero subset. The columns d3 and d7 remove the two disjoint exceptions from ordinary to produce the absolutely simple count. The last two controls give the branch-excluded subset and the number tested by independent power traces. For instance at 1153 in 00 the trace-zero count is 343,058 but only 283 orbits in that parity split after cubing. The middle dyadic block contains a genuine seventh-power exception.

## Reproducibility and independence

* [check.rs](check.rs) adapts the [L11 census](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/check.rs), retaining its exact [discriminant and Sturm methods](roots.rs). It compares the two admissible intervals at every coefficient column, including empties and negative coefficients, and exhaustively tests odd middle coefficients at 17. It scans coefficient values and separately scans primes in the second order interval, recovering the opposite order by the sum. The ordered lists agree pairwise before filtering. They share a sieve, with trial division on a deterministic sample. All nine nested counts agree with [the earlier output](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/finite.txt).
* The canonical trace-zero rule keeps only $c>0$. For blocks, every prime field whose closed Weil interval meets the cut is used, via exact quadratic comparisons as in [L11](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/CHECKS.md#dyadic-blocks). Both shifted residue permutations and the totient identity are checked for each field, and all residue pairs are checked at 17, 43 and 101. The grid determinant uses exact differences.
* [powers.rs](powers.rs) generates seventh-cyclotomic candidates by a norm equation. Independently, the power-sum test covers every ordinary pair through field 101, every predicted exception and indices $1\bmod100003$ in each ordinary parity list. The supplemental [extra.rs](extra.rs) isolates the seventh-power example by trial division and checks a rational branch-point bound at 17. These additional diagnostics were chosen after the frozen census.
* [branch.rs](branch.rs) checks all 40320 permutations. [witness.rs](witness.rs) enumerates branch polynomials and point counts over three extensions, using field operations adapted from [L9](https://github.com/isogeny-labs/crypto/blob/db87ce7f48e95cb4d5586da5991858e5ac89cf70/research/quartic_two_prime_20261211/curves.rs). The two searches stopped at the first matches in field 5. See [the explicit equations and order check](GEOMETRY.md#geometric-controls-for-the-other-two-parities).
* Integer predicates determine every inclusion. Only the local predictions and displayed ratios use floating point. The integer and power-sum bounds are specific to the frozen range. The verifier is intended for these synthetic inputs.

## Proof status

| Claim | Evidence | Formal status |
|---|---|---|
| Absolute simplicity criterion | [Relative norm argument](SIMPLE.md) and exact power tests | Written proof, no Lean declaration |
| Whole parity exclusion | [Cycle and geometry argument](GEOMETRY.md), full matrix table and witnesses | Written proof with finite checks, no Lean declaration |
| Field and block estimates | [Joint estimate](README.md), L10 variance input and L11 mesh | Written proof, no Lean declaration |

The native checks cover the finite assertions. The geometric and asymptotic arguments require mathematical review. No Lean compiler was on the execution path.

## Native replay

Use a clean copy of this directory on a 64-bit host with native rustc (tested on 1.100.0, 0ef1bc386). No downloads, crates, seeds or external data are needed. The script verifies the frozen protocol and native manifests, compiles with warnings denied and overflow checks enabled, and diffs the output of each executable.

```sh
sha256sum -c SHA256SUMS
bash replay.sh
```
