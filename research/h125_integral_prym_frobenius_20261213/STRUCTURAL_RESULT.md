# H125 pre-label structural result

Protocol: `H125-INTEGRAL-PRYM-FROBENIUS-001`

Disposition: **the frozen admission gate refused the experiment before any
scalar-label stream was created**. Every research statement is
`[pcc:unverified]`.

The first fresh curve, `h125-fp157-a1-b4-r151`, evaluated all 150 affine
targets in coordinate order. It produced 16 distinct exact `(e2,e3)` pairs and
all five possible reduced feature pairs, so the lifted integer invariant is
not forced by the base-curve order. However, it distinguished `0/75` target
negation pairs. The protocol requires at least one distinguished pair on every
curve. The producer exited nonzero before opening a label file or scoring any
rule.

The retained partial streams are intentionally one-curve only:

```text
features.tsv  150 data rows  SHA-256 34dc92157cbbb6c62c63f1b9cd2ab8aca81fcc6db33846423bd5f6f36816b9e1
costs.tsv     150 data rows  SHA-256 7a2914545fdaadc219f3ba0c06eee60492088ad2020d6d878fc7667fea8ef44a
```

The independent cost-stream aggregation reports the following semantic
operation totals. The scale-control columns combine the two isomorphic models
`u=2,3`; these are counted operations, not timing or a speed comparison.

| stream | add/sub | mul | inv | pow-mul | group add | group dbl | base points | cube probes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| primary | 182700 | 490050 | 23550 | 306150 | 150 | 150 | 22500 | 67050 |
| scale controls | 365400 | 980100 | 47100 | 612300 | 300 | 300 | 45000 | 134100 |

Six rebound mutations—count, exact invariant, reduced feature, duplicate
target, semantic cost and cost-row coordinate—are each refused by the
independent verifier.

The exact feature pairs are target-varying but symmetric under `Q -> -Q` on
this complete curve. The geometric candidate explanation is that elliptic
negation pulls the Miller-cover family for `Q` to the family for `-Q`, up to a
constant and a permutation of cubic-twist classes. A symmetric function of
the three twist traces therefore cannot distinguish the pair. That cover-level
identity is not yet formalized here.

The arithmetic consequence is independent of cover geometry: on a cyclic
odd-prime subgroup, `Q=[k]G` and `-Q=[r-k]G`. Their residues modulo `m` agree
exactly when `2k=r (mod m)`. For odd `m`, this is one residue class of `k`,
while the remaining classes differ. An even feature `F(Q)=F(-Q)` therefore
cannot determine the residue for every target when at least one differing pair
occurs.
H125 will formalize this conditional obstruction and preserve the failed gate.

No curve, threshold, feature, radix or rule is replaced on this protocol. A
successor must use a chiral, non-symmetric observable whose behavior under
twist relabeling remains well defined.
