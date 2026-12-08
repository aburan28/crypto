# Protocol 013 result: residual line-scan advance, triple dominated

Status: `[pcc:unverified]`

Frozen decision:
`RESIDUAL_QUINTIC_LINE_SCAN_ADVANCE_BUT_TRIPLE_DOMINATED`.

## Outcome

The target-conditioned residual-quintic candidate recovered the exact generic
witness set in all 22 frozen cells: 2,390/2,390 witnesses. Every one of the
32,984 labeled triples had rank three; all 131,936 synthetic divisions had
zero remainder. The residual quotient was linear 32,523 times and a nonzero
constant 461 times, with no exceptional quotient. All 11 planted sources
replayed.

Each true four-point witness was found from all four of its triples: 9,560
exact replay hits deduplicated to 2,390 witnesses. The independently coded
generic group triple-completion control recovered the identical set and the
same planted sources. The full wrong-orientation residual arm processed the
same 32,984 triples and made 9,560 exact-replay trials but recovered zero
witnesses summing to the target.

## Component comparison

The candidate used 32,984 rank-three triple completions versus 606,456
projective line-point visits in the reconstructed Protocol-012 control. This
is an aggregate reduction by the exact factor `75807/4123`, approximately
18.386. Every OOS cell was strictly below its matched pair-line visit count:

| cell family | triples | pair-line visits | visit/triple factor |
|---|---:|---:|---:|
| `p=41,n=20` | 160 | 2,520 | 15.750 |
| `p=41,n=40` | 4,480 | 20,160 | 4.500 |
| `p=181,n=20` | 3,640 | 76,440 | 21.000 |
| `p=241,n=20` | 1,320 | 53,240 | 40.333 |
| `p=241,n=40` | 4,060 | 108,900 | 26.823 |

Each row applies separately to the fresh and planted arms. Thus the frozen
candidate removes Protocol 012's per-line `p+1` enumeration on this panel.

The generic pair-sum control charged only 4,508 pair additions. Candidate
triple count was higher in every one of the 20 nonempty cells and was 7.317
times the aggregate pair count. The generic group triple control charged
98,952 group additions. The polynomial candidate charged 820,912 norm
multiplications, 519,973 norm additions, 459,932 synthetic multiplications,
459,932 synthetic additions, and 63,102 inversions, in addition to row
reduction and replay. Therefore this is not a total-cost improvement over the
generic pair table.

## Custody and verification

Both 75,727-byte producer outputs are byte-identical at SHA-256
`3728e63904c4cc96637d6f2a8a687eb787f7cfe803c7423ebda846b50fc20eb8`.
The independent verifier reconstructed all 22 targets, direct four-subset
truth sets, both row orientations, every norm and division, both residual
arms, generic group triple completion, and complete pair-line controls. It
rejected all nine frozen mutations. Its receipt SHA-256 is
`b3169b9a4996513df266ab5c0a595f34098b0bb8a0c767b9ff382c181d2f822e`.

One `p=31,n=5,planted` implementation diagnostic was disclosed before source
freeze. It was excluded from the decision, and the producer did not change
afterward; the qualified evidence is the complete post-freeze A/A panel.

Lean checks coefficient elimination, the elliptic norm factorization,
section-zero norm vanishing, and a supplied linear residual factor. It does
not formalize the Riemann--Roch divisor bridge, implementation, empirical
sets, or complexity.

## Claim boundary and successor

This is a finite exact component advance over explicit pair-line parameter
enumeration. Residual intersection itself is classical, and no novelty claim
is made. The algorithm enumerates `Theta(B^3)` signed triples, remains worse
in factor-base exponent than the `Theta(B^2)` generic pair table, and supplies
no subquadratic, subexponential, relation-rank, scalar, or complete ECDLP
result.

The next mechanism must batch or avoid the triple layer. A falsifiable route
is to group triples by their rank-three section (25,052 unique sections versus
32,984 triples here), then use exterior/Klein incidence or multipoint product
trees to construct only sections likely to have a factor-base residual. It
must retain the generic pair table and charge all preprocessing and output.
