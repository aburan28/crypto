# Finite checks and limitations

Run `exp compute -- bash g30/replay.sh` from the repository root. Python and NumPy regenerate the three saved outputs and compare them byte for byte. The [test plan](TESTS.md) predates the measurements. The exact group operations in the synthetic experiments are public finite fixtures.

## Exhaustive checks

[Abstract enumeration](exact30.py) and [results](exact30.txt) use several distinct tests.

* For an uneven five-point code in F₇, the 42 affine permutations give twelve empty width-one pools and six occurrences of each point. Across all 8,820 choices of two filters and one residual, the number of representations has mean 45/49 and second factorial moment 20/49, matching the exact permutation calculation. There are 2,448 missing residuals and 1,620 repeated-point occurrences.
* Enumerating all 5⁵ functions on F₅ with every wrong tag assignment for the stated targets gives 750,000 cases across the two laws and two tag choices. The unit reference and reference label are set to zero in this test. The program forms the **original** point and label expressions after filling the two private labels or the single private label from the base rows. The minimum failed inputs in U are 20/25 and 17/25 for two and three tags. For W they are 4/5 and 3/5. This tests the implication about the ambient function even on functions that shared labels may never induce.
* All 2,088,598 small binary walks check the endpoint relation and the permutation of input values. The translation-only adversary at r=100003 with d=316 has 631 bad inputs. Even the best additive correction in the dilation leaves 75,039 failures.
* Direct enumeration over F₁₃ checks 4,334,681 choices of pattern pair and variable assignment for the lower bound. All residual-pair frequencies are equal before target conditioning. The negative control fixes the targets and observes a constant difference between two residuals sharing the endpoint term.

[Literal matrices](rank30.py), [local elimination](linear30.py) and [results](rank30.txt) test all 3,378 retained subsets of the first rows on the indicated single blocks, counting the four law and tag cases once. They compare private elimination with independent scalar elimination from the opposite pivot end. A separate test takes the ten blocks with most selected rows, breaking ties by full size then enumeration order. For each case it checks all 1,024 deletion masks on both first and full populations, 8,192 comparisons total. It reconstructs actual dependencies and checks each nonzero image directly.

| Law | Tags | Masks with g=1, first / full | Fewest block deletions to lose g=1, first / full |
|---|---:|---:|---:|
| U | 2 | 966 / 993 | 5 / 6 |
| U | 3 | 882 / 927 | 4 / 4 |
| W | 2 | 939 / 1000 | 6 / 8 |
| W | 3 | 838 / 929 | 4 / 5 |

These deliberately dense ten-block examples test the algebra. Their deletion tolerances are not estimates of typical resilience.

## Fresh public panels

[Program](panel30.py) · [per-panel counts, ranks and supports](panel30.txt). The ecdb metadata query returned HTTP 503. Independent local enumeration under the [predeclared rule](TESTS.md) gave (p,a,c,r)=(4001,23,14,4127) and (6007,23,18,6047). The fixture counts the roots over the field, checks prime order and compares the generated point cycle with the whole enumerated curve. The sampler uses actual affine inverses of compressed codes and direct point arithmetic. No public cycle index is supplied to a decision.

Each k in {2,3} uses low and high nominal mean μ. Use the least integer w with (rw/P)^k/r≥μ. Set L=ceil(4 n_c/ρ^t) for the observed number n_c of common points. This is a toy cap with an expected four occupied blocks per common column. Both tag choices share pools, points and endpoint samples for each design. Designs share anchor tables and targets at the same k and μ. The panel totals below count each use, including shared observations. The number of independent draws is smaller than the number of panels.

| Law | Nominal μ | Blocks tried | Blocks missing endpoints | Nonempty patterns with several answers | Selected rows | All separated rows | Early g=1, first / full | Final g=1, first / full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| U | 1/2 | 8706 | 6402 | 1152 | 4930 | 6239 | 0 / 0 | 8 / 8 |
| U | 5 | 26238 | 19470 | 36027 | 36934 | 204235 | 4 / 8 | 8 / 8 |
| W | 1/2 | 4364 | 2084 | 885 | 3987 | 5008 | 0 / 0 | 8 / 8 |
| W | 5 | 13266 | 6640 | 28798 | 29599 | 162572 | 6 / 8 | 8 / 8 |

Early means after floor(L/16) attempted blocks. First uses only the lexicographically first raw representative per pattern and checks for physical repeats afterwards. Full uses every physically separated tuple **in the same patterns and sampled blocks**. The low-density panels all failed at the early checkpoint even with every available row there. Among high-density panels six early misses were attributable to restricting to first tuples. All 32 final first populations yielded checked nonzero directions, with support from 60 to 315 original rows. In twelve panels their final point rank was strictly lower than for the full population. Thus an identical tag dimension can coexist with different point ranks.

Across 89,973 attempted pattern queries there were 14,454 empty residuals, 66,862 with more than one raw match, and 69 first answers rejected for repeated physical points. In all, 328 raw rows were rejected for repetitions. The independent checks on each returned certificate include point equations, actual coefficient totals, valid images, cancellation at every occurrence, physical cancellation and a nonzero tag projection. The rank calculation adds the private pivots back to the common rank. These panels use an explicit finite oracle for prefix choices, far smaller means and trial caps than in the proof. They do not measure tensor contraction or show a practical time saving.
