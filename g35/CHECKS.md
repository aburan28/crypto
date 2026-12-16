# Exact checks and adverse cases

Run `exp compute -- bash g35/replay.sh` in the repository root. The driver uses Python 3 with NumPy for the finite point ranks and diffs every saved result with assertions enabled. [Declared fixtures and tests](TESTS.md). After the original comparison, an additional pass checked grouped right coefficients and the count-free decoder. All original output columns were unchanged. These are finite falsification tests. No large contractor was timed.

## Exhaustive synthetic tests

* [Masks and dual products](filters35.py) · [output](filters35.txt). Test 90,644 sets of distinct first images, including repetition of a set at different nominal means, against all 272 affine permutations of F₁₇. Across 24,655,168 cases the minimum singleton probability by set is 2/17. Use the exact rounded two-moment lower bound there. The asymptotic estimate θ≥1/(5μ) is unnecessary on this toy. For two actual affine pools on the codes 0,2,4 of a cyclic group of order three and every further mask and residual, direct enumeration agrees with incremental coefficient multiplication in all 24,000 cases. There are 13,248 singletons including 828 zero addresses. Earlier and later successful layers disagree 5,856 times. Other checks cover a mark that can never be isolated, a tie returning a correct word from S₁, and six distinct addresses giving either a valid or spurious sum with count one modulo five.
* [Composition and batch](compose35.py) · [output](compose35.txt). Enumerate 46,656 normalized noncommutative settings on C₅ with one full slot and one two-entry slot, S₃ labels and identity fixed at the first entry of the second slot. Use Ψ=Φ. Optimize K by the empirical mode at every sum. The six exact cases have constant labels within each slot, and the next positive defect is 26/100. A C₅ image gives the expected torsion escape. On groups of order 503 with zero, one and four holes, marking one to four entries gives exactly twice the product of marked and ordinary counts in failed pairs. These include small positive defects. Every one of 25 count-and-moment measurements over F₅ on four variable weights admits all five values of a designated coordinate. Distinguishing two extra positions gives full recovery across 625 inputs. Nine singular word labels have one common two-word product.
* Over the 49 ordered choices of two nonempty sublists of two three-entry lists in C₇, every proper projection of the signed-sum example has the predicted product probability. Using a full slice as independent would underestimate simultaneous success in 20 cases. Allowing the sublists to be chosen **after** two validation blocks, 174 of 2,401 batches have the specified four hits, below the union upper count 297.
* [Adaptive paths and factor probes](paths35.py) · [output](paths35.txt). Group all 13,122 candidate words by the exact adaptive transcript of a filter with eight slots beyond the free entry. Simultaneous changes give the predicted class sizes from 1 to 64. Revealing the entire address can reduce a class of size 64 to one. Check the restricted tuple count on all 4,096 choices of four subsets. For the constructive reweighting comparison, all 15,625 vectors of weights recover the full product over F₅. In 1,801 cases it vanishes identically. A later evaluation node is needed in 5,824 cases.

## New curve panels

[Code](panel35.py) · [all 32 records](panel35.txt). After the ecdb metadata HTTP 503, local enumeration with the stated rule gave y²=x³+47x+c for (p,c,r)=(503,9,487) and (809,60,857). Seeds are 3500503 and 3500809. Take h=1,2, m=3,4 and q=2 signed or 3 positive. Both q cases share pools, targets and the bank within a parameter choice. Round the width up for nominal μ of 1/2 or 4. Use the realized volume divided by r, floored at one in the sense of taking the maximum with one, for the mask denominator. Use 32 shared masks and a separate independent mask at each tested position. The tests use one field digit per image to avoid a bit-packing restriction at small p.

Of 7,080 attempted blocks, 53 fail validation distinctness. The remaining 23,691 endpoint requests include 19,182 with a raw answer, 15,855 with alternatives and 5,351 with a repeated first entry among alternatives. For each request compute all masked coefficients from a split join. Check the grouped multiplicity formula using one right count and one vector per right sum, compare with visiting individual pairs and compare both with complete Cartesian enumeration. There are **781,803 agreements**, including 643,354 empty masks, 108,989 verified singletons and 29,460 multiple layers. The number of raw admitted words never reaches p here. One multiple layer returns a verified word even without count checking. This leaves every final bank choice unchanged in this sample. There is no general equality claim.

| Nominal μ | Requests | Raw hits | Bank answers | Bank changed first | New single-mask answers | Bank complete blocks | New mask complete blocks |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1/2 | 7,854 | 3,678 | 3,546 | 543 | 937 | 249 | 3 |
| 4 | 15,837 | 15,504 | 13,238 | 8,997 | 2,327 | 3,344 | 22 |

There are 2,173 physically invalid raw bundles, including 278 invalid original first choices and 259 invalid bank choices. Complete blocks require physical validity of every selected bundle. The all-alternatives system also retains differences in incomplete blocks.

| Policy | Complete blocks | Projected panels at 1/2 | Projected panels at 4 | Verified combinations | Active endpoints summed | Literal rows checked |
|---|---:|---:|---:|---:|---:|---:|
| Shared count and sum | 3,593 | 2/16 | 12/16 | 14 | 1,933 | 3,342 |
| Shared sum only | 3,593 | 2/16 | 12/16 | 14 | 1,933 | 3,342 |
| One fresh mask | 25 | 0/16 | 0/16 | 0 | 0 | 0 |
| Original first | 4,530 | 4/16 | 16/16 | 20 | 2,375 | 4,784 |
| All valid alternatives | 4,691 | 10/16 | 16/16 | 26 | 612 | 2,236 |

The two bank rows give the same choices and are not independent observations. Each output rank is the reduced point rank, followed by the difference of augmented and point rank, then support and checked literal row counts. Every positive difference is one. For each, independently solve the normalized projection on a basis with the sparse verifier and expand to literal rows. Check every used affine image, prescribed sum, sign, physical distinctness, both forms of cancellation and first tag one. For the full mode use separate private joins per alternative. The tests share the group and elimination implementation with earlier panels.

The common horizon of six times the realized common column count is short. Neither the large theorem budget nor the 20^m inflation of the single-mask comparison was used. In particular the poor single-mask projection result is real evidence about this small budget. It is not a counterexample to the conditional rank argument.
