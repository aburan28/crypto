# Item 24: exact S4 permutation/sign quotient on a new public curve

`[pcc:unverified]` The frozen [protocol](PROTOCOL.md) specifies the same
single-target relation pipeline in two separately launched GP processes.
The [ordered-grid baseline](BASELINE.gp) and the [unordered/sign quotient](QUOTIENT.gp)
both ran once with shell exit `0`, empty stderr and completion sentinels.
The quotient is a mathematically exact reduction of the relation-candidate
space: slot permutations leave S4, the signed sum, and the coefficient row
unchanged; global sign reversal maps a tested sum `−R` to a valid `R`
relation. The proof applies to repeated base indices. This is distinct
from the earlier 7,876 versus 469 pair-specialization panel.

The fixed workload was `E/F_1031:y²=x³+x+17`, prime order 1061,
`G=(100,410)`, `Q=(32,160)`, and the first 16 nonzero liftable base x
values `[2,3,5,8,12,13,15,16,19,21,22,25,26,27,29,30]`.
The collector received only Q's coordinates. Both arms tried the same
eight `aG` relation targets followed by Q, reached base rank 16 and total
rank 17, and recovered `log_G(Q)=463` with the identical 17 accepted
`rel=[a,b,i,j,k,mask]` rows and all 16 base logs. Each arm separately
ran the fixed same-target Floyd rho, which found a nondegenerate collision
after 28 iterations and independently checked 463.

| Same Q work | Ordered 16³×8 grid | Unordered 816×4 quotient |
|---|---:|---:|
| Relation target points / resultants | 9 / 9 | 9 / 9 |
| S4 triple evaluations | 36,864 | 7,344 |
| Signed candidate patterns | 294,912 | 29,376 |
| Candidate-sum point additions | 589,824 | 58,752 |
| Raw S4-zero triples / signed witnesses | 201 / 201 | 40 / 40 |
| Distinct exact coefficient rows across nine R | 40 | 40 |
| Final rank | 17 | 17 |
| Cold setup CPU / wall ms | 0 / 4 | 0 / 0 |
| Collection, rank and solve CPU / wall ms | 463 / 467 | 58 / 58 |
| Whole cold relation CPU / wall ms | 463 / 471 | 58 / 59 |
| Matched rho iterations / step additions | 28 / 84 | 28 / 84 |
| Matched rho total CPU / wall ms | 0 / 1 | 1 / 0 |

The raw witness counts differ because the baseline repeats slot
permutations; distinct relation rows and rank agree. Exact counted work
reduces S4 evaluations by a factor of 5.02 and candidate-sum additions by
a factor of 10.04. Both whole-cold intervals include curve/base setup,
resultant and finite-field evaluation, rank admission, modular solve, and
point verification. The source does not isolate field evaluation from
rank overhead within those totals. One fixed-order pair of local
millisecond readings is insufficient for a stable runtime ratio. The
quotient's 58 ms cold reading remains far above rho's millisecond timer
resolution on this 1061-point group, and the counted operations strongly
favor rho here. This is a component gain, not an end-to-end ECDLP advantage.

The separately frozen [qualifier](QUALIFIER.gp) rechecked all 17 accepted
rows from each raw output by fresh EC addition and S4 resultant evaluation,
solved both exact matrices, and verified every base point and Q. [pcc:unverified] It then
derived base scalars independently and compared the **complete distinct
relation-row sets** from ordered eight-mask and unordered four-mask
enumeration at each of the nine targets using modular scalar congruences:
per-target sizes `[6,6,4,3,4,5,1,3,8]`, all equal. This checks all
candidate relations by an independent arithmetic path, while S4-zero
agreement on rejected triples remains a producer guard. Qualifier exit was
`0`, stderr empty, completion sentinel present; see [qualifier raw](QUALIFIER.stdout.txt).

Source/input custody SHA-256: ordered source
`b24e777d880bc9334858a50e1fd906837f777ab02963e09c43a6781b60e0da06`,
[ordered raw](BASELINE.stdout.txt)
`93bbdf25426cced0d2b9398b11c8b17b06429fe5dbfd3a482e562c119f9627d9`,
quotient source `2d90dff08b831e959f22537c8a2f8eb566361ba4264888ddec1049d967eec7fe`,
[quotient raw](QUOTIENT.stdout.txt)
`16d2ac48a3e0edbf952996e60492dfe8907be6c6749c3ecf58200d85021eff66`,
qualifier source `1db58769118d621d41cd39f6411c6a0c6f91bb5ac222189edc0b3e59b6072c64`,
qualifier stdout `16d604624822b6d651556b3105cbdbe8d8823d6672ace796cb4cdaa9dd356467`.
The checkpoint gate exited `2` for missing `.resume/RESUME.md`; the
user-authorized local-only bypass was used. No S3 checkpoint is claimed.
