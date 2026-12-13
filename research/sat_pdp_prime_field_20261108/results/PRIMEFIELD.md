# Prime-field structure experiments (m = 2, ell = bits/2, CaDiCaL 1.9.5)

Cells: geometric-mean conflicts / median wall seconds over the targets of that outcome.

| bits | outcome | n | base | hybrid | hybrid-table | cubes-low | cubes-high | low-first | high-first |
|---|---|---|---|---|---|---|---|---|---|
| 14 | unsat | 3 | 21,396 / 3.5s | 25,272 / 1.0s | 19,023 / 0.7s | 14,103 / 2.4s | 15,954 / 2.7s | 15,099 / 2.7s | 17,210 / 3.2s |
| 14 | sat | 3 | 6,724 / 1.2s | 855 / 0.0s | 1,045 / 0.0s | 5,108 / 1.2s | 6,562 / 0.9s | 7,599 / 1.6s | 13,780 / 2.1s |
| 16 | unsat | 2 | 56,135 / 15.1s | 104,643 / 5.8s | 71,988 / 3.7s | 48,579 / 13.2s | 48,712 / 13.0s | 57,266 / 15.2s | 53,743 / 14.6s |
| 16 | sat | 4 | 21,523 / 8.4s | 16,077 / 1.5s | 10,926 / 1.0s | 27,685 / 8.5s | 23,076 / 4.9s | 45,111 / 12.3s | 20,146 / 5.7s |
| 18 | unsat | 2 | 213,482 / 81.9s | 262,825 / 19.5s | 175,421 / 11.5s | 195,430 / 73.3s | 201,649 / 74.6s | 230,557 / 87.7s | 226,409 / 88.3s |
| 18 | sat | 4 | 76,086 / 27.4s | 20,295 / 2.3s | 13,650 / 1.4s | 55,496 / 23.1s | 53,759 / 22.7s | 58,173 / 16.9s | 58,214 / 25.8s |

Hybrid sub-instances on UNSAT targets: geometric-mean conflicts per single-unknown instance / 2^ell candidates: 14 bits: 443 / 128, 16 bits: 742 / 256, 18 bits: 1027 / 512
Low-bit cubes refuted in under 50 conflicts (of 16 per target): 14 bits: 0 vs high-bit 18, 16 bits: 0 vs high-bit 12, 18 bits: 0 vs high-bit 12
