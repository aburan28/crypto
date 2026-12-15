# Benchmark results

## scaling2

| instance class | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 12 bits, ell=6, m=2 | 6 | 2 / 4 / 0 | 0.629 | 3,721 | 11.9 | 0.000 | yes |
| 14 bits, ell=7, m=2 | 6 | 3 / 3 / 0 | 2.8 | 11,994 | 13.6 | 0.000 | yes |
| 16 bits, ell=8, m=2 | 6 | 4 / 2 / 0 | 12.3 | 29,627 | 14.9 | 0.002 | yes |
| 18 bits, ell=9, m=2 | 6 | 4 / 2 / 0 | 38.6 | 107,314 | 16.7 | 0.002 | yes |
| 20 bits, ell=10, m=2 | 6 | 4 / 2 / 0 | 299.8 | 475,314 | 18.9 | 0.006 | yes |

| field | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 12 bits | sat | 2 | 0.522 | 3,086 | 5,153 |
| 12 bits | unsat | 4 | 0.629 | 4,087 | 5,369 |
| 14 bits | sat | 3 | 1.5 | 6,724 | 10,214 |
| 14 bits | unsat | 3 | 4.1 | 21,396 | 27,401 |
| 16 bits | sat | 4 | 9.9 | 21,523 | 28,152 |
| 16 bits | unsat | 2 | 16.9 | 56,135 | 65,110 |
| 18 bits | sat | 4 | 30.6 | 76,086 | 89,822 |
| 18 bits | unsat | 2 | 93.8 | 213,482 | 245,751 |
| 20 bits | sat | 4 | 213.4 | 343,844 | 407,292 |
| 20 bits | unsat | 2 | 466.9 | 908,281 | 1,024,875 |

| fit | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 13 | 0.95 | 1.18 | 0.87 |
| all sizes | sat | 17 | 0.88 | 1.06 | 0.33 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| default | 12 | 2 | 1,550 | 9,017 |
| default | 14 | 2 | 2,188 | 13,010 |
| default | 16 | 2 | 2,793 | 16,740 |
| default | 18 | 2 | 3,461 | 20,900 |
| default | 20 | 2 | 3,968 | 23,858 |

## best

| instance class | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 12 bits, ell=6, m=2 | 6 | 2 / 4 / 0 | 0.163 | 1,541 | 10.6 | 0.000 | yes |
| 14 bits, ell=7, m=2 | 6 | 3 / 3 / 0 | 0.575 | 2,901 | 11.5 | 0.000 | yes |
| 16 bits, ell=8, m=2 | 6 | 4 / 2 / 0 | 2.2 | 8,233 | 13.0 | 0.002 | yes |
| 18 bits, ell=9, m=2 | 6 | 4 / 2 / 0 | 12.2 | 29,695 | 14.9 | 0.003 | yes |
| 20 bits, ell=10, m=2 | 6 | 4 / 2 / 0 | 49.7 | 119,012 | 16.9 | 0.005 | yes |

| field | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 12 bits | sat | 2 | 0.112 | 990 | 1,896 |
| 12 bits | unsat | 4 | 0.187 | 1,922 | 3,520 |
| 14 bits | sat | 3 | 0.491 | 2,473 | 4,604 |
| 14 bits | unsat | 3 | 0.648 | 3,404 | 5,557 |
| 16 bits | sat | 4 | 1.3 | 4,652 | 7,834 |
| 16 bits | unsat | 2 | 7.2 | 25,786 | 31,923 |
| 18 bits | sat | 4 | 7.7 | 19,318 | 25,017 |
| 18 bits | unsat | 2 | 27.1 | 70,166 | 76,109 |
| 20 bits | sat | 4 | 38.1 | 87,756 | 100,905 |
| 20 bits | unsat | 2 | 109.5 | 218,887 | 242,750 |

| fit | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 13 | 0.89 | 1.16 | 0.21 |
| all sizes | sat | 17 | 0.82 | 1.07 | 0.08 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| table | 12 | 2 | 1,550 | 9,079 |
| table | 14 | 2 | 2,188 | 13,152 |
| table | 16 | 2 | 2,793 | 16,970 |
| table | 18 | 2 | 3,461 | 21,412 |
| table | 20 | 2 | 3,968 | 24,872 |

## length

| length | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| m=2, ell=8, chain (2^(m ell) = 2^16) | 6 | 4 / 2 / 0 | 12.5 | 29,627 | 14.9 | 0.002 | yes |
| m=3, ell=6, chain (2^(m ell) = 2^18) | 6 | 1 / 0 / 5 | 488.4 | 715,142 | 19.4 | 0.005 | yes |
| m=3, ell=6, direct-S4 (2^(m ell) = 2^18) | 6 | 4 / 1 / 1 | 674.0 | 54,104 | 15.7 | 0.004 | yes |
| m=4, ell=4, chain (2^(m ell) = 2^16) | 6 | 0 / 0 / 6 | - | n/a | n/a | - | - |

| length | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| m=2, chain | sat | 4 | 9.8 | 21,523 | 28,152 |
| m=2, chain | unsat | 2 | 16.9 | 56,135 | 65,110 |
| m=3, chain | sat | 1 | 488.4 | 715,142 | 857,795 |
| m=3, direct-S4 | sat | 4 | 478.1 | 47,550 | 87,946 |
| m=3, direct-S4 | unsat | 1 | 674.0 | 90,688 | 133,825 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| chain | 16 | 2 | 2,793 | 16,740 |
| chain | 16 | 3 | 13,283 | 79,663 |
| direct-S4 | 16 | 3 | 59,603 | 356,633 |

## elimination

| encoding | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 12 bits, chain | 6 | 0 / 6 / 0 | 27.9 | 77,574 | 16.2 | 0.000 | yes |
| 12 bits, direct-S4 | 6 | 0 / 6 / 0 | 7.0 | 3,159 | 11.6 | 0.000 | yes |
| 15 bits, chain | 6 | 2 / 4 / 0 | 836.4 | 1,094,627 | 20.1 | 0.001 | yes |
| 15 bits, direct-S4 | 6 | 2 / 4 / 0 | 74.6 | 21,589 | 14.4 | 0.001 | yes |

| encoding | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 12 bits, chain | unsat | 6 | 27.9 | 77,574 | 99,173 |
| 12 bits, direct-S4 | unsat | 6 | 7.0 | 3,159 | 10,359 |
| 15 bits, chain | sat | 2 | 361.1 | 602,368 | 768,555 |
| 15 bits, chain | unsat | 4 | 955.7 | 1,475,599 | 1,710,542 |
| 15 bits, direct-S4 | sat | 2 | 46.7 | 10,386 | 32,986 |
| 15 bits, direct-S4 | unsat | 4 | 92.3 | 31,125 | 60,825 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| chain | 12 | 3 | 6,734 | 39,402 |
| chain | 15 | 3 | 10,058 | 59,336 |
| direct-S4 | 12 | 3 | 29,160 | 173,099 |
| direct-S4 | 15 | 3 | 42,874 | 255,384 |

## scaling3

| instance class | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 12 bits, ell=4, m=3 | 6 | 0 / 6 / 0 | 5.9 | 3,159 | 11.6 | 0.000 | yes |
| 15 bits, ell=5, m=3 | 6 | 2 / 4 / 0 | 75.9 | 21,589 | 14.4 | 0.001 | yes |
| 18 bits, ell=6, m=3 | 6 | 2 / 3 / 1 | 795.7 | 53,715 | 15.7 | 0.004 | yes |

| field | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 12 bits | unsat | 6 | 5.9 | 3,159 | 10,359 |
| 15 bits | sat | 2 | 46.8 | 10,386 | 32,986 |
| 15 bits | unsat | 4 | 92.3 | 31,125 | 60,825 |
| 18 bits | sat | 2 | 305.8 | 21,084 | 38,597 |
| 18 bits | unsat | 3 | 859.8 | 100,196 | 150,386 |

| fit | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 13 | 0.86 | 1.21 | 0.38 |
| all sizes | sat | 4 | 0.34 | 0.71 | 0.08 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| direct-S4 | 12 | 3 | 29,160 | 173,099 |
| direct-S4 | 15 | 3 | 42,874 | 255,384 |
| direct-S4 | 18 | 3 | 61,948 | 372,863 |

## ablation

| variant | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| default | 6 | 4 / 2 / 0 | 11.5 | 29,627 | 14.9 | 0.002 | yes |
| eager | 6 | 4 / 2 / 0 | 216.3 | 640,351 | 19.3 | 0.002 | yes |
| no-symmetry | 6 | 4 / 2 / 0 | 15.2 | 61,691 | 15.9 | 0.002 | yes |
| plain-S3 | 6 | 4 / 2 / 0 | 16.3 | 33,442 | 15.0 | 0.002 | yes |
| restoring | 6 | 4 / 2 / 0 | 14.2 | 27,443 | 14.7 | 0.002 | yes |
| restoring+eager | 6 | 4 / 2 / 0 | 26.4 | 41,865 | 15.4 | 0.002 | yes |
| table | 6 | 4 / 2 / 0 | 2.2 | 8,233 | 13.0 | 0.002 | yes |

| variant | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| default | sat | 4 | 9.3 | 21,523 | 28,152 |
| default | unsat | 2 | 16.3 | 56,135 | 65,110 |
| eager | sat | 4 | 72.1 | 445,926 | 928,181 |
| eager | unsat | 2 | 311.2 | 1,320,470 | 2,561,374 |
| no-symmetry | sat | 4 | 11.6 | 32,803 | 39,396 |
| no-symmetry | unsat | 2 | 69.8 | 218,195 | 258,634 |
| plain-S3 | sat | 4 | 10.5 | 26,881 | 34,045 |
| plain-S3 | unsat | 2 | 23.3 | 51,763 | 60,371 |
| restoring | sat | 4 | 10.6 | 19,172 | 36,626 |
| restoring | unsat | 2 | 15.2 | 56,225 | 67,209 |
| restoring+eager | sat | 4 | 20.3 | 34,220 | 45,433 |
| restoring+eager | unsat | 2 | 29.0 | 62,661 | 83,250 |
| table | sat | 4 | 1.3 | 4,652 | 7,834 |
| table | unsat | 2 | 6.8 | 25,786 | 31,923 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| default | 16 | 2 | 2,793 | 16,740 |
| eager | 16 | 2 | 3,333 | 19,398 |
| no-symmetry | 16 | 2 | 2,763 | 16,640 |
| plain-S3 | 16 | 2 | 4,051 | 24,370 |
| restoring | 16 | 2 | 3,480 | 17,780 |
| restoring+eager | 16 | 2 | 4,383 | 20,356 |
| table | 16 | 2 | 2,793 | 16,970 |

## fold

| variant | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| fold | 6 | 4 / 2 / 0 | 21.7 | 28,037 | 14.8 | 0.005 | yes |
| fold+eager | 6 | 4 / 2 / 0 | 18.7 | 31,850 | 15.0 | 0.006 | yes |
| restoring | 6 | 4 / 2 / 0 | 22.3 | 24,771 | 14.6 | 0.007 | yes |
| witness | 6 | 4 / 2 / 0 | 23.6 | 33,686 | 15.0 | 0.007 | yes |

| variant | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| fold | sat | 4 | 13.2 | 19,826 | 31,823 |
| fold | unsat | 2 | 30.5 | 56,068 | 74,054 |
| fold+eager | sat | 4 | 13.2 | 23,368 | 36,437 |
| fold+eager | unsat | 2 | 34.5 | 59,171 | 72,551 |
| restoring | sat | 4 | 13.1 | 16,580 | 29,960 |
| restoring | unsat | 2 | 32.2 | 55,287 | 67,778 |
| witness | sat | 4 | 20.5 | 25,533 | 31,806 |
| witness | unsat | 2 | 33.0 | 58,634 | 67,523 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| fold | 16 | 2 | 2,710 | 15,852 |
| fold+eager | 16 | 2 | 3,011 | 16,816 |
| restoring | 16 | 2 | 3,482 | 17,798 |
| witness | 16 | 2 | 2,889 | 17,448 |

## solvers

| variant | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| cadical153 | 6 | 4 / 2 / 0 | 15.8 | 26,454 | 14.7 | 0.002 | yes |
| cadical195 | 6 | 4 / 2 / 0 | 24.4 | 29,627 | 14.9 | 0.004 | yes |
| cryptominisat | 6 | 4 / 2 / 0 | 15.0 | n/a | n/a | 0.002 | yes |
| glucose4 | 6 | 4 / 2 / 0 | 27.3 | 155,960 | 17.3 | 0.002 | yes |
| kissat4 | 6 | 4 / 2 / 0 | 24.4 | n/a | n/a | 0.002 | yes |
| lingeling | 6 | 4 / 2 / 0 | 55.9 | 52,949 | 15.7 | 0.002 | yes |
| maplechrono | 6 | 4 / 2 / 0 | 53.1 | 157,470 | 17.3 | 0.002 | yes |
| minisat22 | 6 | 4 / 2 / 0 | 174.3 | 521,950 | 19.0 | 0.002 | yes |

| variant | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| cadical153 | sat | 4 | 13.2 | 15,202 | 24,114 |
| cadical153 | unsat | 2 | 30.3 | 80,107 | 100,384 |
| cadical195 | sat | 4 | 19.1 | 21,523 | 28,152 |
| cadical195 | unsat | 2 | 30.1 | 56,135 | 65,110 |
| cryptominisat | sat | 4 | 7.0 | n/a | n/a |
| cryptominisat | unsat | 2 | 48.6 | n/a | n/a |
| glucose4 | sat | 4 | 144.3 | 171,395 | 219,153 |
| glucose4 | unsat | 2 | 27.3 | 129,134 | 154,128 |
| kissat4 | sat | 4 | 17.4 | n/a | n/a |
| kissat4 | unsat | 2 | 32.5 | n/a | n/a |
| lingeling | sat | 4 | 30.3 | 30,619 | 52,755 |
| lingeling | unsat | 2 | 126.6 | 158,337 | 295,675 |
| maplechrono | sat | 4 | 44.8 | 140,261 | 723,555 |
| maplechrono | unsat | 2 | 58.4 | 198,480 | 820,767 |
| minisat22 | sat | 4 | 174.3 | 413,212 | 536,393 |
| minisat22 | unsat | 2 | 364.8 | 832,802 | 1,024,958 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| cadical153 | 16 | 2 | 2,793 | 16,740 |
| cadical195 | 16 | 2 | 2,793 | 16,740 |
| cryptominisat | 16 | 2 | 2,793 | 16,740 |
| glucose4 | 16 | 2 | 2,793 | 16,740 |
| kissat4 | 16 | 2 | 2,793 | 16,740 |
| lingeling | 16 | 2 | 2,793 | 16,740 |
| maplechrono | 16 | 2 | 2,793 | 16,740 |
| minisat22 | 16 | 2 | 2,793 | 16,740 |

## cpsat

| model | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 12 bits, cpsat | 6 | 2 / 4 / 0 | 0.264 | 1,765 | 10.8 | 0.000 | yes |
| 12 bits, cpsat-table | 6 | 2 / 4 / 0 | 0.084 | 336 | 8.4 | 0.000 | yes |
| 14 bits, cpsat | 6 | 3 / 3 / 0 | 1.1 | 2,269 | 11.1 | 0.000 | yes |
| 14 bits, cpsat-table | 6 | 3 / 3 / 0 | 0.109 | 458 | 8.8 | 0.001 | yes |
| 16 bits, cpsat | 6 | 4 / 2 / 0 | 4.4 | 13,945 | 13.8 | 0.010 | yes |
| 16 bits, cpsat-table | 6 | 4 / 2 / 0 | 2.0 | 5,425 | 12.4 | 0.002 | yes |
| 18 bits, cpsat | 6 | 4 / 2 / 0 | 10.1 | 35,566 | 15.1 | 0.009 | yes |
| 18 bits, cpsat-table | 6 | 4 / 2 / 0 | 2.0 | 9,388 | 13.2 | 0.015 | yes |

| model | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 12 bits, cpsat | sat | 2 | 0.226 | 1,223 | 4,789 |
| 12 bits, cpsat | unsat | 4 | 0.306 | 2,119 | 7,267 |
| 12 bits, cpsat-table | sat | 2 | 0.047 | 120 | 349 |
| 12 bits, cpsat-table | unsat | 4 | 0.098 | 563 | 1,216 |
| 14 bits, cpsat | sat | 3 | 0.407 | 621 | 3,367 |
| 14 bits, cpsat | unsat | 3 | 1.4 | 8,293 | 42,879 |
| 14 bits, cpsat-table | sat | 3 | 0.033 | 127 | 211 |
| 14 bits, cpsat-table | unsat | 3 | 0.216 | 1,654 | 3,885 |
| 16 bits, cpsat | sat | 4 | 2.9 | 9,023 | 49,906 |
| 16 bits, cpsat | unsat | 2 | 8.1 | 33,310 | 134,907 |
| 16 bits, cpsat-table | sat | 4 | 1.7 | 3,914 | 20,452 |
| 16 bits, cpsat-table | unsat | 2 | 2.5 | 10,422 | 30,571 |
| 18 bits, cpsat | sat | 4 | 7.6 | 18,192 | 67,420 |
| 18 bits, cpsat | unsat | 2 | 67.8 | 135,941 | 810,737 |
| 18 bits, cpsat-table | sat | 4 | 1.4 | 4,954 | 20,069 |
| 18 bits, cpsat-table | unsat | 2 | 11.9 | 33,708 | 168,769 |

| fit cpsat | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 11 | 1.00 | 1.24 | 0.52 |
| all sizes | sat | 13 | 0.84 | 0.91 | 0.07 |

| fit cpsat-table | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 11 | 1.01 | 1.17 | 0.13 |
| all sizes | sat | 13 | 1.08 | 1.04 | 0.02 |


| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| cpsat | 12 | 2 | 0 | 0 |
| cpsat | 14 | 2 | 0 | 0 |
| cpsat | 16 | 2 | 0 | 0 |
| cpsat | 18 | 2 | 0 | 0 |
| cpsat-table | 12 | 2 | 0 | 0 |
| cpsat-table | 14 | 2 | 0 | 0 |
| cpsat-table | 16 | 2 | 0 | 0 |
| cpsat-table | 18 | 2 | 0 | 0 |

## cubes

| instance class | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| 14 bits, ell=7, m=2 | 6 | 3 / 3 / 0 | 2.5 | 4,113 | 12.0 | 0.000 | yes |
| 16 bits, ell=8, m=2 | 6 | 4 / 2 / 0 | 15.1 | 15,247 | 13.9 | 0.002 | yes |
| 18 bits, ell=9, m=2 | 6 | 4 / 2 / 0 | 37.0 | 39,204 | 15.3 | 0.003 | yes |
| 20 bits, ell=10, m=2 | 6 | 4 / 2 / 0 | 300.1 | 212,421 | 17.7 | 0.006 | yes |

| field | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| 14 bits | sat | 3 | 0.557 | 1,028 | n/a |
| 14 bits | unsat | 3 | 4.4 | 16,455 | n/a |
| 16 bits | sat | 4 | 10.8 | 7,392 | n/a |
| 16 bits | unsat | 2 | 27.8 | 64,867 | n/a |
| 18 bits | sat | 4 | 31.6 | 15,684 | n/a |
| 18 bits | unsat | 2 | 131.2 | 244,952 | n/a |
| 20 bits | sat | 4 | 132.4 | 98,379 | n/a |
| 20 bits | unsat | 2 | 500.6 | 990,344 | n/a |

| fit | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 9 | 0.98 | 1.14 | 0.94 |
| all sizes | sat | 15 | 1.03 | 1.29 | 0.09 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| cubes4 | 14 | 2 | 2,188 | 13,010 |
| cubes4 | 16 | 2 | 2,793 | 16,740 |
| cubes4 | 18 | 2 | 3,461 | 20,900 |
| cubes4 | 20 | 2 | 3,968 | 23,858 |

## smallb

| instance class | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| smallb, 12 bits, ell=6, m=2 | 6 | 1 / 5 / 0 | 0.695 | 4,986 | 12.3 | 0.000 | yes |
| smallb, 14 bits, ell=7, m=2 | 6 | 3 / 3 / 0 | 2.4 | 9,700 | 13.2 | 0.000 | yes |
| smallb, 16 bits, ell=8, m=2 | 6 | 2 / 4 / 0 | 13.5 | 47,722 | 15.5 | 0.001 | yes |
| smallb, 18 bits, ell=9, m=2 | 6 | 2 / 4 / 0 | 84.3 | 108,019 | 16.7 | 0.002 | yes |
| smallb, 20 bits, ell=10, m=2 | 6 | 5 / 1 / 0 | 282.8 | 461,725 | 18.8 | 0.006 | yes |
| smallb-table, 12 bits, ell=6, m=2 | 6 | 1 / 5 / 0 | 0.127 | 1,146 | 10.2 | 0.000 | yes |
| smallb-table, 14 bits, ell=7, m=2 | 6 | 3 / 3 / 0 | 0.491 | 2,613 | 11.4 | 0.000 | yes |
| smallb-table, 16 bits, ell=8, m=2 | 6 | 2 / 4 / 0 | 3.2 | 11,508 | 13.5 | 0.001 | yes |
| smallb-table, 18 bits, ell=9, m=2 | 6 | 2 / 4 / 0 | 19.4 | 40,593 | 15.3 | 0.002 | yes |
| smallb-table, 20 bits, ell=10, m=2 | 6 | 5 / 1 / 0 | 62.0 | 85,630 | 16.4 | 0.006 | yes |

| field | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| smallb, 12 bits | sat | 1 | 0.534 | 3,634 | 4,803 |
| smallb, 12 bits | unsat | 5 | 0.809 | 5,311 | 7,688 |
| smallb, 14 bits | sat | 3 | 1.4 | 5,763 | 10,003 |
| smallb, 14 bits | unsat | 3 | 2.9 | 16,327 | 20,505 |
| smallb, 16 bits | sat | 2 | 9.2 | 36,677 | 42,263 |
| smallb, 16 bits | unsat | 4 | 14.0 | 54,435 | 64,166 |
| smallb, 18 bits | sat | 2 | 20.3 | 24,326 | 37,385 |
| smallb, 18 bits | unsat | 4 | 91.9 | 227,625 | 245,036 |
| smallb, 20 bits | sat | 5 | 240.2 | 404,588 | 472,079 |
| smallb, 20 bits | unsat | 1 | 406.1 | 893,791 | 1,010,807 |
| smallb-table, 12 bits | sat | 1 | 0.023 | 369 | 1,442 |
| smallb-table, 12 bits | unsat | 5 | 0.135 | 1,437 | 2,281 |
| smallb-table, 14 bits | sat | 3 | 0.268 | 1,685 | 3,878 |
| smallb-table, 14 bits | unsat | 3 | 0.711 | 4,052 | 5,378 |
| smallb-table, 16 bits | sat | 2 | 1.3 | 6,775 | 9,322 |
| smallb-table, 16 bits | unsat | 4 | 3.4 | 15,000 | 19,303 |
| smallb-table, 18 bits | sat | 2 | 9.9 | 25,667 | 33,540 |
| smallb-table, 18 bits | unsat | 4 | 20.6 | 51,050 | 56,958 |
| smallb-table, 20 bits | sat | 5 | 37.5 | 70,194 | 81,596 |
| smallb-table, 20 bits | unsat | 1 | 97.3 | 231,334 | 241,789 |

| fit smallb | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 17 | 0.91 | 1.16 | 0.85 |
| all sizes | sat | 13 | 0.90 | 1.12 | 0.39 |

| fit smallb-table | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |
|---|---|---|---|---|---|
| all sizes | unsat | 17 | 0.88 | 1.16 | 0.22 |
| all sizes | sat | 13 | 0.92 | 1.21 | 0.07 |

| bits | p | b |
|---|---|---|
| 12 | 3691 | 2 |
| 14 | 14347 | 3 |
| 16 | 39133 | 11 |
| 18 | 255733 | 5 |
| 20 | 806041 | 13 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| smallb | 12 | 2 | 1,744 | 10,348 |
| smallb | 14 | 2 | 2,142 | 12,643 |
| smallb | 16 | 2 | 2,600 | 15,416 |
| smallb | 18 | 2 | 3,695 | 22,508 |
| smallb | 20 | 2 | 4,086 | 24,642 |
| smallb-table | 12 | 2 | 1,744 | 10,418 |
| smallb-table | 14 | 2 | 2,142 | 12,767 |
| smallb-table | 16 | 2 | 2,600 | 15,676 |
| smallb-table | 18 | 2 | 3,695 | 23,038 |
| smallb-table | 20 | 2 | 4,086 | 25,620 |

## square

| variant | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |
|---|---|---|---|---|---|---|---|
| default, 14 bits | 6 | 3 / 3 / 0 | 2.4 | 11,994 | 13.6 | 0.000 | yes |
| default, 16 bits | 6 | 4 / 2 / 0 | 10.9 | 29,627 | 14.9 | 0.001 | yes |
| square-restoring, 14 bits | 6 | 3 / 3 / 0 | 4.3 | 21,110 | 14.4 | 0.000 | yes |
| square-restoring, 16 bits | 6 | 4 / 2 / 0 | 21.8 | 79,574 | 16.3 | 0.002 | yes |
| square-witness+table, 14 bits | 6 | 3 / 3 / 0 | 2.5 | 23,325 | 14.5 | 0.000 | yes |
| square-witness+table, 16 bits | 6 | 4 / 2 / 0 | 10.6 | 75,852 | 16.2 | 0.001 | yes |
| square-witness, 14 bits | 6 | 3 / 3 / 0 | 8.4 | 56,637 | 15.8 | 0.000 | yes |
| square-witness, 16 bits | 6 | 4 / 2 / 0 | 24.5 | 134,690 | 17.0 | 0.001 | yes |
| table, 14 bits | 6 | 3 / 3 / 0 | 0.520 | 2,901 | 11.5 | 0.000 | yes |
| table, 16 bits | 6 | 4 / 2 / 0 | 2.1 | 8,233 | 13.0 | 0.001 | yes |

| variant | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |
|---|---|---|---|---|---|
| default, 14 bits | sat | 3 | 1.2 | 6,724 | 10,214 |
| default, 14 bits | unsat | 3 | 3.6 | 21,396 | 27,401 |
| default, 16 bits | sat | 4 | 8.5 | 21,523 | 28,152 |
| default, 16 bits | unsat | 2 | 15.0 | 56,135 | 65,110 |
| square-restoring, 14 bits | sat | 3 | 2.8 | 19,128 | 27,696 |
| square-restoring, 14 bits | unsat | 3 | 4.6 | 23,297 | 32,643 |
| square-restoring, 16 bits | sat | 4 | 20.6 | 81,780 | 128,526 |
| square-restoring, 16 bits | unsat | 2 | 21.8 | 75,338 | 119,531 |
| square-witness+table, 14 bits | sat | 3 | 2.8 | 31,650 | 63,581 |
| square-witness+table, 14 bits | unsat | 3 | 2.2 | 17,190 | 33,132 |
| square-witness+table, 16 bits | sat | 4 | 13.1 | 123,160 | 241,332 |
| square-witness+table, 16 bits | unsat | 2 | 6.2 | 28,772 | 49,362 |
| square-witness, 14 bits | sat | 3 | 8.9 | 97,713 | 182,858 |
| square-witness, 14 bits | unsat | 3 | 3.7 | 32,828 | 53,227 |
| square-witness, 16 bits | sat | 4 | 24.5 | 163,165 | 261,271 |
| square-witness, 16 bits | unsat | 2 | 24.3 | 91,781 | 124,794 |
| table, 14 bits | sat | 3 | 0.434 | 2,473 | 4,604 |
| table, 14 bits | unsat | 3 | 0.605 | 3,404 | 5,557 |
| table, 16 bits | sat | 4 | 1.3 | 4,652 | 7,834 |
| table, 16 bits | unsat | 2 | 6.0 | 25,786 | 31,923 |

| variant | bits | m | variables | clauses |
|---|---|---|---|---|
| default | 14 | 2 | 2,188 | 13,010 |
| default | 16 | 2 | 2,793 | 16,740 |
| square-restoring | 14 | 2 | 6,366 | 29,658 |
| square-restoring | 16 | 2 | 8,078 | 37,990 |
| square-witness | 14 | 2 | 4,850 | 27,480 |
| square-witness | 16 | 2 | 6,331 | 36,316 |
| square-witness+table | 14 | 2 | 4,850 | 27,622 |
| square-witness+table | 16 | 2 | 6,331 | 36,546 |
| table | 14 | 2 | 2,188 | 13,152 |
| table | 16 | 2 | 2,793 | 16,970 |
