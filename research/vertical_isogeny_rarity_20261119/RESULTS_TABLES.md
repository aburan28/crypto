### Deuring-mass distribution of the conductor f, p-averaged per scale

Engine: `fp31-class-census` @ `ad2a014c` (`census` subcommand); this driver only pools its per-trace `f`, `volcano` and `H` across primes.

| 2^k | #primes (p range) | mass/2p | ΣH=2p | P(f=1) | P(2\|f) | P(3\|f) | P(5\|f) | P(7\|f) | f_max/√p | max prime\|f |
|--:|:--|--:|:--:|--:|--:|--:|--:|--:|--:|--:|
| 2^16 | 64 (64817..65521) | 0.99804 | ✓ | 0.4410 | 0.4162 | 0.1627 | 0.0468 | 0.0234 | 1.1547 | 293 |
| 2^20 | 64 (1047667..1048573) | 0.99952 | ✓ | 0.4435 | 0.4166 | 0.1528 | 0.0484 | 0.0256 | 1.1547 | 1181 |
| 2^24 | 64 (16776167..16777213) | 0.99987 | ✓ | 0.4324 | 0.4166 | 0.1671 | 0.0574 | 0.0227 | 1.1543 | 4723 |
| 2^26 | 16 (67108661..67108859) | 0.99994 | ✓ | 0.4428 | 0.4167 | 0.1528 | 0.0483 | 0.0234 | 1.1545 | 7937 |

### Rarity tail: P(largest prime factor of f ≥ L), p-averaged

| 2^k | L=10 | L=20 | L=50 | L=100 | L=200 | L=500 | L=1000 |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 2^16 | 3.32e-02 | 1.06e-02 | 3.12e-03 | 1.16e-03 | 3.63e-04 | 0.00e+00 | 0.00e+00 |
| 2^20 | 3.18e-02 | 1.04e-02 | 3.84e-03 | 1.70e-03 | 6.41e-04 | 1.96e-04 | 5.56e-05 |
| 2^24 | 3.25e-02 | 1.02e-02 | 3.79e-03 | 1.66e-03 | 6.83e-04 | 2.39e-04 | 1.08e-04 |
| 2^26 | 3.36e-02 | 1.07e-02 | 3.98e-03 | 1.73e-03 | 7.47e-04 | 2.68e-04 | 1.47e-04 |

### Tail-law fit on the 2^26 scale:  P(lpf ≥ L) vs c/(L ln L)

| L | P(lpf ≥ L) | c = P·L·ln L |
|--:|--:|--:|
| 10 | 3.36e-02 | 0.7735 |
| 20 | 1.07e-02 | 0.6430 |
| 50 | 3.98e-03 | 0.7785 |
| 100 | 1.73e-03 | 0.7977 |
| 200 | 7.47e-04 | 0.7914 |
| 500 | 2.68e-04 | 0.8328 |
| 1000 | 1.47e-04 | 1.0153 |

### Depth: deep (height ≥ 2) volcanoes at large primes

A height-≥2 volcano at ℓ needs ℓ²|f, so ℓ ≤ (2/√3)^½·p^¼ = 1.0746·p^¼ (Corollary A'). `P(deep ℓ≥L)` = P(some prime ℓ≥L has v_ℓ(f)≥2), p-averaged.

| 2^k | P(depth≥2, any prime) | P(deep ℓ≥10) | P(deep ℓ≥20) | P(deep ℓ≥50) | max deep prime | ceiling 1.0746·p^¼ | max height |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 2^16 | 0.1307 | 1.19e-04 | 0.00e+00 | 0.00e+00 | 17 | 17.2 | 7 |
| 2^20 | 0.1331 | 9.52e-05 | 0.00e+00 | 0.00e+00 | 19 | 34.4 | 8 |
| 2^24 | 0.1279 | 1.50e-04 | 1.01e-05 | 0.00e+00 | 23 | 68.8 | 9 |
| 2^26 | 0.1603 | 1.40e-04 | 3.58e-06 | 0.00e+00 | 31 | 97.3 | 8 |

### Controls

| control | result |
|:--|:--|
| Tool `bruteforce`: N(t)=(p−1)/2·H(4p−t²) for all ordinary t | **True** — p=101 (10100 curves, 0 mismatch), p=103 (10506 curves, 0 mismatch), p=211 (44310 curves, 0 mismatch) |
| Tool `census` self-check Σ_t H(4p−t²)=2p per field; mass/2p→1 | 2^16:0.99804 (ΣH=2p ✓), 2^20:0.99952 (ΣH=2p ✓), 2^24:0.99987 (ΣH=2p ✓), 2^26:0.99994 (ΣH=2p ✓) |
| Cost cap: any prime\|f exceeding 2√p | **False** (none); sup f/√p = 1.1547 vs 2/√3 = 1.1547 |
| Depth ceiling (Cor. A'): max deep prime ≤ 1.0746·p^¼ | **True** — 2^16:17≤17.2, 2^20:19≤34.4, 2^24:23≤68.8, 2^26:31≤97.3 |
| Two independent engines agree (Rust census vs pari coredisc/qfbhclassno), scales 2^16–2^26 | **max abs diff 0e+00**; max prime\|f identical at every scale |
