# Goal engine round 2 follow-ups (2026-12-05): all four negative or constant-only

Goal: a prime-field ECDLP decomposition engine faster than generic k-SUM by r^(1/5) per residual. These are the four checks the round-2 proposers named but did not run (`../RESULTS.md`). Every number `[pcc:unverified]`; development checks on a shared host; seeds per the stream rule in `../../PROTOCOLS_TONIGHT.md`.

| check | question | result | moves |
|---|---|---|---|
| F1 `f1_hash/` | do the j = 0 orbit labels X = x^3, y^2 carry additive structure? | no: largest \|z\| 2.72 over 144 cells on two prime-order curves (2^17, 2^20); dlog positive control z about 10^5 or more; orbit-permuted negative controls peak at 4.7 | nothing |
| F2 `f2_orbit_ladder/` | does the orbit factor base beat the multiplier control by more than a constant? | no: orbit/multiplier counted-addition ratio 1.40 [1.39, 1.43] over 2^16..2^24 (240 solves verified), slopes 0.664 / 0.585 / 0.587 for plain / orbit / multiplier with overlapping intervals; the 1.40 is the table-build saving only and falls to 0.64 when native ops are priced at one addition each | constant, and not across the price band |
| F3 `f3_m5/` | integer structure at m = 5? | no: heights match random residues (7 of 8 KS below the null, one 0.0104 not repeated), no residue class above its null in 30 cells, square-product sumset empty; round 2's z = +5 was a triple-counting artefact (vanishes on x-multiset dedup) | nothing |
| F4 `f4_cover_ladder/` | does the genus-2 cover's collision blow-up persist to 2^20? | yes: slope 0.96 [0.89, 1.02] of imgJ/imgE1 against #E2 over 16 cells with at least 628 collisions each; 2+2 control 0 collisions in 16/16; same-seed replay exact | nothing (route stays negative) |

Decision: no follow-up changes the round-2 verdict; the distance to the 2/5 target is unchanged (measured slope 2/3, 4/15 above). One bookkeeping correction: the z = +5 statistic recorded in `../Q3-integer-structure.md` is an artefact of triple counting and is withdrawn by F3.
