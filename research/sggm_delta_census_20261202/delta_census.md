# SGGM delta-census (T23)

[pcc:unverified] for every number below.

Caveat: The EC statement of ePrint 2026/384 could not be extracted (research/lit2026_w3_ggm_audit_20261011/README.md, 'Gap, stated'). Reading an m-term decomposition oracle as the paper's partial operation is the lab's derivation; unique factorization fails for EC sums. Every number here is [pcc:unverified].

| tbl | curve | arm | m | cols | succ/trials | delta (95% Wilson) | 1/delta | log2 1/delta | log2 sqrt r | cols/delta | matched rho GAE/target | IC/rho | delta_count | flag |
|:--|:--|:--|--:|--:|--:|:--|--:|--:|--:|--:|--:|--:|--:|:--|
| B | icv1-fp10-t5-192cb216 | mitm_m2_negfold_walk_balanced | 2 | 5 | 17/276 | 0.0616 [0.0388, 0.0964] | 16.2 | 4.02 | 4.84 | 81.2 | 103 | 6.34 | 0.0668 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m3_negfold | 3 | 16 | 43/43 | 1 [0.918, 1] | 1 | 0 | 4.84 | 16 | 103 | 6.63 | 1 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m2_negfold_walk | 2 | 16 | 35/84 | 0.417 [0.317, 0.523] | 2.4 | 1.26 | 4.84 | 38.4 | 103 | 7.19 | 0.642 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m3_negfold_walk | 3 | 16 | 38/38 | 1 [0.908, 1] | 1 | 0 | 4.84 | 16 | 103 | 7.3 | 1 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m3 | 3 | 16 | 43/43 | 1 [0.918, 1] | 1 | 0 | 4.84 | 16 | 103 | 9.11 | 1 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m2_negfold | 2 | 16 | 43/92 | 0.467 [0.369, 0.569] | 2.14 | 1.1 | 4.84 | 34.2 | 103 | 10.2 | 0.642 | no |
| B | icv1-fp10-t5-192cb216 | semaev_s3_roots_m2 | 2 | 16 | 43/92 | 0.467 [0.369, 0.569] | 2.14 | 1.1 | 4.84 | 34.2 | 103 | 10.6 | 0.642 | no |
| B | icv1-fp10-t5-192cb216 | mitm_m2 | 2 | 16 | 43/92 | 0.467 [0.369, 0.569] | 2.14 | 1.1 | 4.84 | 34.2 | 103 | 12.7 | 0.642 | no |
| B | icv1-fp10-t5-192cb216 | direct_subtraction_m2 | 2 | 16 | 43/92 | 0.467 [0.369, 0.569] | 2.14 | 1.1 | 4.84 | 34.2 | 103 | 14 | 0.642 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m2_negfold_walk | 2 | 16 | 42/285 | 0.147 [0.111, 0.193] | 6.79 | 2.76 | 5.96 | 109 | 178 | 5.47 | 0.136 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m2_negfold_walk_balanced | 2 | 8 | 22/726 | 0.0303 [0.0201, 0.0455] | 33 | 5.04 | 5.96 | 264 | 178 | 5.8 | 0.035 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m3_negfold_walk | 3 | 16 | 41/51 | 0.804 [0.675, 0.89] | 1.24 | 0.315 | 5.96 | 19.9 | 178 | 6.01 | 1 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m3_negfold | 3 | 16 | 43/54 | 0.796 [0.671, 0.882] | 1.26 | 0.329 | 5.96 | 20.1 | 178 | 6.16 | 1 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m3 | 3 | 16 | 43/54 | 0.796 [0.671, 0.882] | 1.26 | 0.329 | 5.96 | 20.1 | 178 | 7.6 | 1 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m2_negfold | 2 | 16 | 36/284 | 0.127 [0.093, 0.17] | 7.89 | 2.98 | 5.96 | 126 | 178 | 18.1 | 0.136 | no |
| B | icv1-fp12-t19-d4a315df | mitm_m2 | 2 | 16 | 36/284 | 0.127 [0.093, 0.17] | 7.89 | 2.98 | 5.96 | 126 | 178 | 19.5 | 0.136 | no |
| B | icv1-fp12-t19-d4a315df | semaev_s3_roots_m2 | 2 | 16 | 36/284 | 0.127 [0.093, 0.17] | 7.89 | 2.98 | 5.96 | 126 | 178 | 26.3 | 0.136 | no |
| B | icv1-fp12-t19-d4a315df | direct_subtraction_m2 | 2 | 16 | 36/284 | 0.127 [0.093, 0.17] | 7.89 | 2.98 | 5.96 | 126 | 178 | 32 | 0.136 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m2_negfold_walk_balanced | 2 | 13 | 35/1500 | 0.0233 [0.0168, 0.0323] | 42.9 | 5.42 | 6.99 | 557 | 259 | 6.43 | 0.0216 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m2_negfold_walk | 2 | 32 | 66/500 | 0.132 [0.105, 0.164] | 7.58 | 2.92 | 6.99 | 242 | 259 | 7.71 | 0.128 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m3_negfold_walk | 3 | 32 | 82/87 | 0.943 [0.872, 0.975] | 1.06 | 0.0854 | 6.99 | 34 | 259 | 8.47 | 1 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m3_negfold | 3 | 32 | 80/83 | 0.964 [0.899, 0.988] | 1.04 | 0.0531 | 6.99 | 33.2 | 259 | 9.75 | 1 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m3 | 3 | 32 | 80/83 | 0.964 [0.899, 0.988] | 1.04 | 0.0531 | 6.99 | 33.2 | 259 | 13.7 | 1 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m2_negfold | 2 | 32 | 72/484 | 0.149 [0.12, 0.183] | 6.72 | 2.75 | 6.99 | 215 | 259 | 27.6 | 0.128 | no |
| B | icv1-fp14-tm43-158b6914 | mitm_m2 | 2 | 32 | 72/484 | 0.149 [0.12, 0.183] | 6.72 | 2.75 | 6.99 | 215 | 259 | 31.5 | 0.128 | no |
| B | icv1-fp14-tm43-158b6914 | semaev_s3_roots_m2 | 2 | 32 | 72/484 | 0.149 [0.12, 0.183] | 6.72 | 2.75 | 6.99 | 215 | 259 | 49 | 0.128 | no |
| B | icv1-fp14-tm43-158b6914 | direct_subtraction_m2 | 2 | 32 | 72/484 | 0.149 [0.12, 0.183] | 6.72 | 2.75 | 6.99 | 215 | 259 | 59.5 | 0.128 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m2_negfold_walk_balanced | 2 | 20 | 49/3631 | 0.0135 [0.0102, 0.0178] | 74.1 | 6.21 | 7.99 | 1.48e+03 | 444 | 6.71 | 0.0126 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m2_negfold_walk | 2 | 64 | 134/943 | 0.142 [0.121, 0.166] | 7.04 | 2.82 | 7.99 | 450 | 444 | 12.9 | 0.127 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m3_negfold_walk | 3 | 64 | 156/158 | 0.987 [0.955, 0.997] | 1.01 | 0.0184 | 7.99 | 64.8 | 444 | 13.7 | 1 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m3_negfold | 3 | 64 | 158/159 | 0.994 [0.965, 0.999] | 1.01 | 0.0091 | 7.99 | 64.4 | 444 | 17.1 | 1 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m3 | 3 | 64 | 158/159 | 0.994 [0.965, 0.999] | 1.01 | 0.0091 | 7.99 | 64.4 | 444 | 26.3 | 1 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m2_negfold | 2 | 64 | 126/1079 | 0.117 [0.099, 0.137] | 8.56 | 3.1 | 7.99 | 548 | 444 | 45.4 | 0.127 | no |
| B | icv1-fp16-t351-d433f24e | mitm_m2 | 2 | 64 | 126/1079 | 0.117 [0.099, 0.137] | 8.56 | 3.1 | 7.99 | 548 | 444 | 54.6 | 0.127 | no |
| B | icv1-fp16-t351-d433f24e | direct_subtraction_m2 | 2 | 64 | 126/1079 | 0.117 [0.099, 0.137] | 8.56 | 3.1 | 7.99 | 548 | 444 | 133 | 0.127 | no |
| B | icv1-fp16-t351-d433f24e | semaev_s3_roots_m2 | 2 | 64 | 126/1079 | 0.117 [0.099, 0.137] | 8.56 | 3.1 | 7.99 | 548 | 444 | 349 | 0.127 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m2_negfold_walk_balanced | 2 | 32 | 55/5741 | 0.00958 [0.00737, 0.0124] | 104 | 6.71 | 9.00 | 3.34e+03 | 740 | 5.82 | 0.00795 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m2_negfold_walk | 2 | 64 | 116/3881 | 0.0299 [0.025, 0.0357] | 33.5 | 5.06 | 9.00 | 2.14e+03 | 740 | 8.93 | 0.0316 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m3_negfold_walk | 3 | 64 | 170/239 | 0.711 [0.651, 0.765] | 1.41 | 0.491 | 9.00 | 90 | 740 | 13 | 1 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m3_negfold | 3 | 64 | 176/235 | 0.749 [0.69, 0.8] | 1.34 | 0.417 | 9.00 | 85.5 | 740 | 16.7 | 1 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m3 | 3 | 64 | 176/235 | 0.749 [0.69, 0.8] | 1.34 | 0.417 | 9.00 | 85.5 | 740 | 22.2 | 1 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m2_negfold | 2 | 64 | 99/3203 | 0.0309 [0.0255, 0.0375] | 32.4 | 5.02 | 9.00 | 2.07e+03 | 740 | 76.7 | 0.0316 | no |
| B | icv1-fp18-t175-45770ebc | mitm_m2 | 2 | 64 | 99/3203 | 0.0309 [0.0255, 0.0375] | 32.4 | 5.02 | 9.00 | 2.07e+03 | 740 | 82.2 | 0.0316 | no |
| B | icv1-fp18-t175-45770ebc | semaev_s3_roots_m2 | 2 | 64 | 99/3203 | 0.0309 [0.0255, 0.0375] | 32.4 | 5.02 | 9.00 | 2.07e+03 | 740 | 209 | 0.0316 | no |
| B | icv1-fp18-t175-45770ebc | direct_subtraction_m2 | 2 | 64 | 99/3203 | 0.0309 [0.0255, 0.0375] | 32.4 | 5.02 | 9.00 | 2.07e+03 | 740 | 254 | 0.0316 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m2_negfold_walk_balanced | 2 | 51 | 92/18587 | 0.00495 [0.00404, 0.00607] | 202 | 7.66 | 10.00 | 1.03e+04 | 1.32e+03 | 8.3 | 0.00502 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m2_negfold_walk | 2 | 128 | 210/6782 | 0.031 [0.0271, 0.0354] | 32.3 | 5.01 | 10.00 | 4.13e+03 | 1.32e+03 | 15.3 | 0.0314 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m3_negfold_walk | 3 | 128 | 339/361 | 0.939 [0.909, 0.959] | 1.06 | 0.0907 | 10.00 | 136 | 1.32e+03 | 18.1 | 1 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m3_negfold | 3 | 128 | 328/353 | 0.929 [0.898, 0.952] | 1.08 | 0.106 | 10.00 | 138 | 1.32e+03 | 22.4 | 1 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m3 | 3 | 128 | 328/353 | 0.929 [0.898, 0.952] | 1.08 | 0.106 | 10.00 | 138 | 1.32e+03 | 34.8 | 1 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m2_negfold | 2 | 128 | 197/5238 | 0.0376 [0.0328, 0.0431] | 26.6 | 4.73 | 10.00 | 3.4e+03 | 1.32e+03 | 85.5 | 0.0314 | no |
| B | icv1-fp20-t1293-3c2999ba | mitm_m2 | 2 | 128 | 197/5238 | 0.0376 [0.0328, 0.0431] | 26.6 | 4.73 | 10.00 | 3.4e+03 | 1.32e+03 | 97.8 | 0.0314 | no |
| B | icv1-fp20-t1293-3c2999ba | semaev_s3_roots_m2 | 2 | 128 | 197/5238 | 0.0376 [0.0328, 0.0431] | 26.6 | 4.73 | 10.00 | 3.4e+03 | 1.32e+03 | 329 | 0.0314 | no |
| B | icv1-fp20-t1293-3c2999ba | direct_subtraction_m2 | 2 | 128 | 197/5238 | 0.0376 [0.0328, 0.0431] | 26.6 | 4.73 | 10.00 | 3.4e+03 | 1.32e+03 | 406 | 0.0314 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m2_negfold_walk_balanced | 2 | 74 | 147/45317 | 0.00324 [0.00276, 0.00381] | 308 | 8.27 | 10.83 | 2.28e+04 | 2.21e+03 | 10.5 | 0.00335 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m2_negfold_walk | 2 | 256 | 388/10455 | 0.0371 [0.0337, 0.0409] | 26.9 | 4.75 | 10.83 | 6.9e+03 | 2.21e+03 | 32.3 | 0.0399 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m3_negfold_walk | 3 | 256 | 628/629 | 0.998 [0.991, 1] | 1 | 0.0023 | 10.83 | 256 | 2.21e+03 | 33.9 | 1 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m3_negfold | 3 | 256 | 654/655 | 0.998 [0.991, 1] | 1 | 0.0022 | 10.83 | 256 | 2.21e+03 | 39.6 | 1 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m3 | 3 | 256 | 654/655 | 0.998 [0.991, 1] | 1 | 0.0022 | 10.83 | 256 | 2.21e+03 | 69.3 | 1 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m2_negfold | 2 | 256 | 373/9354 | 0.0399 [0.0361, 0.044] | 25.1 | 4.65 | 10.83 | 6.42e+03 | 2.21e+03 | 115 | 0.0399 | no |
| B | icv1-fp22-tm1267-a5acaf6d | mitm_m2 | 2 | 256 | 373/9354 | 0.0399 [0.0361, 0.044] | 25.1 | 4.65 | 10.83 | 6.42e+03 | 2.21e+03 | 144 | 0.0399 | no |
| B | icv1-fp22-tm1267-a5acaf6d | semaev_s3_roots_m2 | 2 | 256 | 373/9354 | 0.0399 [0.0361, 0.044] | 25.1 | 4.65 | 10.83 | 6.42e+03 | 2.21e+03 | 631 | 0.0399 | no |
| B | icv1-fp22-tm1267-a5acaf6d | direct_subtraction_m2 | 2 | 256 | 373/9354 | 0.0399 [0.0361, 0.044] | 25.1 | 4.65 | 10.83 | 6.42e+03 | 2.21e+03 | 798 | 0.0399 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m2_negfold_walk_balanced | 2 | 111 | 205/90021 | 0.00228 [0.00199, 0.00261] | 439 | 8.78 | 11.69 | 4.87e+04 | 3.43e+03 | 13.5 | 0.00226 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m2_negfold_walk | 2 | 256 | 452/38511 | 0.0117 [0.0107, 0.0129] | 85.2 | 6.41 | 11.69 | 2.18e+04 | 3.43e+03 | 23.9 | 0.012 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m3_negfold_walk | 3 | 256 | 688/776 | 0.887 [0.862, 0.907] | 1.13 | 0.174 | 11.69 | 289 | 3.43e+03 | 30.5 | 1 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m3_negfold | 3 | 256 | 696/796 | 0.874 [0.85, 0.896] | 1.14 | 0.194 | 11.69 | 293 | 3.43e+03 | 35.6 | 1 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m3 | 3 | 256 | 696/796 | 0.874 [0.85, 0.896] | 1.14 | 0.194 | 11.69 | 293 | 3.43e+03 | 54.7 | 1 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m2_negfold | 2 | 256 | 411/34836 | 0.0118 [0.0107, 0.013] | 84.8 | 6.41 | 11.69 | 2.17e+04 | 3.43e+03 | 239 | 0.012 | no |
| B | icv1-fp24-t1577-77336155 | mitm_m2 | 2 | 256 | 411/34836 | 0.0118 [0.0107, 0.013] | 84.8 | 6.41 | 11.69 | 2.17e+04 | 3.43e+03 | 258 | 0.012 | no |
| B | icv1-fp24-t1577-77336155 | direct_subtraction_m2 | 2 | 256 | 411/34836 | 0.0118 [0.0107, 0.013] | 84.8 | 6.41 | 11.69 | 2.17e+04 | 3.43e+03 | 1.96e+03 | 0.012 | no |
| B | icv1-fp24-t1577-77336155 | semaev_s3_roots_m2 | 2 | 256 | 411/34836 | 0.0118 [0.0107, 0.013] | 84.8 | 6.41 | 11.69 | 2.17e+04 | 3.43e+03 | 4.92e+03 | 0.012 | no |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m2_negfold_walk | 2 | 15 | 29/1630 | 0.0178 [0.0124, 0.0254] | 56.2 | 5.81 | 7.00 | 843 | 257 | 13.1 | 0.0148 | no |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m2_negfold_walk_balanced | 2 | 7 | 21/7590 | 0.00277 [0.00181, 0.00423] | 361 | 8.5 | 7.00 | 2.53e+03 | 257 | 15.1 | 0.00349 | ROBUST |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m3_negfold_walk | 3 | 15 | 45/448 | 0.1 [0.0759, 0.132] | 9.96 | 3.32 | 7.00 | 149 | 257 | 26.4 | 0.151 | no |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m3_negfold | 3 | 15 | 46/319 | 0.144 [0.11, 0.187] | 6.93 | 2.79 | 7.00 | 104 | 257 | 33.4 | 0.151 | no |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m3 | 3 | 15 | 46/319 | 0.144 [0.11, 0.187] | 6.93 | 2.79 | 7.00 | 104 | 257 | 34.3 | 0.151 | no |
| B | icv1-f2m15-t131-ed7256f0 | mitm_m2_negfold | 2 | 15 | 24/1894 | 0.0127 [0.00853, 0.0188] | 78.9 | 6.3 | 7.00 | 1.18e+03 | 257 | 97.5 | 0.0148 | no |
| B | icv1-f2m15-t131-ed7256f0 | semaev_s4_pairs_and_solve_m3 | 3 | 15 | 47/350 | 0.134 [0.103, 0.174] | 7.45 | 2.9 | 7.00 | 112 | 257 | 677 | 0.151 | no |
| B | icv1-f2m18-t393-d2c04152 | mitm_m2_negfold_walk_balanced | 2 | 15 | 24/6677 | 0.00359 [0.00242, 0.00534] | 278 | 8.12 | 7.50 | 4.17e+03 | 363 | 10.6 | 0.00431 | ROBUST |
| B | icv1-f2m18-t393-d2c04152 | mitm_m2_negfold_walk | 2 | 32 | 41/2402 | 0.0171 [0.0126, 0.0231] | 58.6 | 5.87 | 7.50 | 1.87e+03 | 363 | 17.4 | 0.0175 | no |
| B | icv1-f2m18-t393-d2c04152 | mitm_m3_negfold_walk | 3 | 32 | 96/320 | 0.3 [0.252, 0.352] | 3.33 | 1.74 | 7.50 | 107 | 363 | 29.4 | 0.335 | no |
| B | icv1-f2m18-t393-d2c04152 | mitm_m3_negfold | 3 | 32 | 78/292 | 0.267 [0.22, 0.321] | 3.74 | 1.9 | 7.50 | 120 | 363 | 37.1 | 0.335 | no |
| B | icv1-f2m18-t393-d2c04152 | mitm_m3 | 3 | 32 | 78/292 | 0.267 [0.22, 0.321] | 3.74 | 1.9 | 7.50 | 120 | 363 | 39.9 | 0.335 | no |
| B | icv1-f2m18-t393-d2c04152 | mitm_m2_negfold | 2 | 32 | 43/2725 | 0.0158 [0.0117, 0.0212] | 63.4 | 5.99 | 7.50 | 2.03e+03 | 363 | 113 | 0.0175 | no |
| B | icv1-f2m18-t393-d2c04152 | semaev_s4_pairs_and_solve_m3 | 3 | 32 | 73/292 | 0.25 [0.204, 0.303] | 4 | 2 | 7.50 | 128 | 363 | 1.36e+03 | 0.335 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m2_negfold_walk_balanced | 2 | 31 | 68/65196 | 0.00104 [8.23e-04, 0.00132] | 959 | 9.91 | 10.00 | 2.97e+04 | 1.39e+03 | 18 | 9.56e-04 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m2_negfold_walk | 2 | 61 | 106/34768 | 0.00305 [0.00252, 0.00369] | 328 | 8.36 | 10.00 | 2.00e+04 | 1.39e+03 | 18.4 | 0.00362 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m3_negfold_walk | 3 | 61 | 174/1429 | 0.122 [0.106, 0.14] | 8.21 | 3.04 | 10.00 | 501 | 1.39e+03 | 47.8 | 0.148 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m3_negfold | 3 | 61 | 173/1220 | 0.142 [0.123, 0.163] | 7.05 | 2.82 | 10.00 | 430 | 1.39e+03 | 57 | 0.148 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m3 | 3 | 61 | 173/1220 | 0.142 [0.123, 0.163] | 7.05 | 2.82 | 10.00 | 430 | 1.39e+03 | 59.7 | 0.148 | no |
| B | icv1-f2m21-t2591-de54d72e | mitm_m2_negfold | 2 | 61 | 109/30448 | 0.00358 [0.00297, 0.00432] | 279 | 8.13 | 10.00 | 1.70e+04 | 1.39e+03 | 411 | 0.00362 | no |
| B | icv1-f2m21-t2591-de54d72e | semaev_s4_pairs_and_solve_m3 | 3 | 61 | 173/1223 | 0.141 [0.123, 0.162] | 7.07 | 2.82 | 10.00 | 431 | 1.39e+03 | 6.28e+03 | 0.148 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m2_negfold_walk_balanced | 2 | 67 | 121/97364 | 0.00124 [0.00104, 0.00148] | 805 | 9.65 | 10.50 | 5.39e+04 | 1.71e+03 | 23 | 0.00118 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m2_negfold_walk | 2 | 137 | 255/55404 | 0.0046 [0.00407, 0.0052] | 217 | 7.76 | 10.50 | 2.98e+04 | 1.71e+03 | 32.1 | 0.00454 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m3_negfold_walk | 3 | 137 | 389/1158 | 0.336 [0.309, 0.364] | 2.98 | 1.57 | 10.50 | 408 | 1.71e+03 | 67.1 | 0.414 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m3_negfold | 3 | 137 | 393/1095 | 0.359 [0.331, 0.388] | 2.79 | 1.48 | 10.50 | 382 | 1.71e+03 | 75.1 | 0.414 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m3 | 3 | 137 | 393/1095 | 0.359 [0.331, 0.388] | 2.79 | 1.48 | 10.50 | 382 | 1.71e+03 | 86.1 | 0.414 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | mitm_m2_negfold | 2 | 137 | 216/49541 | 0.00436 [0.00382, 0.00498] | 229 | 7.84 | 10.50 | 3.14e+04 | 1.71e+03 | 580 | 0.00454 | no |
| B | icv1-f2m24-tm3047-2d0c0e8c | semaev_s4_pairs_and_solve_m3 | 3 | 137 | 393/1096 | 0.359 [0.331, 0.387] | 2.79 | 1.48 | 10.50 | 382 | 1.71e+03 | 1.55e+04 | 0.414 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m2_negfold_walk_balanced | 2 | 127 | 119/461603 | 2.58e-04 [2.15e-04, 3.08e-04] | 3.88e+03 | 11.9 | 12.21 | 4.93e+05 | 4.57e+03 | 38.2 | 2.49e-04 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m2_negfold_walk | 2 | 263 | 271/258398 | 0.00105 [9.31e-04, 0.00118] | 953 | 9.9 | 12.21 | 2.51e+05 | 4.57e+03 | 43.1 | 0.00104 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m3_negfold_walk | 3 | 263 | 722/4445 | 0.162 [0.152, 0.174] | 6.16 | 2.62 | 12.21 | 1.62e+03 | 4.57e+03 | 175 | 0.182 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m3_negfold | 3 | 263 | 735/4493 | 0.164 [0.153, 0.175] | 6.11 | 2.61 | 12.21 | 1.61e+03 | 4.57e+03 | 198 | 0.182 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m3 | 3 | 263 | 735/4493 | 0.164 [0.153, 0.175] | 6.11 | 2.61 | 12.21 | 1.61e+03 | 4.57e+03 | 213 | 0.182 | no |
| B | icv1-f2m27-t12543-569dca8b | mitm_m2_negfold | 2 | 263 | 367/338337 | 0.00108 [9.79e-04, 0.0012] | 922 | 9.85 | 12.21 | 2.42e+05 | 4.57e+03 | 1.7e+03 | 0.00104 | no |
| B | icv1-f2m27-t12543-569dca8b | semaev_s4_pairs_and_solve_m3 | 3 | 263 | 735/4498 | 0.163 [0.153, 0.174] | 6.12 | 2.61 | 12.21 | 1.61e+03 | 4.57e+03 | 1.19e+05 | 0.182 | no |
| A | icv1-f2m47-t22705043-f4e44623 | koblitz_one_target | 3 | 56 | 64/276 | 0.232 [0.186, 0.285] | 4.31 | 2.11 | 18.32 | 242 | 3.33e+05 | 4.08 | 0.228 | no |
| A | icv1-f2m57-tm747311035-c1f545af | koblitz_one_target | 3 | 64 | 64/707938 | 9.04e-05 [7.08e-05, 1.15e-04] | 1.11e+04 | 13.4 | 19.00 | 7.08e+05 | 4.85e+05 | 4.73 | 9.67e-05 | no |
| A | icv1-f2m41-tm2308219-7f48b14a | koblitz_one_target | 3 | 80 | 64/1818356 | 3.52e-05 [2.76e-05, 4.49e-05] | 2.84e+04 | 14.8 | 19.50 | 2.27e+06 | 5.41e+05 | 6.14 | 3.91e-05 | no |
| A | icv1-f2m53-tm56619371-dac20a85 | koblitz_one_target | 3 | 264 | 64/3608605 | 1.77e-05 [1.39e-05, 2.26e-05] | 5.64e+04 | 15.8 | 22.13 | 1.49e+07 | 2.72e+06 | 7.46 | 1.86e-05 | no |
| A | icv1-f2m59-tm943548413-98844ecc | koblitz_one_target | 3 | 256 | 64/3273984 | 1.95e-05 [1.53e-05, 2.50e-05] | 5.12e+04 | 15.6 | 22.26 | 1.31e+07 | 3.12e+06 | 6.83 | 1.81e-05 | no |
| A | icv1-f2m61-t158598901-ab42b6c5 | koblitz_one_target | 3 | 320 | 64/14004725 | 4.57e-06 [3.58e-06, 5.84e-06] | 2.19e+05 | 17.7 | 23.61 | 7.00e+07 | 6.77e+06 | 11.1 | 4.68e-06 | no |
| C | icv1-f2m19-tm797-9c54981b | koblitz_collection_m3_aimed | 3 | 8 | 15/16 | 0.938 [0.717, 0.989] | 1.07 | 0.0931 | 9.00 | 8.53 | 167 | 14.9 | 1 | no |
| C | icv1-f2m19-tm797-9c54981b | koblitz_collection_m3_aimed#descent | 3 | 8 | 32/262 | 0.122 [0.0879, 0.167] | 8.19 | 3.03 | 9.00 | 65.5 | 167 | 14.9 | 0.177 | no |
| C | icv1-f2m23-tm5197-1f85e9e1 | koblitz_collection_m3_aimed | 3 | 8 | 11/48 | 0.229 [0.133, 0.365] | 4.36 | 2.13 | 11.00 | 34.9 | 420 | 6.99 | 1 | no |
| C | icv1-f2m23-tm5197-1f85e9e1 | koblitz_collection_m3_aimed#descent | 3 | 8 | 32/3375 | 0.00948 [0.00672, 0.0134] | 105 | 6.72 | 11.00 | 844 | 420 | 6.99 | 0.0162 | no |
| C | icv1-f2m45-tm6236725-40939294 | koblitz_collection_m3_aimed | 3 | 8 | 8/32 | 0.25 [0.133, 0.421] | 4 | 2 | 12.40 | 32 | 644 | 7.19 | 1 | no |
| C | icv1-f2m45-tm6236725-40939294 | koblitz_collection_m3_aimed#descent | 3 | 8 | 32/5145 | 0.00622 [0.00441, 0.00877] | 161 | 7.33 | 12.40 | 1.29e+03 | 644 | 7.19 | 0.00889 | no |
| C | icv1-f2m37-tm534059-32aad96b | koblitz_collection_m3_aimed | 3 | 8 | 8/684 | 0.0117 [0.00594, 0.0229] | 85.5 | 6.42 | 13.89 | 684 | 1.4e+03 | 5.26 | 0.151 | no |
| C | icv1-f2m37-tm534059-32aad96b | koblitz_collection_m3_aimed#descent | 3 | 8 | 32/51820 | 6.18e-04 [4.37e-04, 8.72e-04] | 1.62e+03 | 10.7 | 13.89 | 1.30e+04 | 1.4e+03 | 5.26 | 7.62e-04 | no |
| C | icv1-f2m43-tm998717-e2e742b0 | koblitz_collection_m3_aimed | 3 | 16 | 16/2280 | 0.00702 [0.00432, 0.0114] | 142 | 7.15 | 16.05 | 2.28e+03 | 4.54e+03 | 4.88 | 0.0939 | no |
| C | icv1-f2m43-tm998717-e2e742b0 | koblitz_collection_m3_aimed#descent | 3 | 16 | 32/163677 | 1.96e-04 [1.38e-04, 2.76e-04] | 5.11e+03 | 12.3 | 16.05 | 8.18e+04 | 4.54e+03 | 4.88 | 2.04e-04 | no |
| C | icv1-f2m47-t22705043-f4e44623 | koblitz_collection_m3_aimed | 3 | 56 | 56/2460 | 0.0228 [0.0176, 0.0294] | 43.9 | 5.46 | 18.32 | 2.46e+03 | 1.97e+04 | 3.89 | 0.227 | no |
| C | icv1-f2m47-t22705043-f4e44623 | koblitz_collection_m3_aimed#descent | 3 | 56 | 32/164 | 0.195 [0.142, 0.262] | 5.12 | 2.36 | 18.32 | 287 | 1.97e+04 | 3.89 | 0.227 | no |
| C | icv1-f2m41-tm2308219-7f48b14a | koblitz_collection_m3_aimed | 3 | 80 | 86/9968 | 0.00863 [0.00699, 0.0106] | 116 | 6.86 | 19.50 | 9.27e+03 | 4.94e+04 | 3.62 | 0.0856 | no |
| C | icv1-f2m41-tm2308219-7f48b14a | koblitz_collection_m3_aimed#descent | 3 | 80 | 32/772286 | 4.14e-05 [2.94e-05, 5.85e-05] | 2.41e+04 | 14.6 | 19.50 | 1.93e+06 | 4.94e+04 | 3.62 | 3.91e-05 | no |
| C | icv1-f2m53-tm56619371-dac20a85 | koblitz_collection_m3_aimed | 3 | 264 | 267/16224 | 0.0165 [0.0146, 0.0185] | 60.8 | 5.93 | 22.13 | 1.60e+04 | 2.34e+05 | 5.11 | 0.173 | no |
| C | icv1-f2m53-tm56619371-dac20a85 | koblitz_collection_m3_aimed#descent | 3 | 264 | 32/1498526 | 2.14e-05 [1.51e-05, 3.01e-05] | 4.68e+04 | 15.5 | 22.13 | 1.24e+07 | 2.34e+05 | 5.11 | 1.86e-05 | no |
| C | icv1-f2m61-t158598901-ab42b6c5 | koblitz_collection_m3_aimed | 3 | 320 | 336/66576 | 0.00505 [0.00454, 0.00561] | 198 | 7.63 | 23.61 | 6.34e+04 | 6.77e+05 | 9.2 | 0.0609 | no |
| C | icv1-f2m61-t158598901-ab42b6c5 | koblitz_collection_m3_aimed#descent | 3 | 320 | 32/6215802 | 5.15e-06 [3.65e-06, 7.27e-06] | 1.94e+05 | 17.6 | 23.61 | 6.22e+07 | 6.77e+05 | 9.2 | 4.68e-06 | no |

## Algebraic m = 2 linear ladder (model delta; no relation counts in the records)

| n | a | d | log2 r | log2 trials/solve | delta_model = 2^(2d-n-2) | log2 1/delta | log2 sqrt r | flag |
|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| 13 | 0 | 4 | 10.97 | 9.21 | 0.00781 | 7.0 | 5.48 | yes |
| 17 | 1 | 6 | 16.00 | 11.66 | 0.00781 | 7.0 | 8.00 | no |
| 19 | 0 | 6 | 17.00 | 13.49 | 0.00195 | 9.0 | 8.50 | yes |
| 19 | 1 | 6 | 18.00 | 13.56 | 0.00195 | 9.0 | 9.00 | no |
| 23 | 0 | 8 | 21.00 | 15.35 | 0.00195 | 9.0 | 10.50 | no |
| 23 | 1 | 8 | 22.00 | 15.58 | 0.00195 | 9.0 | 11.00 | no |
| 41 | 0 | 14 | 39.00 | 27.44 | 3.05e-05 | 15.0 | 19.50 | no |

## Rows and sections lacking the records needed

- `algebraic_ladder (research/ic_m2_linear_ladder_20261024/fit.json)` (linear m=2 IC): records give trials per solve but no relation count; delta shown is the report's model 2^(2d-n-2), not a measurement
- `f4_fp_ic_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `jv_cover_linear_stage_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `postgb_linear_stage_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `quartic_polynomial_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `quartic_thin_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `quartic_dense_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `ghs_weak_n4_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `ghs_weak_relstage_component` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `conductor_gap_count_diagnostic` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `f6_small_cold_diagnostic` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `native_tournament_pilot` ((component/diagnostic section)): relation counts without a sampled-target denominator in leaderboard.json; no table A-C row; not censused
- `n83_image_closed_degree2_diagnostic` (image-closed fiber): useful_relation_probability = 0 recorded (structural rejection): delta = 0, 1/delta = inf > sqrt(r); trivially flagged, no sampled denominator

## Flags from the exact ceiling (no sampling)

delta_exact_upper = round-5 `decomposition_probability_ceiling_exact` + sum_{j<m} C(B+j-1,j)/r (B = signed base points). A = generic automorphisms.

| curve | arm | delta_exact_upper | 1/delta | sqrt r | sqrt(r/A) | flag | flag, sqrt(r/A) | flag, 1/(A delta) |
|:--|:--|--:|--:|--:|--:|:--|:--|:--|
| icv1-f2m15-t131-ed7256f0 | mitm_m2_negfold_walk_balanced | 0.00435 | 230 | 128 | 90.3 | True | True | True |
| icv1-f2m18-t393-d2c04152 | mitm_m2_negfold_walk_balanced | 0.00523 | 191 | 181 | 128 | True | True | False |

Summary: 131 arm-rows censused; flagged (point) 2; flagged (robust Wilson) 2; flagged (exact ceiling, no sampling) 2.
