# Commands that produced the files in this directory (run from out/)
+ p25 info --k {17,19,31,61} > info-k*.json
+ ../native/target/release/p25 gate --out gate.json
+ ../native/target/release/p25 yield --k 17 --base root --n 102 --targets 400 --seed 1 --deterministic --out k17-n102-root-proj.json
+ ../native/target/release/p25 yield --k 17 --base random --b 53 --targets 400 --seed 1 --base-seed 101 --deterministic --out k17-n102-random101-proj.json
+ ../native/target/release/p25 yield --k 17 --base random --b 53 --targets 400 --seed 1 --base-seed 102 --deterministic --out k17-n102-random102-proj.json
+ ../native/target/release/p25 yield --k 17 --base random --b 53 --targets 400 --seed 1 --base-seed 103 --deterministic --out k17-n102-random103-proj.json
+ ../native/target/release/p25 yield --k 17 --base random --b 53 --targets 400 --seed 1 --base-seed 104 --deterministic --out k17-n102-random104-proj.json
+ ../native/target/release/p25 yield --k 17 --base random --b 53 --targets 400 --seed 1 --base-seed 105 --deterministic --out k17-n102-random105-proj.json
+ ../native/target/release/p25 yield --k 17 --base ap --b 53 --targets 400 --seed 1 --base-seed 101 --deterministic --out k17-n102-ap-proj.json
+ ../native/target/release/p25 planted --k 17 --base root --n 102 --count 16 --seed 3 --deterministic --out k17-n102-planted-proj.json
+ ../native/target/release/p25 yield --k 17 --base root --n 102 --targets 400 --seed 1 --no-project --deterministic --out k17-n102-root-full.json
+ ../native/target/release/p25 yield --k 17 --base random --b 54 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k17-n102-random101-full.json
+ ../native/target/release/p25 yield --k 17 --base random --b 54 --targets 400 --seed 1 --base-seed 102 --no-project --deterministic --out k17-n102-random102-full.json
+ ../native/target/release/p25 yield --k 17 --base random --b 54 --targets 400 --seed 1 --base-seed 103 --no-project --deterministic --out k17-n102-random103-full.json
+ ../native/target/release/p25 yield --k 17 --base random --b 54 --targets 400 --seed 1 --base-seed 104 --no-project --deterministic --out k17-n102-random104-full.json
+ ../native/target/release/p25 yield --k 17 --base random --b 54 --targets 400 --seed 1 --base-seed 105 --no-project --deterministic --out k17-n102-random105-full.json
+ ../native/target/release/p25 yield --k 17 --base ap --b 54 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k17-n102-ap-full.json
+ ../native/target/release/p25 planted --k 17 --base root --n 102 --count 16 --seed 3 --no-project --deterministic --out k17-n102-planted-full.json
+ ../native/target/release/p25 solve --k 17 --base root --n 102 --seed 5 --extra 16 --deterministic --out k17-n102-solve.json
+ ../native/target/release/p25 yield --k 19 --base root --n 171 --targets 400 --seed 1 --no-project --deterministic --out k19-n171-root-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 79 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k19-n171-random101-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 79 --targets 400 --seed 1 --base-seed 102 --no-project --deterministic --out k19-n171-random102-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 79 --targets 400 --seed 1 --base-seed 103 --no-project --deterministic --out k19-n171-random103-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 79 --targets 400 --seed 1 --base-seed 104 --no-project --deterministic --out k19-n171-random104-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 79 --targets 400 --seed 1 --base-seed 105 --no-project --deterministic --out k19-n171-random105-full.json
+ ../native/target/release/p25 yield --k 19 --base ap --b 79 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k19-n171-ap-full.json
+ ../native/target/release/p25 planted --k 19 --base root --n 171 --count 16 --seed 3 --no-project --deterministic --out k19-n171-planted-full.json
+ ../native/target/release/p25 solve --k 19 --base root --n 171 --seed 5 --extra 16 --deterministic --out k19-n171-solve.json
+ ../native/target/release/p25 yield --k 19 --base root --n 342 --targets 400 --seed 1 --no-project --deterministic --out k19-n342-root-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 178 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k19-n342-random101-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 178 --targets 400 --seed 1 --base-seed 102 --no-project --deterministic --out k19-n342-random102-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 178 --targets 400 --seed 1 --base-seed 103 --no-project --deterministic --out k19-n342-random103-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 178 --targets 400 --seed 1 --base-seed 104 --no-project --deterministic --out k19-n342-random104-full.json
+ ../native/target/release/p25 yield --k 19 --base random --b 178 --targets 400 --seed 1 --base-seed 105 --no-project --deterministic --out k19-n342-random105-full.json
+ ../native/target/release/p25 yield --k 19 --base ap --b 178 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k19-n342-ap-full.json
+ ../native/target/release/p25 planted --k 19 --base root --n 342 --count 16 --seed 3 --no-project --deterministic --out k19-n342-planted-full.json
+ ../native/target/release/p25 solve --k 19 --base root --n 342 --seed 5 --extra 16 --deterministic --out k19-n342-solve.json
+ ../native/target/release/p25 yield --k 31 --base root --n 231 --targets 20000 --seed 1 --no-project --deterministic --out k31-n231-root-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 20000 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n231-random101-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 20000 --seed 1 --base-seed 102 --no-project --deterministic --out k31-n231-random102-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 20000 --seed 1 --base-seed 103 --no-project --deterministic --out k31-n231-random103-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 20000 --seed 1 --base-seed 104 --no-project --deterministic --out k31-n231-random104-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 20000 --seed 1 --base-seed 105 --no-project --deterministic --out k31-n231-random105-full.json
+ ../native/target/release/p25 yield --k 31 --base ap --b 98 --targets 20000 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n231-ap-full.json
+ ../native/target/release/p25 planted --k 31 --base root --n 231 --count 16 --seed 3 --no-project --deterministic --out k31-n231-planted-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 231 --seed 5 --extra 16 --deterministic --out k31-n231-solve.json
+ ../native/target/release/p25 yield --k 31 --base root --n 462 --targets 4000 --seed 1 --no-project --deterministic --out k31-n462-root-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 4000 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n462-random101-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 4000 --seed 1 --base-seed 102 --no-project --deterministic --out k31-n462-random102-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 4000 --seed 1 --base-seed 103 --no-project --deterministic --out k31-n462-random103-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 4000 --seed 1 --base-seed 104 --no-project --deterministic --out k31-n462-random104-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 4000 --seed 1 --base-seed 105 --no-project --deterministic --out k31-n462-random105-full.json
+ ../native/target/release/p25 yield --k 31 --base ap --b 229 --targets 4000 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n462-ap-full.json
+ ../native/target/release/p25 planted --k 31 --base root --n 462 --count 16 --seed 3 --no-project --deterministic --out k31-n462-planted-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 462 --seed 5 --extra 16 --deterministic --out k31-n462-solve.json
+ ../native/target/release/p25 yield --k 31 --base root --n 1023 --targets 400 --seed 1 --no-project --deterministic --out k31-n1023-root-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 483 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n1023-random101-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 483 --targets 400 --seed 1 --base-seed 102 --no-project --deterministic --out k31-n1023-random102-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 483 --targets 400 --seed 1 --base-seed 103 --no-project --deterministic --out k31-n1023-random103-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 483 --targets 400 --seed 1 --base-seed 104 --no-project --deterministic --out k31-n1023-random104-full.json
+ ../native/target/release/p25 yield --k 31 --base random --b 483 --targets 400 --seed 1 --base-seed 105 --no-project --deterministic --out k31-n1023-random105-full.json
+ ../native/target/release/p25 yield --k 31 --base ap --b 483 --targets 400 --seed 1 --base-seed 101 --no-project --deterministic --out k31-n1023-ap-full.json
+ ../native/target/release/p25 planted --k 31 --base root --n 1023 --count 16 --seed 3 --no-project --deterministic --out k31-n1023-planted-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 1023 --seed 5 --extra 16 --deterministic --out k31-n1023-solve.json
# AMENDMENT2: one relation per target
+ ../native/target/release/p25 solve --k 17 --base root --n 102 --seed 5 --extra 16 --one-per-target --deterministic --out k17-n102-solve1-proj.json
+ ../native/target/release/p25 solve --k 17 --base root --n 102 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k17-n102-solve1-full.json
+ ../native/target/release/p25 solve --k 19 --base root --n 171 --seed 5 --extra 16 --one-per-target --deterministic --out k19-n171-solve1-proj.json
+ ../native/target/release/p25 solve --k 19 --base root --n 171 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k19-n171-solve1-full.json
+ ../native/target/release/p25 solve --k 19 --base root --n 342 --seed 5 --extra 16 --one-per-target --deterministic --out k19-n342-solve1-proj.json
+ ../native/target/release/p25 solve --k 19 --base root --n 342 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k19-n342-solve1-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 231 --seed 5 --extra 16 --one-per-target --deterministic --out k31-n231-solve1-proj.json
+ ../native/target/release/p25 solve --k 31 --base root --n 231 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k31-n231-solve1-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 462 --seed 5 --extra 16 --one-per-target --deterministic --out k31-n462-solve1-proj.json
+ ../native/target/release/p25 solve --k 31 --base root --n 462 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k31-n462-solve1-full.json
+ ../native/target/release/p25 solve --k 31 --base root --n 1023 --seed 5 --extra 16 --one-per-target --deterministic --out k31-n1023-solve1-proj.json
# AMENDMENT3: confirmatory root-vs-random and E40 planted controls
+ ../native/target/release/p25 yield --k 31 --base root --n 231 --targets 100000 --seed 21 --no-project --threads 4 --deterministic --out confirm/k31-n231-root.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 201 --no-project --threads 4 --deterministic --out confirm/k31-n231-random201.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 202 --no-project --threads 4 --deterministic --out confirm/k31-n231-random202.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 203 --no-project --threads 4 --deterministic --out confirm/k31-n231-random203.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 204 --no-project --threads 4 --deterministic --out confirm/k31-n231-random204.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 205 --no-project --threads 4 --deterministic --out confirm/k31-n231-random205.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 206 --no-project --threads 4 --deterministic --out confirm/k31-n231-random206.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 207 --no-project --threads 4 --deterministic --out confirm/k31-n231-random207.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 208 --no-project --threads 4 --deterministic --out confirm/k31-n231-random208.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 209 --no-project --threads 4 --deterministic --out confirm/k31-n231-random209.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 210 --no-project --threads 4 --deterministic --out confirm/k31-n231-random210.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 211 --no-project --threads 4 --deterministic --out confirm/k31-n231-random211.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 212 --no-project --threads 4 --deterministic --out confirm/k31-n231-random212.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 213 --no-project --threads 4 --deterministic --out confirm/k31-n231-random213.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 214 --no-project --threads 4 --deterministic --out confirm/k31-n231-random214.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 215 --no-project --threads 4 --deterministic --out confirm/k31-n231-random215.json
+ ../native/target/release/p25 yield --k 31 --base random --b 98 --targets 100000 --seed 21 --base-seed 216 --no-project --threads 4 --deterministic --out confirm/k31-n231-random216.json
+ ../native/target/release/p25 yield --k 31 --base root --n 462 --targets 20000 --seed 21 --no-project --threads 4 --deterministic --out confirm/k31-n462-root.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 201 --no-project --threads 4 --deterministic --out confirm/k31-n462-random201.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 202 --no-project --threads 4 --deterministic --out confirm/k31-n462-random202.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 203 --no-project --threads 4 --deterministic --out confirm/k31-n462-random203.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 204 --no-project --threads 4 --deterministic --out confirm/k31-n462-random204.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 205 --no-project --threads 4 --deterministic --out confirm/k31-n462-random205.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 206 --no-project --threads 4 --deterministic --out confirm/k31-n462-random206.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 207 --no-project --threads 4 --deterministic --out confirm/k31-n462-random207.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 208 --no-project --threads 4 --deterministic --out confirm/k31-n462-random208.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 209 --no-project --threads 4 --deterministic --out confirm/k31-n462-random209.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 210 --no-project --threads 4 --deterministic --out confirm/k31-n462-random210.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 211 --no-project --threads 4 --deterministic --out confirm/k31-n462-random211.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 212 --no-project --threads 4 --deterministic --out confirm/k31-n462-random212.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 213 --no-project --threads 4 --deterministic --out confirm/k31-n462-random213.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 214 --no-project --threads 4 --deterministic --out confirm/k31-n462-random214.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 215 --no-project --threads 4 --deterministic --out confirm/k31-n462-random215.json
+ ../native/target/release/p25 yield --k 31 --base random --b 229 --targets 20000 --seed 21 --base-seed 216 --no-project --threads 4 --deterministic --out confirm/k31-n462-random216.json
+ ../native/target/release/p25 planted --k 61 --base root --n 4950 --count 16 --seed 3 --deterministic --out e40-planted-n4950.json
+ ../native/target/release/p25 planted --k 61 --base root --n 12810 --count 16 --seed 3 --deterministic --out e40-planted-n12810.json
# stopped k31-n1023-solve1-proj after 22 min wall (saturated: ~1.78e6 decompositions per target in the r=20261 subgroup); not completed, not reported
+ ../native/target/release/p25 solve --k 31 --base root --n 1023 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k31-n1023-solve1-full.json
+ ../native/target/release/p25 yield --k 61 --base root --n 4950 --targets 100000000 --seed 11 --threads 4 --max-seconds 3600 --out e40-n4950.json
+ ../native/target/release/p25 yield --k 61 --base root --n 12810 --targets 100000000 --seed 12 --threads 4 --max-seconds 3600 --out e40-n12810.json
# 10:08Z: the first attempt of the n=12810 run was killed by the session's 2-hour background-task limit seconds before completion (both E40 runs shared one wrapper); no record was written; the identical command was rerun alone
+ ../native/target/release/p25 yield --k 61 --base root --n 12810 --targets 100000000 --seed 12 --threads 4 --max-seconds 3600 --out e40-n12810.json
