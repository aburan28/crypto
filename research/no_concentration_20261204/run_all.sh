#!/bin/zsh
# Reproduction driver for research/no_concentration_20261204 (from the worktree root).
#   cargo build --release -p hashed-ecdl-tensor --bin nocon
#   zsh research/no_concentration_20261204/run_all.sh
# Total wall time ~20 min on 14 cores (Apple M4 Pro).
set -e
N=./target/release/nocon
O=research/no_concentration_20261204/out
T=${THREADS:-14}
mkdir -p $O
# primes used
$N primes --bits 12,16,20,24,31,40,61 --kinds 0,1,2,3 > $O/primes.json
# Task 2: prescribed grid (random cubes, random Z, random c; exact enumeration)
$N grid --bits 12,16,20,24,31,40 --kinds 0,1,2 --ds 10,14,18,22 --ells 1,2,4,6,8 \
    --cubes 256 --seed 1 --threads $T --topk 40 --out $O/grid.json
$N grid --bits 61 --kinds 2 --ds 10,14,18,22 --ells 1,2,4,6,8 \
    --cubes 256 --seed 1 --threads $T --topk 40 --out $O/grid_b61.json
# Task 3: grid-aligned stress (Mersenne / near-Mersenne; fills random | zeros | ones)
$N stress --bits 31 --kinds 0,1,2 --ds 10,14,18,22 --ells 1,2,4,6,8 --max-pairs 120 \
    --seed 7 --threads $T --topk 40 --out $O/stress_b31.json
$N stress --bits 40 --kinds 0,1 --ds 10,14,18,22 --ells 1,2,4,6,8 --max-pairs 120 \
    --seed 7 --threads $T --topk 40 --out $O/stress_b40.json
$N stress --bits 61 --kinds 2 --ds 10,14,18,22 --ells 1,2,4,6,8 --max-pairs 120 \
    --seed 7 --threads $T --topk 40 --out $O/stress_b61.json
# Named adversarial families + rotation sweep (exact up to d=30, Monte-Carlo lower bound above)
$N families --bits 12,16,20,24,31,40,61 --kinds 0,1,2 --seed 3 --threads $T \
    --exact-max-d 30 --mc-n 4194304 --topk 40 --out $O/families.json
# Balanced regime d − ℓ = ⌊b/2⌋ (the regime the rectangle bound uses): exact / Monte-Carlo
$N balanced --bits 12,16,20,24,31 --kinds 0,1,2 --cubes 32 --seed 11 --threads $T \
    --exact-max-d 26 --mc-n 4194304 --topk 40 --out $O/balanced_exact.json
$N balanced --bits 40,61 --kinds 0,1,2 --cubes 64 --seed 11 --threads $T \
    --exact-max-d 0 --mc-n 1048576 --topk 40 --out $O/balanced_mc.json
# Targeted small-x cubes (residual family of the random grid)
$N smallx --bits 12,16,20,24,31,40,61 --kinds 0,1,2 --ds 14,18,22 --ell 8 --cubes 48 --nz 8 \
    --seed 23 --threads $T --exact-max-d 24 --mc-n 4194304 --topk 12 --out $O/smallx.json
# Python: NEQ min-split rank (bonus) + tables
python3 research/no_concentration_20261204/neq_min_rank.py
python3 research/no_concentration_20261204/analyze.py
echo "run_all: done"
