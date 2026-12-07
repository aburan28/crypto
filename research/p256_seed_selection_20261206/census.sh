#!/usr/bin/env bash
# Census of the X9.62 candidate stream for one NIST prime-curve run.
#
#   bash census.sh <srand48> <last-candidate> <p-hex> [jobs]
#
# Emits the stream with `p256_seed_selection`, keeps the candidates whose b^2
# is a square, counts both orders with PARI `ellcard` (the point-counting
# reference in AGENTS.md section 15), and writes
#   /tmp/p256_census.txt          i, isprime(#E), isprime(twist), #E
#
# P-256:  census.sh 871696354 1842 ffffffff00000001000000000000000000000000ffffffffffffffffffffffff
# P-192:  census.sh 863966734 139  fffffffffffffffffffffffffffffffeffffffffffffffff
# P-224:  census.sh 891607927 7026 ffffffffffffffffffffffffffffffff000000000000000000000001
set -euo pipefail

T=${1:?srand48 argument}
N=${2:?last candidate index}
P=${3:?prime p in hex}
JOBS=${4:-8}
WORK=$(mktemp -d)
BIN=${BIN:-target/release/p256_seed_selection}

"$BIN" table "$T" "$N" "$P" > "$WORK/stream.tsv"
awk -F'\t' '$6==1 {printf "f(%s,0x%s);\n", $1, $4}' "$WORK/stream.tsv" > "$WORK/calls.txt"
LINES=$(( ($(wc -l < "$WORK/calls.txt") + JOBS - 1) / JOBS ))
split -l "$LINES" "$WORK/calls.txt" "$WORK/chunk_"
printf 'default(parisize, 900000000);\np=%s; a=-3;\nf(i,b)={my(n=ellcard(ellinit([a,b],p)),m=2*p+2-n);print(i,"\\t",isprime(n),"\\t",isprime(m),"\\t",n);};\n' "0x$P" > "$WORK/hdr.gp"
for c in "$WORK"/chunk_*; do
    cat "$WORK/hdr.gp" "$c" > "$c.gp"
    gp -q "$c.gp" > "$c.out" 2>&1 &
done
wait
cat "$WORK"/chunk_*.out | awk -F'\t' 'NF==4' | sort -t$'\t' -k1,1n -u > /tmp/p256_census.txt
echo "candidates with square b^2: $(wc -l < "$WORK/calls.txt")"
echo "prime order:               $(awk -F'\t' '$2==1' /tmp/p256_census.txt | wc -l)"
echo "prime twist order:         $(awk -F'\t' '$3==1' /tmp/p256_census.txt | wc -l)"
