#!/usr/bin/env bash
# A small set spanning the two old lengths and both first passing caps.
set -euo pipefail
src=$1
dest=$2
mkdir -p "$dest"
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for id in 4 5 7 8; do
    awk -F'\t' 'FNR==1 || !seen[$5,$6]++ || ($3==0 && !one++) ||
        ($7>0 && !tie[$6]++) || ($1==163 && $2==556) ||
        ($1==710 && $2==4616) || ($1==1 && $2==305) ||
        ($1==1419 && $2==2826) || ($1==655 && $2==459) {print FNR}' "$src/lookup-$id.tsv" > "$tmp"
    for name in lookup ties; do
        awk 'NR==FNR {rows[$1]=1;next} FNR in rows' "$tmp" "$src/$name-$id.tsv" > "$dest/$name-$id.tsv"
    done
    awk -F'\t' 'NR==FNR {
        if(FNR>1){n=split($8,w,",");for(i=1;i<=n;i++){
            j=w[i]+0;if(j<0)j=-j;need[j]=1;if(j<=272)need[273-j]=1
        }}
        next
    } FNR==1 || $1 in need' "$dest/lookup-$id.tsv" "$src/catalog-$id.tsv" > "$dest/catalog-$id.tsv"
done
