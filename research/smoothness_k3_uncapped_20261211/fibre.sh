#!/usr/bin/env bash
# Read one complete fibre. Records at or below 18 come from the pinned census.
set -euo pipefail
export LC_ALL=C
dir=${1:?usage: bash fibre.sh EXPORT_DIR ID S}
id=${2:?fixture ID}
s=${3:?base parameter}
case $id in
    4|8) p=8191 ;;
    5) p=1021 ;;
    7) p=4093 ;;
    *) echo "Choose fixture 4, 5, 7 or 8." >&2; exit 2 ;;
esac
"$dir/read-base" "$dir/base" "$id" "$s" |
awk -v s="$s" -v p="$p" 'BEGIN {FS=OFS="\t"}
    NR==FNR { if ($1==s) {y[$2]=$3;h[$2]=$4;l[$2]=$6;label[$2]=$7;pure[$2]=$9} next }
    FNR==1 {print "x","y","height","length","pure","label";next}
    $3=="outside-L" {print $1,$2,"outside","-","-","-";next}
    $3!=">18" {print $1,$2,$3,$4,$5,$8;next}
    {
        x=$1
        if (!(x in h) || ($2!=y[x] && $2+y[x]!=p)) exit 3
        sign=($2==y[x]?1:-1)
        n=split(label[x],a,",");v=sign*a[1]
        for(i=2;i<=n;i++) v=v "," sign*a[i]
        print x,$2,h[x],l[x],pure[x],v
    }' "$dir/new-$id.tsv" -
