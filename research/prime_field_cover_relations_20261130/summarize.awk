BEGIN {FS=","}
NR==1 {next}
$6=="direct-full" { full++; next }
$7==0 {
  key=$1 FS $2 FS $3 FS $6
  k=$6
  candidate[key]=$17
  size[key]=$5
  arm[key]=k
  count[k]++
  candidate_sum[k]+=$17
  pair_sum[k]+=$9
  aux[k]+=$10
  lookups[k]+=$11
  witness[k]+=$12
  rows[k]+=$15
  ver[k]+=$16
  full_rank[k]+=($17==$5-1)
  next
}
{
  key=$1 FS $2 FS $3 FS $6
  ranks[key,$7]=$17
  direct_verify[$6]+=$16
  if ($17>candidate[key]) direct_wins[$6]++
  if ($17==candidate[key]) direct_ties[$6]++
  if ($17<candidate[key]) direct_losses[$6]++
}
END {
  if (full!=32) exit 2
  print "arm,cells,source_pair_adds,aux_adds,lookups,lift_witnesses,verified_rows,verify_adds,rank,full,beats_median,ties_median,loses_median,median_direct_rank_sum,median_direct_full,beats_direct_samples,ties_direct_samples,loses_direct_samples,direct_verify_adds_sum_8"
  for (key in candidate) {
    k=arm[key]
    for (j=1;j<=8;j++) {
      x=ranks[key,j]
      t=j-1
      while (t>0 && v[t]>x) { v[t+1]=v[t];t-- }
      v[t+1]=x
    }
    delta=2*candidate[key]-v[4]-v[5]
    beats[k]+=(delta>0)
    ties[k]+=(delta==0)
    losses[k]+=(delta<0)
    direct_med[k]+=(v[4]+v[5])/2
    direct_full[k]+=(v[4]==size[key]-1)
  }
  for (k in count) {
    if (count[k]!=32) exit 2
    printf "%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.1f,%d,%d,%d,%d,%d\n", k,count[k],pair_sum[k],aux[k],lookups[k],witness[k],rows[k],ver[k],candidate_sum[k],full_rank[k],beats[k],ties[k],losses[k],direct_med[k],direct_full[k],direct_losses[k],direct_ties[k],direct_wins[k],direct_verify[k]
  }
}
