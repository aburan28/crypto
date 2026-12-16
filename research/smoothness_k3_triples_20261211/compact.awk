# Keep class prices and the witnesses on the combined Pareto frontier.
BEGIN { FS=OFS="\t" }
function costs(field,    n,i,a,r,w) {
    if(field=="-") return field
    n=split(field,a,";")
    for(i=1;i<=n;i++) {
        split(a[i],w,",")
        r=r (i>1?";":"") w[1] "," w[2]
    }
    return r
}
NR==1 { $5="mixed_costs"; $6="double_cost"; print; next }
{ $5=costs($5); $6=costs($6); print }
