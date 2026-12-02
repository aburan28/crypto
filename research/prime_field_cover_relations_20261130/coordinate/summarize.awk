BEGIN { FS="," }
FNR==NR {
    if ($7!=0 || ($6!="all-2" && $6!="all-2-offsets")) next
    arm=($6=="all-2" ? "torsion" : "offsets")
    key=$1 FS $2 FS $3 FS arm
    expected[key]=$9 FS $15 FS $17
    next
}
FNR==1 { next }
{
    key=$1 FS $2 FS $3 FS $4
    observed=$6 FS $7 FS $8
    if (!(key in expected) || observed!=expected[key]) {
        print "mismatch", key, observed, expected[key] > "/dev/stderr"
        failed=1
    }
    arm=$4 FS $5
    cells[arm]++
    for (i=6;i<=17;i++) totals[arm,i]+=$i
    if ($18>max_online[arm]) max_online[arm]=$18
    if ($19>max_setup[arm]) max_setup[arm]=$19
    if ($3==0) {
        root_muls[arm]+=$20
        root_adds[arm]+=$21
        if ($22) root_checks[arm]+=$1
    }
}
END {
    if (failed) exit 2
    print "arm,method,cells,pairs,rows,rank,shared_source_adds,setup_inv,setup_mul,setup_add,online_inv,online_mul,online_add,probes,witnesses,max_online_batch,max_setup_batch,root_mul_once,root_add_once,root_evals_once"
    for (arm in cells) {
        if (cells[arm]!=32) exit 2
        printf "%s,%d",arm,cells[arm]
        for (i=6;i<=17;i++) printf ",%d",totals[arm,i]
        printf ",%d,%d,%d,%d,%d\n",max_online[arm],max_setup[arm],root_muls[arm],root_adds[arm],root_checks[arm]
    }
}
