function field(name,  i,p) { for(i=1;i<=NF;i++){split($i,p,"=");if(p[1]==name)return p[2]} return "" }
function scalar_adds(k,  n){n=0;while(k>0){n+=k%2;n++;k=int(k/2)}return n}
/^input / { case_id=field("case"); order[case_id]=field("order_check_group_adds")+0 }
/^arm=/ {
 a=field("arm"); c=case_id; n[a]++;
 pin=field("target_pinned");pins[a]+=pin=="true";
 if(pin!="true") censored[a]++;
 setup[a]+=field("setup_group_adds");cand[a]+=field("candidate_group_adds");verify[a]+=field("source_verify_group_adds");replay[a]+=field("replay_group_adds");
 filter_a[a]+=field("filter_mod_adds");filter_m[a]+=field("filter_mod_muls");filter_i[a]+=field("filter_mod_invs");
 rank_a[a]+=field("rank_mod_adds");rank_m[a]+=field("rank_mod_muls");rank_i[a]+=field("rank_mod_invs");
 target[a]+=(pin=="true"?scalar_adds(field("recovered")+0):0);order_sum[a]+=order[c];
 printf "CASE %s %s source=%s completed=%s rank_base=%s rank_aug=%s pinned=%s recovered=%s\n",c,a,field("source_rows"),field("complete_rows"),field("rank_base"),field("rank_aug"),pin,field("recovered")
}
/^rho /{rho_n++;rho_pin+=field("target_pinned")=="true";rho_add+=field("group_adds")}
END{
 split("full_only partial_filter",arms," ");for(i=1;i<=2;i++){a=arms[i];printf "TOTAL %s cases=%d pinned=%d censored=%d order_adds=%d setup_adds=%d candidate_adds=%d source_verify_adds=%d replay_adds=%d target_check_adds=%d all_listed_group_adds=%d filter_adds=%d filter_muls=%d filter_invs=%d rank_adds=%d rank_muls=%d rank_invs=%d\n",a,n[a],pins[a],censored[a],order_sum[a],setup[a],cand[a],verify[a],replay[a],target[a],order_sum[a]+setup[a]+cand[a]+verify[a]+replay[a]+target[a],filter_a[a],filter_m[a],filter_i[a],rank_a[a],rank_m[a],rank_i[a]}
 printf "RHO cases=%d pinned=%d group_adds=%d\n",rho_n,rho_pin,rho_add
}
