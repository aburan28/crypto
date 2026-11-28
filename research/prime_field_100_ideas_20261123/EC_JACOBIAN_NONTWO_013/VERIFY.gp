\\ Independent GP replay of every source and all accepted E1 point relations.
verify()={
  my(e=ellinit([0,102,0,520,1198],1619),G=[416,379],Q=[177,1376],ab,src,exact=0,neg=0,first_exact=[],first_neg=[],rows,base,A,t,v,first_pivot=0);
  ab=[[291,346],[298,283],[282,257],[285,24],[337,210],[18,215],[69,37],[397,176],[247,290],[222,252],[76,397],[212,83],[135,278],[269,89],[46,348],[352,258],[172,11],[319,348],[22,289],[91,212],[385,305],[128,210],[52,287],[310,179]];
  src=vector(24,i,elladd(e,ellmul(e,G,ab[i][1]),ellmul(e,Q,ab[i][2])));
  for(j=2,24,for(i=1,j-1,
    if(src[i]==src[j],exact++;if(#first_exact==0,first_exact=[i-1,j-1]));
    if(src[i]==ellneg(e,src[j]),neg++;if(#first_neg==0,first_neg=[i-1,j-1]));
  ));
  if(exact!=0||first_neg!=[10,14],error("source collision profile mismatch"));
  \\ trial, P1, P2, H1, H2; all copied from frozen Rust raw.
  rows=[
    [4,[521,9],[391,205],[243,433],[749,57]],
    [5,[341,623],[278,1052],[990,563],[1582,408]],
    [7,[19,1278],[1124,377],[559,457],[923,1108]],
    [8,[954,702],[779,236],[823,536],[200,643]],
    [10,[233,1580],[984,398],[1054,219],[239,226]],
    [14,[233,39],[984,1221],[1054,1400],[239,1393]],
    [16,[940,290],[1532,691],[1403,546],[416,1240]],
    [19,[527,1399],[458,326],[104,475],[663,337]],
    [20,[1194,709],[498,946],[572,1409],[1285,1532]],
    [22,[336,1387],[93,1208],[351,1202],[1110,1096]]
  ];
  for(i=1,10,
    my(r=rows[i],trial=r[1]+1,s=src[trial]);
    if(ellmul(e,r[2],4)!=r[4]||ellmul(e,r[3],4)!=r[5],error("cofactor mismatch",i));
    if(elladd(e,r[2],r[3])!=ellmul(e,s,2),error("split quotient mismatch",i));
    if(elladd(e,r[4],r[5])!=ellmul(e,s,8),error("signed relation mismatch",i));
  );
  base=Set(concat(vector(10,i,rows[i][4][1]),vector(10,i,rows[i][5][1])));
  if(#base!=18,error("observed x vertex count"));
  A=matrix(10,#base,i,j,Mod(0,401));
  t=vector(10,i,Mod(-8*ab[rows[i][1]+1][2],401));
  for(i=1,10,
    my(h1=rows[i][4],h2=rows[i][5]);
    A[i,setsearch(base,h1[1])]+=Mod(if(h1[2]<1619-h1[2],1,-1),401);
    A[i,setsearch(base,h2[1])]+=Mod(if(h2[2]<1619-h2[2],1,-1),401);
  );
  if(matrank(A)!=9||matrank(matconcat([A,Mat(t~)]))!=10,error("rank mismatch"));
  for(j=1,10,
    my(Aj=matrix(j,#base,i,k,A[i,k]),tj=vector(j,i,t[i]));
    if(matrank(matconcat([Aj,Mat(tj~)]))>matrank(Aj),first_pivot=rows[j][1];break);
  );
  if(first_pivot!=14,error("prefix pivot trial mismatch"));
  \\ Explicit two-row signed-x cancellation at source trials 10 and 14.
  if(sum(k=1,#base,lift(A[5,k]+A[6,k])!=0)!=0,error("two-row signed-x mismatch"));
  v=lift(-Mod(76+46,401)/Mod(397+348,401));
  if(v!=375||ellmul(e,G,v)!=Q,error("direct signed-collision scalar mismatch"));
  print("sources=24 exact_collisions=",exact," negation_collisions=",neg," first_negation_pair=",first_neg," accepted_rows=10 observed_x_vertices=18 base_rank=9 augmented_rank=10 first_pivot_trial=",first_pivot);
  print("trial10_plus_trial14 source_coefficients=[122,344] signed_x_columns_cancel=true direct_scalar=",v," group_check=true");
  print("complete independent signed-source and EC-row replay");
};
verify();
