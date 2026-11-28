\\ Independent GP replay of all 12 frozen source points and 5 signed rows.
verify()={
  my(e=ellinit([0,102,0,520,1198],1619),G=[416,379],Q=[177,1376],ab,src,accepted,base,k,A,t,h1,h2,i,j);
  ab=[[238,275],[326,191],[118,314],[208,226],[131,375],[78,126],[281,87],[174,149],[231,54],[171,236],[284,278],[62,51]];
  src=vector(12,i,elladd(e,ellmul(e,G,ab[i][1]),ellmul(e,Q,ab[i][2])));
  if(#Set(src)!=12,error("direct source collision"));
  accepted=[
    [1,[85,1516],[1586,103],[1182,195],[1132,1467],[67,37]],
    [2,[773,1440],[822,631],[422,109],[1110,523],[610,691]],
    [5,[104,1144],[1116,645],[181,854],[1019,57],[960,20]],
    [9,[189,205],[1187,956],[817,587],[1460,1260],[522,114]],
    [10,[895,367],[1407,161],[1087,1213],[1577,219],[749,57]]
  ];
  for(i=1,#accepted,
    my(row=accepted[i],ridx=row[1]);
    if(src[ridx]!=row[2],error("source mismatch at accepted row",i));
    if(ellmul(e,row[3],4)!=row[5]||ellmul(e,row[4],4)!=row[6],error("cofactor image mismatch",i));
    if(elladd(e,row[5],row[6])!=ellmul(e,src[ridx],8),error("signed relation mismatch",i));
  );
  base=Set(concat(vector(5,i,accepted[i][5]),vector(5,i,accepted[i][6])));
  k=#base; A=matrix(5,k,i,j,Mod(0,401));
  t=vector(5,i,Mod(-8*ab[accepted[i][1]][2],401));
  for(i=1,5,A[i,setsearch(base,accepted[i][5])]+=Mod(1,401);A[i,setsearch(base,accepted[i][6])]+=Mod(1,401));
  if(matrank(A)!=5||matrank(matconcat([A,Mat(t~)]))!=5,error("rank mismatch"));
  if(ellmul(e,G,375)!=Q,error("target point check failed"));
  print("all_12_sources_distinct=true all_5_signed_rows_valid=true observed_base=",k," base_rank=5 augmented_rank=5 target_witness_from_relations=false");
  print("rho_scalar_point_check=true");
};
verify();
