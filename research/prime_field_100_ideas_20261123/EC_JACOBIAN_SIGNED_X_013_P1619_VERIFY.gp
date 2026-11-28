\\ Independent GP replay of the frozen 20-source signed-x F1619 arm.
verify()={
  my(e=ellinit([0,102,0,520,1198],1619),G=[416,379],Q=[177,1376],ab,src,accepted,base,A,t,k);
  ab=[[204,20],[226,145],[250,310],[324,323],[220,348],[22,315],[172,373],[145,102],[330,333],[131,336],[10,334],[119,0],[165,114],[331,299],[3,112],[78,255],[67,144],[123,19],[349,104],[57,278]];
  src=vector(20,i,elladd(e,ellmul(e,G,ab[i][1]),ellmul(e,Q,ab[i][2])));
  if(#Set(src)!=20,error("direct source collision in 20 candidates"));
  \\ One-based trial index, source, P1, P2, H1, H2 from immutable Rust stdout.
  accepted=[
    [1,[1284,1334],[684,827],[183,912],[1333,1125],[751,816]],
    [3,[1465,103],[1182,195],[1586,1516],[67,37],[1132,152]],
    [13,[1134,1078],[63,75],[775,1035],[1216,52],[1615,675]],
    [16,[852,92],[351,1202],[32,1338],[1156,326],[790,935]],
    [17,[1252,1362],[773,1440],[1279,1157],[830,20],[1355,322]],
    [18,[189,205],[1187,956],[817,587],[1460,1260],[522,114]],
    [19,[730,146],[1045,65],[915,492],[1012,627],[95,1172]]
  ];
  for(i=1,7,
    my(r=accepted[i],s=src[r[1]]);
    if(s!=r[2],error("source mismatch",i));
    if(elladd(e,r[3],r[4])!=ellmul(e,s,2),error("split place push mismatch",i));
    if(ellmul(e,r[3],4)!=r[5]||ellmul(e,r[4],4)!=r[6],error("cofactor mismatch",i));
    if(elladd(e,r[5],r[6])!=ellmul(e,s,8),error("signed relation mismatch",i));
  );
  base=Set(concat(vector(7,i,accepted[i][5][1]),vector(7,i,accepted[i][6][1])));
  if(#base!=14,error("unexpected x vertex reuse"));
  k=#base; A=matrix(7,k,i,j,Mod(0,401));
  t=vector(7,i,Mod(-8*ab[accepted[i][1]][2],401));
  for(i=1,7,
    my(h1=accepted[i][5],h2=accepted[i][6]);
    A[i,setsearch(base,h1[1])]+=Mod(if(h1[2]<1619-h1[2],1,-1),401);
    A[i,setsearch(base,h2[1])]+=Mod(if(h2[2]<1619-h2[2],1,-1),401);
  );
  if(matrank(A)!=7||matrank(matconcat([A,Mat(t~)]))!=7,error("signed graph rank mismatch"));
  if(ellmul(e,G,375)!=Q,error("rho scalar point mismatch"));
  print("all_20_sources_distinct=true all_7_signed_rows_valid=true observed_x_vertices=14 base_rank=7 augmented_rank=7 target_pivot=false");
  print("rho_scalar_point_check=true");
};
verify();
