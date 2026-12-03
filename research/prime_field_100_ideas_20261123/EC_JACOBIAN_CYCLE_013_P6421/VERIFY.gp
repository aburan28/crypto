\\ Independent EC point and modular-row replay of the frozen producer output.
read("research/prime_field_100_ideas_20261123/EC_JACOBIAN_CYCLE_013_P6421/INPUT.gp");
p=6421; r=3191; E=ellinit([0,2994,0,1521,5873],p);
G=[Mod(3722,p),Mod(3946,p)]; Q=[Mod(5097,p),Mod(1389,p)];
pt(x,y)=[Mod(x,p),Mod(y,p)];
verts=List();
idx(v)={for(j=1,#verts,if(verts[j]==v,return(j)));listput(verts,v);return(#verts)};
verify()={
  my(sources=vector(#candidates),signed=0,usable=0,pairs=vector(#accepted));
  if(ellcard(E)!=6382,error("curve order"));
  if(ellmul(E,G,r)!=[0]||ellmul(E,Q,r)!=[0],error("subgroup"));
  for(i=1,#candidates,
    my(c=candidates[i],R=elladd(E,ellmul(E,G,c[2]),ellmul(E,Q,c[3])));
    if(c[1]!=i-1,error("trial order"));
    sources[i]=R;
    if(R!=[0],for(j=1,i-1,
      if(sources[j]!=[0]&&R[1]==sources[j][1],
        signed++;
        my(sign=if(R==sources[j],1,-1),den=c[3]-sign*candidates[j][3]);
        if(den%r!=0,
          my(d=lift(Mod(sign*candidates[j][2]-c[2],r)/Mod(den,r)));
          if(ellmul(E,G,d)!=Q,error("signed collision scalar"));
          usable++;
        );
      );
    ));
  );
  for(i=1,#accepted,
    my(v=accepted[i],R=sources[accepted[i][1]+1],P1=pt(accepted[i][6],accepted[i][7]),P2=pt(accepted[i][8],accepted[i][9]),H1=pt(accepted[i][10],accepted[i][11]),H2=pt(accepted[i][12],accepted[i][13]));
    if(candidates[v[1]+1][2]!=v[2]||candidates[v[1]+1][3]!=v[3],error("coeff mismatch"));
    if(R!=pt(v[4],v[5]),error("source mismatch"));
    if(!ellisoncurve(E,P1)||!ellisoncurve(E,P2),error("projected point off curve"));
    if(P1==P2||H1==H2,error("projected collapse"));
    if(elladd(E,P1,P2)!=ellmul(E,R,2),error("projected row"));
    if(ellmul(E,P1,2)!=H1||ellmul(E,P2,2)!=H2,error("cofactor image"));
    if(elladd(E,H1,H2)!=ellmul(E,R,4),error("subgroup row"));
    if(ellmul(E,H1,r)!=[0]||ellmul(E,H2,r)!=[0],error("subgroup point"));
    pairs[i]=[idx(H1),idx(H2)];
  );
  my(A=matrix(#accepted,#verts,i,j,Mod(0,r)));
  for(i=1,#accepted,
    A[i,pairs[i][1]]=A[i,pairs[i][1]]+Mod(1,r);
    A[i,pairs[i][2]]=A[i,pairs[i][2]]+Mod(1,r);
  );
  my(B=matrix(#accepted,#verts+1,i,j,if(j<=#verts,A[i,j],Mod(-4*accepted[i][3],r))));
  my(ra=matrank(A),rb=matrank(B));
  if(signed!=0||usable!=0||ra!=35||rb!=35,error("collision/rank mismatch"));
  if(ellmul(E,G,997)!=Q,error("rho scalar verification"));
  print("verify_summary candidates=",#candidates," accepted=",#accepted," signed_collisions=",signed," usable=",usable," vertices=",#verts," base_rank=",ra," augmented_rank=",rb," scalar997_checked=1");
  print("complete independent EC #13 P6421 replay");
};
verify();
