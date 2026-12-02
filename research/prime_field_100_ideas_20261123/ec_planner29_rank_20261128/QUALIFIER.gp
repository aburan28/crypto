\\ Independent scalar-congruence replay of #29 rank-reward planner.
B=16;H=8;
pointlog(P)={my(k=0);while(k<r,k++;if(ellmul(E,G,k)==P,return(k)));error("point log anchor")};
findgen()={my(q,T);for(xx=0,p-1,q=Mod(xx^3+xx+b,p);if(issquare(q),T=[Mod(xx,p),sqrt(q)];if(T!=[0] && ellorder(E,T)==r,return(T))));error("generator scan")};
setup(pp,bb,rr,gg,expectedTargets)={my(n=0,xx=1,q);
  p=pp;b=bb;r=rr;E=ellinit([Mod(1,p),Mod(b,p)]);G=if(gg==0,findgen(),gg);
  if(ellcard(E)!=r || ellorder(E,G)!=r,error("qualifier group guard"));
  fb=vector(B);targets=vector(H);targetx=vector(H);
  while(n<B+H && xx<p,
    q=Mod(xx^3+xx+b,p);
    if(issquare(q),n++;if(n<=B,fb[n]=[Mod(xx,p),sqrt(q)],targets[n-B]=[Mod(xx,p),sqrt(q)];targetx[n-B]=xx));xx++;
  );
  if(n!=B+H || targetx!=expectedTargets,error("qualifier target sequence"));
  flog=vector(B,i,pointlog(fb[i]));tlog=vector(H,i,pointlog(targets[i]));
};
scalarhit(i,j,k,m,u)=lift(Mod(if(m%2,-flog[i],flog[i])+if((m\2)%2,-flog[j],flog[j])+if((m\4)%2,-flog[k],flog[k])-tlog[u],r))==0;
row_for(i,j,k,m,u)={my(v=vector(B+H,t,0));v[i]+=if(m%2,-1,1);v[j]+=if((m\2)%2,-1,1);v[k]+=if((m\4)%2,-1,1);v[B+u]=-1;v};
count_block(u,block,keep)={my(n=0,v);for(i=4*block-3,4*block,for(j=1,B,for(k=1,B,for(m=0,7,
  if(scalarhit(i,j,k,m,u),n++;if(keep,v=row_for(i,j,k,m,u);listput(~rows,v)));
))));n};
rank_of(rows)={my(V=Vec(rows),M);if(#V==0,return(0));M=matrix(#V,B+H,ii,jj,Mod(V[ii][jj],r));matrank(M)};
bestblock(v)={my(j=1);for(i=2,4,if(v[i]>v[j],j=i));j};
run()={my(tot=vector(4,t,0),trank=vector(4,t,0),choices,expectedHits=[75,75,55,61],
  expectedRanks=[23,23,23,22],n,rew,cover,gain,q,oldrank,choicesExpected,rng);
  setup(1009,14,1013,[Mod(0,1009),Mod(425,1009)],[42,43,44,45,48,49,54,55]);
  for(block=1,4,rows=List();for(u=1,H,tot[block]+=count_block(u,block,1));trank[block]=rank_of(rows));
  if(tot!=[37,37,51,49] || trank!=[15,15,17,18],error("qualifier train totals/ranks"));
  print("qualifier_train curve_order=",r," block_totals=",tot," block_ranks=",trank," point_logs_anchored=",B+H);
  setup(1031,17,1061,0,[32,36,37,40,42,43,44,46]);
  for(arm=1,4,
    rows=List();n=0;cover=0;rew=vector(H);gain=vector(H);choices=vector(H);
    q=vector(4,t,trank[t]/H);rng=20261125;
    for(u=1,H,
      if(arm==1,choices[u]=bestblock(q));
      if(arm==2,choices[u]=4);
      if(arm==3,choices[u]=1);
      if(arm==4,rng=(1103515245*rng+12345)%(2^31);choices[u]=1+((rng\65536)%4));
      oldrank=rank_of(rows);rew[u]=count_block(u,choices[u],1);
      gain[u]=rank_of(rows)-oldrank;n+=rew[u];if(rew[u]>0,cover++);
      if(arm==1,q[choices[u]]=(q[choices[u]]+gain[u])/2);
    );
    choicesExpected=if(arm==1 || arm==2,vector(H,t,4),if(arm==3,vector(H,t,1),[1,1,3,1,4,1,1,1]));
    if(choices!=choicesExpected || n!=expectedHits[arm] || rank_of(rows)!=expectedRanks[arm] || cover!=8,
      error("qualifier heldout choices/totals/rank"));
    print("qualifier_arm=",arm," choices=",choices," rewards=",rew," rank_gains=",gain,
      " hits=",n," coverage=",cover," rank=",rank_of(rows));
  );
  print("qualifier_heldout curve_order=",r," point_logs_anchored=",B+H," all_scalar_relations_valid=true");
};
run();print("complete independent EC planner scalar replay");
