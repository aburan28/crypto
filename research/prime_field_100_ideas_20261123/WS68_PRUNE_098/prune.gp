\\ Frozen deterministic two-curve S4 relation/rank/target and same-target Floyd rho.
\\ Public selection rule: for p=10007,20011 in order, choose the first
\\ a=1..12,b=1..20 with prime #E and liftable x=0. Then first 16 liftable
\\ nonzero x form the base; the next liftable x is the target.
B=16;X='X;Y='Y;W='W;T='T;
s3(u,v,z)=(u-v)^2*z^2-2*((u+v)*(u*v+Mod(a,p))+2*Mod(b,p))*z+(u*v-Mod(a,p))^2-4*Mod(b,p)*(u+v);
select_curve(pp)={my(st=getabstime(),sw=getwalltime(),found=0,E0,n,tests=0);
  if(!isprime(pp),error("field prime guard"));p=pp;
  for(aa=1,12,if(!found,for(bb=1,20,if(!found,
    if(Mod(4*aa^3+27*bb^2,p)!=0 && issquare(Mod(bb,p)),
      E0=ellinit([Mod(aa,p),Mod(bb,p)]);tests++;n=ellcard(E0);
      if(isprime(n),a=aa;b=bb;r=n;found=1)
    )
  ))));
  if(!found,error("no eligible prime-order curve"));
  selection_curve_tests=tests;selection_cpu_ms=getabstime()-st;selection_wall_ms=getwalltime()-sw;
  print("selection p=",p," a=",a," b=",b," order=",r," curve_tests=",tests," cpu_ms=",selection_cpu_ms," wall_ms=",selection_wall_ms);
};
base_x_values=[1,3,4,5,9,14,15,17,20,26,27,28,29,30,34,35];
build_base()={my(xx,q);fbx=base_x_values;fb=vector(B);negfb=vector(B);
  for(i=1,B,xx=fbx[i];q=Mod(xx^3+a*xx+b,p);if(!issquare(q),error("base lift guard"));fb[i]=[Mod(xx,p),sqrt(q)];negfb[i]=ellsub(E,[0],fb[i]);if(!ellisoncurve(E,fb[i]),error("base point guard")));
  xx=1;my(n=0);while(n<32,if(issquare(Mod(xx^3+a*xx+b,p)),n++);xx++);while(!issquare(Mod(xx^3+a*xx+b,p)),xx++);
  Q=[Mod(xx,p),sqrt(Mod(xx^3+a*xx+b,p))];target_x=xx;
  if(!ellisoncurve(E,Q) || ellorder(E,Q)!=r,error("target point/order guard"));
};
row_for(i,j,k,mask,b0)={my(v=vector(B+1,h,0));v[i]+=if(mask%2,-1,1);v[j]+=if((mask\2)%2,-1,1);v[k]+=if((mask\4)%2,-1,1);v[B+1]=-b0;v};
rank_of(L)={my(V=Vec(L),M);if(#V==0,return(0));M=matrix(#V,B+1,ii,jj,Mod(V[ii][jj],r));matrank(M)};
sum_for(i,j,k,mask)={my(P1=if(mask%2,negfb[i],fb[i]),P2=if((mask\2)%2,negfb[j],fb[j]),P3=if((mask\4)%2,negfb[k],fb[k]));elladd(E,elladd(E,P1,P2),P3)};
ptkey(P)=if(P==[0],p^2,lift(P[1])+p*lift(P[2]));
build_pairs()={my(P1,P2,S,key,old);pairs=Map();for(i=1,B,for(j=1,B,for(mask=0,3,
  P1=if(mask%2,negfb[i],fb[i]);P2=if((mask\2)%2,negfb[j],fb[j]);S=elladd(E,P1,P2);pairBuildAdds++;groupAdds++;
  key=ptkey(S);if(mapisdefined(pairs,key,&old),mapput(~pairs,key,concat(old,[[i,j,mask]])),mapput(~pairs,key,[[i,j,mask]]));
)))};
collect_target(a0,b0)={my(R=elladd(E,ellmul(E,G,a0),ellmul(E,Q,b0)),z,zeros=0,witness=0,oldrank=rankNow,P3,need,key,pairlist,wits=List(),records,rec,li=0,lj=0,lk=0,v,newrank);
  targetScalarMuls+=2;targetComposeAdds++;
  if(R==[0],print("skip_infinity a=",a0," b=",b0);return());
  z=R[1];targetsTried++;
  for(k=1,B,for(sign=0,1,
    P3=if(sign,negfb[k],fb[k]);need=ellsub(E,R,P3);lookupAdds++;groupAdds++;mapLookups++;
    key=ptkey(need);if(mapisdefined(pairs,key,&pairlist),for(h=1,#pairlist,
      rec=pairlist[h];listput(~wits,[rec[1],rec[2],k,rec[3]+4*sign]);
    ));
  ));
  records=vecsort(Vec(wits));witness=#records;
  for(h=1,#records,
    rec=records[h];if(rec[1]!=li || rec[2]!=lj || rec[3]!=lk,zeros++;li=rec[1];lj=rec[2];lk=rec[3]);
    if(sum_for(rec[1],rec[2],rec[3],rec[4])!=R,error("pair witness point mismatch"));witnessVerifyAdds+=2;groupAdds+=2;
    v=row_for(rec[1],rec[2],rec[3],rec[4],b0);listput(~rows,v);newrank=rank_of(rows);
    if(newrank>rankNow,listput(~rhs,a0);rankNow=newrank;print("rel=",[a0,b0,rec[1],rec[2],rec[3],rec[4]]),listpop(~rows));
  );
  allZeros+=zeros;allWitnesses+=witness;
  print("target a=",a0," b=",b0," x=",lift(z)," S4_zero_triples=",zeros," signed_witnesses=",witness," rank_before=",oldrank," rank_after=",rankNow);
};
prune_base()={my(V=Vec(rows),C=Vec(rhs),counts=vector(B),drop=0,best=-1,kept=List(),kept_rhs=List(),oldB=B,oldrank=rankNow,oldfb=fb,oldnegfb=negfb,oldx=fbx,oldn=#V,st=getabstime(),sw=getwalltime());
  for(h=1,#V,for(j=1,B,if(V[h][j]!=0,counts[j]++)));
  for(j=1,B,if(counts[j]>best,best=counts[j];drop=j));
  for(h=1,#V,if(V[h][drop]==0,listput(~kept,vector(oldB,k,V[h][if(k<drop,k,k+1)]));listput(~kept_rhs,C[h])));
  B=oldB-1;fb=vector(B,i,oldfb[if(i<drop,i,i+1)]);negfb=vector(B,i,oldnegfb[if(i<drop,i,i+1)]);fbx=vector(B,i,oldx[if(i<drop,i,i+1)]);
  rows=kept;rhs=kept_rhs;rankNow=rank_of(rows);pairs=Map();build_pairs();
  print("prune checkpoint=64 dropped_old_index=",drop," dropped_x=",oldx[drop]," incidence=",best," counts=",counts," old_rows=",oldn," kept_rows=",#Vec(rows)," lost_rows=",oldn-#Vec(rows)," old_rank=",oldrank," new_rank=",rankNow," new_base_x=",fbx," rebuild_pair_adds=",B*B*4," prune_cpu_ms=",getabstime()-st," prune_wall_ms=",getwalltime()-sw);
};
run_ic()={my(collect0=getabstime(),collectW0=getwalltime(),rankB0,collectCpu,collectWall,V,C,A,Yrhs,Sol,d);
  build_pairs();for(a0=1,64,collect_target(a0,0));prune_base();
  for(a0=65,256,if(rankNow<15,collect_target(a0,0)));
  rankB0=rankNow;
  for(a0=0,64,if(rankNow<16,collect_target(a0,1)));
  if(rankB0!=15 || rankNow!=16,
    print("ic_censored phase0_rank=",rankB0," final_rank=",rankNow," cap=64_then_256_phase0_64_phase1 targets=",targetsTried),
    V=Vec(rows);C=Vec(rhs);A=matrix(#V,B+1,ii,jj,Mod(V[ii][jj],r));Yrhs=vector(#C,ii,Mod(C[ii],r))~;
    if(matrank(A)!=16,error("solve rank guard"));
    Sol=matsolve(A,Yrhs);if(A*Sol!=Yrhs,error("solve residual"));d=lift(Sol[B+1]);
    if(ellmul(E,G,d)!=Q,error("target log verification"));
    for(i=1,B,if(ellmul(E,G,lift(Sol[i]))!=fb[i],error("base log verification")));
    print("ic_solution p=",p," target_log=",d," base_logs=",vector(B,i,lift(Sol[i]))," all_point_checks=true")
  );
  collectCpu=getabstime()-collect0;collectWall=getwalltime()-collectW0;
  print("ic_summary p=",p," phase0_rank=",rankB0," final_rank=",rankNow," targets=",targetsTried," resultants=",resultants,
        " poly_evals=",polyEvals," signed_patterns=",signedPatterns," pair_group_adds=",groupAdds,
        " pair_build_adds=",pairBuildAdds," lookup_adds=",lookupAdds," witness_verify_adds=",witnessVerifyAdds," map_lookups=",mapLookups," target_scalar_muls=",targetScalarMuls," target_compose_adds=",targetComposeAdds,
        " S4_zeros=",allZeros," signed_witnesses=",allWitnesses,
        " cold_setup_cpu_ms=",commonSetupCpu," cold_setup_wall_ms=",commonSetupWall,
        " collection_solve_cpu_ms=",collectCpu," collection_solve_wall_ms=",collectWall,
        " cold_total_cpu_ms=",getabstime()-tCold," cold_total_wall_ms=",getwalltime()-wCold);
};
rho_step(S)={my(P=S[1],u=S[2],v=S[3],bucket=if(P==[0],0,lift(P[1])%3));
  if(bucket==0,return([elladd(Erho,P,Grho),(u+1)%r,v]));
  if(bucket==1,return([elladd(Erho,P,Qrho),u,(v+1)%r]));
  [elladd(Erho,P,P),(2*u)%r,(2*v)%r]
};
rho_run()={my(t0=getabstime(),w0=getwalltime(),setupC,setupW,P,S,H,collision=0,den,delta,logq=-1,iterations=0);
  Erho=ellinit([Mod(a,p),Mod(b,p)]);Grho=[Mod(0,p),sqrt(Mod(b,p))];Qrho=[Mod(target_x,p),sqrt(Mod(target_x^3+a*target_x+b,p))];
  if(ellcard(Erho)!=r || !ellisoncurve(Erho,Grho) || !ellisoncurve(Erho,Qrho) || ellorder(Erho,Grho)!=r || ellorder(Erho,Qrho)!=r,error("rho setup guard"));
  setupC=getabstime()-t0;setupW=getwalltime()-w0;
  P=elladd(Erho,Grho,Qrho);S=[P,1,1];H=S;
  while(!collision && iterations<10000,S=rho_step(S);H=rho_step(rho_step(H));iterations++;if(S[1]==H[1],collision=1));
  if(collision,den=Mod(S[3]-H[3],r);delta=Mod(H[2]-S[2],r);if(den!=0,logq=lift(delta/den)));
  if(logq>=0 && ellmul(Erho,Grho,logq)!=Qrho,error("rho log verification"));
  print("rho_summary p=",p," collision=",collision," degenerate=",collision && logq<0," iterations=",iterations,
        " step_group_adds=",3*iterations," initial_group_adds=1 target_log=",logq," verified=",logq>=0,
        " setup_cpu_ms=",setupC," setup_wall_ms=",setupW,
        " total_cpu_ms=",getabstime()-t0," total_wall_ms=",getwalltime()-w0);
};
run_case(pp)={
  select_curve(pp);if(p!=40009 || a!=1 || b!=12 || r!=39901,error("heldout curve identity guard"));tCold=getabstime();wCold=getwalltime();
  E=ellinit([Mod(a,p),Mod(b,p)]);G=[Mod(0,p),sqrt(Mod(b,p))];
  if(ellcard(E)!=r || !ellisoncurve(E,G) || ellorder(E,G)!=r,error("curve/G guard"));
  build_base();if(target_x!=69,error("heldout target x guard"));commonSetupCpu=getabstime()-tCold;commonSetupWall=getwalltime()-wCold;
  print("header p=",p," a=",a," b=",b," order=",r," G=",G," Q=",Q," base_x=",fbx," selection_curve_tests=",selection_curve_tests," selection_cpu_ms=",selection_cpu_ms," selection_wall_ms=",selection_wall_ms," common_setup_cpu_ms=",commonSetupCpu," common_setup_wall_ms=",commonSetupWall);
  rows=List();rhs=List();rankNow=0;targetsTried=0;polyEvals=0;signedPatterns=0;groupAdds=0;resultants=0;pairBuildAdds=0;lookupAdds=0;witnessVerifyAdds=0;mapLookups=0;allZeros=0;allWitnesses=0;targetScalarMuls=0;targetComposeAdds=0;
  run_ic();rho_run();print("case_complete p=",p);
};
run_case(40009);print("complete #98 online-prune EC panel");
