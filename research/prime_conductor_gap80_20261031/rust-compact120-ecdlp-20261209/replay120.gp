must(v,msg)=if(!v,error(msg));
loadvector(path)=eval(strjoin(readstr(path),""));
{
 iferr(
 my(v=loadvector(getenv("BENCH_REPLAY")),answers=loadvector(getenv("BENCH_ANSWERS")),pr=v[1],N=v[2],q=v[3],models=v[4],points=v[5],solved=v[6],scalars=v[7],ic=v[8],curves,checks=0);
 must(isprime(pr)&&isprime(q)&&N%q==0&&N%q^2!=0,"prime field/subgroup and exact cofactor");
 curves=vector(#models,jj,ellinit([0,0,0,models[jj][1],models[jj][2]],pr));
 for(mm=1,#models,
   my(E=curves[mm],G=models[mm][3]);
   must(ellcard(E)==N&&G!=[0]&&ellisoncurve(E,G)&&ellmul(E,G,q)==[0],"fresh model count/generator");
   must(#points[mm]==#answers,"target cohort size");
   for(tt=1,#answers,my(Q=points[mm][tt]);must(Q!=[0]&&ellisoncurve(E,Q)&&ellmul(E,G,answers[tt])==Q,"same known-answer coordinate target");checks++);
 );
 if(#models==3,
   my(ell=1329227995784915872903164452570400763);
   must(models[1][1..2]==models[2][1..2]&&models[2]==models[3],"projected arithmetic model and generator identity");
   must(ellmul(curves[1],models[1][3],ell)==models[3][3],"explicit ell-rescaled generator control");
   for(tt=1,#answers,must(points[2][tt]==points[3][tt]&&ellmul(curves[1],points[1][tt],ell)==points[3][tt],"matched projected target control"))
 );
 for(jj=1,#solved,my(w=solved[jj],mm=w[1]+1,tt=w[2]+1,d=w[3]);must(d==answers[tt]&&ellmul(curves[mm],models[mm][3],d)==points[mm][tt],"independent ECDLP recovery");checks++);
 for(jj=1,#scalars,my(w=scalars[jj],mm=w[1]+1,tt=w[2]+1);must(ellmul(curves[mm],points[mm][tt],w[3])==w[4],"independent scalar multiplication");checks++);
 for(jj=1,#ic,
   my(run=ic[jj],mm=run[1]+1,tt=run[2]+1,B=run[5],reported=run[6],nr=run[7],witnesses=run[8],E=curves[mm],G=models[mm][3],Q=points[mm][tt],A=matrix(#witnesses+1,B+1),rhs=vector(#witnesses+1),known=vector(B,ii,[0]));
   must(nr==#witnesses,"all IC relation witnesses retained");
   if(reported==0,must(#witnesses==0,"incomplete factor base has no relation"),
     A[1,1]=1;rhs[1]=1;known[1]=G;
     for(kk=1,#witnesses,
       my(w=witnesses[kk],aa=w[1],bb=w[2],ii=w[3]+1,jj2=w[4]+1,sgn=w[5],Pi=w[6],Pj=w[7],R=w[8]);
       must(ii>=1&&ii<=B&&jj2>=1&&jj2<=B&&(sgn==1||sgn==-1),"relation indices/sign");
       for(nn=1,3,my(P=[Pi,Pj,R][nn]);must(P!=[0]&&ellisoncurve(E,P)&&ellmul(E,P,q)==[0],"witness subgroup membership"));
       must(elladd(E,Pi,ellmul(E,Pj,sgn))==R&&elladd(E,ellmul(E,G,aa),ellmul(E,Q,bb))==R,"two-sum and walk witnesses");
       if(known[ii]!=[0],must(known[ii]==Pi,"factor-base index consistency"),known[ii]=Pi);
       if(known[jj2]!=[0],must(known[jj2]==Pj,"factor-base index consistency"),known[jj2]=Pj);
       A[kk+1,ii]++;A[kk+1,jj2]+=sgn;A[kk+1,B+1]-=bb;rhs[kk+1]=aa;checks++;
     );
     A=matrix(matsize(A)[1],matsize(A)[2],ii,jj2,Mod(A[ii,jj2],q));
     must(matrank(A)==reported,"independent IC rank");
     must(matrank(matconcat([A,Col(apply(x->Mod(x,q),rhs))]))==reported,"independent augmented rank consistency");
   );
 );
 print("PASS independent endpoint replay: models=",#models," targets_per_model=",#answers," recovered=",#solved," scalar_outputs=",#scalars," IC_calls=",#ic," checks=",checks);
 ,failure,print(failure);quit(2));
}
quit(0);
