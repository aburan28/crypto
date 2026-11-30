\\ Bounded, synthetic geometry control. No timing or scaling claim.
\\ This source is frozen before first execution; all failures must be retained.
must(b,msg)=if(!b,error(msg));
points(E,p)={
  my(v=List(),x,r,y);
  for(i=0,p-1,
    x=Mod(i,p);r=x^3+E[4]*x+E[5];
    if(issquare(r),y=sqrt(r);listput(v,[x,y]);if(y!=0,listput(v,[x,-y])))
  );Vec(v)
};
norm2(z,p)=z*z^p;
\\ Coordinates only: no discrete logarithm or generating scalar is accepted.
lift3(P,E,K,p,d,s)={
  my(R,X,C,lam,beta,a,n,e,k,Z,A,B,L);
  must(P!=[0] && ellisoncurve(E,P),"invalid finite source point");
  R=ellmul(E,P,3);must(R!=[0],"source lies in rational three-kernel");
  X=R[1]/d;C=R[2]/d^2;
  lam=(3*K[1]^2+E[4]/d^2)/(2*K[2]);beta=K[2]-lam*K[1];
  a=lam*X+beta-C*s;n=-(X-K[1]);must(a!=0 && n!=0,"exceptional root chart");
  e=lift(Mod(3,p+1)^(-1));k=(3*e-1)/(p+1);
  Z=a^e/n^k;
  A=polcoef(lift(Z),0);B=polcoef(lift(Z),1);
  [X,C,A,B,Z,a,n]
};
{
  my(p=43,d=Mod(2,43),j=Mod(-884736,43),kap,a,b,T,E,PT,PE,K,R,L,ks);
  my(s=Mod(z,Mod(1,43)*(z^2-2)),out=getenv("MILLER_OUT"),rows=List());
  my(lambda,beta,c,a2,a4,a6,W,ash,bsh,V,iv,u2,u,pts,images,H,expected);
  my(CP,X,C,A,B,Z,fa,n,den,Psum,idx,count_aff,count_inf);
  my(total=0,pairchecks=0,negative=0,zeta=znprimroot(43)^14,modeljs=List());
  must(isprime(p) && !issquare(d),"field or nonsquare fixture");
  kap=j/(1728-j);a=3*kap;b=2*kap;T=ellinit([a,b],p);
  if(ellcard(T)!=45,a*=d^2;b*=d^3;T=ellinit([a,b],p));
  E=ellinit([d^2*a,d^3*b],p);
  must(T.j==j && E.j==j && ellcard(T)==45 && ellcard(E)==43,"CM fixture counts");
  must(gcd(3,43)==1 && zeta!=1 && zeta^3==1,"coprimality and roots of unity");
  PT=points(T,p);PE=points(E,p);must(#PT==44 && #PE==42,"complete affine lists");
  K=[0];R=[0];
  for(i=1,#PT,L=ellmul(T,PT[i],5);if(L!=[0],K=L;break));
  must(K!=[0] && ellmul(T,K,3)==[0],"first three-torsion basis point");
  for(i=1,#PT,L=ellmul(T,PT[i],5);if(L!=[0] && L!=K && L!=ellneg(T,K),R=L;break));
  must(R!=[0] && ellmul(T,R,3)==[0],"independent three-torsion basis point");
  ks=concat(vector(3,i,elladd(T,K,ellmul(T,R,i-1))),[R]);
  must(#Set(vector(4,i,ks[i][1]))==4,"four distinct cyclic kernel lines");
  pts=concat([[0]],PE);
  print("FIXTURE ",[p,lift(d),lift(a),lift(b),lift(E[4]),lift(E[5]),K,R,ks]);
  for(line=1,4,
    L=ks[line];lambda=(3*L[1]^2+a)/(2*L[2]);beta=L[2]-lambda*L[1];
    must(3*L[1]^2+a==2*L[2]*lambda,"tangent normalization");
    must((lambda*x+beta)^2-(x^3+a*x+b)==-(x-L[1])^3,"symbolic Miller norm identity");
    c=(27*L[2]-4*lambda^3)/(27*d);must(c!=0,"linear Weierstrass chart degenerates");
    a2=-lambda^2/(3*d);a4=-2*lambda*c/(9*d);a6=-c^2/(27*d);
    W=ellinit([0,a2,0,a4,a6],p);
    must(W.disc!=0 && ellcard(W)==43 && W.j!=E.j,"nonsingular nonmaximal quotient");
    listput(modeljs,W.j);
    ash=a4-a2^2/3;bsh=2*a2^3/27-a2*a4/3+a6;
    iv=ellisogeny(E,x-d*L[1]);V=ellinit(iv[1],p);
    must(V.j==W.j && ellcard(V)==43,"independent Velu target");
    must(ash*bsh*V[4]*V[5]!=0,"nonexceptional scaling formula");
    u2=bsh*V[4]/(ash*V[5]);must(issquare(u2),"Fp target scaling");u=sqrt(u2);
    must(ash==u^4*V[4] && bsh==u^6*V[5],"target equation scaling");
    images=vector(#pts);images[1]=[0];
    for(i=1,#PE,
      CP=lift3(PE[i],E,L,p,d,s);X=CP[1];C=CP[2];A=CP[3];B=CP[4];
      Z=CP[5];fa=CP[6];n=CP[7];
      must(Z^3==fa && norm2(Z,p)==n,"root and norm equations");
      must(d*C^2==X^3+a*X+b && A^2-d*B^2==-(X-L[1]),"source and descent equations");
      must(A^3+3*d*A*B^2+lambda*A^2-lambda*d*B^2-L[2]==0,"explicit plane cubic");
      must(X==L[1]-A^2+d*B^2 && C==-B*(3*A^2+d*B^2),"dual cover projection");
      must([d*X,d^2*C]==ellmul(E,PE[i],3),"dual composition on source");
      den=3*A-lambda;must(den!=0,"nonzero target has finite Weierstrass image");
      H=[c/den,c*B/den];must(ellisoncurve(W,H) && ellmul(W,H,43)==[0],"target membership/order");
      expected=ellisogenyapply(iv[2],PE[i]);
      if(i==1,if([(H[1]+a2/3)/u^2,H[2]/u^3]!=expected,u=-u));
      must([(H[1]+a2/3)/u^2,H[2]/u^3]==expected,"independent full Velu coordinates");
      must((Z*zeta)^3==fa && norm2(Z*zeta,p)!=n,"malformed component must be rejected");
      negative++;images[i+1]=H;total++;
      listput(rows,[line,PE[i],CP,H,expected]);
    );
    count_aff=0;for(ai=0,p-1,for(bi=0,p-1,
      A=Mod(ai,p);B=Mod(bi,p);
      if(A^3+3*d*A*B^2+lambda*A^2-lambda*d*B^2-L[2]==0,count_aff++)
    ));
    count_inf=0;for(ai=0,p-1,A=Mod(ai,p);if(A^3+3*d*A==0,count_inf++));
    must(count_aff==42 && count_inf==1 && count_aff+count_inf==ellcard(W),"complete plane count");
    for(i=1,#pts,for(jj=1,#pts,
      Psum=elladd(E,pts[i],pts[jj]);idx=0;
      for(ii=1,#pts,if(pts[ii]==Psum,idx=ii;break));must(idx!=0,"complete point lookup");
      must(elladd(W,images[i],images[jj])==images[idx],"all finite group laws");pairchecks++
    ));
    print("LINE ",[line,L,lambda,c,a2,a4,a6,lift(W.j),count_aff,count_inf,u]);
  );
  must(total==168 && pairchecks==7396 && negative==168,"frozen coverage totals");
  must(#Set(Vec(modeljs))==4,"distinct target j invariants");
  if(out!="",write(out,"fixture=",[p,d,a,b,ks],";");write(out,"rows=",Vec(rows),";"));
  print("PASS degree3/p43 all4 lines/168 nonzero images/7396 pair laws/168 malformed roots; anomalous geometry control only");
}
