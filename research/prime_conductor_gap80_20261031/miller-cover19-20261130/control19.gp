\\ Frozen proposed nonanomalous control. Do not run during the44-bit dual.
\\ The dense Riemann--Roch function is independent of binary Miller evaluation.
must(b,msg)=if(!b,error(msg));
quoted(v)=Str("\"",v,"\"");
pointjson(P)=Str("[",quoted(lift(P[1])),",",quoted(lift(P[2])),"]");
allpoints(E,p)={
  my(v=List(),xv,r,y);
  for(i=0,p-1,
    xv=Mod(i,p);r=xv^3+E[4]*xv+E[5];
    if(issquare(r),y=sqrt(r);listput(v,[xv,y]);if(y!=0,listput(v,[xv,-y])))
  );Vec(v)
};
dense_function(K,at,bt,ell)={
  my(h=(ell-1)/2,xx=K[1]+u,Y=K[2]+O(u^(ell+1)),F,M,rhs,co,A,B,jet,basis,detM);
  F=xx^3+at*xx+bt;
  for(i=1,ell,Y+=(polcoef(F,i)-polcoef(Y^2,i))/(2*K[2])*u^i);
  basis=concat(vector(h+1,i,xx^(i-1)),vector(h-1,i,xx^(i-1)*Y));
  must(#basis==ell-1,"dense basis size");
  M=matrix(ell-1,ell-1,i,j,polcoef(basis[j],i-1));
  rhs=vector(ell-1,i,polcoef(xx^(h-1)*Y,i-1))~;
  detM=matdet(M);must(detM!=0,"singular independent Taylor system");
  co=matsolve(M,rhs);
  A=sum(i=0,h,co[i+1]*x^i);
  B=sum(i=0,h-2,co[h+2+i]*x^i)-x^(h-1);
  jet=subst(A,x,xx)+subst(B,x,xx)*Y;
  for(i=0,ell-1,must(polcoef(jet,i)==0,"dense function jet below ell"));
  must(polcoef(jet,ell)!=0,"dense function must have exact ell-order zero");
  must(poldegree(A)<=h && poldegree(B)==h-1 && polcoef(B,h-1)+1==0,"monic t=-x/y normalization");
  must(A^2-B^2*(x^3+at*x+bt)==-(x-K[1])^ell,"global dense Miller norm polynomial");
  [A,B,detM]
};
dense_lift(R,K,A,B,at,bt,p,d,s,ell,e,k)={
  my(X=R[1]/d,C=R[2]/d^2,fa,n,Z,zr,zi);
  must(d*C^2==X^3+at*X+bt,"auxiliary source equation");
  fa=subst(A,x,X)+subst(B,x,X)*C*s;n=-(X-K[1]);
  must(fa!=0 && n!=0,"exceptional dense root chart");
  must(fa*fa^p==n^ell,"dense value norm");
  Z=fa^e/n^k;
  must(Z^ell==fa && Z*Z^p==n,"dense root and prescribed norm");
  zr=polcoef(lift(Z),0);zi=polcoef(lift(Z),1);
  must(zr^2-d*zi^2==n,"descended norm component");
  [X,C,zr,zi,polcoef(lift(fa),0),polcoef(lift(fa),1),n]
};
{
  my(p=1787,ell=19,d=Mod(2,1787),j=Mod(-884736,1787),kap,at,bt,T,E,NT=1805,N=1771);
  my(s=Mod(z,Mod(1,1787)*(z^2-2)),out=getenv("MILLER19_OUT"));
  my(PT,PE,K=[0],R=[0],L,span,ks,qs=[7,11,23],Gs=vector(3),Qpoints=vector(3));
  my(f,A,B,Mdet,hker,iv,V,CP,RP,P,H,expected,points_json,input,caseid=0);
  my(horizontal=0,descending=0,query_total=0,fibre_total=0,per_line=0,targetjs=List());
  my(e=lift(Mod(ell,p+1)^(-1)),k=(ell*e-1)/(p+1),cert=Str(out,"/source-certificate.gpvec"));
  must(isprime(p) && isprime(ell) && !issquare(d) && (p-1)%ell==0,"field and prime degree conditions");
  must(j!=0 && j!=Mod(1728,p),"nonexceptional CM source");
  must(gcd(ell,N)==1 && N==7*11*23 && NT==5*ell^2,"declared source orders");
  must((p+1-N)^2-4*p==-19*ell^2 && (p+1-N)%p!=0,"ordinary Frobenius discriminant");
  kap=j/(1728-j);at=3*kap;bt=2*kap;T=ellinit([at,bt],p);
  if(ellcard(T)!=NT,at*=d^2;bt*=d^3;T=ellinit([at,bt],p));
  E=ellinit([d^2*at,d^3*bt],p);
  must(T.j==j && E.j==j && ellcard(T)==NT && ellcard(E)==N,"fresh CM source counts");
  PT=allpoints(T,p);PE=allpoints(E,p);must(#PT==NT-1 && #PE==N-1,"complete source point enumeration");
  for(i=1,#PT,L=ellmul(T,PT[i],5);if(L!=[0] && ellmul(T,L,ell)==[0],K=L;break));
  must(K!=[0],"first ell-torsion basis point");span=Set(vector(ell,i,ellmul(T,K,i-1)));
  for(i=1,#PT,L=ellmul(T,PT[i],5);if(L!=[0] && ellmul(T,L,ell)==[0] && !setsearch(span,L),R=L;break));
  must(R!=[0],"independent full ell-torsion basis");
  ks=concat(vector(ell,i,elladd(T,K,ellmul(T,R,i-1))),[R]);
  must(#Set(vector(ell+1,i,ks[i][1]))==ell+1,"all20 distinct cyclic lines");
  for(qi=1,3,
    must(isprime(qs[qi]) && N%qs[qi]==0 && gcd(qs[qi],ell)==1,"prime subgroup cohort");
    Gs[qi]=[0];
    for(i=1,#PE,P=ellmul(E,PE[i],N/qs[qi]);if(P!=[0],Gs[qi]=P;break));
    must(Gs[qi]!=[0] && ellmul(E,Gs[qi],qs[qi])==[0],"exact prime subgroup generator");
    Qpoints[qi]=vector(qs[qi]-1,i,ellmul(E,Gs[qi],i));
    must(#Set(Qpoints[qi])==qs[qi]-1,"distinct complete nonzero subgroup");
  );
  must(#Set(concat(concat(Qpoints[1],Qpoints[2]),Qpoints[3]))==38,"38 distinct declared source queries");
  write(cert,"source_certificate=",[p,ell,d,N,NT,at,bt,E[4],E[5],K,R,ks,qs,Gs,PE],";");
  print("SOURCE ",[p,ell,d,N,NT,at,bt,E[4],E[5],K,R,qs,Gs,#PT,#PE]);
  for(line=1,ell+1,
    L=ks[line];f=dense_function(L,at,bt,ell);A=f[1];B=f[2];Mdet=f[3];
    hker=prod(i=1,(ell-1)/2,x-d*ellmul(T,L,i)[1]);
    must(poldegree(hker)==(ell-1)/2,"complete same-kernel Velu polynomial");
    iv=ellisogeny(E,hker);V=ellinit(iv[1],p);
    must(V.disc!=0 && ellcard(V)==N,"fresh independent Velu quotient count");
    if(V.j==E.j,horizontal++,descending++);listput(targetjs,V.j);
    write(Str(out,"/dense-polynomials.gpvec"),Str("dense_line",line,"="),[L,A,B,Mdet,hker,iv[1],V.j],";");
    per_line=0;
    for(pi=1,#PE,
      CP=dense_lift(PE[pi],L,A,B,at,bt,p,d,s,ell,e,k);
      per_line++;fibre_total++;
    );
    must(per_line==1770,"complete finite source-projection fibre coverage");
    print("FIBRES ",[line,per_line]);
    for(qi=1,3,
      caseid++;expected=vector(qs[qi]-1);points_json="[";
      for(i=1,#Qpoints[qi],
        P=Qpoints[qi][i];RP=ellmul(E,P,ell);must(RP!=[0],"coprime forward source multiplication");
        CP=dense_lift(RP,L,A,B,at,bt,p,d,s,ell,e,k);
        H=ellisogenyapply(iv[2],P);
        must(H!=[0] && ellisoncurve(V,H) && ellmul(V,H,qs[qi])==[0],"independent same-kernel quotient subgroup");
        must(H==ellmul(V,ellisogenyapply(iv[2],Gs[qi]),i),"independent Velu subgroup scalar law");
        expected[i]=concat(vector(2,jj,lift(P[jj])),vector(7,jj,lift(CP[jj])));
        points_json=Str(points_json,if(i>1,",",""),pointjson(P));query_total++;
      );
      points_json=Str(points_json,"]");
      input=Str("{\"schema\":\"conductor.miller-coordinate-input/v1\",",
        "\"source_object_uid\":\"cm19-p1787-E\",\"cover_object_uid\":\"cm19-p1787-cover19-line",line,"\",",
        "\"p\":\"1787\",\"ell\":\"19\",\"d\":\"2\",",
        "\"source\":",pointjson([E[4],E[5]]),",\"auxiliary\":",pointjson([at,bt]),",\"kernel\":",pointjson(L),",",
        "\"subgroup_order\":",quoted(qs[qi]),",\"source_group_order\":\"1771\",",
        "\"points\":",points_json,",\"external_parameter_certificate\":",quoted(cert),"}");
      write(Str(out,"/input-case",caseid,".json"),input);
      write(Str(out,"/expected-case",caseid,".gpvec"),"expected=",expected,";");
    );
    print("LINE ",[line,L,V.j,iv[1],Mdet,38]);
  );
  must(horizontal==1 && descending==19 && #Set(Vec(targetjs))==20,"all-line horizontal/descending classification");
  must(caseid==60 && query_total==760 && fibre_total==35400,"frozen complete coverage totals");
  print("PASS degree19/p1787:20lines,60contexts,760dense query witnesses,35400finite projection fibres,1horizontal/19descending; native parity and geometric normalization remain separate");
}
