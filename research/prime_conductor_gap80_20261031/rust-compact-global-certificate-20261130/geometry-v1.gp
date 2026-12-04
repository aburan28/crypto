\\ Exact finite controls; no clocks or security claims. See PROTOCOL.md.
must(v,msg)=if(!v,error(msg));
applyshort(P,u2,u)=if(P==[0],[0],[u2*P[1],u2*u*P[2]]);
{
 iferr(
 my(fixtures=read(getenv("GEOMETRY_FIXTURE")),out=getenv("GEOMETRY_OUT"),p=43,d=Mod(2,43),T=ellinit([27,36],43),E=ellinit([22,30],43));
 my(pointchecks=0,pairchecks=0,identities=0,table=List());
 must(isprime(p)&&ellcard(E)==43&&#fixtures==4&&kronecker(2,p)==-1,"degree3 domain");
 for(j=1,4,
  my(K=Mod(1,p)*fixtures[j][1],rows=fixtures[j][2],r=K[1],y0=K[2],m=(3*r^2+T.a4)/(2*y0),nu=y0-m*r);
  must(K!=[0]&&ellmul(T,K,3)==[0]&&#rows==42,"exact3 kernel/panel");
  my(F=a^3+3*d*a*b^2+m*a^2-m*d*b^2-y0,X=r-a^2+d*b^2,C=-3*a^2*b-d*b^3,R=a^3+3*d*a*b^2,L=m*X+nu);
  must((m*x+nu)^2-(x^3+T.a4*x+T.a6)==-(x-r)^3,"tangent norm polynomial");identities++;
  must(d*C^2-(X^3+T.a4*X+T.a6)==F*(R+L),"plane-to-auxiliary exact polynomial");identities++;
  my(D=4*m^3-27*y0,al=-D/(27*d),be=-m^2/(3*d),ga=-2*m/(9*d),de=-1/(27*d),uvar=3*a-m);
  must(D!=0,"birational chart nondegenerate");
  must(d*(uvar*b^2-al-be*uvar-ga*uvar^2-de*uvar^3)==F,"Weierstrass birational polynomial");identities++;
  my(W=ellinit([0,be,0,al*ga,al^2*de],p),Ws=ellinit([al*ga-be^2/3,2*be^3/27-be*al*ga/3+al^2*de],p));
  my(iso=ellisogeny(E,x-d*r),V=ellinit(iso[1],p),u2=V.a6*Ws.a4/(V.a4*Ws.a6),u=sqrt(u2),mapped=List(),source=List());
  must(W.disc!=0&&Ws.disc!=0&&Ws.j==V.j&&ellcard(Ws)==43,"explicit nonsingular quotient");
  must(V.a4==u2^2*Ws.a4&&V.a6==u2^3*Ws.a6,"quotient isomorphism");
  for(i=1,42,
   my(row=Mod(1,p)*rows[i],P=row[1..2],AA=row[5],BB=row[6],uu=3*AA-m,Q,Qv);
   must(ellisoncurve(E,P)&&subst(subst(F,a,AA),b,BB)==0&&uu!=0,"coordinate-only plane membership");
   must(subst(subst(X,a,AA),b,BB)==row[3]&&subst(subst(C,a,AA),b,BB)==row[4],"plane elimination matches native tuple");
   Q=[al/uu+be/3,al*BB/uu];must(ellisoncurve(Ws,Q),"explicit short quotient point");
   must(m+(3*al/(Q[1]-be/3))==3*AA&&Q[2]/(Q[1]-be/3)==BB,"birational inverse");
   Qv=ellisogenyapply(iso[2],P);if(i==1&&applyshort(Q,u2,u)!=Qv,u=-u);
   must(applyshort(Q,u2,u)==Qv,"explicit compact map equals independent Velu");
   listput(source,P);listput(mapped,Qv);pointchecks++;
  );
  must(#Set(Vec(source))==42,"exhaustive nonzero source coverage");
  listput(source,[0]);listput(mapped,[0]);
  for(i=1,43,for(k=1,43,
   my(S=elladd(E,source[i],source[k]),idx=setsearch(Set(Vec(source)),S));
   must(idx>0,"closed finite source group");
   my(QS=if(S==[0],[0],ellisogenyapply(iso[2],S)));
   must(elladd(V,mapped[i],mapped[k])==QS,"all finite addition pairs");pairchecks++;
  ));
  listput(table,lift([K,[Ws.a4,Ws.a6],[V.a4,V.a6],u2,u,42,43^2]));
 );
 write(Str(out,"/degree3-certificate.gpvec"),Vec(table));
 print("PASS degree3: ",identities," exact polynomial identities; ",pointchecks," explicit forward/inverse/Velu coordinate checks; ",pairchecks," group pairs");
 my(p5=131,d5=Mod(2,131),T5=ellinit([-152,722],131));
 if(ellcard(T5)!=125,T5=ellinit([4*T5.a4,8*T5.a6],131));
 my(E5=ellinit([4*T5.a4,8*T5.a6],131),reps=List(),seen=Set([]),tpoints=0);
 must(isprime(p5)&&ellcard(T5)==125&&ellcard(E5)==139&&kronecker(2,p5)==-1,"CM19 degree5 domain");
 must((p5+1-ellcard(T5))^2-4*p5==-19*5^2,"CM19 Frobenius order");
 for(xx=0,p5-1,for(yy=0,p5-1,
  my(P=Mod(1,p5)*[xx,yy]);if(ellisoncurve(T5,P)&&ellmul(T5,P,5)==[0],
   tpoints++;
   my(line=Set(vector(4,k,lift(ellmul(T5,P,k)))));
   if(!setsearch(seen,line),seen=setunion(seen,Set([line]));listput(reps,P));
  )
 ));
 must(tpoints==24&&#reps==6,"all degree5 cyclic lines");
 my(horiz=0,desc=0,psi,psiV,usq,uu,witnesses=List());
 for(j=1,6,my(isoj=ellisogeny(T5,reps[j]),Vj=ellinit(isoj[1],p5));if(Vj.j==T5.j,
  horiz++;if(horiz==1,psi=isoj;psiV=Vj;usq=Vj.a6*T5.a4/(Vj.a4*T5.a6);uu=sqrt(usq));
 ,desc++));
 must(horiz==2&&desc==4,"two horizontal/four descending controls");
 must(psiV.a4==usq^2*T5.a4&&psiV.a6==usq^3*T5.a6,"CM5 self-isomorphism");
 for(j=1,6,
  my(K=reps[j],PK=ellisogenyapply(psi[2],K),wv,Vj=ellinit(ellisogeny(T5,K)[1],p5));
  if(PK!=[0],PK=[PK[1]/usq,PK[2]/(usq*uu)]);
  must(ellisoncurve(T5,PK),"CM5 action membership");
  wv=if(PK==[0],Mod(1,p5),ellweilpairing(T5,K,PK,5));
  must((wv==1)==(Vj.j==T5.j),"CM-stability distinguishes horizontal move");
  listput(witnesses,lift([K,Vj.j,wv]));
 );
 write(Str(out,"/horizontal5-certificate.gpvec"),lift([p5,T5.a4,T5.a6,T5.j,tpoints,horiz,desc,Vec(witnesses)]));
 print("PASS degree5 CM19:24 torsion points;6 lines;2 horizontal/4 descending;6 independent CM-stability comparisons");
 ,failure,print(failure);quit(2));
}
quit(0);
