\\ Independent mathematical revalidation of the native-generated candidate.
must(v,msg)=if(!v,error(msg));
linepoint(P)=Str(lift(P[1])," ",lift(P[2]));
{
 iferr(
 my(v=read(getenv("CANDIDATE_AUDIT_INPUT")),pr=v[1],degree=v[2],q=v[3],N=v[4],NT=v[5],aa=v[6][1],bb=v[6][2],a=v[7][1],b=v[7][2],K=v[8],S=v[10],G=v[11],T,E,t,disc,h,iso5,C5,u2,u,psiK,ewitness,R=[0],epair=0,folder=getenv("CANDIDATE_OUT"));
 must(isprime(pr)&&isprime(degree)&&isprime(q),"prime parameters");
 must(exponent(degree)+1==44&&exponent(q)+1==32&&exponent(pr)+1>=89&&exponent(pr)+1<=91,"requested degree bits");
 must(pr==5*degree^2-degree+1&&N==5*degree^2-2*degree+4&&NT==5*degree^2,"family identities");
 must(N%q==0&&N%q^2!=0&&degree!=q&&degree!=pr,"subgroup/degree coprimality");
 must(N/q<2^64,"endpoint cofactor width");
 must(sqrtint((degree-1)\4)<=2200000&&((degree-1)\2)\(2*sqrtint((degree-1)\4))<=2200000,"declared evaluator window");
 must(kronecker(2,pr)==-1&&Mod(a,pr)==Mod(4*aa,pr)&&Mod(b,pr)==Mod(8*bb,pr),"twist identity");
 T=ellinit([0,0,0,aa,bb],pr);E=ellinit([0,0,0,a,b],pr);
 must(ellcard(T)==NT&&ellcard(E)==N,"fresh independent point counts");
 t=pr+1-N;disc=t^2-4*pr;must(t==degree-2&&disc==-19*degree^2&&gcd(t,pr)==1,"ordinary CM trace/discriminant");
 h=polclass(-19);must(h==x+884736&&qfbclassno(-19)==1&&subst(h,x,E.j)==0,"source maximal order");
 must(ellisoncurve(T,K)&&K!=[0]&&ellmul(T,K,degree)==[0],"exact auxiliary kernel order");
 must(ellisoncurve(T,S)&&S!=[0]&&ellmul(T,S,5)==[0],"exact5-torsion witness");
 must(ellisoncurve(E,G)&&G!=[0]&&ellmul(E,G,q)==[0],"exact chosen subgroup generator");
 must(#v[12]==3&&#v[13]==3&&v[12][1]==1,"declared three-point panel");
 for(jj=1,3,must(v[12][jj]>=1&&v[12][jj]<q&&ellmul(E,G,v[12][jj])==v[13][jj],"native target law"));
 for(jj=1,#v[9],my(P=v[9][jj]);must(ellisoncurve(T,P)&&P!=[0]&&ellmul(T,P,degree)==[0],"probe ell-order");if(R==[0],my(e=ellweilpairing(T,K,P,degree));if(e!=1,R=P;epair=lift(e))));
 must(R!=[0],"no independent auxiliary probe");
 iso5=ellisogeny(T,S);C5=ellinit(iso5[1],pr);must(C5.j==T.j,"five-isogeny not horizontal");
 u2=C5.a6*T.a4/(C5.a4*T.a6);u=sqrt(u2);
 must(C5.a4==u2^2*T.a4&&C5.a6==u2^3*T.a6,"normalized CM isomorphism");
 psiK=ellisogenyapply(iso5[2],K);psiK=[psiK[1]/u2,psiK[2]/(u2*u)];must(ellisoncurve(T,psiK),"CM action membership");
 ewitness=lift(ellweilpairing(T,K,psiK,degree));must(ewitness!=1,"kernel CM-stable: horizontal candidate rejected");
 write(Str(folder,"/probe.txt"),pr," ",aa," ",bb," ",degree," ",K[1]," ",K[2]," 1");write(Str(folder,"/probe.txt"),linepoint(R));
 write(Str(folder,"/source-certificate.gpvec"),lift([pr,degree,q,N,NT,t,disc,E.j,ewitness,epair,u2,psiK,R]));
 print("PASS generated source/auxiliary counts, maximal source, chosen subgroup and3 targets, exact kernel, independent probe and non-CM-stable descending line; quotient not evaluated");
 ,failure,print(failure);quit(2));
}
quit(0);
