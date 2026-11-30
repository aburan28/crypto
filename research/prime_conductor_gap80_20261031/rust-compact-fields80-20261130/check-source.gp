\\ Independent mathematical revalidation of the native-generated candidate.
must(v,msg)=if(!v,error(msg));
linepoint(P)=Str(lift(P[1])," ",lift(P[2]));
{
 iferr(
 my(j=read(getenv("FIELD_J_INPUT")),A=(j^2+19)/4,v=read(getenv("CANDIDATE_AUDIT_INPUT")),pr=v[1],degree=v[2],q=v[3],N=v[4],NT=v[5],aa=v[6][1],bb=v[6][2],a=v[7][1],b=v[7][2],K=v[8],S=v[10],G=v[11],T,E,t,disc,h,iso5,C5,u2,u,psiK,ewitness,R=[0],epair=0,folder=getenv("CANDIDATE_OUT"));
 must(isprime(pr)&&isprime(degree)&&isprime(q),"prime parameters");
 must(exponent(degree)+1==80&&exponent(q)+1==32&&exponent(pr)+1>=161&&exponent(pr)+1<=256,"requested degree bits");
 must(j>1&&j%80==1&&pr==A*degree^2-j*degree+1&&N==A*degree^2-2*j*degree+4&&NT==A*degree^2,"family identities");
 must(N%q==0&&N%q^2!=0&&degree!=q&&degree!=pr,"subgroup/degree coprimality");
 must(N/q>=2^128,"declared wide cofactor; old endpoint backend is inapplicable");
 \\ New compact-function experiment; old square-root-window evaluator is not invoked.
 must(kronecker(2,pr)==-1&&Mod(a,pr)==Mod(4*aa,pr)&&Mod(b,pr)==Mod(8*bb,pr),"twist identity");
 T=ellinit([0,0,0,aa,bb],pr);E=ellinit([0,0,0,a,b],pr);
 must(ellcard(T)==NT&&ellcard(E)==N,"fresh independent point counts");
 t=pr+1-N;disc=t^2-4*pr;must(t==j*degree-2&&disc==-19*degree^2&&gcd(t,pr)==1,"ordinary CM trace/discriminant");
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
 my(panel=vector(32,i,lift(ellmul(E,G,i))),cofactor=N/q);
 must(#Set(panel)==32,"distinct source panel");
 for(i=1,32,must(ellmul(E,panel[i],q)==[0]&&panel[i]!=[0],"panel subgroup"));
 write(Str(folder,"/panel.gpvec"),panel);
 my(js=Str("{\"schema\":\"conductor.miller-coordinate-input/v1\",\"source_object_uid\":\"",getenv("SOURCE_UID"),"\",\"cover_object_uid\":\"",getenv("COVER_UID"),"\",\"p\":\"",pr,"\",\"ell\":\"",degree,"\",\"d\":\"2\",\"source\":[\"",lift(a),"\",\"",lift(b),"\"],\"auxiliary\":[\"",lift(aa),"\",\"",lift(bb),"\"],\"kernel\":[\"",lift(K[1]),"\",\"",lift(K[2]),"\"],\"subgroup_order\":\"",q,"\",\"source_group_order\":\"",N,"\",\"external_parameter_certificate\":\"source-certificate.gpvec (independent GP; global compact geometry pending)\",\"points\":["));
 for(i=1,32,js=Str(js,if(i>1,",",""),"[\"",panel[i][1],"\",\"",panel[i][2],"\"]"));
 write(Str(folder,"/native-input.json"),js,"]}");
 write(Str(folder,"/source-certificate.gpvec"),lift([pr,degree,q,N,NT,t,disc,E.j,ewitness,epair,u2,psiK,R]));
 print("PASS80 additional source primality/counts/CM19/nonsquare/exactkernel/nonstable witness and32 coordinate-only queries; compact quotient geometry and conventional80 crossing pending");
 ,failure,print(failure);quit(2));
}
quit(0);
