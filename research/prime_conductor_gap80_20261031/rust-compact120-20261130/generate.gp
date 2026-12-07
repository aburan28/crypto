\\ Exact certification and deterministic points, separate from Rust MR filtering.
must(b,s)=if(!b,error(s));
findpoint(T,m,n,start)={
 for(x0=start,start+4095,
  my(x=Mod(x0,T.p),rhs=x^3+T.a4*x+T.a6);
  if(issquare(rhs),my(P=ellmul(T,[x,sqrt(rhs)],m));
   if(P!=[0]&&ellmul(T,P,n)==[0],return([P,x0+1]));
  );
 );error("bounded point search exhausted");
};
{
 iferr(
 my(v=read(getenv("SEARCH_CANDIDATE")),folder=getenv("CANDIDATE_OUT"),p=v[1],ell=v[2],q=v[3],N=v[4],NT=v[5],T,actual);
 must(isprime(p)&&isprime(ell)&&isprime(q),"exact prime certification failed");
 must(exponent(ell)+1==120&&exponent(q)+1==32&&exponent(p)+1<=256,"frozen bounds");
 must(ell%80==43&&p==5*ell^2-ell+1&&NT==5*ell^2&&N==5*ell^2-2*ell+4,"frozen family");
 must(p%8==3&&N%q==0&&N%q^2!=0&&gcd(N,ell)==1,"source subgroup structure");
 T=ellinit([-152,722],p);actual=ellcard(T);
 if(actual!=NT,must(actual==2*(p+1)-NT,"unexpected CM19 trace");T=ellinit([4*T.a4,8*T.a6],p));
 must(ellcard(T)==NT,"fresh auxiliary count");
 my(E=ellinit([4*T.a4,8*T.a6],p));must(ellcard(E)==N,"fresh source count");
 my(got=findpoint(T,NT/5,5,0),S5=got[1],iso=ellisogeny(T,S5),V5=ellinit(iso[1],p),u2,u);
 must(V5.j==T.j,"CM5 quotient");u2=V5.a6*T.a4/(V5.a4*T.a6);u=sqrt(u2);
 must(V5.a4==u2^2*T.a4&&V5.a6==u2^3*T.a6,"CM5 self-isomorphism");
 my(K=[0],psiK,wit=1,start=0);
 for(attempt=1,4096,
  got=findpoint(T,5,ell,start);K=got[1];start=got[2];
  psiK=ellisogenyapply(iso[2],K);psiK=[psiK[1]/u2,psiK[2]/(u2*u)];
  must(ellisoncurve(T,psiK),"CM image membership");wit=ellweilpairing(T,K,psiK,ell);
  if(wit!=1,break);
 );
 must(K!=[0]&&wit!=1,"nonstable kernel search exhausted");
 got=findpoint(E,N/q,q,0);my(G=got[1],panel=vector(3,i,lift(ellmul(E,G,i))));
 write(Str(folder,"/candidate-audit.gpvec"),lift([p,ell,q,N,NT,[T.a4,T.a6],[E.a4,E.a6],K,[psiK],S5,G,[1,2,3],panel]));
 write(Str(folder,"/j.gpvec"),1);
 write(Str(folder,"/generation-receipt.gpvec"),lift([p,ell,q,NT,N,2-ell,T.j,u2,wit]));
 print("PASS120 exact primes, fresh orders, CM5 and nonstable kernel generated; independent source replay and native images pending");
 ,failure,print(failure);quit(2));
}
quit(0);
