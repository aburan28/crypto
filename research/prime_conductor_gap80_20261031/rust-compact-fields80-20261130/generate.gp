\\ Deterministic synthetic additional fields, fixed ell and q. No timing claim.
must(b,s)=if(!b,error(s));
findpoint(T,m,n,start)= {
 my(p=T.p);
 for(x0=start,start+4095,
  my(x=Mod(x0,p),rhs=x^3+T.a4*x+T.a6);
  if(issquare(rhs),my(P=ellmul(T,[x,sqrt(rhs)],m));
   if(P!=[0]&&ellmul(T,P,n)==[0],return([P,x0+1]));
  );
 );error("bounded point search exhausted");
};
{
 iferr(
 my(out=getenv("FIELDS_OUT"),ell=604462909808096348171963,q=2489023279,s=lift(sqrt(Mod(-19,q))),j0,step=80*q,found=0,oldp=5*ell^2-ell+1);
 must(isprime(ell)&&isprime(q)&&exponent(ell)+1==80,"fixed certified primes");
 s=min(s,q-s);j0=lift(chinese(Mod(4,q)/Mod(ell,q)+Mod(s,q),Mod(1,80)));
 must(j0%80==1&&((j0*ell-4)^2+19*ell^2)%q==0,"CRT root");
 write(Str(out,"/progression.gpvec"),[ell,q,s,j0,step]);
 for(index=0,4095,
  my(j=j0+index*step,A=(j^2+19)/4,p=A*ell^2-j*ell+1,prime);
  if(p==oldp,write(Str(out,"/search-events.gpvec"),[index,j,p,"old-field-excluded"]);next);
  if(exponent(p)+1>256,error("field width exceeds qualified backend"));
  prime=isprime(p);write(Str(out,"/search-events.gpvec"),[index,j,p,prime]);
  if(!prime,next);
  found++;my(folder=Str(out,"/field",found),NT=A*ell^2,N=A*ell^2-2*j*ell+4,tT=2-j*ell,T=ellinit([-152,722],p),actual);
  must(p%8==3&&A%5==0&&N%q==0&&N%q^2!=0&&gcd(N,ell)==1,"fixed-domain arithmetic");
  actual=ellcard(T);
  if(actual!=NT,must(actual==2*(p+1)-NT,"CM19 unexpected base trace");T=ellinit([4*T.a4,8*T.a6],p));
  must(ellcard(T)==NT,"auxiliary count");
  my(E=ellinit([4*T.a4,8*T.a6],p));must(ellcard(E)==N,"source count");
  must((p+1-NT)==tT&&tT^2-4*p==-19*ell^2&&gcd(tT,p)==1,"ordinary CM19 discriminant");
  my(got=findpoint(T,NT/5,5,0),S5=got[1],iso=ellisogeny(T,S5),V5=ellinit(iso[1],p),u2,u);
  must(V5.j==T.j,"horizontal CM5 quotient");u2=V5.a6*T.a4/(V5.a4*T.a6);u=sqrt(u2);
  must(V5.a4==u2^2*T.a4&&V5.a6==u2^3*T.a6,"CM5 isomorphism");
  my(K=[0],psiK,wit=1,start=0);
  for(attempt=1,4096,
   got=findpoint(T,A,ell,start);K=got[1];start=got[2];
   psiK=ellisogenyapply(iso[2],K);psiK=[psiK[1]/u2,psiK[2]/(u2*u)];
   must(ellisoncurve(T,psiK),"CM image membership");wit=ellweilpairing(T,K,psiK,ell);
   if(wit!=1,break);
  );
  must(K!=[0]&&wit!=1,"nonstable kernel search exhausted");
  got=findpoint(E,N/q,q,0);my(G=got[1],panel=vector(3,i,lift(ellmul(E,G,i))));
  write(Str(folder,"/candidate-audit.gpvec"),lift([p,ell,q,N,NT,[T.a4,T.a6],[E.a4,E.a6],K,[psiK],S5,G,[1,2,3],panel]));
  write(Str(folder,"/j.gpvec"),j);
  write(Str(folder,"/generation-receipt.gpvec"),lift([index,j,p,ell,q,A,NT,N,tT,T.j,u2,wit]));
  print("GENERATED field",found," pbits=",exponent(p)+1," j=",j," p=",p);
  if(found==2,break);
 );
 must(found==2,"bounded field search found fewer than two fields");
 print("PASS two additional fixed80/q32 fields generated; independent source/native qualification still pending");
 ,failure,print(failure);quit(2));
}
quit(0);
