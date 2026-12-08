\\ Input validation for the exact original signed80-bit coordinate case.
must(v,msg)=if(!v,error(msg));
integers(line)=apply(s->eval(s),strsplit(line," "));
{
 iferr(
 my(lines=readstr(getenv("ORIGINAL80_INPUT")),h=integers(lines[1]),meta=integers(readstr(getenv("ORIGINAL80_SOURCE"))[1]),pr=h[1],a=h[2],b=h[3],degree=h[4],K=[h[5],h[6]],q=meta[7],G=[meta[8],meta[9]],N=meta[10],E,t,D,S,iso,C,u2,u,psi,ewitness,folder=getenv("ORIGINAL80_OUT"));
 must(#h==7&&h[7]==33&&#lines==34,"exact original33-point input shape");
 must(isprime(pr)&&isprime(degree)&&isprime(q)&&exponent(degree)+1==80,"prime parameters and degree bits");
 must(meta[1]==pr&&meta[2]==a&&meta[3]==b&&meta[4]==degree&&meta[5]==K[1]&&meta[6]==K[2],"same original source/header");
 E=ellinit([0,0,0,a,b],pr);must(ellcard(E)==N,"fresh source cardinality");
 t=pr+1-N;D=t^2-4*pr;
 must(D==-28*degree^2&&gcd(t,pr)==1&&E.j==-3375&&polclass(-7)==x+3375,"ordinary maximal CM source; Frobenius conductor2ell");
 must(N%q==0&&N%q^2!=0&&gcd(degree,q)==1&&ellisoncurve(E,G)&&G!=[0]&&ellmul(E,G,q)==[0],"chosen subgroup/cofactor");
 must(ellisoncurve(E,K)&&K!=[0]&&ellmul(E,K,degree)==[0],"exact original kernel order");
 for(jj=2,34,my(P=integers(lines[jj]));must(#P==2&&ellisoncurve(E,P)&&P!=[0]&&ellmul(E,P,q)==[0],"original nonkernel q-point"));
 S=[Mod(7,pr)+sqrt(Mod(-7,pr)),0];must(ellisoncurve(E,S),"horizontal2-kernel");
 iso=ellisogeny(E,S);C=ellinit(iso[1],pr);must(C.j==E.j,"horizontal CM2-isogeny");
 u2=C.a6*E.a4/(C.a4*E.a6);u=sqrt(u2);
 must(C.a4==u2^2*E.a4&&C.a6==u2^3*E.a6,"normalized CM isomorphism");
 psi=ellisogenyapply(iso[2],K);psi=[psi[1]/u2,psi[2]/(u2*u)];must(ellisoncurve(E,psi),"CM image membership");
 ewitness=lift(ellweilpairing(E,K,psi,degree));must(ewitness!=1,"original kernel is CM-stable: descending lead rejected");
 write(Str(folder,"/source80-certificate.gpvec"),lift([pr,degree,q,N,t,D,E.j,ewitness,psi]));
 print("PASS original signed80-bit input: fresh ordinary maximal source, exact ell-kernel and33 chosen subgroup points, non-CM-stable kernel; prime End-ratio80-bit existence supported, explicit quotient/images not evaluated");
 ,failure,print(failure);quit(2));
}
quit(0);
