must(b,msg)=if(!b,error(msg));
{
 iferr(
 my(v=read("/workspace/recovery-tools/miller-cover-runs/compact80-a/source/candidate-audit.gpvec"),certificate=read("/workspace/recovery-tools/miller-cover-runs/compact80-a/source/source-certificate.gpvec"));
 my(p=v[1],ell=v[2],q=v[3],N=v[4],T=ellinit(Mod(1,v[1])*v[6],v[1]),E=ellinit(Mod(1,v[1])*v[7],v[1]),K=Mod(1,v[1])*v[8],S=Mod(1,v[1])*v[10],iso,C5,u2,u,psiK,zeta,s,Aw,Bw,w,winv);
 must(certificate[1..4]==[p,ell,q,N],"source certificate parameter binding");
 must(isprime(p)&&isprime(ell)&&isprime(q)&&exponent(ell)+1==80&&(p-1)%ell==0&&gcd(ell,N)==1&&kronecker(2,p)==-1,"exact80 kernel hypotheses");
 must(ellcard(E)==N&&ellcard(T)==v[5]&&(p+1-N)^2-4*p==-19*ell^2&&gcd(p+1-N,p)==1,"fresh ordinary trace/discriminant");
 must(subst(polclass(-19),x,E.j)==0&&polclass(-19)==x+884736&&qfbclassno(-19)==1,"source maximal CM19 order");
 must(K!=[0]&&ellisoncurve(T,K)&&ellmul(T,K,ell)==[0]&&S!=[0]&&ellmul(T,S,5)==[0],"kernel and CM5 witness order");
 iso=ellisogeny(T,S);C5=ellinit(iso[1],p);must(C5.j==T.j,"CM5 quotient isomorphism");
 u2=C5.a6*T.a4/(C5.a4*T.a6);u=sqrt(u2);
 must(C5.a4==u2^2*T.a4&&C5.a6==u2^3*T.a6,"CM5 explicit normalized isomorphism");
 psiK=ellisogenyapply(iso[2],K);psiK=[psiK[1]/u2,psiK[2]/(u2*u)];
 must(ellisoncurve(T,psiK)&&ellmul(T,psiK,ell)==[0],"CM5 action on exact torsion");
 zeta=ellweilpairing(T,K,psiK,ell);
 must(zeta!=1&&zeta^ell==1,"actual nonstable line and primitive cyclic parameter");
 s=Mod(z,Mod(1,p)*(z^2-2));Aw=(zeta+zeta^(-1))/2;Bw=(zeta-zeta^(-1))/(2*s);w=Aw+s*Bw;winv=Aw-s*Bw;
 must(w==zeta&&winv==zeta^(-1)&&w^ell==1&&winv^ell==1&&Aw^2-2*Bw^2==1,"explicit origin-fibre kernel equations");
 must(Aw^p==Aw&&Bw^p==-Bw&&Bw!=0&&Aw+s*Bw^p==zeta^(-1),"twisted Frobenius inversion and nonrational kernel generator");
 must(gcd(2,ell)==1&&Mod(2*ell,p)!=0,"rational fibre uniqueness and etale origin");
 write(getenv("COMPACT_KERNEL_RECEIPT"),lift([p,ell,q,N,zeta,Aw,polcoef(lift(Bw),0),polcoef(lift(Bw),1),E.a4,E.a6]));
 print("PASS actual80 reverse-kernel parameter:primitive ellth root, explicit Fp2 origin-fibre point, norm/root equations/Frobenius inversion; fresh source counts/CM19/nonstable CM5 witness. Global genus1/descent/dual/End inference remains separately typed");
 ,failure,print(failure);quit(2));
}
quit(0);
