D=x^3+x-2;N=1-3*x^2+18*x;l=N-3*D*x;
h=N*(3*x^2+1)+D*(6*x-18);g=3*N*x+3*D;
A=6*D*h+l*g;U=9*D^2*h+3*D*l*g+N*l^2;B=h*U;C=A^2-4*B;
check(ok,msg)=if(!ok,error(msg))
{
p=8317;q=36793;s=3420134893458360;
check(isprime(p)&&isprime(q)&&p%84==1&&q%84==1&&s%9240==0,"congruences");
check(polisirreducible(Mod(1,5)*h)&&polisirreducible(Mod(1,5)*l),"quartics");
P=subst(l,x,s);Q=subst(h,x,s);a=subst(A,x,s);
u=-P/p;v=-Q/q;
check(u>1&&v>1&&denominator(u)==1&&denominator(v)==1&&isprime(u)&&isprime(v),"prime cofactors");
check(#Set([p,q,u,v])==4,"disjoint support");
M=9240*p^2*q^2;
f=subst(l,x,s+M*x)/p;g=subst(h,x,s+M*x)/q;
check(content(f*g)==1 && poldegree(f*g)==8,"primitive progression");
for(i=1,7,
  z=[2,3,5,7,11,p,q][i];
  check(poldegree(Mod(1,z)*f*g)==0,"nonzero constant required")
);
check(kronecker(p,q)==-1&&kronecker(q,p)==-1&&kronecker(7,q)==1,"reciprocity");
check(P<0&&Q<0&&a>0&&a%7==5&&Q%7==2&&P%4==1&&(a/2)%4==3,"small primes");
E=ellinit([0,a,0,Q^3,0]);T=ellinit([0,-a/2,0,-7*P^3,0]);
check(E.disc==-1792*Q^6*P^3&&T.disc==16*(-7*P^3)^2*Q^3,"models");
check(elllocalred(E,p)[4]==3&&elllocalred(E,q)[4]==6&&elllocalred(T,p)[4]==6&&elllocalred(T,q)[4]==3,"components");
check(elltors(E)[1]==2&&elltors(T)[1]==2,"torsion");
print("parameter ",s,", certified prime cofactors ",u," and ",v);
print("separate quartics irreducible mod 5, primitive product, no fixed prime");
src=List();dst=List();miss7=0;miss2=0;
for(i=0,7,
  d=(-1)^bittest(i,0)*q^bittest(i,1)*v^bittest(i,2);
  if(kronecker(d,p)==1,miss7++;if(kronecker(d,7)==1,listput(src,d)));
  d=7^bittest(i,0)*p^bittest(i,1)*u^bittest(i,2);
  if(kronecker(d,q)==1,miss2++;if(d%4==1,listput(dst,d)))
);
check(Set(Vec(src))==Set([1,Q])&&Set(Vec(dst))==Set([1,7*p*u]),"descent witnesses");
check(miss7==4&&miss2==4,"dropped tests");
print("actual descent candidates ",#src," and ",#dst,", without 7 or 2 respectively ",miss7," and ",miss2);
print("two torsion witnesses on each curve, resulting rank cap ",valuation(#src*#dst,2)-2)
}
symb(z,w)=(1-kronecker(z,w))/2
{
nc=0; flips=0; nonsplit=0; skipped=0; savings=0;tight=0;
for(i=1,60,
 s=9240*i; P=subst(l,x,s);Q=subst(h,x,s);a=subst(A,x,s);
 pp=factor(abs(P))[,1];qq=factor(abs(Q))[,1];
 ps=select(z->valuation(P,z)%2,Vec(pp));qs=select(z->valuation(Q,z)%2,Vec(qq));
 skipped+=#pp+#qq-#ps-#qs;
 check(#ps>0 && #qs>0,"empty odd part");
 M=matrix(#ps,#qs,j,k,Mod(symb(qs[k],ps[j])+symb(-1,ps[j])*symb(qs[k],7),2));
 R=matrix(#qs,#ps,k,j,Mod(symb(ps[j],qs[k])+symb(7,qs[k])*symb(-1,ps[j]),2));
 check(M==R~,"corrected transpose");
 check(M*vector(#qs,j,1)~==0&&R*vector(#ps,j,1)~==0,"torsion vectors");
 for(j=1,#ps,for(k=1,#qs,
    nc++;flips+=symb(qs[k],ps[j])!=symb(ps[j],qs[k])
 ));
 nonsplit+=sum(j=1,#ps,symb(-2*a,ps[j]))+sum(k=1,#qs,symb(a,qs[k]));
 savings+=2*matrank(M);
 tight+=(#pp+#qq==2*matrank(M)+2)
);
check(flips>0&&nonsplit>0&&savings>0,"controls");
print("60 parameters, ",nc," pairs, ",flips," raw disagreements, ",nonsplit," nonsplit nodes");
print("removed ",savings," dimensions in aggregate, ",tight," zero caps, ",skipped," even valuations")
}
