check(ok,msg)=if(!ok,error(msg))
D=x^3+x-2;N=1-3*x^2+18*x;l=N-3*D*x;
h=N*(3*x^2+1)+D*(6*x-18);g=3*N*x+3*D;
A=6*D*h+l*g;U=9*D^2*h+3*D*l*g+N*l^2;B=h*U;C=A^2-4*B;
{
E=ellinit([0,0,0,1,-2]);
check(polisirreducible(elldivpol(E,3)) && valuation(E.disc,7)==1,"residual image");
check(l==-elldivpol(E,3) && U==h^2 && C==-112*l^3,"pencil");
check(abs(polresultant(l,h))==2^16*3^6*7^4,"resultant");
check(poldisc(l)==-2^16*3^3*7^2 && poldisc(h)==-2^20*3^3*7^4,"separable");
pr=[1549,5653,2833,6121];r=vector(4);
for(i=1,4,
  p=pr[i];check(isprime(p) && p%12==1,"prime");
  check(#polrootsmod(l,p)==4 && #polrootsmod(h,p)==4,"cusps");
  check(ellgroup(E,p)[2]%3==0,"torsion");
  g=if(i<=2,l,h);r[i]=polrootsmod(g,p)[1]
);
for(i=1,2,for(j=1,2,
  check(kronecker(pr[i],pr[j+2])==if(i==j,-1,1),"forward");
  check(kronecker(pr[j+2],pr[i])==if(i==j,-1,1),"reverse")
));
s=lift(chinese(r));a=subst(A,x,s);b=subst(B,x,s);
e=ellinit([0,a,0,b,0]);dual=ellinit([0,-2*a,0,a^2-4*b,0]);
print("parameter ",s);
for(i=1,4,
  p=pr[i];n=if(i<=2,3,6);
  check(valuation(e.disc,p)==n && valuation(dual.disc,p)==9-n,"width");
  check(elllocalred(e,p)[4]==n && elllocalred(dual,p)[4]==9-n,"split");
  check(issquare(Mod(if(i<=2,-a/2,a),p)),"node");
  roots=polrootspadic(l,p,20);smooth=0;
  for(j=1,4,
    t=roots[j];w=sqrt(t^3+t-2);
    z=(t-s)/(subst(N,x,s)-3*subst(D,x,s)*t);
    X=subst(h,x,s)^2*z;Y=subst(h,x,s)^2*(1+3*subst(D,x,s)*z)*w;
    check(valuation(Y^2-X^3-a*X^2-b*X,p)>=10,"map");
    check(valuation(subst(elldivpol(e,3),x,X),p)>=10,"transported torsion");
    if(valuation(X-if(i<=2,-a/2,0),p)<=0,smooth+=2)
  );
  check(smooth==2,"Tate line");
  print("p=",p,", widths ",n,"/",9-n,", two smooth nonzero torsion points")
);
bad=lift(polrootspadic(l,pr[1],2)[1]);
check(valuation(subst(l,x,bad),pr[1])>=2,"repeated prime control");
cnt=0;
forprime(p=11,800,if(e.disc%p!=0,
  check((ellap(E,p)-ellap(e,p))%3==0,"trace");cnt++
));
print(cnt," good prime trace comparisons, repeated-prime error detected")
}
