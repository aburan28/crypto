depth(u)=valuation(denominator(u),2)/2;
check(A,B,G,m)={
  my(E=ellinit([A,B]),r=#G,seen=0,hit=0,other=0,neg=0);
  for(i=1,r,if(!ellisoncurve(E,G[i]),quit(1)));
  forvec(v=vector(r,j,[-m,m]),
    my(P=[0],H=[0],even=1);
    for(j=1,r,
      P=elladd(E,P,ellmul(E,G[j],v[j]));
      if(v[j]%2,even=0,H=elladd(E,H,ellmul(E,G[j],v[j]/2)))
    );
    if(#P==1,next);
    my(u=P[1],n=depth(u));
    if(n<3 || n>8 || max(abs(numerator(u)),denominator(u))>2^(4^n),next);
    seen++;
    my(c=x^3+A*x+B, F=x^4-2*A*x^2-8*B*x+A^2-4*u*c, roots=nfroots(,F),ok=0);
    for(j=1,#roots,
      my(z=roots[j],w=((3*z^2+A)*(z-u)-2*(z^3+A*z+B))/(2*P[2]));
      if(!ellisoncurve(E,[z,w])||ellmul(E,[z,w],2)!=P,quit(1));
      if(depth(z)==n-1,ok++);
      if(depth(z)==n,quit(1))
    );
    if(ok>1,quit(1));
    if(even,
      if(!setsearch(Set(roots),H[1]),quit(1));
      if(depth(H[1])>=2 && ok!=1,quit(1))
    );
    if(ok,hit++);
    if(#roots && !ok,other++);
    if(!#roots,neg++)
  );
  print([A,B]," in shell ",seen," depth-matched ",hit," only wrong depth ",other," no root ",neg);
  return([seen,hit,other,neg])
};
{
  my(a=check(-1681,0,[[-9,120],[841,24360]],12));
  my(b=check(-4,1,[[0,1],[2,1]],12));
  my(c=check(-112,400,[[4,4],[8,4],[-8,28]],6));
  if(a!=[42,42,0,0] || b!=[20,12,8,0] || c!=[72,26,0,46],quit(1));
  print("quartic controls passed")
}
