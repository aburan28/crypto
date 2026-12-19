\\ Deterministic finite controls. PARI uses its own global two-descent.
check(c,a,b,q)=
{
  my(f=x^3-c*x+1, old=ellinit([-c,1]), G, J, P, n, dlist, dims, hit, core, dist);
  if(a%8!=1 || b%8 || (a-1)%q || b%q || gcd(a,b)!=1,error("local data"));
  if(c==3 && a<=2*abs(b),error("real order"));
  if(!polisirreducible(f) || #ell2cover(old)!=1 || ellorder(old,[0,1])!=0,error("base"));
  my(l=if(c==1,5,17),witness=if(c==1,3,7));
  if(subst(f,x,witness)%l || kronecker(-witness,l)!=-1,error("old class not detected"));
  G=subst(polresultant(f,y-a*x-b*x^2,x),y,x);
  J=factor(abs(a^3-c*a*b^2+b^3)); P=J[,1]; n=#P;
  if(poldisc(G)!=poldisc(f)*factorback(J)^2,error("index"));
  hit=vector(n,i,kronecker(-a*b,P[i])==-1);
  core=(vecsum(hit)==0);
  for(i=1,n,
    my(p=P[i],r=Mod(a,p)/b,w=a*r+b*r^2);
    if(subst(f,x,r)!=0 || subst(G,x,w)!=0 || subst(deriv(G),x,w)==0,error("isolated root"));
    if(!isprime(p) || (2*q)%p==0,error("exceptional prime"));
  );
  dlist=vector(2^n);
  forprime(d=3,100000,
    if(d%8!=1 || kronecker(d,q)!=1 || factorback(J)%d==0 || #polrootsmod(f,d),next);
    my(k=1+sum(i=1,n,2^(i-1)*(kronecker(d,P[i])<0)));
    if(!dlist[k],dlist[k]=d);
    if(vecmin(dlist),break);
  );
  if(!vecmin(dlist),error("incomplete signs"));
  dims=vector(2^n,k,
    my(d=dlist[k],E=ellinit([0,d*polcoef(G,2),0,d^2*polcoef(G,1),d^3*polcoef(G,0)]));
    #ell2cover(E)
  );
  if(vecmin(dims)!=core,error("wrong minimum"));
  for(k=1,2^n,
    dist=n+1;
    for(j=1,2^n,if(dims[j]==core,dist=min(dist,hammingweight(bitxor(k-1,j-1)))));
    if(dist+core!=dims[k],error("distance"));
  );
  if(b==184,
    if(kronecker(-17,59)!=-1 || kronecker(-55,59)!=1,error("root control"));
    if(dims!=[2,1,1,2,1,0,0,1] || dims[6]==dims[5],error("sign control"));
  );
  print([c,a,b]," primes ",P~," orders ",J[,2]~," roots ",vector(n,i,#polrootsmod(f,P[i]))," bits ",hit," twists ",dlist," dimensions ",dims," core ",core);
}
setrand(20261218);
check(1,1,184,23);
check(1,1,-184,23);
check(1,1,-6072,23);
check(1,1,2392,23);
check(1,1,2944,23);
check(3,49,24,3);
check(3,97,24,3);
quit
