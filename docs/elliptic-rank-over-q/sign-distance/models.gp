check()={
 my(A=[47,73], P=vector(2,i,A[i]^3-55296),a=3454883695969,b=-144,f=x^3+4);
 my(R=(a^3+4*b^3)/prod(i=1,2,P[i]),L=concat(P,[R]),G=subst(polresultant(f,y-a*x-b*x^2,x),y,x));
 if(a%24!=1 || #ell2cover(ellinit([0,4]))!=0,error("base"));
 if(poldisc(G)!=-432*prod(i=1,3,L[i])^2,error("disc"));
 for(i=1,3,
   my(p=L[i],r=Mod(a,p)/b);
   if(!isprime(p)||subst(f,x,r)!=0,error("prime"));
   for(j=1,2,
     my(c=A[j]+24*r);
     if(i==j,
       if(c!=0||!issquare((-b*3*r^2)/(3*A[j]^2)),error("diagonal")),
       if(!issquare(P[j]/c),error("off diagonal"))
     )
   )
 );
 print("selected ",P," residual ",R);
 my(D=vector(8),V=vector(8));
 forprime(d=5,10000,
   if(d%24!=1||#polrootsmod(f,d),next);
   my(k=1+sum(i=1,3,2^(i-1)*(kronecker(d,L[i])<0)));
   if(!D[k],D[k]=d);
   if(vecmin(D),break)
 );
 for(i=1,9,
   my(d=if(i==9,1,D[i]),E=ellinit([0,d*polcoef(G,2),0,d^2*polcoef(G,1),d^3*polcoef(G,0)]),n=#ell2cover(E),m=sum(j=1,2,kronecker(d,P[j])==1));
   if(n<m||n>m+1,error("dimension"));
   if(i<9,V[i]=n,print("untwisted ",n))
 );
 print("inert primes ",D," dimensions ",V);
 if(vecmin(V)!=0||V[1]==V[2],error("control"))
}
setrand(20261218);
check()
quit
