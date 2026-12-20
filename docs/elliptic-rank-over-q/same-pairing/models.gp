check()={
 my(E=ellinit([0,1,1,-2,0]),f=x^3+2*x^2-8*x+2,q=y^3-336*y-1712,t=Mod(y,q));
 my(A=(4*t-32)/3,B=(4*t+64)/3,C=(4*t+16)/3,M=(16*t+160)/3);
 my(H=A*x^2-24*x+(-2*t^2+8*t+64)/9,g=x^4+4*x^2+12*x+8);
 my(gamma=polcoef(lift(B*C*H/M),2,y));
 if(E.disc!=389 || !polisirreducible(f) || nfdisc(f)!=1556,error("field"));
 if(A*B*C!=M^2 || gamma!=-4*(x+2)/9,error("Fisher"));
 if(#ell2cover(E)!=2,error("base"));
 print("gamma(x,1) = ", gamma);
 my(ms=msfromell(E,1));
 for(i=1,3,
   my(p=[41,409,769][i],T=elltwist(E,p),r=polrootsmod(g,p),R=ellrank(T));
   if(!isprime(p)||p%8!=1||kronecker(p,389)!=1||#polrootsmod(f,p),error("twist"));
   if(#r!=1 || subst(deriv(g),x,r[1])==0,error("root"));
   my(s=kronecker(-lift(r[1])-2,p));
   if(s!=[ -1,1,1 ][i] || s!=hilbert(p,subst(gamma,x,lift(r[1])),p),error("local"));
   if(#ell2cover(T)!=2 || R[3]!=1-s,error("descent"));
   if(ellglobalred(T)[1]!=389*p^2 || ellrootno(T)!=1,error("sign"));
   my(L=sum(j=1,p-1,kronecker(j,p)*mseval(ms[1],ms[2],[oo,j/p])));
   if(abs(L)!=[8,0,32][i],error("symbol"));
   print(p," root ",lift(r[1])," Fisher sign ",s," rank interval ",[R[1],R[2]]," pairing rank ",R[3]," symbol ",L);
   if(p==409,
     my(P=[[-204,9894],[1000,33243]]);
     if(!ellisoncurve(T,P[1]) || !ellisoncurve(T,P[2]),error("points"));
     my(Z=matrix(2,2,j,k,kronecker(2*(2*P[j][1]-p*[4,6][k]),11)));
     if(Z!=[1,-1;-1,1],error("independence"));
     print("point characters ",Z)
   )
 )
}
setrand(20261218);
check()
quit
