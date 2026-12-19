check()={
 my(s=184,d=41,f=x^3-x+1,A=[23,41,59,173,607]);
 my(E=ellinit([0,-2*s*d,0,(s^2+3*s-1)*d^2,(1-s^2-s^3)*d^3]));
 if(#ell2cover(E)!=2 || factor(abs(E.disc))[,1]!=concat([2],A)~,error("model"));
 if(kronecker(-17,59)!=-1 || subst(f,x,17)%59 || (s*17-1)%59,error("detector"));
 for(i=1,2,
   my(p=[4057,10529][i],T=elltwist(E,p),r=ellrank(T));
   if(!isprime(p)||p%8!=1||#polrootsmod(f,p),error("inert"));
   if(vecmin(vector(#A,j,kronecker(p,A[j])))!=1,error("local condition"));
   if(#ell2cover(T)!=2||r[2]+r[3]!=2||r[3]!=2*(i-1),error("pairing"));
   print(p," Sel2 2, rank interval ",[r[1],r[2]],", pairing rank ",r[3])
 );
 if(kronecker(41,59)!=1||kronecker(73,59)!=-1,error("changed sign"));
}
setrand(20261218);
check()
quit
