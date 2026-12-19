check()={
 my(f=x^3-3*x+1,d=34,E=ellinit([-3*d^2,d^3]),n=0);
 if(poldisc(f)!=81 || !polisirreducible(f) || #ell2cover(E)!=2,error("base"));
 if(factor(abs(E.disc))[,1]!=[2,3,17]~,error("places"));
 my(R=ellrank(E));
 if(R[1]!=2 || R[2]!=2,error("base rank"));
 print("base rank 2, Sel2 dimension 2");
 forprime(p=5,1000,
   if(p%8!=1 || kronecker(p,3)!=1 || kronecker(p,17)!=1 || #polrootsmod(f,p),next);
   my(T=elltwist(E,p),r=ellrank(T));
   n++;
   if(#ell2cover(T)!=2 || r[2]+r[3]!=2 || r[3]!=[2,0,2][n],error("pairing"));
   print(p," Sel2 dimension 2, pairing rank ",r[3],", rank interval ",[r[1],r[2]])
 );
 if(n!=3,error("prime set"));
}
setrand(20261218);
check()
quit
