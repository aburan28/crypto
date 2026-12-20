check()={
 my(E=ellinit([0,1,1,-2,0]),f=x^3+2*x^2-8*x+2,g=x^4+4*x^2+12*x+8);
 my(P=[5,7,13,19,41],cases=0,bad=0,zero=0,seen=vector(4));
 for(k=0,33,
   my(d=if(k<32,prod(i=1,5,if(bittest(k,i-1),P[i],1)),if(k==32,409,769)));
   my(T=if(d==1,E,elltwist(E,quaddisc(d))),Z=ellrank(T),S=factor(d)[,1],sign=1,odd=1);
   if(#ell2cover(T)!=2 || Z[2]+Z[3]!=2,error("Selmer dimension"));
   for(i=1,#S,
     my(p=S[i],roots=polrootsmod(g,p));
     if(#polrootsmod(f,p)||kronecker(p,389)!=1||#roots!=1,error("prime"));
     my(r=lift(roots[1]));
     if(subst(deriv(g),x,roots[1])==0,error("multiple root"));
     sign*=kronecker(r+2,p);
     odd*=hilbert(d,-4*(r+2)/9,p)
   );
   if(sign!=odd*hilbert(d,-5,2)||Z[3]!=1-sign,error("sign mismatch at ",d));
   if(sign!=odd,bad++);
   if(sign==-1,zero++);
   if(k>=32,print("prime ",d," sign ",sign," rank interval ",[Z[1],Z[2]]));
   seen[1+(d%8-1)/2]++;
   cases++
 );
 if(bad!=16||zero!=16||vecmin(seen)<8,error("control"));
 print(cases," comparisons, ",zero," nonsingular, ",bad," errors without dyadic factor");
 print("counts for 1,3,5,7 modulo 8 ",seen)
}
setrand(20261218);
check()
quit
