check(c)=if(!c,error("control failure"));
{
 my(E=ellinit([0,1,1,-2,0]),f=x^3+2*x^2-8*x+2,g=x^4+4*x^2+12*x+8);
 my(colors=List());
 for(i=1,3,
   my(q=[5,13,7][i],r=polrootsmod(g,q));
   check(#polrootsmod(f,q)==0 && #r==1 && kronecker(q,389)==1);
   listput(colors,[q%8,kronecker(lift(r[1])+2,q)])
 );
 check(colors[1]==colors[2] && colors[1]!=colors[3]);
 print("colors for 5,13,7 ",Vec(colors));
 my(ms=msfromell(E,1));
 for(i=1,2,
   my(d=[35,91][i],D=quaddisc(d),T=elltwist(E,D),R=ellrank(T));
   my(s=sum(j=1,D,kronecker(D,j)*mseval(ms[1],ms[2],[oo,j/D])));
   check(R[3]==0 && s==[32,0][i] && D==4*d);
   print(d," outside factor ",d/[5,13][i]," first pairing rank ",R[3]," exact plus sum ",s)
 );
 my(T=elltwist(E,409),P=[[-204,9894],[1000,33243]]);
 check(ellisoncurve(T,P[1]) && ellisoncurve(T,P[2]));
 my(A=matrix(2,2,i,j,kronecker(2*(2*P[i][1]-409*[4,6][j]),11)));
 check(A==[1,-1;-1,1] && polrootsmod(f,11)==[Mod(4,11),Mod(6,11),Mod(10,11)]~);
 print("409 point character matrix ",A)
}
