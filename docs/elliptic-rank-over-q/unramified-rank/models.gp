check(ok,msg)=if(!ok,error(msg))
{
T=[7,11,13];m=1;
for(i=1,3,
  m*=T[i];
  u=lift(chinese(Mod(-1,30)/m^23,Mod(-2,23)/m^23));
  b=2+m^23*u;
  check(b%30==1 && b%23==0 && gcd(m,u)==1,"congruences");
  E=ellinit([-3,b]);
  check(E.disc==-432*m^23*u*(4+m^23*u),"discriminant");
  check(polisirreducible(Mod(1,5)*(x^3-3*x+b)),"irreducibility");
  check(ellcard(E,23)==24 && E.disc%23,"supersingular");
  check(valuation(E.j,2)>=0 && valuation(E.j,3)>=0,"potential good reduction");
  d=0;
  for(j=1,i,
    q=T[j];
    check(valuation(E.disc,q)==23 && E.c4%q && q%23!=1,"Tate parameters");
    n=2;while(kronecker(n,q)!=-1,n++);
    twist=if(elllocalred(E,q)[4]==23,1,n);
    d=if(j==1,Mod(twist,q),chinese(d,Mod(twist,q)));
    D=elltwist(E,quaddisc(q));
    check(elllocalred(D,q)[4]%23 && elllocalred(D,q)[1]==2,"additive control"));
  d=lift(d);
  while(d%23==0,d+=m);
  S=elltwist(E,quaddisc(d));
  check(ellcard(S,23)==24,"twisted supersingular");
  for(j=1,i,
    q=T[j];n=2;while(kronecker(n,q)!=-1,n++);
    check(elllocalred(S,q)[4]==23,"split");
    check(elllocalred(elltwist(S,quaddisc(n)),q)[4]==1,"nonsplit");
    check(elllocalred(ellinit([-3,2+m^22*u]),q)[4]%23,"exponent 22"));
  print("product ",m,", u ",u,", split representative ",d,", ",i," selected places"));
print("local model controls passed")
}
