check(ok,msg)=if(!ok,error(msg))
{
for(i=1,4,
  t=[2,4,78,5702][i]; h=t*(t+1); M=9*t+1;
  E=ellinit([1-t,-h,-h,0,0]);
  P=[0,0]; Q=ellmul(E,P,2);
  check(Q==[h,t*h] && ellmul(E,P,3)==[t,t^2] && ellorder(E,P)==6,"torsion");
  F=ellinit(ellisogeny(E,Q)[1]);
  J=ellinit(ellisogeny(E,[t,t^2])[1]);
  check(E.disc==t^6*(t+1)^3*M && F.disc==t^2*(t+1)*M^3,"Velu");
  check(issquare(E.disc/((t+1)*M)) && issquare(J.disc/(-t)),"division fields");
  check(!issquare((t+1)*M) && !issquare(t^3*(t+1)^3*M/16),"norm");
  S=factor(M)[,1];
  for(j=1,#S,
    p=S[j];
    check(p%9==1 && elllocalred(E,p)[4]==1 && elllocalred(F,p)[4]==3,"orientation");
    u=2;while(kronecker(u,p)!=-1,u++);
    check(elllocalred(elltwist(E,quaddisc(u)),p)[4]==elllocalred(elltwist(F,quaddisc(u)),p)[4],"nonsquare"));
  print("t=",t," split primes ",S));
d=-127; D=elltwist(E,d); C=elltwist(F,d);
S=[3,19,37,73,1901,2851];
check(prod(j=1,#S,kronecker(593*d,S[j])==1) && (593-d)%8==0,"finite classes");
check(ellrootno(D)==1 && ellrootno(elltwist(E,593))==-1,"root number");
check(elltors(D)[1]==2 && elltors(C)[1]==2,"torsion after twist");
z=ellrank(D); check(z[1..3]==[0,0,2],"rank and pairing");
check(elltamagawa(D)==96 && elltamagawa(C)==864,"finite factors");
check(elllocalred(D,3)[3][1]==1 && elllocalred(C,3)[3][1]==1,"minimality");
print("d=",d," rank interval and pairing ",z[1..3]," Tamagawa quotient ",elltamagawa(C)/elltamagawa(D));
print("twist controls passed")
}
