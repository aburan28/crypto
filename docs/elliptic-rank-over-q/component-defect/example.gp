check(ok,msg)=if(!ok,error(msg))
first(E,R)={my(W=ellmul(E,R,25));return(lift(Mod(-W[1]/(23*W[2]),23)))}
identity(E,R)={return(#R==1 || valuation(R[1],2)<=0)}
{
E=ellinit([1,0,0,0,11*2^23]);
P=[2048,92160]; Q=[3584,212992];
check(ellisoncurve(E,P)&&ellisoncurve(E,Q),"points");
check(ellrank(E)[1..2]==[2,2] && elltors(E)[1]==1,"rank");
check(-E.disc==2^23*11*39862665217 && isprime(39862665217),"discriminant");
check(elllocalred(E,2)[4]==23 && ellap(E,2)==1,"split I23");
check(ellcard(E,23)==25 && ellap(E,23)==-1,"ordinary");
check(first(E,P)==1 && first(E,Q)==8,"formal residues");
check(!identity(E,Q),"Q component");
v=select(i->identity(E,elladd(E,P,ellmul(E,Q,i))),vector(23,z,z-1));
check(v==[14],"component relation");
check(first(E,ellsub(E,ellmul(E,P,3),ellmul(E,Q,4)))==17,"identity component logarithm");
R=ellsub(E,Q,ellmul(E,P,8));
check(first(E,R)==0 && !identity(E,R),"missed direction");
print("rank interval [2,2], split I23 at 2, 25 points modulo 23");
print("rows (1,8) and (9,1), unique P+iQ on identity component at i=14");
print("Q-8P survives the formal test and fails the component test");
print("rational component controls passed")
}
