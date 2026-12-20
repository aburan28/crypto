n=719688001;
E=ellinit([-n^2,0]);
P=[-22102539492243062078382719232/5625444769^2,816699398794440551004792998748146404499952/5625444769^3];
Q=[122281126173902596967978689/408492481^2,254743462147514129710596593543485774560/408492481^3];
phi(x,y)=[x+2*n^2/(x-n),y*(1-2*n^2/(x-n)^2)];
dual(t,z)=[(t+n^2/(t+2*n))/4,z*(1-n^2/(t+2*n)^2)/8];
check(b)=if(!b,error("control failed"));
{
for(seed=1,3,
  setrand(seed);
  r=ellrank(E)[1..3];check(r[2..3]==[4,2]);print(seed," source ",r);
  for(i=-1,1,
    L=ellisogeny(E,[i*n,0]);A=ellinit(L[1]);r=ellrank(A)[1..3];
    check(r[2..3]==if(i==1,[2,4],[4,0]));
    print(seed," kernel ",i," ",r);
    if(i!=1,next);
    check(L[1]==[0,0,0,-11*n^2,-14*n^3]);
    check(ellisogenyapply(L[2],[n,0])==[0]);
    W=List();
    for(j=1,3,
      R=[P,Q,elladd(E,P,Q)][j];check(ellisoncurve(E,R));
      S=phi(R[1],R[2]);listput(W,S);
      check(S==ellisogenyapply(L[2],R)&&ellisoncurve(A,S));
      check(dual(S[1],S[2])==ellmul(E,R,2));
      check(dual(S[1],-S[2])!=ellmul(E,R,2));
      check(!ellisoncurve(A,[S[1],R[2]*(1+2*n^2/(R[1]-n)^2)]))
    );
    check(elladd(A,W[1],W[2])==W[3]);
    r=ellrank(A,0,[W[1],W[2]])[1..3];check(r==[2,2,4]);print(seed," transported ",r)
  )
)
}
print("All quotient and point controls passed");
