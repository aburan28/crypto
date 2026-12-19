default(realprecision,80);
setrand(1);
check(b)=if(!b,error("control failed"));
L=bnfinit(y^3+y+9,1);
check(L.cyc==[2]&&bnfcertify(L));
P=idealadd(L,3,y);
check(idealnorm(L,P)==3&&bnfisprincipal(L,P,0)==[1]~);
{
for(j=1,4,
  p=[17,73,97,257][j];m=7*p;
  B=bnfinit(x^6+m^2*x^2+9*m^3,1);
  check(bnfcertify(B)==1);
  n=sum(i=1,#B.cyc,B.cyc[i]%2==0);
  U=matrix(n,n,i,l,bnfisprincipal(B,nfgaloisapply(B,-x,B.gen[l]),0)[i]);
  T=Mod(U,2); N=T+matid(n);
  check(N*N==0);V=idealadd(B,3,x^2/m);
  check(idealnorm(B,V)==9);
  v=Mod(bnfisprincipal(B,V,0),2);
  check(matrank(N)==(v!=0)&&matrank(concat(N,v))==matrank(N));
  R=ellrank(ellinit([p^2,9*p^3]));check(R[1]==R[2]);
  print(p,"|",B.cyc,"|",lift(T),"|",lift(v),"|",R[1..3])
)
}
