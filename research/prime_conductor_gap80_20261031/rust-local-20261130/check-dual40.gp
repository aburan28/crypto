\\ Independent normalized dual compositions on a subgroup with nontrivial cofactor.
must(v,msg)=if(!v,error(msg));
{
 iferr(
 my(main=read(getenv("MAIN_AUDIT_INPUT")),dual=read(getenv("DUAL_AUDIT_INPUT")),cv=main[1],m=main[2],dm=dual[2],pr=cv[1],degree=cv[2],q=cv[3],N=cv[4],E,C,D,expected,scaled,inverse,folder=getenv("DUAL_OUT"));
 must(dual[1]==cv&&dm[5]==degree&&dm[6]==pr&&dm[4]==(degree-1)/2,"same candidate and complete dual coverage");
 must(#m[2]==3&&#dm[3]==3&&dm[2]==m[3],"exact three-point dual input/output panel");
 must(isprime(q)&&N%q==0&&N%q^2!=0&&gcd(degree,q)==1,"chosen subgroup, cofactor and invertible degree");
 E=ellinit(concat([0,0,0],cv[7]),pr);C=ellinit(concat([0,0,0],m[1]),pr);
 must(ellcard(E)==N&&ellcard(C)==N,"fresh matched endpoint counts");
 must(dm[1]==[lift(Mod(degree^4*cv[7][1],pr)),lift(Mod(degree^6*cv[7][2],pr))],"normalized double quotient equation");
 D=ellinit(concat([0,0,0],dm[1]),pr);must(ellcard(D)==N&&D.j==E.j,"fresh normalized dual count and j");
 inverse=lift(Mod(degree,q)^-1);
 for(jj=1,3,
  must(ellisoncurve(E,m[2][jj])&&m[2][jj]!=[0]&&ellmul(E,m[2][jj],q)==[0],"source chosen q-order");
  must(ellisoncurve(C,m[3][jj])&&m[3][jj]!=[0]&&ellmul(C,m[3][jj],q)==[0],"image chosen q-order");
  expected=ellmul(E,m[2][jj],degree);must(#expected==2&&#dm[3][jj]==2,"nonzero composition");
  scaled=[Mod(degree^2,pr)*expected[1],Mod(degree^3,pr)*expected[2]];
  must(ellisoncurve(D,dm[3][jj])&&scaled==dm[3][jj],"normalized dual composition");
  must(ellmul(E,expected,inverse)==m[2][jj],"subgroup inverse transfer"));
 write(Str(folder,"/dual-certificate.gpvec"),lift([pr,degree,q,N,dm[1],inverse,m[2],m[3],dm[3]]));
 print("PASS three normalized dual compositions, exact chosen prime subgroup with explicit cofactor, and inverse transfer; no ECDLP timing claim");
 ,failure,print(failure);quit(2));
}
quit(0);
