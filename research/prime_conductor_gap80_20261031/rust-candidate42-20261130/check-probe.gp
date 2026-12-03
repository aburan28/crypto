\\ Independent auxiliary image check and dual-kernel input construction.
must(v,msg)=if(!v,error(msg));
linepoint(P)=Str(lift(P[1])," ",lift(P[2]));
{
 iferr(
 my(main=read(getenv("MAIN_AUDIT_INPUT")),probe=read(getenv("PROBE_AUDIT_INPUT")),cert=read(getenv("SOURCE_CERTIFICATE")),cv=main[1],m=main[2],pm=probe[2],pr=cv[1],degree=cv[2],d=Mod(2,pr),T,D,R,folder=getenv("PROBE_OUT"));
 must(probe[1]==cv&&cert[1]==pr&&cert[2]==degree,"same frozen candidate");
 must(pm[5]==degree&&pm[6]==pr&&pm[4]==(degree-1)/2,"complete probe coverage");
 must(#pm[2]==1&&#pm[3]==1&&pm[2][1]==cert[13],"exact independently selected probe");
 T=ellinit(concat([0,0,0],cv[6]),pr);D=ellinit(concat([0,0,0],pm[1]),pr);
 must(pm[1]==[lift(Mod(m[1][1],pr)/d^2),lift(Mod(m[1][2],pr)/d^3)],"same auxiliary quotient under twist");
 must(ellcard(D)==cv[5]&&D.j!=T.j,"fresh auxiliary count and nonmaximal j");
 R=pm[3][1];must(#R==2&&ellisoncurve(D,R)&&R!=[0]&&isprime(degree)&&ellmul(D,R,degree)==[0],"exact nonzero dual kernel order");
 must(#m[3]==3,"original three-point main panel");
 write(Str(folder,"/dual-input.txt"),pr," ",lift(D.a4)," ",lift(D.a6)," ",degree," ",linepoint(R)," 3");
 for(jj=1,3,write(Str(folder,"/dual-input.txt"),linepoint(m[3][jj])));
 write(Str(folder,"/probe-certificate.gpvec"),lift([pr,degree,cv[5],D.a4,D.a6,R,D.j]));
 print("PASS exact auxiliary quotient and count, independently selected nonkernel probe image, exact ell-order dual kernel and three-point dual input; dual composition not yet evaluated");
 ,failure,print(failure);quit(2));
}
quit(0);
