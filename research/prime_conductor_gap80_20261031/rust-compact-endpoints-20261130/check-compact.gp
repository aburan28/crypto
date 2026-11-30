must(b,msg)=if(!b,error(msg));
modpoint(P,p)=if(P==[0],[0],Mod(1,p)*P);
functionvalue(program,X,C,s,p)={
 my(fa=1,L,den);
 for(j=1,#program,
  L=program[j];if(L[1],fa=fa^2);
  if(L[2]==0,fa*=X-Mod(L[5],p),den=X-Mod(L[5],p);must(den!=0,"finite function denominator");fa*=(Mod(L[3],p)*X+Mod(L[4],p)-s*C)/den);
 );fa
};

checkcompact(P,R,c)={
 my(p=c[1],ell=c[2],d=Mod(c[3],p));
 if(P==[0],must(R==[0],"compact origin");return(1));
 my(X=Mod(P[1],p),C=Mod(P[2],p),A=Mod(P[3],p),B=Mod(P[4],p),s=Mod(z,Mod(1,p)*(z^2-c[3])),Z=A+s*B,n=-(X-Mod(c[6][1],p)),fa);
 must(d*C^2==X^3+Mod(c[5][1],p)*X+Mod(c[5][2],p)&&n!=0,"compact chart");
 fa=functionvalue(c[9],X,C,s,p);
 must(Z^ell==fa&&Z*Z^p==n&&lift([d*X,d^2*C])==R,"independent compact root/norm/projected output");1
};
{
 iferr(
 my(out=getenv("ENDPOINT_OUT"),checks=0,v=eval(strjoin(readstr(Str(out,"/native/replay.gpvec")),"")),w=eval(strjoin(readstr(Str(out,"/native/compact-replay.gpvec")),"")));
 read("/workspace/recovery-tools/compact-point-runs/qualify-v2-b/fixtures/expected.gpvec");
 my(c=compact_cases[65],p=c[1],ell=c[2],E=ellinit(Mod(1,p)*c[4],p));
 must(v[1]==p&&v[2]==c[8]&&v[3]==c[7]&&isprime(p)&&isprime(ell)&&isprime(c[7])&&ellcard(E)==c[8]&&gcd(ell,c[7])==1,"actual compact/source class binding");
 checkcompact(w[1],v[4][2][3],c);checks++;
 must(#w[2]==32&&#w[3]==1568,"frozen compact target and scalar-output coverage");
 for(t=1,32,checkcompact(w[2][t],v[5][2][t],c);checks++);
 for(i=1,#w[3],my(row=w[3][i],t=row[1]+1,k=row[2],P=row[3],R=lift(ellmul(E,modpoint(v[5][2][t],p),k)));must(row[5]==64,"actual per-batch repetition declaration");checkcompact(P,R,c);checks++);
 write(Str(out,"/compact-certificate.gpvec"),[checks,32,1568]);
 print("PASS independent compact endpoint replay:",checks," root/norm/projection checks;32targets/1568scalaroutputs, each declared64actual lifts; global group/End inference separately typed");
 ,failure,print(failure);quit(2));
}
quit(0);
