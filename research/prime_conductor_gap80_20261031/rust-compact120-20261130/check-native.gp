\\ Independent built-in GP group arithmetic audits each native line/divisor step.
must(b,msg)=if(!b,error(msg));
validroot(A,B,n,d,ell,fa,s)=(A^2-d*B^2==n && (A+s*B)^ell==fa);
{
 iferr(
 my(out=getenv("MILLER80_OUT"),v=read(Str(out,"/source/candidate-audit.gpvec")),panel=read(Str(out,"/source/panel.gpvec")));
 my(p=v[1],ell=v[2],q=v[3],N=v[4],at=Mod(v[6][1],p),bt=Mod(v[6][2],p),d=Mod(2,p),K=Mod(1,p)*v[8]);
 my(T=ellinit([at,bt],p),E=ellinit(Mod(1,p)*v[7],p),s=Mod(z,Mod(1,p)*(z^2-2)),m=1,A=K,B,W,mnext,L,lam,beta,xden,F=x^3+at*x+bt);
 my(e=lift(Mod(ell,p+1)^(-1)),k=(ell*e-1)/(p+1),linechecks=0,queries=0,mutations=0,R,X,C,fa,n,Z,row,expect,a0,b0);
 read(Str(out,"/native-audit.gpvec"));
 must(exponent(ell)+1==120 && #panel==32 && #native_rows==32,"frozen120/query coverage");
 must(native_exponents==[e,k],"independent norm-root exponents");
 for(j=1,#native_program,
  L=native_program[j];must(#L==5 && (L[1]==0||L[1]==1),"step shape/flag");
  must(A==ellmul(T,K,m) && A!=[0],"actual prefix group point");
  if(L[1],B=A;mnext=2*m,B=K;mnext=m+1);
  must(mnext<=ell,"chain overshoot");W=elladd(T,A,B);xden=Mod(L[5],p);
  if(L[2]==0,
   must(W==[0] && mnext==ell && A[1]==B[1] && A[2]+B[2]==0 && xden==A[1],"final vertical divisor");
  ,
   must(L[2]==1 && W!=[0] && mnext<ell,"proper nonvertical divisor step");
   lam=Mod(L[3],p);beta=Mod(L[4],p);
   must(lam*A[1]+beta==A[2] && lam*B[1]+beta==B[2],"line incidence");
   if(A==B,must(2*A[2]*lam==3*A[1]^2+at,"tangent derivative"));
   must(xden==W[1],"actual sum denominator");
   must((lam*x+beta)^2-F==-(x-A[1])*(x-B[1])*(x-W[1]),"exact line norm polynomial");
  );
  A=W;m=mnext;linechecks++;
 );
 must(m==ell && A==[0],"complete chain endpoint; normalized divisor recursion");
 for(i=1,32,
  row=native_rows[i];must(#row==9 && row[1..2]==panel[i],"source coordinate only panel");
  R=ellmul(E,Mod(1,p)*panel[i],ell);must(R!=[0] && ellmul(E,R,q)==[0],"nonkernel projection/subgroup");
  X=R[1]/d;C=R[2]/d^2;must(d*C^2==X^3+at*X+bt,"auxiliary source equation");fa=1;
  for(j=1,#native_program,
   L=native_program[j];if(L[1],fa=fa^2);
   if(L[2]==0,fa*=X-Mod(L[5],p),must(X!=Mod(L[5],p),"finite denominator chart");fa*=((Mod(L[3],p)*X+Mod(L[4],p))-s*C)/(X-Mod(L[5],p)));
  );
  n=-(X-K[1]);must(n!=0 && fa!=0 && fa*fa^p==n^ell,"independent function norm");Z=fa^e/n^k;
  a0=polcoef(lift(Z),0);b0=polcoef(lift(Z),1);
  must(validroot(a0,b0,n,d,ell,fa,s),"root power and prescribed norm");
  expect=lift(concat(panel[i],[X,C,a0,b0,polcoef(lift(fa),0),polcoef(lift(fa),1),n]));
  must(row==expect,"native projection/cover/function/norm tuple mismatch");
  my(ch=a0+1);if(ch^2-d*b0^2==n,ch=a0+2);must(!validroot(ch,b0,n,d,ell,fa,s),"altered real coordinate rejection");mutations++;
  ch=b0+1;if(a0^2-d*ch^2==n,ch=b0+2);must(!validroot(a0,ch,n,d,ell,fa,s),"altered imaginary coordinate rejection");mutations++;
  queries++;
 );
 must(queries==32 && mutations==64,"declared output coverage");
 write(Str(out,"/function-circuit-certificate.gpvec"),[p,ell,q,N,linechecks,queries,mutations,e,k]);
 print("PASS120 native line/divisor recurrence and exact norm polynomials: ",linechecks," steps;32 independent coordinate tuples;64 altered roots rejected. Globalcompactgeometry/End/conventionalW/endpointECDLP pending");
 ,failure,print(failure);quit(2));
}
quit(0);
