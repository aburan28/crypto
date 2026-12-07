must(b,msg)=if(!b,error(msg));
modpoint(P,p)=if(P==[0],[0],Mod(1,p)*P);
functionvalue(program,X,C,s,p)={
 my(fa=1,L,den);
 for(j=1,#program,
  L=program[j];if(L[1],fa=fa^2);
  if(L[2]==0,fa*=X-Mod(L[5],p),den=X-Mod(L[5],p);must(den!=0,"finite function denominator");fa*=(Mod(L[3],p)*X+Mod(L[4],p)-s*C)/den);
 );fa
};
{
 iferr(
 my(out=getenv("COMPACT_POINT_OUT"),seen=List(),finite=0,origins=0,rejected=0);
 read(Str(out,"/fixtures/expected.gpvec"));read(Str(out,"/native-audit.gpvec"));
 must(#compact_cases==65&&#compact_rows==1025&&#compact_negatives==1920,"frozen compact interface coverage");
 for(ci=1,65,
  my(c=compact_cases[ci],p=c[1],ell=c[2],d=Mod(c[3],p),E=ellinit(Mod(1,p)*c[4],p));
  must(isprime(p)&&isprime(ell)&&isprime(c[7])&&ellcard(E)==c[8]&&c[8]%c[7]==0&&(p-1)%ell==0&&kronecker(c[3],p)==-1,"independent declared class hypotheses");
 );
 for(i=1,#compact_rows,
  my(row=compact_rows[i],ci=row[1]+1,pi=row[2]+1,c=compact_cases[ci],p=c[1],ell=c[2],d=Mod(c[3],p),P=c[10][pi],R=c[11][pi],E=ellinit(Mod(1,p)*c[4],p));
  must(row[3]==R&&row[4]==P&&row[5]==P,"new native projection/lift differs from independently checked saved points");listput(seen,[ci,pi]);
  if(P==[0],must(R==[0],"origin projection");origins++,
   my(X=Mod(P[1],p),C=Mod(P[2],p),A=Mod(P[3],p),B=Mod(P[4],p),at=Mod(c[5][1],p),bt=Mod(c[5][2],p),s=Mod(z,Mod(1,p)*(z^2-c[3])),Z=A+s*B,n=-(X-Mod(c[6][1],p)),fa);
   must(d*C^2==X^3+at*X+bt&&n!=0,"independent compact source chart");
   fa=functionvalue(c[9],X,C,s,p);
   must(Z^ell==fa&&Z*Z^p==n&&fa*fa^p==n^ell,"independent compact root/norm");
   must(lift([d*X,d^2*C])==R&&R!=[0]&&ellisoncurve(E,modpoint(R,p))&&ellmul(E,modpoint(R,p),c[7])==[0],"independent nonkernel chosen-subgroup projection");
   finite++;
  );
 );
 for(i=1,#compact_negatives,
  my(row=compact_negatives[i],ci=row[1]+1,pi=row[2]+1,component=row[3]+1,c=compact_cases[ci],p=c[1],ell=c[2],d=Mod(c[3],p),original=c[10][pi],changed=row[4],expect=original);
  must(component==3||component==4,"declared altered root component");expect[component]=(expect[component]+1)%p;
  must(changed==expect,"exact altered-coordinate challenge retained");
  my(X=Mod(changed[1],p),C=Mod(changed[2],p),s=Mod(z,Mod(1,p)*(z^2-c[3])),Z=Mod(changed[3],p)+s*Mod(changed[4],p),n=-(X-Mod(c[6][1],p)),fa=functionvalue(c[9],X,C,s,p));
  must(Z^ell!=fa||Z*Z^p!=n,"independent altered compact root rejection");rejected++;
 );
 must(#Set(Vec(seen))==1025&&finite==960&&origins==65&&rejected==1920,"all distinct declared interface points and negatives");
 write(Str(out,"/point-certificate.gpvec"),[65,1025,finite,origins,rejected]);
 print("PASS compact point API:65contexts/1025queries/960finite projection-lift roundtrips/65origins/1920altered-root rejections; independent class/root/norm/subgroup replay");
 ,failure,print(failure);quit(2));
}
quit(0);
