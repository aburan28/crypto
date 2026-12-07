modpoint(P,p)=if(P==[0],[0],Mod(1,p)*P);
must(b,msg)=if(!b,error(msg));
{
 iferr(
 my(out=getenv("WIDE_PROJECT_OUT"),cases=read(Str(out,"/expected-parameters.gpvec")),passed=0,mask64=vector(4),mask128=vector(4),projected=0,identities=0,seen=List(),rows);
 read(Str(out,"/native-audit.gpvec"));rows=projector_rows;
 must(#rows==3040,"native projector row coverage");
 for(i=1,#rows,
  my(row=rows[i],mi=row[1]+1,pi=row[2]+1,si=row[3]+1,c=cases[mi],p=c[1],E=ellinit([c[2],c[3]],p),P=modpoint(c[7][pi],p),k=c[8][si],F=lift(ellmul(E,P,k)),L64=lift(ellmul(E,P,k%2^64)),L128=lift(ellmul(E,P,k%2^128)));
  must(row[4]==F&&row[5]==L64&&row[6]==L128,"full or truncated independent GP point mismatch");
  must(row[7]==1,"one declared scalar multiplication call");
  listput(seen,[mi,pi,si]);passed++;
  if(F!=L64,mask64[mi]++);if(F!=L128,mask128[mi]++);
  if(si==5,must(ellmul(E,modpoint(row[4],p),c[5])==[0],"actual cofactor q projection");projected++);
  if(P==[0],must(F==[0],"identity projection");identities++);
 );
 must(#Set(Vec(seen))==3040&&passed==3040&&projected==304&&identities==40,"complete distinct declared projector panel");
 for(mi=1,4,must(mask64[mi]>0&&mask128[mi]>0,"high-bit panel must reject both truncation widths in every model"));
 write(Str(out,"/projection-certificate.gpvec"),[passed,projected,identities,mask64,mask128]);
 print("PASS wide projector:3040full/3040low64/3040low128 GP coordinate checks;304actualcofactor checks;40identity cases; low64 differences=",mask64," low128 differences=",mask128);
 ,failure,print(failure);quit(2));
}
quit(0);
