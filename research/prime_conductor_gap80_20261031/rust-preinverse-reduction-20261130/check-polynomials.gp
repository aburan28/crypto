\\ Independent polynomial remainder engine; no map or timing claim.
must(v,msg)=if(!v,error(msg));
polynomial(v,p)=sum(ii=1,#v,Mod(v[ii],p)*x^(ii-1));
{
 iferr(
 my(v=read(getenv("POLYNOMIAL_INPUT")),keys=List(),newton=0,generic=0,cancel=0,fields=[5,7,11,71,2305843009213693951,48800384694425925204753139,170141183460469231731687303715884105727,4794168233664648458988367110514316682522236917173341621535751]);
 must(#v==6240,"fixed extended polynomial cohort size");
 for(ii=1,#fields,must(isprime(fields[ii]),"field primality"));
 for(jj=1,#v,
  my(w=v[jj],pr=w[1],n=#w[2]-1,A,H,R,h1,h2);
  must(#w==7&&setsearch(Set(fields),pr)>0&&n>=1&&n<=12,"fixed field/modulus cohort");
  must(#w[3]<=3*n+12,"declared input-length range");
  H=polynomial(w[2],pr);A=polynomial(w[3],pr);R=polynomial(w[4],pr);
  h1=x^n+sum(ii=0,n-1,Mod(if(pr>2^64,-1,1)*(3*ii^2+7*ii+5),pr)*x^ii);h2=(Mod(1,pr)*x-1)^n;
  must(H==h1||H==h2,"declared mixed/repeated-root modulus");
  must(w[2][n+1]==1&&poldegree(H)==n,"nonconstant monic modulus");
  must(polrem(A,H)==R&&poldegree(R)<n,"independent PARI remainder");
  must((w[5]==0||w[5]==1)&&(w[6]==0||w[6]==1)&&w[5]+w[6]<=1&&w[7]>=0&&w[7]<=4,"native call/cancellation ledger");
  if(w[6]==1,must(#w[3]>2*n+4&&w[7]==0,"generic fallback bound"));
  if(w[5]==1,must(#w[3]<=2*n+4,"Newton guard bound"));
  newton+=w[5];generic+=w[6];cancel+=w[7];
  listput(keys,Str([pr,w[2],#w[3]]));
 );
 must(#Set(Vec(keys))==#v,"no duplicated cohort cases");
 must(newton>0&&generic>0&&cancel>0,"all reduction paths exercised");
 print("PASS independent polynomial remainders: cases=",#v," newton_calls=",newton," generic_calls=",generic," leading_cancellations=",cancel,"; complete map qualification remains separate");
 ,failure,print(failure);quit(2));
}
quit(0);
