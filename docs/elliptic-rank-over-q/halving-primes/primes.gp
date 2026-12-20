check(ok,msg)=if(!ok,error(msg))
imagepoints(F,p,n)={
  my(S=List(),v);
  listput(S,[0]);
  for(x=0,p-1,v=ellordinate(F,x);
    for(j=1,#v,listput(S,lift(ellmul(F,[x,v[j]],n)))));
  return(Set(S))
}
{
forstep(b=2,4,2,
  E=ellinit([0,-1-b,0,b,0]);
  check(ellrank(E)[2]==0 && elltors(E)[2]==[2,2],"rank-zero basis");
  seen=0; best=0;
  forprime(p=3,43,if(E.disc%p,
    F=ellinit(E[1..5],p); S=imagepoints(F,p,2);
    mask=sum(i=1,3,if(setsearch(S,[[0,0],[1,0],[b,0]][i]),0,2^(i-1)));
    if(mask==7 && !best,best=p);
    seen=bitor(seen,mask)));
  check(seen==7 && (best>0)==(b==2),"local halves");
  print("b=",b," first separating prime through 43: ",best));
E=ellinit([0,1,1,-2,0]);
check(ellrank(E)[1..2]==[2,2],"rank two");
P=[-2,0]; Q=[4,8];
check(ellisoncurve(E,P) && ellisoncurve(E,Q),"rational points");
pr=[3541,5059]; vec=List();
for(i=1,2,
  p=pr[i]; F=ellinit(E[1..5],p);
  check(isprime(p) && E.disc%p && p%23==22 && ellcard(F)%23==0,"Frobenius type");
  S=imagepoints(F,p,23);
  check(23*#S==ellcard(F),"local quotient");
  T=Set(select(j->setsearch(S,lift(elladd(F,ellmul(F,P,j%23),ellmul(F,Q,j\23))))!=0,vector(529,j,j-1)));
  check(#T==23 && T[1]==0,"single local kernel");
  listput(vec,T));
check(setintersect(vec[1],vec[2])==[0],"joint kernel");
check(#setintersect(vec[1],vec[1])==23,"repeated prime");
print("rank two, kernel sizes 23 and 23, joint 1, repeated 23");
print("local divisibility controls passed")
}
