\\ Independent modular scalar replay of item 8 image cardinalities.
r=79;lam=55;
cmnorm(a,b)=a^2-a*b+b^2;
ma=lift(Mod(1-lam,r));mb=lift(Mod(24+lam,r));
if(cmnorm(1,-1)!=3 || cmnorm(24,1)!=553 || ma!=25 || mb!=0,error("ideal scalar anchors"));
replay()={my(sa=vector(r),sb=vector(r),da=0,db=0,va,vb);
  for(k=0,r-1,va=(ma*k)%r;vb=(mb*k)%r;sa[va+1]=1;sb[vb+1]=1);
  for(j=1,r,da+=sa[j];db+=sb[j]);
  if(da!=79 || db!=1,error("modular image size"));
  print("scalar_A=",ma," scalar_B=",mb," image_A=",da," image_B=",db,
    " nonidentity_admitted_A=",da-1," nonidentity_admitted_B=",db-1);
};
replay();print("complete item8 scalar replay");
