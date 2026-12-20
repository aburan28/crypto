sample(k)={
  my(P=[31,61,151,181,211],M=prod(i=1,k,P[i]),a=3-17*M);
  my(E=ellinit([a,0,1,0,0]),F=ellinit([a,0,1,-5*a,-a^3-7]));
  if(E.disc!=a^3-27 || F.disc!=E.disc^3,error("discriminant"));
  if(!polisirreducible(Mod(1,5)*(4*x^3+(a*x+1)^2)),error("mod 5"));
  my(iso=ellisogeny(E,[0,0],1));
  if(ellinit(iso).j!=F.j,error("quotient"));
  my(L=factor(-E.disc)[,1],d=0);
  for(i=1,1000000,
    forstep(s=-1,1,2,
      my(t=s*i);
      if(t%24!=1 || !issquarefree(t),next);
      if(!prod(j=1,#L,kronecker(t,L[j])==if(M%L[j]==0,1,-1)),next);
      if(ellrootno(elltwist(E,t))==1,d=t;break(2))
    )
  );
  if(!d,error("empty search"));
  my(U=elltwist(E,d),V=elltwist(F,d),z=1);
  for(j=1,#L,
    my(p=L[j],c=elllocalred(U,p)[4],b=elllocalred(V,p)[4]);
    if(b!=c*if(p==17 || M%p==0,3,1),error("factor"));
    z*=b/c
  );
  if(z!=3^(k+1),error("product"));
  my(r=P[1],t=2);
  while(kronecker(t,r)!=-1,t++);
  my(w=if(t%4==1,t,4*t));
  if(elllocalred(elltwist(U,w),r)[4]!=elllocalred(elltwist(V,w),r)[4],error("nonsquare"));
  my(e=if(d>0,1,-1),u=-e);
  while(u%24!=1 || !issquarefree(u) || !prod(j=1,#L,kronecker(u,L[j])==kronecker(d,L[j])),u-=e);
  if(ellrootno(elltwist(E,u))!=-1,error("sign"));
  print("k ",k," A ",a," d ",d," ratio ",z," flipped factor 1, opposite sign ",u," root -1")
}
for(k=1,5,sample(k))
a=-524;E=ellinit([a,0,1,0,0]);F=ellinit([a,0,1,-5*a,-a^3-7]);
setrand(777);print("initial sample ",ellrank(elltwist(E,-743),0)[1..3]);
d=-1943;U=elltwist(E,d);V=elltwist(F,d);
if(!issquarefree(d)||d%24!=1||kronecker(d,31)!=1||kronecker(d,13)!=-1||kronecker(d,17)!=-1||kronecker(d,21001)!=-1,error("local classes"));
setrand(777);result=[ellrank(U,0)[1..3],ellglobalred(U)[3],ellglobalred(V)[3],elltors(U)[1],elltors(V)[1],ellrootno(U)];
if(result!=[[0,0,2],4,36,1,1,1],error("example"));
print("d -1943 ",result)
