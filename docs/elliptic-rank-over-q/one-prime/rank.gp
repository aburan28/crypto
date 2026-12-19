setrand(1);
data(d)={my(v=ellrank(ellinit([-d^2,0])));return([v[2]+v[3],v[2]])};
eligible(d,q)={my(p=factor(d)[,1]);return(isprime(q)&&q%8==1&&sum(i=1,#p,kronecker(q,p[i]))==#p)};
{
  for(i=1,5,
    my(d=[17,41,2329,598553,259173449][i],k=omega(d));
    my(q=[257,73,761,1753,1249][i],r=[89,113,257,433,4297][i]);
    my(p=factor(d)[,1]);
    if(!issquarefree(d)||!eligible(d,q)||!eligible(d,r),quit(1));
    for(j=1,k,if(!eligible(d/p[j],p[j]),quit(1)));
    my(a=data(d),b=data(d*q),c=data(d*r));
    if(a[1]!=2*k||b!=[2*k+2,0]||c!=[2*k+2,2],quit(1));
    print(d," ",a," q=",q," ",b," control=",r," ",c)
  );
  print("Five completions and five controls passed")
}
