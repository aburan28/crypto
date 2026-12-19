setrand(1);
check(b)=if(!b,error("failed control"));
P=[2137,99529];U=[6673,18617];q=23801;f=x^3+x+9;
r(d)={my(e=ellrank(ellinit([d^2,9*d^3])));return([e[2]+e[3],e[2]])};
{
for(i=1,3,
  z=[U[1],U[2],q][i];
  check(isprime(z)&&!#polrootsmod(f,z)&&z%8==1);
  for(j=1,6,check(kronecker(z,[7,17,257,313,P[1],P[2]][j])==1))
);
for(mask=0,3,
  d=257*prod(i=1,2,if(bittest(mask,i-1),P[i],1));
  b=d*prod(i=1,2,if(bittest(mask,i-1),U[i],1));
  n=2*hammingweight(mask);
  v=[r(d),r(b),r(b*q),r(17*b),r(17*b*q)];
  check(v==[[n,[0,0,2,2][1+mask]],[n,0],[n,n],[0,0],[0,0]]);
  print(mask," ",v)
)
}
