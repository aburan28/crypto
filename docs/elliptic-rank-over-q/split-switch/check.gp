setrand(1);
check(b)=if(!b,error("control failed"));
sel(n)={my(e=ellrank(ellinit([n^2,9*n^3])));return(e[2]+e[3])};
P=[2137,99529];Q=[401,89];f=x^3+x+9;
{
for(i=1,2,
  p=P[i];check(isprime(p)&&p%8==1&&kronecker(p,257)==1&&#polrootsmod(f,p)==3);
  check(kronecker(17,p)==-1&&kronecker(P[3-i],p)==1);
  for(j=1,2,check(kronecker(Q[j],p)==if(i==j,-1,1)))
);
for(i=1,3,q=[17,401,89][i];check(isprime(q)&&q%8==1&&kronecker(q,257)==1&&!#polrootsmod(f,q)));
for(mask=0,3,
  n=257*prod(i=1,2,if(bittest(mask,i-1),P[i],1));
  for(bits=0,3,
    m=n*prod(i=1,2,if(bittest(bits,i-1),Q[i],1));
    s=sel(m);t=sel(17*m);
    check(t==2*hammingweight(bitand(mask,bits))&&s+t==2*hammingweight(mask));
    print(mask," ",bits," ",s," ",t)
  )
)
}
R=[47417,55697,73009];q=433;
{
check(isprime(q)&&q%8==1&&kronecker(q,257)==1&&!#polrootsmod(f,q));
for(i=1,3,
  p=R[i];check(isprime(p)&&p%8==1&&kronecker(p,257)==1&&#polrootsmod(f,p)==3&&kronecker(q,p)==-1);
  for(j=1,i-1,check(kronecker(R[j],p)==1))
);
for(mask=0,7,
  n=257*prod(i=1,3,if(bittest(mask,i-1),R[i],1));
  s=sel(n);t=sel(q*n);
  check(!s&&t==2*hammingweight(mask));
  print("triple ",mask," ",s," ",t)
)
}
p=2713;
check(isprime(p)&&p%8==1&&kronecker(p,257)==1&&#polrootsmod(f,p)==3);
check(kronecker(p,2137)==1&&kronecker(17,p)==-1);
check(sel(257*p)==2&&!sel(257*p*17));
check(sel(257*2137*p)==2&&!sel(257*2137*p*17));
print("control 2713 gives two instead of four");
