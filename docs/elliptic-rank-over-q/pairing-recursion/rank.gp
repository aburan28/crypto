setrand(1);
signbit(x)={my(s=kronecker(lift(x),x.mod));if(!s,quit(1));return((1-s)/2)};
quart(x,l)={my(s=centerlift(Mod(x,l)^((l-1)/4)));if(abs(s)!=1,quit(1));return((1-s)/2)};
normbit(p,r,q)={my(v=qfsolve(matdiagonal([1,-p,-r])),u=sqrt(Mod(p,q)));if(v[1]^2-p*v[2]^2!=r*v[3]^2||gcd(v)!=1,quit(1));my(h=v[1]+v[2]*u);if(!h,h=v[1]-v[2]*u);return(signbit(h))};
{
v=[17,137,257,433,1249];n=#v;
A=vector(n,i,signbit(1+sqrt(Mod(-1,v[i]))));
B=matrix(n,n,i,j,if(i==j,0,normbit(-1,v[i],v[j])));
C=matrix(n,n,i,j,if(i==j,0,normbit(2,v[i],v[j])));
D=matrix(n,n,i,j,if(i==j,0,quart(v[j],v[i])));
T=vector(n,k,matrix(n,n,i,j,if(i==j||i==k||j==k,0,normbit(v[i],v[j],v[k]))));
for(i=1,n,if(!isprime(v[i])||v[i]%8!=1,quit(1));for(j=1,n,if(i!=j&&kronecker(v[i],v[j])!=1,quit(1));if(B[i,j]!=(D[i,j]+D[j,i])%2||C[i,j]!=C[j,i],quit(1));for(k=1,n,if(T[i][j,k]!=T[j][k,i]||T[i][j,k]!=T[i][k,j],quit(1)))));
print(A);print(B);print(C);print(D);for(i=1,n,print(T[i]));
}
{
bad=0;flips=0;
for(mask=1,2^n-1,
my(s=select(i->bittest(mask,i-1),vector(n,i,i)),k=#s,d=prod(i=1,k,v[s[i]]));
my(Z=matrix(k,k,i,j,if(i==j,A[s[i]]+sum(l=1,k,D[s[i],s[l]]),D[s[i],s[j]]+sum(l=1,k,T[s[l]][s[i],s[j]]))));
my(L=matrix(k,k,i,j,C[s[i],s[j]]),R=matrix(k,k,i,j,B[s[i],s[j]]));
my(M=Mod(matconcat([L,Z;Z~,R]),2),rr=2*k-matrank(M),e=ellrank(ellinit([-d^2,0])));
if(rr!=e[2]||e[2]+e[3]!=2*k,bad++;print("Mismatch ",s," ",rr," ",e[2]));
my(Z0=matrix(k,k,i,j,if(i==j,Z[i,j],D[s[i],s[j]])));
if(rr!=2*k-matrank(Mod(matconcat([L,Z0;Z0~,R]),2)),flips++;print("drop ",s));
print("mask ",mask," n ",d," upper ",rr));
if(bad||flips!=3,quit(1));print("31 products passed and 3 triple omissions detected")
}
