R=PolynomialRing(QQ,names=('s1','s2','s3','e4','T','Y')); s1,s2,s3,e4,T,Y=R.gens()
f=Y^4-s1*Y^3+s2*Y^2-s3*Y+e4
P=f.resultant(Y^2-T*Y+1,Y)
Rp=PolynomialRing(QQ,names=('s1','s2','s3','e4','T')); Tp=Rp.gen()
Pp=Rp(P)
c=[expand(Pp.coefficient({Tp:k})) for k in range(5)]
for k in range(5): print('c%d ='%k, c[k])
print()
print('sigma1 = c3/e4 =',c[3],' / e4')
print('sigma2 = -c2/e4 =',-c[2],' / e4')
print('sigma3 = c1/e4 =',c[1],' / e4')
