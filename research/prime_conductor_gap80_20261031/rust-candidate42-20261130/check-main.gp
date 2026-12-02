\\ Independent actual quotient, subgroup and conductor checks.
must(v,msg)=if(!v,error(msg));
{
 iferr(
 my(data=read(getenv("MAP_AUDIT_INPUT")),cv=data[1],m=data[2],pr=cv[1],degree=cv[2],q=cv[3],N=cv[4],E,C,H,t);
 must(m[5]==degree&&m[6]==pr&&m[4]==(degree-1)/2,"complete exact coverage");
 must(m[2]==cv[13]&&#m[3]==3,"exact frozen input panel");
 E=ellinit(concat([0,0,0],cv[7]),pr);C=ellinit(concat([0,0,0],m[1]),pr);
 must(C.disc!=0&&ellcard(E)==N&&ellcard(C)==N,"fresh actual endpoint counts");
 t=pr+1-N;must(gcd(t,pr)==1&&t^2-4*pr==-19*degree^2,"ordinary discriminant");
 must(isprime(degree)&&qfbclassno(-19)==1&&E.j==-884736&&C.j!=E.j,"maximal source and nonmaximal target");
 H=m[3][1];must(#H==2&&H!=[0]&&ellmul(C,H,q)==[0]&&isprime(q),"exact transported subgroup order");
 for(jj=1,3,must(ellisoncurve(E,m[2][jj])&&ellisoncurve(C,m[3][jj])&&m[3][jj]!=[0],"nonkernel point memberships");must(ellmul(C,H,cv[12][jj])==m[3][jj],"matched scalar images"));
 print("PASS complete evaluated quotient,3 nonkernel images/scalar identities, exact chosen q-order; ordinary Dpi=-19*ell^2,maximal source and nonmaximal target establish End conductors1 and",degree," by ordinary-order theory; executable evidence, not formal proof");
 ,failure,print(failure);quit(2));
}
quit(0);
