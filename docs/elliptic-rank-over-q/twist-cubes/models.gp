g=y^4+4*y^2+12*y+8;t=Mod(y,g);K=bnfinit(g);e=t^3-t^2+5*t+7;p=t^3/2+2*t+5;Z=apply(h->Mod(h,g),K.zk);
coef(a,j)=polcoef(lift(a),j,y);
mat(a,j)=matrix(4,4,i,k,coef(a*Z[i]*Z[k],j));
Q(a)=mat(a,2)-t*mat(a,3);

check(c)=if(!c,error("certificate failed"));
D=idealprimedec(K,2);
{
 check(bnfcertify(K) && K.no==1 && K.tu[1]==2 && K.sign==[0,2]);
 check(Z==[1,-t^3/4-t-2,(t^3-t^2+4*t+6)/2,(-t^3+t^2-6*t-6)/2]);
 check(K.index==8 && K.disc==1556 && K.fu[1]==e);
 check(p/e==-t^3/2-t-1 && norm(p)==35 && norm(e)==1);
 check(apply(w->[w[3],w[4]],D)==[[3,1],[1,1]]);
 for(i=1,3,check(apply(w->w[4],idealprimedec(K,[5,7,13][i]))==[1,3]));
 foreach(idealprimedec(K,389),w,check(nfislocalpower(K,w,e,2)));
 print("certified quartic field, unit, primes and local squares")
}
contentI(l)={
 my(I=idealhnf(K,l[1]));
 for(i=2,4,I=idealadd(K,I,l[i]));return(I)
};
forms(a,M)={
 my(H,A=Q(a),v=vector(4,i,nfbasistoalg(K,M[,i]))~,U=List(),l,r);
 check(matdet(mat(a,2)-x*mat(a,3))==norm(a)/64*subst(g,y,x));
 check(matdet(mat(a,2)+t*mat(a,3))!=0 && matrank(A)==3);
 setrand(768);for(i=0,2,
   H=vector(4,j,bittest(i,j-1))~;
   l=if(i==0,v,2*(v~*H)*A*H-(H~*A*H)*v);if(l==0,next);
   l/=nfbasistoalg(K,bnfisprincipal(K,contentI(l),1)[2]);
   check(contentI(l)==matid(4));
   r=matinverseimage(A,l);check(#r==4 && A*r==l && r~*l==0);
   listput(U,Mat(apply(w->nfalgtobasis(K,w),Vec(l))))
 );return(Vec(U))
};
odd(w)={
 my(P=idealfactor(K,w),h=1);
 for(i=1,matsize(P)[1],if(P[i,2]%2,
   my(q=P[i,1],R=nfmodprinit(K,q));
   if(q[1]==2,next);
   if(!issquare(nfmodpr(K,e,R)),h=-h)
 ));return(h)
};
symbol(w)={
 if(idealval(K,w,D[1])>=3 || idealval(K,w,D[2])>=1,return(0));
 my(b=nfbasistoalg(K,w),h=prod(i=1,2,nfhilbert(K,b,e,D[i])));
 check(odd(w)==h);return(h)
};
res(a,L,m,h)={
 my(A=2*mat(a,2),B=4*mat(a,3),n=0);
 check(denominator(A)==1 && denominator(B)==1);
 forvec(z=vector(4,i,[0,m-1]),
   my(j=1);while(j<=4 && gcd(z[j],m)>1,j++);
   if(j>4 || z[j]!=1 || (z*A*z~)%m || (z*B*z~)%m,next);
   if(m!=8 && nfalgtobasis(K,Z*z~*a)%m==[0,0,0,0]~,next);
   my(w=(L*z~)%m);
   if(m==8,check(symbol(w)==h),check(norm(nfbasistoalg(K,w))%m!=0));
   n++
 );check(n==if(m==8,16,m));return(n)
};
trial(f,M)={
 my(a=Mod(f,g),U=forms(a,M),A=Q(a),L=apply(N->vector(4,j,nfbasistoalg(K,N[,j]))~,U));
 my(first=(a==p/e),h=if(first,-1,1),r=1);
 check((first || a==p) && #U==3);
 if(!first,
   my(v=matinverseimage(A,L[3]),b=(v~*L[2])/(v~*L[1]));
   check(b!=0 && v~*A*v==0);
   my(S=apply(w->nfhilbert(K,b,e,w),idealprimedec(K,7)));
   check(S==[1,-1]);r=vecprod(S);check(h*r==-1 && h==1)
 );
 my(C=[res(a,U[2],8,h),res(a,U[2],5,1),res(a,U[if(first,2,1)],7,1)]);
 check(h*r==-1);print("a ",lift(a)," candidates ",C," signs ",[h,1,r])
};
trial(-1/2*y^3 - y - 1,[3, 3, -2, 8; 1, -1, -2, -4; -2, -2, 3, -12; -1, 2, 4, -5]);
trial(1/2*y^3 + 2*y + 5,[118, 83, -187, 293; -49, 45, -22, -62; 129, 95, -176, 171; 39, -165, 200, 13]);
{
 my(E=ellinit([0,1,1,-2,0]),ms=msfromell(E,1));
 for(i=1,4,
   my(q=[5,7,13,41][i],r=polrootsmod(g,q));
   check(#r==1 && !#polrootsmod(y^3+2*y^2-8*y+2,q) && kronecker(lift(r[1])+2,q)==-1)
 );
 for(i=1,8,
   my(d=[1,35,65,91,205,287,533,18655][i],D=quaddisc(d),T=elltwist(E,D));
   if(i<=4 && i!=2,
     my(P=if(i==1,[-2,0],if(i==3,[-29,619],[-699,5797])));
     check(ellisoncurve(T,P) && gcd(ellcard(T,3),ellcard(T,11))==2);
     check(2*P[2]+T.a1*P[1]+T.a3!=0)
   );
   my(S=sum(j=1,D,kronecker(D,j)*mseval(ms[1],ms[2],[oo,j/D])));
   check(S==[0,32,0,0,0,32,128,128][i]);
   print("twist ",d," plus sum ",S)
 )
}
