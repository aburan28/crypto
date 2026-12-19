g=y^4+4*y^2+12*y+8;t=Mod(y,g);K=bnfinit(g);e=t^3-t^2+5*t+7;p=-t^3+t^2-7*t-5;Z=apply(h->Mod(h,g),K.zk);
coef(a,j)=polcoef(lift(a),j,y);
mat(a,j)=matrix(4,4,i,k,coef(a*Z[i]*Z[k],j));
Q(a)=mat(a,2)-t*mat(a,3);

check(c)=if(!c,error("certificate failed"));
D=idealprimedec(K,2);
{
 check(bnfcertify(K) && K.no==1 && K.tu[1]==2 && K.sign==[0,2]);
 check(Z==[1,-t^3/4-t-2,(t^3-t^2+4*t+6)/2,(-t^3+t^2-6*t-6)/2]);
 check(K.index==8 && K.disc==1556 && K.fu[1]==e);
 check(p/e==2*t^2-3 && norm(p)==769 && norm(e)==1);
 check(apply(w->[w[3],w[4]],D)==[[3,1],[1,1]]);
 check(apply(w->w[4],idealprimedec(K,769))==[1,3]);
 for(i=1,2,foreach(idealprimedec(K,[389,769][i]),w,check(nfislocalpower(K,w,e,2))));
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
 for(i=0,15,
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
probe(a,U)={
 forvec(z=vector(4,i,[0,7]),
   my(v=nfalgtobasis(K,a*nfbasistoalg(K,z~)^2)%16);
   if(v[1]%2==0 || v[2..4]!=[0,0,0]~,next);
   for(s=1,#U,
     my(h=symbol((U[s]*z~)%8));
     if(h,print1(" point ",z," scalar ",v[1]," sign ",h);return(h))
   )
 );error("no usable tangent")
};
scan(a,U,h)={
 my(A=2*mat(a,2),B=4*mat(a,3),n=0,miss=0);
 check(denominator(A)==1 && denominator(B)==1);
 forvec(z=vector(4,i,[0,7]),
   my(j=1);while(j<=4 && !(z[j]%2),j++);
   if(j>4 || z[j]!=1 || (z*A*z~)%8 || (z*B*z~)%8,next);
   n++;
   my(ok=0);for(s=1,#U,my(k=symbol((U[s]*z~)%8));if(k,check(h==k);ok=1;break));
   if(!ok,miss++)
  );check(n==80 && miss==0);print(" classes ",n," missed ",miss)
};
diag(A)={
 my(S=matid(4),v,w);
 for(i=1,3,
   for(j=i,4,if(S[,j]~*A*S[,j],v=S[,i];S[,i]=S[,j];S[,j]=v;break));
   v=S[,i]; for(j=i+1,4,w=S[,j];S[,j]=w-v*((v~*A*w)/(v~*A*v)))
 );
 return(S)
};
tangent(a)={
 my(A=Q(a),S=diag(A),B=S~*A*S,L=-B[2,2]/B[1,1],R=-B[3,3]/B[1,1]);

 if(nfhilbert(K,L,R)==-1,return(0));my(den=denominator(content(lift(L))));L*=den^2;S[,2]*=den;my(sol=rnfisnorm(rnfisnorminit(K,x^2-lift(L),1),R));
 if(sol[2]!=1,error("failed"));
 my(z=lift(sol[1]),v=S*[polcoef(z,0,x),polcoef(z,1,x),1,0]~,l=A*v);
 if(v~*l!=0,error("conic"));
 return(l)
};

prim(l)={
 my(I=idealhnf(K,l[1]),d,v,b);
 for(i=2,4,I=idealadd(K,I,l[i]));
 d=nfbasistoalg(K,bnfisprincipal(K,I,1)[2]);v=l/d;
 b=(x->norml2(concat(Vec(apply(w->Vec(nfalgtobasis(K,w)),x)))));
 forstep(j=12,0,-1,forstep(i=-1,1,2,if(b(v*e^(i*2^j))<b(v),v*=e^(i*2^j))));
 return(v)
};
setrand(772);
{
 my(E=ellinit([0,1,1,-2,0]),ms=msfromell(E,1),a=2*t^2-3,b=-2*t^2+4*t+5);
 check(norm(a)==769 && norm(b)==2657 && norm(a*b)==2043233);
 for(i=1,3,
   my(q=[41,769,2657][i],J=idealprimedec(K,q),r=polrootsmod(g,q));
   check(isprime(q) && q%8==1 && kronecker(q,389)==1);
   check(#polrootsmod(y^3+2*y^2-8*y+2,q)==0 && #r==1);
   check(kronecker(lift(r[1])+2,q)==if(i==1,-1,1));
   if(i>1,check(apply(w->w[4],J)==[1,3] && apply(w->nfislocalpower(K,w,e,2),J)==[1,1]))
 );
 for(i=1,3,
   my(c=[a,b,a*b][i],d=norm(c),v=prim(tangent(c)),M=Mat(apply(w->nfalgtobasis(K,w),Vec(v))));
   my(U=forms(c,M),h=probe(c,U));
   check(h==-1);print1(" d ",d);scan(c,U,h);
   my(S=2*sum(j=1,(d-1)/2,kronecker(j,d)*mseval(ms[1],ms[2],[oo,j/d])));
   check(S!=0);print("plus symbol ",S)
 )
}
