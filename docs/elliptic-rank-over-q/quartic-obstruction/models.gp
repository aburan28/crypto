M1=[-28399390518984733019312612954640, -69710135861840071863441035929440, 20581720190695688745524694996855, -12533630147856926663220014405075; -37101382477317708435385543000737, -117673227215561709170818166333238, 30239136158163278180956196405929, -22415811184612072706169533418569; -12413658073005794693756903357874, -102956392628742039677790460623600, 103691370023444069162861867335091, 18867286645141802538921937862057; 38401006905619403546269493152287, 40598263504501180091900731112637, 57811015450784797832588009053605, 42381247711102373027268911952787];
M2=[110, -187, -226, 794; 100, 396, -546, 248; 99, 167, -418, 397; -46, -299, 359, -88];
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
 my(A=Q(a),v=vector(4,i,nfbasistoalg(K,M[,i]))~,U=List(),l,r);
 check(matdet(mat(a,2)-x*mat(a,3))==769/64*subst(g,y,x));
 check(matdet(mat(a,2)+t*mat(a,3))!=0 && matrank(A)==3);
 forstep(i=0,3,1,
   if(i==2,next);
   l=if(i==0,v,2*v[i]*A[,i]-A[i,i]*v);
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
scan(a,M)={
 my(A=2*mat(a,2),B=4*mat(a,3),U=forms(a,M),counts=[0,0,0],total=0,flips=0);
 forvec(z=vector(4,i,[0,7]),
   my(j=1);while(j<=4 && !(z[j]%2),j++);
   if(j>4 || z[j]!=1 || (z*A*z~)%8 || (z*B*z~)%8,next);
   total++;
   for(s=1,#U,
     my(w=(U[s]*z~)%8,b=nfbasistoalg(K,w));
     if(idealval(K,w,D[1])>=3 || idealval(K,w,D[2])>=1,next);
     my(h=prod(i=1,2,nfhilbert(K,b,e,D[i])));
     check(h==-1 && odd(w)==h);
     counts[s]++;if(nfhilbert(K,b,e,D[2])!=h,flips++);break
   )
 );
 print("classes ",total," by tangent ",counts," changed on omitting ramified place ",flips);
 check(total==80 && vecsum(counts)==total)
};
scan(p/e,M1);
scan(p,M2);
