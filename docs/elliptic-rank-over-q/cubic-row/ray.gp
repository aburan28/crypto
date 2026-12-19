check(ok,msg)=if(!ok,error(msg))
rowtest(B,expected)={
  my(q=13,E=ellinit([0,0,0,-3,B]),red=ellglobalred(E),T=1);
  for(i=1,matsize(red[4])[1],
    if(red[4][i,1]!=3 && red[5][i][4]%3==0,T*=red[4][i,1])
  );
  check(T==q && ellap(E,q)==1 && valuation(E.disc,q)==3,"support and split I3");
  my(D=ellinit([0,0,0,-27,-27*B]));
  my(f=polresultant(elldivpol(D,3,y),x^2-y^3+27*y+27*B,y));
  check(polisirreducible(f) && poldegree(f)==8,"row orbit");
  my(b=bnfinit(f,1),r=bnrinit(b,q,1),pr=idealprimedec(b,q));
  check(#pr==8 && b.sign==[2,3],"split and signature");
  my(s=varhigher("X",x),Y=Mod(x,b.pol));
  my(H=gcd(s^3-27*s-27*B-Y^2,elldivpol(D,3,s)));
  my(X=-polcoef(H,0)/polcoef(H,1));
  check(poldegree(H)==1 && ellisoncurve(D,[X,Y]),"row coordinates");
  my(v=vector(8,i,if(idealval(b,Y,pr[i])==0,0,lift(nfmodpr(b,Y/(X+3),pr[i])))));
  check(sum(i=1,8,v[i]==0)==2 && sum(i=1,8,v[i]==2)==3 && sum(i=1,8,v[i]==11)==3,"node branches");
  my(h=#r.cyc,A=bnrgaloismatrix(r,-x),R=matdiagonal(r.cyc));
  my(M=matconcat([R,A+matid(h)]));
  my(crt=idealchinese(b,Mat([pr~,vector(8,i,2)~])),I=matrix(h,8),J=matrix(h,8));
  for(i=1,8,
    my(u=idealchinese(b,crt,vector(8,j,if(i==j,2,1))));
    my(w=idealchinese(b,crt,vector(8,j,if(i==j,q,1))));
    I[,i]=bnrisprincipal(r,u,0);
    J[,i]=bnrisprincipal(r,idealdiv(b,w,pr[i]),0)
  );
  my(W=matker(Mod(matrix(1,8,i,j,if(v[j]==0,0,if(v[j]==2,1,-1))),3)));
  my(L=matconcat([M,I*W]),U=matconcat([L,J*W]));
  my(dims=[h-matrank(Mod(M,3)),h-matrank(Mod(L,3)),h-matrank(Mod(U,3))]);
  check(dims==expected,"unexpected row ranks");
  check(matrank(Mod(matconcat([L,(J+I)*W]),3))==h-dims[3],"uniformizer change");
  print("B=",B,", conditional anti / inertia / Frobenius dimensions ",dims)
}
rowtest(2199,[2,0,0])
rowtest(-2195,[2,1,1])
rowtest(17578,[2,1,0])
