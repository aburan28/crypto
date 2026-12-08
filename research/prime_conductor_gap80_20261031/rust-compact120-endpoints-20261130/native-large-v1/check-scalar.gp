\\ Pinned independent external-tool comparison to native recorded coordinates.
must(b,s)=if(!b,error(s));
phi(E,P,ell,d,K,program,p)={
 if(P==[0],return([0]));
 my(R=ellmul(E,P,ell),X=R[1]/d,C=R[2]/d^2,s=Mod(z,Mod(1,p)*(z^2-lift(d))),fa=1,L,n,e,k,Z);
 for(j=1,#program,L=program[j];if(L[1],fa=fa^2);if(L[2]==0,fa*=X-Mod(L[5],p),must(X!=Mod(L[5],p),"finite denominator");fa*=(Mod(L[3],p)*X+Mod(L[4],p)-s*C)/(X-Mod(L[5],p))));
 n=K[1]-X;must(n!=0&&fa!=0&&fa*fa^p==n^ell,"canonical norm input");
 e=lift(Mod(ell,p+1)^(-1));k=(ell*e-1)/(p+1);Z=fa^e/n^k;
 must(Z^ell==fa&&Z*Z^p==n,"canonical root");
 lift([X,C,polcoef(lift(Z),0),polcoef(lift(Z),1)])
};
{
 iferr(
 my(field=getenv("DIRECT120_FIELD"),v=read(Str(field,"/source/candidate-audit.gpvec")),p=v[1],ell=v[2],q=v[3],d=Mod(2,p),K=Mod(1,p)*v[8],E=ellinit(Mod(1,p)*v[7],p),G=Mod(1,p)*v[11],rows=read(getenv("DIRECT120_REFERENCES")),scalars=[0,1,2,17,65537,2147483647,2489023278,2489023279,2489023280]);
 read(Str(field,"/native-audit.gpvec"));
 must(ell==1329227995784915872903164452570400763&&q==2489023279&&#rows==288,"exact120 full288-reference panel");
 for(i=1,#rows,
  my(row=rows[i],pi=(i-1)\9+1,si=(i-1)%9+1,P=ellmul(E,G,pi),S=ellmul(E,P,scalars[si]),C=phi(E,S,ell,d,K,native_program,p));
  must(row[1]==pi&&row[2]==scalars[si],"fixed point/scalar coverage");
  must(row[3]==lift(S)&&row[4]==C,"native scalar reference differs from independent built-in source and canonical compact lift");
 );
 print("PASS independent actual120 matched scalar references:288source and288compact coordinates; complete32point/9scalar panel");
 ,failure,print(failure);quit(2));
}
quit(0);
