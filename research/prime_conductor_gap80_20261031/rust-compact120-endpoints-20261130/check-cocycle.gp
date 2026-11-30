\\ Independent dense/Velu replay of native p43 results, then a GP large-field formula control.
must(b,s)=if(!b,error(s));
mp(P,p)=if(P==[0],[0],Mod(1,p)*P);
compactmap(P,K,al,be,p)={
 if(P==[0],return([0]));
 my(m=(3*K[1]^2+Mod(27,p))/(2*K[2]),u=3*Mod(P[3],p)-m);
 must(u!=0,"degree3 short-coordinate chart");
 [al/u+be/3,al*Mod(P[4],p)/u]
};
phi(E,P,ell,d,K,program,p)={
 if(P==[0],return([0]));
 my(R=ellmul(E,P,ell),X=R[1]/d,C=R[2]/d^2,s=Mod(z,Mod(1,p)*(z^2-lift(d))),fa=1,L,n,e,k,Z);
 for(j=1,#program,L=program[j];if(L[1],fa=fa^2);
  if(L[2]==0,fa*=X-Mod(L[5],p),must(X!=Mod(L[5],p),"finite denominator");fa*=(Mod(L[3],p)*X+Mod(L[4],p)-s*C)/(X-Mod(L[5],p))));
 n=K[1]-X;must(n!=0&&fa!=0&&fa*fa^p==n^ell,"canonical norm input");
 e=lift(Mod(ell,p+1)^(-1));k=(ell*e-1)/(p+1);Z=fa^e/n^k;
 must(Z^ell==fa&&Z*Z^p==n,"canonical root");
 lift([X,C,polcoef(lift(Z),0),polcoef(lift(Z),1)])
};
cadd(P,Q,K,a,d,p)={
 if(P==[0],return(Q));if(Q==[0],return(P));
 my(U=Mod(1,p)*P,V=Mod(1,p)*Q);
 if(U[1]==V[1]&&U[2]+V[2]==0,return([0]));
 my(lam=if(U[1]==V[1],(3*U[1]^2+a)/(2*d*U[2]),(V[2]-U[2])/(V[1]-U[1])));
 my(X=d*lam^2-U[1]-V[1],C=lam*(U[1]-X)-U[2],H=U[2]+lam*(K[1]-U[1]));
 my(s=Mod(z,Mod(1,p)*(z^2-lift(d))),Z=(U[3]+s*U[4])*(V[3]+s*V[4])*(K[2]+s*H)/((K[1]-U[1])*(K[1]-V[1])));
 lift([X,C,polcoef(lift(Z),0),polcoef(lift(Z),1)])
};
{
 iferr(
 my(out=getenv("COCYCLE_OUT"),native=getenv("COCYCLE_NATIVE"),fixtures=read(getenv("COCYCLE_FIXTURE")),rows=read(Str(native,"/rows.gpvec")),bad=read(Str(native,"/negative-rows.gpvec")),E=ellinit([22,30],43));
 must(isprime(43)&&ellcard(E)==43&&#fixtures==4&&#rows==7396&&#bad==168,"small full coverage");
 my(refs=List(),pointchecks=0,pairchecks=0,rejections=0);
 for(ci=1,4,
  my(K=Mod(1,43)*fixtures[ci][1],r=K[1],y0=K[2],d=Mod(2,43),m=(3*r^2+27)/(2*y0),D=4*m^3-27*y0);
  my(al=-D/(27*d),be=-m^2/(3*d),ga=-2*m/(9*d),de=-1/(27*d),Ws=ellinit([al*ga-be^2/3,2*be^3/27-be*al*ga/3+al^2*de],43));
  my(iso=ellisogeny(E,x-d*r),V=ellinit(iso[1],43),u2=V.a6*Ws.a4/(V.a4*Ws.a6),u=sqrt(u2));
  my(src=concat([[0]],vector(42,i,fixtures[ci][2][i][1..2])),cp=concat([[0]],vector(42,i,fixtures[ci][2][i][3..6])),Wimages=List());
  must(#Set(src)==43&&ellmul(ellinit([27,36],43),K,3)==[0],"all distinct source points and exact small kernel");
  must(Ws.disc!=0&&Ws.j==V.j&&ellcard(Ws)==43,"independent degree3 quotient");
  my(first=compactmap(cp[2],K,al,be,43),firstV=ellisogenyapply(iso[2],mp(src[2],43)));
  if([u2*first[1],u2*u*first[2]]!=firstV,u=-u);
  must(V.a4==u2^2*Ws.a4&&V.a6==u2^3*Ws.a6,"quotient normalization");
  for(i=1,43,
   must(ellisoncurve(E,mp(src[i],43)),"source reference membership");
   my(Q=compactmap(cp[i],K,al,be,43),QV=if(Q==[0],[0],[u2*Q[1],u2*u*Q[2]]));
   must(QV==ellisogenyapply(iso[2],mp(src[i],43)),"fixed input compact/Velu reference");listput(Wimages,QV);pointchecks++;
  );
  listput(refs,[K,src,cp,al,be,iso[2],V,u2,u,Vec(Wimages)]);
 );
 for(i=1,#rows,
  my(row=rows[i],ci=row[1]+1,ii=row[2]+1,jj=row[3]+1,c=refs[ci],S=elladd(E,mp(c[2][ii],43),mp(c[2][jj],43)),idx=0);
  must(row[4]==lift(S),"native source reference differs from built-in GP");
  for(k=1,43,if(c[2][k]==lift(S),idx=k;break));must(idx>0&&row[5]==c[3][idx],"native compact sum differs from independent fixed isogeny tuple");
  my(W=compactmap(row[5],c[1],c[4],c[5],43),WV=if(W==[0],[0],[c[8]*W[1],c[8]*c[9]*W[2]]));
  must(WV==elladd(c[7],c[10][ii],c[10][jj]),"native compact sum differs from independent Weierstrass group law");pairchecks++;
 );
 for(i=1,#bad,
  my(row=bad[i],ci=row[1]+1,ii=row[2]+1,c=refs[ci],P=Mod(1,43)*row[3],original=c[3][ii],s=Mod(z,Mod(1,43)*(z^2-2)),Z=P[3]+s*P[4],K=c[1],m=(3*K[1]^2+27)/(2*K[2]),fa=m*P[1]+K[2]-m*K[1]-s*P[2]);
  must(P[1..2]==Mod(1,43)*original[1..2]&&Z*Z^43==K[1]-P[1],"wrong-fiber mutation preserves base and norm");
  must(Z^3!=fa,"independent wrong-fiber root rejection");rejections++;
 );
 write(Str(out,"/small-certificate.gpvec"),[43,3,4,pointchecks,pairchecks,rejections]);
 print("PASS native cocycle independent small replay:",pointchecks," input images;",pairchecks," pairs against independent Weierstrass/Velu;",rejections," norm-preserving wrong fibers rejected");
 my(field=getenv("COCYCLE_FIELD"),v=read(Str(field,"/source/candidate-audit.gpvec")),p=v[1],ell=v[2],q=v[3],d=Mod(2,p),K=Mod(1,p)*v[8],T=ellinit(Mod(1,p)*v[6],p),Et=ellinit(Mod(1,p)*v[7],p),G=Mod(1,p)*v[11]);
 read(Str(field,"/native-audit.gpvec"));
 must(isprime(p)&&isprime(ell)&&isprime(q)&&exponent(ell)+1==120&&ellcard(Et)==v[4]&&gcd(q,p+1)==1,"large declared class and torus separation");
 must(ell==1329227995784915872903164452570400763&&q==2489023279&&G!=[0]&&ellmul(Et,G,q)==[0],"exact large instance and subgroup binding");
 my(points=vector(65,i,phi(Et,ellmul(Et,G,i-1),ell,d,K,native_program,p)),largepairs=0,inverses=0,mutants=0,s=Mod(z,Mod(1,p)*(z^2-2)),unit=(1+s)/(1-s),large=List());
 must(unit!=1&&unit*unit^p==1&&gcd(ell,p+1)==1,"nontrivial norm-unit mutation");
 for(i=1,32,must(points[i+1]==native_rows[i][3..6],"large oracle/native input binding"));
 for(i=0,32,for(j=0,32,
  my(S=cadd(points[i+1],points[j+1],K,T.a4,d,p));must(S==points[i+j+1],"large GP cocycle differs from independent canonical isogeny image");
  listput(large,[i,j,S]);largepairs++;
 ));
 for(i=1,32,
  my(P=points[i+1],neg=lift([Mod(P[1],p),-Mod(P[2],p),Mod(P[3],p),-Mod(P[4],p)]));
  must(cadd(P,neg,K,T.a4,d,p)==[0],"large inverse branch");inverses++;
  my(Z=(Mod(P[3],p)+s*Mod(P[4],p))*unit,old=Mod(P[3],p)+s*Mod(P[4],p));
  must(Z*Z^p==old*old^p&&Z^ell!=old^ell,"large wrong-fiber rejection with unchanged norm");mutants++;
 );
 write(Str(out,"/large-sums.gpvec"),Vec(large));write(Str(out,"/large-certificate.gpvec"),[p,ell,q,65,largepairs,inverses,mutants]);
 print("PASS GP-only actual120 cocycle formula control:",largepairs," sums including origins;",inverses," inverse pairs;",mutants," norm-preserving wrong fibers; native large-field implementation and timings pending");
 ,failure,print(failure);quit(2));
}
quit(0);
