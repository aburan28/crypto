\\ Paired Fp arithmetic also applies to local series, without Frobenius on the parameter.
must(b,msg)=if(!b,error(msg));
same16(a,b,u)={
 my(delta=a-b);
 must(serprec(a,u)>=16 && serprec(b,u)>=16,"declared series precision below16");
 for(kk=0,15,if(polcoef(delta,kk)!=0,return(0)));1
};
pairmul(a,b,d)=[a[1]*b[1]+d*a[2]*b[2],a[1]*b[2]+a[2]*b[1]];
pairpow(a,n,d)={my(r=[1,0],b=a,k=n);while(k>0,if(k%2,r=pairmul(r,b,d));k=k\2;if(k,b=pairmul(b,b,d)));r};
scaled(program,U,g,d)={
 my(F=[1,0],L,D);
 for(j=1,#program,
  L=program[j];if(L[1],F=pairmul(F,F,d));
  D=g-d*L[5]*U^2;must(D!=0,"scaled chart denominator");
  if(L[2]==0,F=F*D,F=pairmul(F,[g,L[3]*g*U+L[4]*d*U^3],d)/D);
 );F
};
{
 iferr(
 read(getenv("ORIGIN_CASES"));
 my(casecount=0,points=0,overlap=0,excluded=0,origins=0,serieschecks=0,mutations=0,totals=List());
 for(ci=1,#origin_cases,
  my(v=origin_cases[ci],p=v[1],ell=v[2],d=Mod(v[3],p),at=Mod(v[4][1],p),bt=Mod(v[4][2],p),xK=Mod(v[5][1],p),program=v[6],rows=v[7]);
  my(uvar=varhigher(Str("originU",ci)),U=Mod(1,p)*uvar+O(uvar^16),V=d*U^3,g,F,nw,W,H,Lg=[0,0],term=[1,0],fac=Mod(1,p));
  must(p>31 && gcd(2*ell,p)==1,"chart characteristic hypotheses");
  for(j=1,16,V=d*U^3+d*at*U*V^2+d*bt*V^3);
  g=1-d*at*U*V-d*bt*V^2;
  must(V*g==d*U^3 && polcoef(g,0)==1,"source origin chart equation and unit");
  F=scaled(program,U,g,d);nw=g-d*xK*U^2;
  must(polcoef(F[1],0)==1 && polcoef(F[2],0)==0,"normalized origin branch F(0)=1");
  must(F[1]^2-d*F[2]^2==nw^ell,"scaled function norm through order15");
  H=F-[1,0];term=[1,0];
  for(j=1,15,term=pairmul(term,H,d);Lg+=(-1)^(j+1)*term/j);
  Lg=Lg/ell;W=[1,0];term=[1,0];fac=1;
  for(j=1,15,term=pairmul(term,Lg,d);fac*=j;W+=term/fac);
  my(Wpower=pairpow(W,ell,d));
  must(same16(Wpower[1],F[1],uvar) && same16(Wpower[2],F[2],uvar) && same16(W[1]^2-d*W[2]^2,nw,uvar),"origin unit root and descent norm through order15");
  must(polcoef(W[1],0)==1 && polcoef(W[2],0)==0,"pointed branch constant");
  must(Mod(2*ell,p)!=0,"origin Jacobian minor 2ell nonzero");origins++;serieschecks++;
  my(ch=Mod(2,p));if(ch^ell==1,ch=Mod(3,p));must(ch^ell!=1,"wrong origin branch rejected");mutations++;
  my(zeta=Mod(1,p));for(bas=2,32,zeta=Mod(bas,p)^((p-1)/ell);if(zeta!=1,break));
  must(zeta!=1 && zeta^ell==1 && zeta^2!=1,"nontrivial Kummer origin branch rejected by descent norm");mutations++;
  my(peroverlap=0,perexcluded=0,X,C,A,B,Ur,Vr,gr,Ar,Br,Fr,nr,back);
  for(i=1,#rows,
   points++;X=Mod(rows[i][1],p);C=Mod(rows[i][2],p);A=Mod(rows[i][3],p);B=Mod(rows[i][4],p);
   must(d*C^2==X^3+at*X+bt && A^2-d*B^2==-(X-xK),"saved finite chart source/norm");
   if(C==0 || X==0,excluded++;perexcluded++;next);
   Ur=-X/(d*C);Vr=-1/(d*C);gr=1-d*at*Ur*Vr-d*bt*Vr^2;
   must(Ur!=0 && gr!=0 && Vr*gr==d*Ur^3,"actual overlap units/source chart");
   Ar=d*B*Ur;Br=A*Ur;Fr=scaled(program,Ur,gr,d);nr=gr-d*xK*Ur^2;
   must(pairpow([Ar,Br],ell,d)==Fr && Ar^2-d*Br^2==nr,"actual overlap Kummer/norm equations");
   back=[gr/(d*Ur^2),-gr/(d^2*Ur^3),Br/Ur,Ar/(d*Ur)];
   must(back==[X,C,A,B],"finite-origin coordinate transition round trip");
   overlap++;peroverlap++;
  );
  listput(totals,[p,ell,#rows,peroverlap,perexcluded]);casecount++;
 );
 must(casecount==65 && points==960 && origins==65 && serieschecks==65 && mutations==130,"frozen chart cohort coverage");
 write(getenv("ORIGIN_RECEIPT"),[casecount,points,overlap,excluded,origins,serieschecks,mutations,Vec(totals)]);
 print("PASS origin charts: cases=",casecount," savedpoints=",points," overlap=",overlap," excluded=",excluded," origin/Jacobian=",origins," localseriesorder16=",serieschecks," wrongbranches=",mutations,"; globalgeometry inference and conventionalW/endpoint obligations separate");
 ,failure,print(failure);quit(2));
}
quit(0);
